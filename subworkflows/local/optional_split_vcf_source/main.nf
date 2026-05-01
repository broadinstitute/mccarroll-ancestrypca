include { BCFTOOLS_INDEX } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_SPLIT } from '../../../modules/nf-core/bcftools/split/main'
include { BCFTOOLS_VIEW  } from '../../../modules/nf-core/bcftools/view/main'

workflow OPTIONAL_SPLIT_VCF_SOURCE {
    take:
    contig_source_pairs

    main:
    ch_passthrough_sources = contig_source_pairs.filter { meta, _vcf, _tbi, contigPlanList ->
        meta.source_contig_count == 1
    }
    ch_split_sources = contig_source_pairs.filter { meta, _vcf, _tbi, _contigPlanList ->
        meta.source_contig_count != 1
    }

    ch_passthrough_normalized = ch_passthrough_sources.map { meta, vcf, tbi, contigPlanList ->
        if (contigPlanList.size() != 1) {
            error("Expected exactly one requested contig plan for single-contig source '${meta.id}', observed ${contigPlanList.size()}")
        }

        [createNormalizedMeta(meta, vcf, tbi, contigPlanList[0]), vcf, tbi]
    }

    ch_split_plan_lookup = ch_split_sources.map { meta, vcf, tbi, contigPlanList ->
        def splitMeta = createSplitSourceMeta(meta, contigPlanList)
        [
            splitMeta,
            [
                source_vcf_name  : vcf.name,
                source_index_name: tbi.name,
                contig_plans     : contigPlanList
            ]
        ]
    }
    ch_split_inputs = ch_split_sources.map { meta, vcf, tbi, contigPlanList ->
        [createSplitSourceMeta(meta, contigPlanList), vcf, tbi]
    }

    BCFTOOLS_VIEW(ch_split_inputs, [], [], [])

    ch_filtered_split_inputs = BCFTOOLS_VIEW.out.vcf.join(BCFTOOLS_VIEW.out.tbi)

    BCFTOOLS_SPLIT(ch_filtered_split_inputs)

    ch_split_normalized_input = BCFTOOLS_SPLIT.out.split_vcf
        .join(ch_split_plan_lookup)
        .flatMap { meta, splitVcfFiles, splitPlanInfo ->
            def splitVcfs = splitVcfFiles instanceof List ? splitVcfFiles : [splitVcfFiles]
            def contigPlansByContig = splitPlanInfo.contig_plans.collectEntries { contigPlan ->
                [(contigPlan.contig): contigPlan]
            }

            splitVcfs.collect { splitVcf ->
                def contig = parseSplitContig(meta.id, splitVcf.name)
                def contigPlan = contigPlansByContig[contig]

                if (!contigPlan) {
                    error("Split output '${splitVcf.name}' did not match any requested contig plan for source '${meta.id}'")
                }

                [createNormalizedMeta(meta, splitPlanInfo.source_vcf_name, splitPlanInfo.source_index_name, contigPlan), splitVcf]
            }
        }

    BCFTOOLS_INDEX(ch_split_normalized_input)

    ch_split_normalized = ch_split_normalized_input.join(BCFTOOLS_INDEX.out.tbi)
        .map { meta, vcf, tbi -> [meta, vcf, tbi] }

    ch_versions = ch_passthrough_normalized
        .map { _meta, _vcf, _tbi -> null }
        .filter { false }
        .mix(BCFTOOLS_VIEW.out.versions_bcftools)
        .mix(BCFTOOLS_SPLIT.out.versions_bcftools)
        .mix(BCFTOOLS_INDEX.out.versions_bcftools)

    emit:
    normalized_tuples = ch_passthrough_normalized.mix(ch_split_normalized)
    versions          = ch_versions
}

def createNormalizedMeta(meta, sourceVcf, sourceIndex, contigPlan) {
    def sourceVcfName = sourceVcf instanceof CharSequence ? sourceVcf.toString() : sourceVcf.name
    def sourceIndexName = sourceIndex instanceof CharSequence ? sourceIndex.toString() : sourceIndex.name

    meta + [
        id               : "${meta.id}__${contigPlan.contig}",
        source_id        : meta.id,
        source_vcf_name  : sourceVcfName,
        source_index_name: sourceIndexName,
        contig           : contigPlan.contig,
        region_start     : contigPlan.region_start,
        region_end       : contigPlan.region_end,
        record_count     : contigPlan.record_count
    ]
}

def createSplitSourceMeta(meta, contigPlanList) {
    meta + [requested_contigs_csv: contigPlanList.collect { contigPlan -> contigPlan.contig }.join(',')]
}

def parseSplitContig(metaId, splitVcfName) {
    def prefix = "${metaId}."
    def suffix = '.vcf.gz'

    if (!splitVcfName.startsWith(prefix) || !splitVcfName.endsWith(suffix)) {
        error("Expected split VCF name '${splitVcfName}' to match '${prefix}<contig>${suffix}'")
    }

    splitVcfName.substring(prefix.size(), splitVcfName.size() - suffix.size())
}