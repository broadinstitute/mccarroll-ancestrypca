include { BCFTOOLS_ISEC           as BCFTOOLS_ISEC_COMMON_VARIANTS_PER_CONTIG } from '../../../modules/nf-core/bcftools/isec/main'
include { BCFTOOLS_MERGE          as BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG } from '../../../modules/nf-core/bcftools/merge/main'
include { BCFTOOLS_ANNOTATE       as BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG } from '../../../modules/nf-core/bcftools/annotate/main'
include { BCFTOOLS_PLUGINFILLTAGS as BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG } from '../../../modules/nf-core/bcftools/pluginfilltags/main'
include { BCFTOOLS_VIEW           as BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG } from '../../../modules/nf-core/bcftools/view/main'

workflow MERGE_COMMON_VARIANTS_PER_CONTIG {
    take:
    source_a_tuples
    source_b_tuples

    main:
    // Input: none.
    // Emits: empty versions channel that is progressively mixed with per-step version tuples/files.
    ch_versions = channel.empty()

    // Input: none.
    // Emits: value channel containing one empty path placeholder list for optional module inputs.
    ch_empty_path = channel.value([])

    // Input: none.
    // Emits: value channel containing one placeholder merge reference tuple [metaMap, referenceFiles, referenceIndexes].
    ch_merge_reference = channel.value([[:], [], []])

    // Input: source A and source B cleaned tuples shaped as [meta, path(variants), path(index)].
    // Emits: per-contig tuples [merged_meta, sourceATuple, sourceBTuple] after matching and validating both source collections.
    ch_paired_source_tuples = source_a_tuples
        .collect(flat: false)
        .map { tuples -> ['paired_sources', tuples ?: []] }
        .join(source_b_tuples.collect(flat: false).map { tuples -> ['paired_sources', tuples ?: []] })
        .flatMap { _key, sourceATuples, sourceBTuples ->
            validateAndPairSourceTuples(sourceATuples, sourceBTuples)
        }

    // Input: paired per-contig source tuples.
    // Emits: bcftools isec input tuples [merged_meta, List<path(vcf)>, List<path(index)>, [], [], []].
    ch_isec_input = ch_paired_source_tuples.map { meta, sourceATuple, sourceBTuple ->
        [
            meta,
            [sourceATuple[1], sourceBTuple[1]],
            [sourceATuple[2], sourceBTuple[2]],
            [],
            [],
            []
        ]
    }

    BCFTOOLS_ISEC_COMMON_VARIANTS_PER_CONTIG(ch_isec_input)
    EXTRACT_ISEC_SHARED_VARIANTS(BCFTOOLS_ISEC_COMMON_VARIANTS_PER_CONTIG.out.results)

    // Input: extracted shared source-specific VCFs and their tbis from the isec result directory.
    // Emits: bcftools merge input tuples [merged_meta, List<path(shared_vcf.gz)>, List<path(shared_vcf.gz.tbi)>, []].
    ch_merge_input = EXTRACT_ISEC_SHARED_VARIANTS.out.merge_input
        .map { meta, vcfs, tbis ->
            [meta, vcfs, tbis, []]
        }

    BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG(ch_merge_input, ch_merge_reference)

    // Input: merged cohort-level variant outputs plus their indexes.
    // Emits: bcftools annotate input tuples [meta, path(merged_vcf.gz), path(index), [], [], [], [], []].
    ch_merged_input = BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG.out.vcf
        .join(BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG.out.index)
        .map { meta, vcf, index ->
            [meta, vcf, index, [], [], [], [], []]
        }

    BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG(ch_merged_input)

    // Input: annotate index outputs, emitted as either tbi or csi.
    // Emits: one mixed index channel for the stale-INFO-stripped merged variants.
    ch_annotated_index = BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.tbi
        .mix(BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.csi)

    // Input: stale-INFO-stripped merged variants plus their indexes.
    // Emits: tuples [meta, path(clean_info_vcf.gz), path(index)] ready for fill-tags recomputation.
    ch_filltags_input = BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.vcf
        .join(ch_annotated_index)

    BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG(
        ch_filltags_input,
        ch_empty_path,
        ch_empty_path,
        ch_empty_path
    )

    // Input: fill-tags index outputs, emitted as either tbi or csi.
    // Emits: one mixed index channel for the filled-tags merged variants.
    ch_filled_tags_index = BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.tbi
        .mix(BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.csi)

    // Input: filled-tags merged variants plus their indexes.
    // Emits: tuples [meta, path(filled_tags_vcf.gz), path(index)] ready for common-variant filtering.
    ch_view_input = BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.vcf
        .join(ch_filled_tags_index)

    BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG(
        ch_view_input,
        ch_empty_path,
        ch_empty_path,
        ch_empty_path
    )

    // Input: final filtered common-variant VCF outputs plus their indexes.
    // Emits: tuples [merged_meta, path(common_vcf.gz), path(index)] for downstream whole-cohort concatenation.
    ch_common_indexed_tuples = BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG.out.vcf
        .join(BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG.out.tbi.mix(BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG.out.csi))
        .map { meta, vcf, index -> [meta, vcf, index] }

    // Input: final bcftools view outputs after exact-match merge, INFO refill, and common SNP filtering.
    // Emits: tuples [merged_meta, path(common_vcf.gz)] with one filtered cohort-level output per contig.
    ch_common_tuples = BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG.out.vcf

    // Input: version channels from isec, merge, annotate, fill-tags, and view.
    // Emits: one mixed versions channel for the per-contig common-variant merge slice.
    ch_versions = ch_versions
        .mix(BCFTOOLS_ISEC_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)

    emit:
    common_tuples         = ch_common_tuples
    common_indexed_tuples = ch_common_indexed_tuples
    versions              = ch_versions
}

process EXTRACT_ISEC_SHARED_VARIANTS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(isec_dir)

    output:
    tuple val(meta), path('*.vcf.gz'), path('*.vcf.gz.tbi'), emit: merge_input

    script:
    def sourceAName = "${meta.id}.source_a.shared.vcf.gz"
    def sourceBName = "${meta.id}.source_b.shared.vcf.gz"
    """
    cp ${isec_dir}/0000.vcf.gz ${sourceAName}
    cp ${isec_dir}/0000.vcf.gz.tbi ${sourceAName}.tbi
    cp ${isec_dir}/0001.vcf.gz ${sourceBName}
    cp ${isec_dir}/0001.vcf.gz.tbi ${sourceBName}.tbi
    """

    stub:
    def sourceAName = "${meta.id}.source_a.shared.vcf.gz"
    def sourceBName = "${meta.id}.source_b.shared.vcf.gz"
    """
    echo '' | gzip > ${sourceAName}
    touch ${sourceAName}.tbi
    echo '' | gzip > ${sourceBName}
    touch ${sourceBName}.tbi
    """
}

def validateAndPairSourceTuples(sourceATuples, sourceBTuples) {
    sourceATuples = normalizeTupleCollection(sourceATuples)
    sourceBTuples = normalizeTupleCollection(sourceBTuples)

    if (!sourceATuples) {
        error('MERGE_COMMON_VARIANTS_PER_CONTIG requires at least one source A tuple.')
    }

    if (!sourceBTuples) {
        error('MERGE_COMMON_VARIANTS_PER_CONTIG requires at least one source B tuple.')
    }

    def sourceAByContig = indexTuplesByContig(sourceATuples, 'source A')
    def sourceBByContig = indexTuplesByContig(sourceBTuples, 'source B')

    def sourceAContigs = sourceAByContig.keySet() as Set
    def sourceBContigs = sourceBByContig.keySet() as Set

    if (sourceAContigs != sourceBContigs) {
        def onlySourceA = (sourceAContigs - sourceBContigs).sort()
        def onlySourceB = (sourceBContigs - sourceAContigs).sort()
        def details = []

        if (onlySourceA) {
            details << "source A only: ${onlySourceA.join(', ')}"
        }

        if (onlySourceB) {
            details << "source B only: ${onlySourceB.join(', ')}"
        }

        error("MERGE_COMMON_VARIANTS_PER_CONTIG requires matching contigs across both sources; ${details.join('; ')}")
    }

    sourceAContigs.toList().sort().collect { contig ->
        def sourceATuple = sourceAByContig[contig]
        def sourceBTuple = sourceBByContig[contig]
        def sourceAMeta = sourceATuple[0]
        def sourceBMeta = sourceBTuple[0]
        def mergedMeta = buildMergedMeta(sourceAMeta, sourceBMeta, contig)

        [mergedMeta, sourceATuple, sourceBTuple]
    }
}

def normalizeTupleCollection(tuples) {
    if (!tuples) {
        return []
    }

    if (tuples instanceof List && tuples.size() >= 3 && tuples[0] instanceof Map) {
        return [tuples]
    }

    tuples
}

def indexTuplesByContig(tuples, label) {
    def tuplesByContig = [:]

    tuples.each { tuple ->
        if (!(tuple instanceof List) || tuple.size() < 3) {
            error("MERGE_COMMON_VARIANTS_PER_CONTIG expects ${label} tuples shaped as [meta, variants, index].")
        }

        def meta = tuple[0]
        if (!(meta instanceof Map)) {
            error("MERGE_COMMON_VARIANTS_PER_CONTIG expects ${label} tuple metadata to be a map.")
        }

        if (!meta.id || !meta.source || !meta.contig) {
            error("MERGE_COMMON_VARIANTS_PER_CONTIG expects ${label} metadata with id, source, and contig. Observed ${meta}")
        }

        if (tuplesByContig.containsKey(meta.contig)) {
            error("MERGE_COMMON_VARIANTS_PER_CONTIG received multiple ${label} tuples for contig '${meta.contig}'.")
        }

        tuplesByContig[meta.contig] = tuple
    }

    tuplesByContig
}

def buildMergedMeta(sourceAMeta, sourceBMeta, contig) {
    [
        id         : "${sourceAMeta.source}__${sourceBMeta.source}__${contig}",
        contig     : contig,
        source_a   : sourceAMeta.source,
        source_b   : sourceBMeta.source,
        source_a_id: sourceAMeta.id,
        source_b_id: sourceBMeta.id
    ]
}