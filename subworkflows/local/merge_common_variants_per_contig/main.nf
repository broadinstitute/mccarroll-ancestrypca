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
    ch_versions = channel.empty()
    ch_empty_path = Channel.value([])
    ch_merge_reference = Channel.value([[:], [], []])

    ch_paired_source_tuples = source_a_tuples
        .collect(flat: false)
        .map { tuples -> tuples ?: [] }
        .combine(source_b_tuples.collect(flat: false).map { tuples -> tuples ?: [] })
        .flatMap { pair ->
            validateAndPairSourceTuples(pair[0], pair[1])
        }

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

    ch_merge_input = EXTRACT_ISEC_SHARED_VARIANTS.out.merge_input
        .map { meta, vcfs, tbis ->
            [meta, vcfs, tbis, []]
        }

    BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG(ch_merge_input, ch_merge_reference)

    ch_merged_input = BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG.out.vcf
        .join(BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG.out.index)
        .map { meta, vcf, index ->
            [meta, vcf, index, [], [], [], [], []]
        }

    BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG(ch_merged_input)

    ch_annotated_index = BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.tbi
        .mix(BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.csi)
    ch_filltags_input = BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.vcf
        .join(ch_annotated_index)

    BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG(
        ch_filltags_input,
        ch_empty_path,
        ch_empty_path,
        ch_empty_path
    )

    ch_filled_tags_index = BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.tbi
        .mix(BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.csi)
    ch_view_input = BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.vcf
        .join(ch_filled_tags_index)

    BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG(
        ch_view_input,
        ch_empty_path,
        ch_empty_path,
        ch_empty_path
    )

    ch_common_tuples = BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG.out.vcf
    ch_versions = ch_versions
        .mix(BCFTOOLS_ISEC_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)
        .mix(BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG.out.versions_bcftools)

    emit:
    common_tuples = ch_common_tuples
    versions      = ch_versions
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