include { BCFTOOLS_NORM as BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE } from '../../../modules/nf-core/bcftools/norm/main'
include { BCFTOOLS_QUERY as BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE } from '../../../modules/nf-core/bcftools/query/main'
include { BCFTOOLS_PLUGINFIXPLOIDY as BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE } from '../../../modules/nf-core/bcftools/pluginfixploidy/main'

workflow CLEAN_SINGLE_SOURCE_VCF {
    take:
    normalized_tuples
    reference_fasta

    main:
    BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE(normalized_tuples, reference_fasta)

    // Input: bcftools norm index outputs, emitted as either csi or tbi depending on module configuration.
    // Emits: one mixed index channel keyed by normalized tuple metadata.
    ch_norm_index = BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE.out.csi.mix(BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE.out.tbi)

    // Input: normalized variant outputs and their indexes from BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE.
    // Emits: tuples [meta, path(normalized_variants), path(index)] ready for ID standardization.
    ch_norm_tuples = BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE.out.vcf
        .join(ch_norm_index)

    SET_VARIANT_IDS(ch_norm_tuples)

    // Input: SET_VARIANT_IDS index outputs, emitted as either csi or tbi.
    // Emits: one mixed index channel for annotated variant files.
    ch_annotated_index = SET_VARIANT_IDS.out.csi.mix(SET_VARIANT_IDS.out.tbi)

    // Input: SET_VARIANT_IDS variant outputs, emitted as either bcf.gz or vcf.gz.
    // Emits: one mixed annotated-variant channel keyed by metadata.
    ch_annotated_variant = SET_VARIANT_IDS.out.vcf_bcf.mix(SET_VARIANT_IDS.out.vcf_gz)

    // Input: annotated variant outputs plus their indexes.
    // Emits: tuples [meta, path(annotated_variants), path(index)] for duplicate-ID checking.
    ch_annotated_tuples = ch_annotated_variant
        .join(ch_annotated_index)

    BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE(
        ch_annotated_tuples,
        channel.value([]),
        channel.value([]),
        channel.value([])
    )

    // Input: annotated tuples joined with their queried variant-ID text files.
    // Emits: tuples [meta, path(annotated_variants), path(index), path(duplicate_counts.txt)] after duplicate-ID validation.
    ch_duplicate_checks = ch_annotated_tuples
        .join(BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE.out.output)
        .map { meta, annotatedVcf, annotatedIndex, idListFile ->
            validateUniqueVariantIds(meta, annotatedVcf, annotatedIndex, idListFile)
        }

    BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE(
        ch_duplicate_checks.map { meta, annotatedVcf, annotatedIndex, _duplicateCounts -> [meta, annotatedVcf, annotatedIndex] },
        channel.value([]),
        channel.value([]),
        channel.value([]),
        channel.value([])
    )

    // Input: fixploidy index outputs, emitted as either csi or tbi.
    // Emits: one mixed index channel for the cleaned single-source outputs.
    ch_fixed_index = BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE.out.csi.mix(BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE.out.tbi)

    // Input: fixploidy variant outputs plus their indexes.
    // Emits: cleaned tuples [meta, path(cleaned_variants), path(index)] for downstream cross-source merging.
    ch_cleaned_tuples = BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE.out.vcf
        .join(ch_fixed_index)
        .map { meta, vcf, index -> [meta, vcf, index] }

    // Input: version channels from norm, set-id, query, and fixploidy steps.
    // Emits: one mixed versions channel for the single-source cleanup slice.
    ch_versions = BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE.out.versions_bcftools
        .mix(SET_VARIANT_IDS.out.versions)
        .mix(BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE.out.versions_bcftools)
        .mix(BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE.out.versions_bcftools)

    emit:
    cleaned_tuples   = ch_cleaned_tuples
    duplicate_counts = ch_duplicate_checks.map { meta, _vcf, _index, duplicateCounts -> [meta, duplicateCounts] }
    versions         = ch_versions
}

def validateUniqueVariantIds(meta, annotatedVcf, annotatedIndex, idListFile) {
    def duplicateCounts = [:].withDefault { 0 }
    idListFile.text.readLines().findAll { line -> line }.each { variantId ->
        duplicateCounts[variantId] = duplicateCounts[variantId] + 1
    }

    def duplicates = duplicateCounts.findAll { _variantId, count -> count > 1 }
    def duplicateCountsFile = new File("${idListFile.parent}/${meta.id}.duplicate_id_counts.txt")
    duplicateCountsFile.text = duplicates.keySet().sort().collect { variantId ->
        "${duplicateCounts[variantId]}\t${variantId}"
    }.join('\n') + (duplicates ? '\n' : '')

    if (duplicates) {
        error("Duplicate variant IDs detected for '${meta.id}': ${duplicates.keySet().sort().join(', ')}")
    }

    [meta, annotatedVcf, annotatedIndex, duplicateCountsFile]
}

process SET_VARIANT_IDS {
    tag "${meta.id}"
    label 'process_low'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b4d52ca9a56d07be3f78a12af654e5116f5112908dba277e6796fd9dfb83fe5/data' :
        'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'}"

    input:
    tuple val(meta), path(vcf), path(index)

    output:
    tuple val(meta), path('*.bcf.gz'), emit: vcf_bcf, optional: true
    tuple val(meta), path('*.vcf.gz'), emit: vcf_gz, optional: true
    tuple val(meta), path('*.csi'), emit: csi, optional: true
    tuple val(meta), path('*.tbi'), emit: tbi, optional: true
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d; s/^.*bcftools //'") , emit: versions, topic: versions

    script:
    def outputType = task.ext.output_type ?: 'b'
    def outputExtension = outputType == 'z' ? 'vcf.gz' : 'bcf.gz'
    def writeIndexArg = outputType == 'z' ? '--write-index=tbi' : '--write-index'
    def prefix = "${meta.id}.annotated"
    """
    bcftools annotate \
        --remove ID \
        --set-id '%CHROM:%POS:%REF:%ALT' \
        --output-type ${outputType} \
        ${writeIndexArg} \
        --output ${prefix}.${outputExtension} \
        ${vcf}
    """

    stub:
    def outputType = task.ext.output_type ?: 'b'
    def outputExtension = outputType == 'z' ? 'vcf.gz' : 'bcf.gz'
    def indexExtension = outputType == 'z' ? 'tbi' : 'csi'
    def prefix = "${meta.id}.annotated"
    """
    echo '##fileformat=VCFv4.2' | gzip > ${prefix}.${outputExtension}
    touch ${prefix}.${outputExtension}.${indexExtension}
    """
}