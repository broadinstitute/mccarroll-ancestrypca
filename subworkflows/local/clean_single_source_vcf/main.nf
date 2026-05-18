include { BCFTOOLS_NORM as BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE } from '../../../modules/nf-core/bcftools/norm/main'
include { BCFTOOLS_QUERY as BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE } from '../../../modules/nf-core/bcftools/query/main'
include { BCFTOOLS_PLUGINFIXPLOIDY as BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE } from '../../../modules/nf-core/bcftools/pluginfixploidy/main'
include { FILTER_DUPLICATE_VARIANT_IDS } from '../../../modules/local/bcftools/filter_duplicate_variant_ids/main'
include { SET_VARIANT_IDS } from '../../../modules/local/bcftools/set_variant_ids/main'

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
    // Emits: tuples [meta, path(annotated_variants), path(index), path(id_list.txt)] for duplicate filtering.
    ch_duplicate_filter_inputs = ch_annotated_tuples
        .join(BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE.out.output)

    FILTER_DUPLICATE_VARIANT_IDS(
        ch_duplicate_filter_inputs
    )

    // Input: duplicate-filtered variant outputs plus their indexes.
    // Emits: tuples [meta, path(filtered_variants), path(index)] for the downstream fixploidy step.
    ch_duplicate_filtered_index = FILTER_DUPLICATE_VARIANT_IDS.out.csi.mix(FILTER_DUPLICATE_VARIANT_IDS.out.tbi)
    ch_duplicate_filtered_tuples = FILTER_DUPLICATE_VARIANT_IDS.out.vcf
        .join(ch_duplicate_filtered_index)

    BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE(
        ch_duplicate_filtered_tuples,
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
        .mix(FILTER_DUPLICATE_VARIANT_IDS.out.versions)
        .mix(BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE.out.versions_bcftools)

    emit:
    cleaned_tuples   = ch_cleaned_tuples
    duplicate_counts = FILTER_DUPLICATE_VARIANT_IDS.out.duplicate_counts
    versions         = ch_versions
}