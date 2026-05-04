include { GATHER_METADATA } from '../gather_metadata/main'
include { OPTIONAL_SPLIT_VCF_SOURCE } from '../optional_split_vcf_source/main'
include { VALIDATE_NORMALIZED_VCF_SOURCE } from '../validate_normalized_vcf_source/main'

workflow NORMALIZE_VCF_SOURCE {
    take:
    source_pairs
    requested_contigs_file

    main:
    GATHER_METADATA(source_pairs, requested_contigs_file)
    OPTIONAL_SPLIT_VCF_SOURCE(GATHER_METADATA.out.contig_source_pairs)
    VALIDATE_NORMALIZED_VCF_SOURCE(OPTIONAL_SPLIT_VCF_SOURCE.out.normalized_tuples, GATHER_METADATA.out.requested_list)

    // Input: versions channels from metadata gathering, optional splitting, and normalized-source validation.
    // Emits: one mixed versions channel containing version tuples/files for the full normalization slice.
    ch_versions = GATHER_METADATA.out.versions
        .mix(OPTIONAL_SPLIT_VCF_SOURCE.out.versions)
        .mix(VALIDATE_NORMALIZED_VCF_SOURCE.out.versions)

    emit:
    normalized_tuples = VALIDATE_NORMALIZED_VCF_SOURCE.out.normalized_tuples
    versions          = ch_versions
}