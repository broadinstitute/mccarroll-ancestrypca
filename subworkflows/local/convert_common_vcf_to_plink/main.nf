include { PLINK_VCF as PLINK_VCF_CONVERT_COMMON_VCF } from '../../../modules/local/plink/vcf/main'

workflow CONVERT_COMMON_VCF_TO_PLINK {
    take:
    concatenated_common_vcf
    split_x_start
    split_x_end

    main:
    // Input: concatenated cohort VCF tuples plus workflow-provided split-X coordinates.
    // Emits: module input tuples [meta, path(common_all_contigs.vcf.gz), split_x_start, split_x_end].
    ch_plink_input = concatenated_common_vcf
        .combine(split_x_start)
        .combine(split_x_end)
        .map { meta, vcf, resolvedSplitXStart, resolvedSplitXEnd ->
            [meta, vcf, resolvedSplitXStart, resolvedSplitXEnd]
        }

    // Input: concatenated cohort VCF tuples with explicit split-X coordinates.
    // Emits: PLINK import outputs on separate channels for the same metadata map.
    PLINK_VCF_CONVERT_COMMON_VCF(ch_plink_input)

    // Input: PLINK bed, bim, and fam outputs emitted separately for the imported cohort dataset.
    // Emits: one joined tuple [meta, path(bed), path(bim), path(fam)] for downstream PLINK-based QC leaves.
    ch_plink_tuples = PLINK_VCF_CONVERT_COMMON_VCF.out.bed
        .join(PLINK_VCF_CONVERT_COMMON_VCF.out.bim)
        .join(PLINK_VCF_CONVERT_COMMON_VCF.out.fam)
        .map { meta, bed, bim, fam -> [meta, bed, bim, fam] }

    // Input: version tuples emitted by the PLINK VCF import module.
    // Emits: one versions channel for the VCF-to-PLINK conversion slice.
    ch_versions = PLINK_VCF_CONVERT_COMMON_VCF.out.versions_plink

    emit:
    plink_tuples = ch_plink_tuples
    versions     = ch_versions
}