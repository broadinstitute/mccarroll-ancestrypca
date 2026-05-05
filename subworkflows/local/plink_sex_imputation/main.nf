include { PLINK_IMPUTE_SEX } from '../../../modules/local/plink/impute_sex/main'
include { PLINK_EXTRACT_SEX_CALLS } from '../../../modules/local/plink/extract_sex_calls/main'
include { PLINK_ASSOC_FISHER } from '../../../modules/local/plink/assoc_fisher/main'
include { PLINK_EXTRACT_SEX_EXCLUSIONS } from '../../../modules/local/plink/extract_sex_exclusions/main'

workflow PLINK_SEX_IMPUTATION {
    take:
    qc_pruned_plink_tuples
    sex_impute_female_max
    sex_impute_male_min
    sex_assoc_p

    main:
    // Input: qc-pruned PLINK tuples plus workflow-provided female/male F-stat thresholds.
    // Emits: module input tuples [meta, bed, bim, fam, female_max, male_min] for PLINK --impute-sex.
    ch_impute_sex_input = qc_pruned_plink_tuples
        .combine(sex_impute_female_max)
        .combine(sex_impute_male_min)

    // Input: qc-pruned PLINK tuples with explicit imputation thresholds.
    // Emits: separate bed, bim, fam, and sexcheck outputs for the sex-imputed dataset.
    PLINK_IMPUTE_SEX(ch_impute_sex_input)

    // Input: sex-imputed bed, bim, and fam outputs emitted separately for the same metadata map.
    // Emits: one joined tuple [meta, bed, bim, fam] for downstream sex-association filtering.
    ch_sex_imputed_tuples = PLINK_IMPUTE_SEX.out.bed
        .join(PLINK_IMPUTE_SEX.out.bim)
        .join(PLINK_IMPUTE_SEX.out.fam)
        .map { meta, bed, bim, fam -> [meta, bed, bim, fam] }

    // Input: sexcheck reports produced from sex-imputed PLINK trios.
    // Emits: confident donor keep lists and ambiguous donor summaries keyed by the same metadata map.
    PLINK_EXTRACT_SEX_CALLS(PLINK_IMPUTE_SEX.out.sexcheck)

    // Input: sex-imputed PLINK tuples joined with confident donor keep lists.
    // Emits: one PLINK sex-association report per metadata map using only confident donors.
    PLINK_ASSOC_FISHER(ch_sex_imputed_tuples.join(PLINK_EXTRACT_SEX_CALLS.out.sex_confident_keep))

    // Input: sex-association reports plus the workflow-provided p-value threshold.
    // Emits: sorted marker exclusion lists for downstream PCA filtering.
    PLINK_EXTRACT_SEX_EXCLUSIONS(PLINK_ASSOC_FISHER.out.assoc_fisher.combine(sex_assoc_p))

    // Input: version tuples from the PLINK runtime modules.
    // Emits: one mixed versions channel for this subworkflow.
    ch_versions = PLINK_IMPUTE_SEX.out.versions_plink
        .mix(PLINK_ASSOC_FISHER.out.versions_plink)

    emit:
    sex_imputed_tuples    = ch_sex_imputed_tuples
    sexcheck              = PLINK_IMPUTE_SEX.out.sexcheck
    sex_confident_keep    = PLINK_EXTRACT_SEX_CALLS.out.sex_confident_keep
    sex_ambiguous_samples = PLINK_EXTRACT_SEX_CALLS.out.sex_ambiguous_samples
    assoc_fisher          = PLINK_ASSOC_FISHER.out.assoc_fisher
    sex_ex                = PLINK_EXTRACT_SEX_EXCLUSIONS.out.sex_ex
    versions              = ch_versions
}