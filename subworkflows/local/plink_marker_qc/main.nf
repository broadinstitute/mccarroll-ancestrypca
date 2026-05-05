include { PLINK_MISSING } from '../../../modules/local/plink/missing/main'
include { PLINK_PRUNE_LONG_RANGE_LD } from '../../../modules/local/plink/prune_long_range_ld/main'
include { PLINK_EXTRACT_MISSING_ARTIFACTS } from '../../../modules/local/plink/extract_missing_artifacts/main'
include { PLINK_EXTRACT_HWE_EXCLUSIONS } from '../../../modules/local/plink/extract_hwe_exclusions/main'
include { PLINK_EXTRACT_LD_EXCLUSIONS } from '../../../modules/local/plink/extract_ld_exclusions/main'
include { PLINK_MERGE_EXCLUSIONS } from '../../../modules/local/plink/merge_exclusions/main'
include { PLINK_HWE as PLINK_HWE_QC } from '../../../modules/nf-core/plink/hwe/main'
include { PLINK_EXCLUDE as PLINK_EXCLUDE_QC } from '../../../modules/nf-core/plink/exclude/main'
include { PLINK_INDEPPAIRWISE as PLINK_INDEPPAIRWISE_QC } from '../../../modules/nf-core/plink/indeppairwise/main'
include { PLINK_EXTRACT as PLINK_EXTRACT_QC } from '../../../modules/nf-core/plink/extract/main'

workflow PLINK_MARKER_QC {
    take:
    plink_tuples
    ld_bed
    lmiss
    hwe_pval

    main:
    // Input: one binary PLINK trio [meta, path(bed), path(bim), path(fam)].
    // Emits: per-marker and per-sample missingness tables for the unfiltered dataset.
    PLINK_MISSING(plink_tuples)

    // Input: one binary PLINK trio [meta, path(bed), path(bim), path(fam)].
    // Emits: Hardy-Weinberg tables for the unfiltered dataset.
    PLINK_HWE_QC(plink_tuples)

    // Input: one PLINK trio plus one workflow-level long-range LD BED path.
    // Emits: `.set` membership text assigning markers to the configured LD regions.
    PLINK_PRUNE_LONG_RANGE_LD(plink_tuples.combine(ld_bed))

    // Input: missingness outputs plus the workflow-level `lmiss` threshold.
    // Emits: marker missingness exclusions and cumulative locus/individual histogram text files.
    PLINK_EXTRACT_MISSING_ARTIFACTS(
        PLINK_MISSING.out.lmiss
            .join(PLINK_MISSING.out.imiss)
            .combine(lmiss)
    )

    // Input: HWE output plus the workflow-level heterozygote-excess p-value threshold.
    // Emits: a marker exclusion list containing HWE failures only.
    PLINK_EXTRACT_HWE_EXCLUSIONS(PLINK_HWE_QC.out.hwe.combine(hwe_pval))

    // Input: `.set` output from PLINK `--make-set --write-set`.
    // Emits: sorted unique long-range LD exclusion markers.
    PLINK_EXTRACT_LD_EXCLUSIONS(PLINK_PRUNE_LONG_RANGE_LD.out.set)

    // Input: marker exclusion lists from missingness, HWE, and LD-region parsing.
    // Emits: one sorted unique combined exclusion list for downstream pruning.
    PLINK_MERGE_EXCLUSIONS(
        PLINK_EXTRACT_MISSING_ARTIFACTS.out.miss_ex
            .join(PLINK_EXTRACT_HWE_EXCLUSIONS.out.hwe_ex)
            .join(PLINK_EXTRACT_LD_EXCLUSIONS.out.ld_ex)
    )

    // Input: one PLINK trio plus the combined exclusion marker list.
    // Emits: an excluded PLINK trio with missing/HWE/LD markers removed before LD pruning.
    PLINK_EXCLUDE_QC(plink_tuples.join(PLINK_MERGE_EXCLUSIONS.out.ex))

    // Input: separate excluded PLINK bed/bim/fam emits.
    // Emits: one excluded PLINK trio [meta, path(bed), path(bim), path(fam)] for pruning and final extraction.
    ch_excluded_tuples = PLINK_EXCLUDE_QC.out.bed
        .join(PLINK_EXCLUDE_QC.out.bim)
        .join(PLINK_EXCLUDE_QC.out.fam)

    // Input: the exclusion-filtered PLINK trio.
    // Emits: prune.in and prune.out marker lists from PLINK LD pruning.
    PLINK_INDEPPAIRWISE_QC(ch_excluded_tuples, 50, 5, 0.2)

    // Input: the exclusion-filtered PLINK trio plus prune.in retained markers.
    // Emits: one qc-pruned PLINK trio containing only retained variants.
    PLINK_EXTRACT_QC(ch_excluded_tuples.join(PLINK_INDEPPAIRWISE_QC.out.prunein))

    // Input: PLINK extract bed, bim, and fam outputs emitted separately after exclusion and pruning.
    // Emits: one qc-pruned PLINK trio [meta, path(bed), path(bim), path(fam)] for downstream PCA leaves.
    ch_qc_pruned_tuples = PLINK_EXTRACT_QC.out.bed
        .join(PLINK_EXTRACT_QC.out.bim)
        .join(PLINK_EXTRACT_QC.out.fam)

    // Input: version tuples emitted by the PLINK-based marker-QC modules.
    // Emits: one versions channel for the marker-QC slice.
    ch_versions = PLINK_MISSING.out.versions_plink
        .mix(PLINK_HWE_QC.out.versions_plink)
        .mix(PLINK_PRUNE_LONG_RANGE_LD.out.versions_plink)
        .mix(PLINK_EXCLUDE_QC.out.versions_plink)
        .mix(PLINK_INDEPPAIRWISE_QC.out.versions_plink)
        .mix(PLINK_EXTRACT_QC.out.versions_plink)

    emit:
    miss_ex          = PLINK_EXTRACT_MISSING_ARTIFACTS.out.miss_ex
    hwe_ex           = PLINK_EXTRACT_HWE_EXCLUSIONS.out.hwe_ex
    ld_ex            = PLINK_EXTRACT_LD_EXCLUSIONS.out.ld_ex
    ex               = PLINK_MERGE_EXCLUSIONS.out.ex
    prune_in         = PLINK_INDEPPAIRWISE_QC.out.prunein
    prune_out        = PLINK_INDEPPAIRWISE_QC.out.pruneout
    lhist            = PLINK_EXTRACT_MISSING_ARTIFACTS.out.lhist
    ihist            = PLINK_EXTRACT_MISSING_ARTIFACTS.out.ihist
    qc_pruned_tuples = ch_qc_pruned_tuples
    versions         = ch_versions
}