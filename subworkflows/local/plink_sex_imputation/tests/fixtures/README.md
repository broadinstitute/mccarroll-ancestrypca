# PLINK Sex Imputation Test Fixtures

This fixture directory contains two binary PLINK trios used by the `PLINK_SEX_IMPUTATION` subworkflow tests.

## `sex_qc_pruned.*`

This panel contains four confidently female samples (`F1`-`F4`), four confidently male samples (`M1`-`M4`), and one ambiguous sample (`U1`) at the default `--impute-sex 0.2 0.8` thresholds.

Markers:

- `x1`-`x4`: non-PAR chrX markers used to drive PLINK sex imputation. Each marker also carries one homozygous alternate call in a different male-like sample so the sex-association report has low non-zero `F_U` values and finite odds ratios.
- `auto_sex_assoc`: autosomal marker that is strongly associated with inferred sex among the confident donor subset.
- `auto_na`: autosomal marker that yields an `NA` odds ratio / non-informative association row and must not appear in `sex.ex`.
- `xy_not_sig`: chromosome `25` marker that survives `--autosome-xy` but is not significantly associated with sex.

Expected behavior:

- Default thresholds classify `F1`-`F4` as female, `M1`-`M4` as male, and `U1` as ambiguous.
- Raising the female threshold to `0.5` promotes `U1` into the confident set.
- `auto_sex_assoc` is the only marker expected in `sex.ex` at `sex_assoc_p = 1e-3`.
- The `assoc.fisher` report should show `F_U = 0.25` and non-`NA` odds ratios for `x1`-`x4`.

## `sex_qc_pruned_no_confident.*`

This panel contains only borderline chrX heterozygosity patterns.

Expected behavior:

- Default thresholds classify every donor as `SNPSEX = 0`.
- The helper that extracts confident donor calls must fail with an explicit empty-confident-set error.

## A note on data set size

This fixture is intentionally small and synthetic. It is designed to exercise
the --impute-sex threshold behavior and to keep the chrX association rows
numerically stable enough for regression testing.
