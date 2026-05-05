# PLINK Marker QC Test Fixture

This fixture encodes a six-marker PLINK panel used by the `PLINK_MARKER_QC` subworkflow tests.

Markers:

- `rs_independent_1`: independent marker. It survives missingness/HWE/long-range-LD filtering and remains in `prune.in`.
- `rs_missing`: marker with 50% missingness. It should appear only in `miss.ex` and the combined `ex` list.
- `rs_hwe_het`: all ten samples are heterozygous. It should appear in `hwe.ex`, `ld.ex`, and the combined `ex` list.
- `rs_long_range`: marker placed in the long-range-LD BED region. It should appear in `ld.ex` and the combined `ex` list.
- `rs_ld_a`: high-LD marker outside the BED exclusion region. It should survive exclusion-based filtering and remain in `prune.in`.
- `rs_ld_b`: high-LD partner of `rs_ld_a`. It should survive exclusion-based filtering and appear in `prune.out`.
- `rs_independent_2`: independent marker. It survives missingness/HWE/long-range-LD filtering and remains in `prune.in`.

Long-range LD BED:

- The BED file covers `rs_hwe_het` so that marker is flagged by both HWE and LD-region filtering.
- The BED file also covers `rs_long_range` so long-range-LD exclusion contributes a marker that is distinct from the pruning-only LD pair.

Only `panel.bed`, `panel.bim`, `panel.fam`, and `ld_regions.bed` are consumed by tests. The text source files used to generate the binary trio are intentionally not committed.