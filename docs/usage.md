# mccarroll/ancestrypca: Usage

## Introduction

`mccarroll/ancestrypca` merges two indexed VCF or BCF sources, normalizes and harmonizes variant IDs per contig, removes duplicated standardized IDs within each source, intersects exact allele matches across sources, applies PLINK-based marker QC and sex imputation, and emits PCA outputs for ancestry analysis.

This page covers the practical inputs and run patterns for this repository. The full parameter schema still lives in [nextflow_schema.json](/Users/nemesh/mccarroll-ancestrypca/nextflow_schema.json).

## Required inputs

The pipeline requires five top-level inputs:

- `--input`: CSV manifest describing the two source datasets
- `--requested_contigs_file`: text file listing contigs to process, one per line
- `--fasta`: reference FASTA used by `bcftools norm`
- `--ld_bed`: BED file of long-range LD regions to exclude before LD pruning
- `--outdir`: output directory

### Manifest format

The manifest is a comma-separated file with exactly three columns:

```csv
source,vcf,tbi
1kg,/path/to/source_a.chr1.bcf,/path/to/source_a.chr1.bcf.csi
bican,/path/to/source_b.chr1.bcf,/path/to/source_b.chr1.bcf.csi
```

In the common reference-plus-query setup, `1kg` refers to the [Thousand Genomes Project](https://www.internationalgenome.org/).

Historical column names are preserved for compatibility:

- `source`: source dataset name
- `vcf`: path to the source variant file; this may be `.vcf.gz`, `.bcf`, or `.bcf.gz`
- `tbi`: path to the matching index; this may be `.tbi` or `.csi` depending on the variant file format

Important input rules:

- The pipeline currently expects exactly two distinct `source` values in the manifest.
- Each row is one source file plus its matching index.
- All manifest rows are filtered by the same requested-contigs file.
- The contig sets should be compatible across the two sources.

An example manifest is provided at [assets/samplesheet.csv](/Users/nemesh/mccarroll-ancestrypca/assets/samplesheet.csv).

### Requested contigs file

Provide a plain text file with one contig name per line:

```text
chr1
chr2
chrX
```

The pipeline uses this file for source splitting, normalization validation, and final concat ordering.

By default, concat validates that observed contigs match the requested order. If you have an unusual naming convention and want unmatched contigs appended with fallback sorting, you can set `--ignore_requested_contig_order_validation true`.

## Running the pipeline

### Minimal real-data run

```bash
nextflow run main.nf -profile docker \
  --input /path/to/manifest.csv \
  --requested_contigs_file /path/to/requested_contigs.txt \
  --fasta /path/to/reference.fasta.gz \
  --ld_bed /path/to/ld.grch38.bed \
  --output_prefix analysis_name \
  --outdir /path/to/results
```

Docker is not enabled by default in this repository. Supply `-profile docker` when you want containerized execution.

### Local debugging run with reports

```bash
nextflow run main.nf -profile docker  \
  -work-dir /path/to/results/work \
  -with-report /path/to/results/report.html \
  -with-trace /path/to/results/trace.txt \
  -with-timeline /path/to/results/timeline.html \
  --input /path/to/manifest.csv \
  --requested_contigs_file /path/to/requested_contigs.txt \
  --fasta /path/to/reference.fasta.gz \
  --ld_bed /path/to/ld.grch38.bed \
  --outdir /path/to/results
```

If you rerun in place with fixed report filenames, delete the output directory first or remove the old report, trace, and timeline files before rerunning. Otherwise Nextflow can abort observer initialization because those files already exist.

### Clean rerun in place

```bash
OUTDIR=/path/to/results

rm -rf "${OUTDIR}"
mkdir -p "${OUTDIR}"

nextflow run main.nf -profile docker \
  -work-dir "${OUTDIR}/work" \
  -with-report "${OUTDIR}/report.html" \
  -with-trace "${OUTDIR}/trace.txt" \
  -with-timeline "${OUTDIR}/timeline.html" \
  --input /path/to/manifest.csv \
  --requested_contigs_file /path/to/requested_contigs.txt \
  --fasta /path/to/reference.fasta.gz \
  --ld_bed /path/to/ld.grch38.bed \
  --outdir "${OUTDIR}"
```

This removes both published outputs and the custom work directory, so it is a fresh run rather than a resumable one.

## Common parameters

The most commonly adjusted pipeline parameters are:

- `--split_x_start` and `--split_x_end`: coordinates passed to PLINK `--split-x`
- `--lmiss`: missingness threshold for marker QC; default `0.02`
- `--hwe_pval`: heterozygote-excess HWE threshold; default `1e-6`
- `--sex_impute_female_max`: PLINK female F-statistic threshold; default `0.2`
- `--sex_impute_male_min`: PLINK male F-statistic threshold; default `0.8`
- `--sex_assoc_p`: sex-association exclusion threshold; default `1e-6`
- `--pca_components`: number of principal components to compute; default `20`
- `--output_prefix`: optional prefix used for all published workflow outputs in `--outdir`

For the authoritative defaults and validation rules, see [nextflow_schema.json](/Users/nemesh/mccarroll-ancestrypca/nextflow_schema.json).

## Profiles

Useful profiles in this repository:

- `docker`: recommended standard runtime
- `test`: small test dataset and test-oriented overrides
- `test_full`: larger repository-managed test configuration
- `conda`, `singularity`, `podman`, `apptainer`: alternative execution environments if needed
- `debug`: keeps extra execution diagnostics and enables config process-name validation

Multiple profiles can be combined, for example `-profile test,docker`.

## Parameters files

You can provide pipeline parameters with `-params-file` instead of writing them all on the command line:

```bash
nextflow run main.nf -profile docker -params-file params.yaml
```

Example:

```yaml
input: /path/to/manifest.csv
requested_contigs_file: /path/to/requested_contigs.txt
fasta: /path/to/reference.fasta.gz
ld_bed: /path/to/ld.grch38.bed
outdir: /path/to/results
```

Do not use `-c` to supply pipeline parameters. Use CLI flags or `-params-file` for parameters, and reserve `-c` for Nextflow configuration such as resources, executors, or module overrides.

## Resume behavior

Use `-resume` to reuse cached task results when inputs and parameters have not changed:

```bash
nextflow run main.nf -profile docker -resume \
  --input /path/to/manifest.csv \
  --requested_contigs_file /path/to/requested_contigs.txt \
  --fasta /path/to/reference.fasta.gz \
  --ld_bed /path/to/ld.grch38.bed \
  --outdir /path/to/results
```

If you delete the work directory, there is nothing to resume.

## Outputs and run diagnostics

Published workflow outputs are described in [docs/output.md](/Users/nemesh/mccarroll-ancestrypca/docs/output.md). For runtime diagnostics, Nextflow can also emit:

If `--output_prefix` is supplied, only the published final filenames in `--outdir` are renamed. Internal task filenames, intermediate artifacts, and metadata IDs retain the default workflow-derived naming.

- HTML execution reports via `-with-report`
- trace tables via `-with-trace`
- execution timelines via `-with-timeline`
- the main workflow log in `.nextflow.log`

These artifacts are useful for debugging data validation failures, understanding scheduling behavior, and reviewing CPU and memory use on larger runs.

## Notes for local runs

- The pipeline uses the local executor unless you select another backend.
- For local workstation runs, `-executor.cpus <N>` can make the CPU budget explicit.
- Actual parallelism depends on workflow dependencies and tool behavior, not just reserved CPUs.
- Small manifests are useful for correctness checks, but they are not good benchmarks for realistic parallelism.
