# mccarroll/ancestrypca

## Introduction

**mccarroll/ancestrypca** is a Nextflow pipeline for harmonizing two indexed variant sources, intersecting shared variants, applying PLINK-based marker QC and sex filtering, and projecting donors into a joint ancestry PCA space.

The pipeline expects exactly two input sources described in a CSV manifest. In a common use case, one source is a query cohort and the other is the [Thousand Genomes Project](https://www.internationalgenome.org/) reference cohort. For each source, it normalizes and cleans per-contig VCF or BCF inputs, removes duplicated standardized IDs within each source, merges exact shared sites across the two sources, converts the combined panel to PLINK, applies marker QC and sex-imputation filtering, and emits flat final outputs including `.sexcheck`, `.sex.ex`, `.assoc.fisher`, `.eigenvec`, and `.eigenval` files.

At a high level, the workflow performs these stages:

- validate the two-source manifest and requested contigs list
- normalize and clean each source independently
- intersect exact shared variants per contig and merge the two cohorts
- convert the combined VCF to PLINK and run marker QC
- impute sex, exclude sex-associated markers, and compute ancestry PCA
- publish flat final outputs plus run metadata in `pipeline_info/`

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a manifest with one row per source VCF/BCF input. The historical `vcf` and `tbi` column names are still used, but the pipeline accepts either VCF or BCF in `vcf` and either TBI or CSI in `tbi` when supported by that variant file.

`samplesheet.csv`:

```csv
source,vcf,tbi
cohort,/path/to/inputs/cohort.vcf.gz,/path/to/inputs/cohort.vcf.gz.csi
reference,/path/to/inputs/reference.bcf,/path/to/inputs/reference.bcf.csi
```

Each row represents one source dataset and its matching index. The pipeline currently expects exactly two sources in the manifest.

Now, you can run the pipeline using:

```bash
nextflow run mccarroll/ancestrypca \
   -profile docker \
   --input samplesheet.csv \
   --requested_contigs_file requested_contigs.txt \
   --fasta /path/to/reference.fasta.gz \
   --ld_bed /path/to/ld.grch38.bed \
   --output_prefix analysis_name \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

The full usage guide is in [docs/usage.md](/Users/nemesh/mccarroll-ancestrypca/docs/usage.md).

## Outputs

Published outputs are written flat into `--outdir`, with run metadata under `pipeline_info/`. For a combined dataset prefix such as `1kg__query__all_contigs`, the published files include:

- `1kg__query__all_contigs.sex_imputed.bed`
- `1kg__query__all_contigs.sex_imputed.bim`
- `1kg__query__all_contigs.sex_imputed.fam`
- `1kg__query__all_contigs.sex_imputed.sexcheck`
- `1kg__query__all_contigs.sex_confident.keep`
- `1kg__query__all_contigs.sex_ambiguous.samples`
- `1kg__query__all_contigs.sex_assoc.assoc.fisher`
- `1kg__query__all_contigs.sex.ex`
- `1kg__query__all_contigs.pca.eigenvec`
- `1kg__query__all_contigs.pca.eigenval`

If you supply `--output_prefix`, the published workflow outputs use that prefix instead. For example, `--output_prefix ancestry_run_01` would publish `ancestry_run_01.pca.eigenvec`, `ancestry_run_01.pca.eigenval`, `ancestry_run_01.sexcheck`, and the other flat final outputs under the same prefix. Internal task filenames and metadata IDs are unchanged.

The detailed output guide is in [docs/output.md](/Users/nemesh/mccarroll-ancestrypca/docs/output.md).

## Credits

mccarroll/ancestrypca was originally written by James Nemesh.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

## Citations

There is not yet a pipeline-specific release DOI documented in this repository. If you use the workflow, cite the repository revision you ran together with the underlying nf-core framework and the toolchain used in your analysis.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
