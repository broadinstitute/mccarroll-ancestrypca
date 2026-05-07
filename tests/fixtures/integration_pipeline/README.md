# Full Pipeline Integration Fixture

This directory contains the committed local fixture used by the top-level `main.nf` integration test.

Fixture shape:

- two sources: `kg` and `query`
- in this fixture, `kg` is the short internal label for the 1kg source
- four requested contigs: `chr1`, `chr2`, `chr10`, `chrX`
- one VCF/TBI pair per source/contig
- one reference FASTA shared by all source files
- one LD BED file used by the marker-QC slice

Design goals:

- preserve the structured ancestry PCA signal used by the local PCA leaf tests
- place chrX markers outside the default PLINK split-X PAR interval so the standard workflow args retain non-PAR X loci for sex imputation
- include a small set of autosomal sex-associated markers so the full pipeline emits a non-empty `sex.ex`
- stay small enough for repeated local Docker-backed end-to-end tests

Regeneration:

Run `generate_integration_fixture.sh` from this directory or from the repository root.
