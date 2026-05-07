# Merge Common Variants Fixtures

These fixtures drive the contig-scoped subworkflow `MERGE_COMMON_VARIANTS_PER_CONTIG`.

In this fixture set, `kg` is the short internal label for the 1kg source.

Files:

- `kg_chr1_cleaned.vcf` and `query_chr1_cleaned.vcf` are the human-readable fixture sources for the success-path tests.
- `kg_chr1_cleaned.bcf`, `query_chr1_cleaned.bcf`, and their `.csi` indexes are compiled forms of those VCF fixtures so the tests exercise the cleaned-tuple contract used by the pipeline.
- `query_chr2_cleaned.vcf` and `query_chr2_cleaned.bcf(.csi)` are the minimal contig-mismatch fixtures for the failure-path test.

If one of the `.vcf` files is edited, the corresponding `.bcf` and `.bcf.csi` files should be regenerated to keep the test inputs in sync.

## Success-path fixture intent

The `chr1` fixtures are designed so each record exercises one specific stage of the subworkflow:

1. `bcftools isec -c none -n=2`
2. `bcftools merge`
3. `bcftools annotate -x INFO/AC,INFO/AN,INFO/AF,INFO/MAF`
4. `bcftools +fill-tags -t AC,AN,AF,MAF`
5. `bcftools view -f .,PASS -a -v snps -m2 -M2 -i 'INFO/MAF >= 0.05'`

## Record-by-record expectations

| Record | Present in 1kg (`kg`) | Present in query | Expected outcome | Step responsible |
| --- | --- | --- | --- | --- |
| `chr1:100:A:G` | yes | yes | Retained in final output. Stale INFO tags are removed and recomputed on the merged cohort. Final expected tags are `AC=6`, `AN=22`, `AF=0.272727`, `MAF=0.272727`. | `annotate` strips stale tags, `+fill-tags` recomputes them, `view` retains it |
| `chr1:105:C:T` | yes | yes | Retained in final output. Stale INFO tags are removed and recomputed on the merged cohort. Final expected tags are `AC=7`, `AN=22`, `AF=0.318182`, `MAF=0.318182`. | `annotate` strips stale tags, `+fill-tags` recomputes them, `view` retains it |
| `chr1:110:G:A` | yes | yes | Exact shared site survives `isec`, but is filtered from the final output because the merged cohort MAF drops below `0.05`. | `+fill-tags` recomputes low MAF, final `view` filters it |
| `chr1:120:T:C` | yes | yes | Exact shared site survives `isec`, but is filtered from the final output because both inputs carry filter `q10`. | final `view -f .,PASS` filters it |
| `chr1:130:A:AT` | yes | yes | Exact shared site survives `isec`, but is filtered from the final output because it is an indel rather than a SNP. | final `view -v snps -m2 -M2` filters it |
| `chr1:160:G:A` in 1kg (`kg`) and `chr1:160:G:T` in query | yes, but allele differs | yes, but allele differs | Removed before merge because the two sources do not match exactly on `CHROM`, `POS`, `REF`, and `ALT`. | `isec -c none -n=2` excludes both records |
| `chr1:170:C:G` | yes | no | Removed before merge because it is private to the 1kg source. | `isec -n=2` excludes it |
| `chr1:180:G:C` | no | yes | Removed before merge because it is private to the query source. | `isec -n=2` excludes it |

## Contig-mismatch fixture intent

- `kg_chr1_cleaned.*` paired with `query_chr2_cleaned.*` is used only for the failure-path test.
- No records are compared across those files.
- The subworkflow should fail during input pairing because source A carries `contig=chr1` and source B carries `contig=chr2`.
