# VCF Sources

Assume:   
2 VCF sources  
Each source contains one VCF file plus index file for each contig that should be included in the analysis  
The two sources have the exact same set of contigs, with no extra or missing contigs.

# Additional Dependencies

bcftools fill-tags plugin (available from nf-core)

The reference genome sequence (fasta)  
Giulio’s long distance marker set for hg38 (/broad/mccarroll/giulio/res/ld.grch38.bed)

Coordinates of the non-PAR regions (default: `2781479 155701383)`  
A site level missingness parameter (lmiss=".02")  
An HWE p-value for filtering sites \- (`hwe_pval="1e-6")`  
A p-value threshold for sex association test (sexAssocP="1e-6")

# Open Questions

**BCF VS VCF**  
Are there steps which require VCF vs BCF? Is it better to write uncompressed BCF files and have many large temporary files, or write compressed BCFs which are significantly smaller?  
Commands are currently inconsistent in their use of BCF/VCF format.

**Index generation**  
Which steps require indexes?  Don’t index unless required

**File space issues**  
Nextflow does not clean up intermediate files in the workflow.  Emitting uncompressed files  
may be too space inefficient, so we may need to emit compressed data in between pipeline steps.

**How late can I perform the merge and plink conversion?**   
Per-chromosome analysis with bcftools will be faster.

**Taking advantage of nextflow task.ext.args**  
Nextflow modules can allow arbitrary arguments to be passed into module steps  
So for cases where there are filter lists of markers or samples, these can be passed in if they are configured.  
This may allow for some steps in this pipeline to be collapsed.

# What outputs are published?

The plink files (bed/bim/fam) after sex imputation  
The donor list with confidently assigned sex  
The sex F-statistic  
Markers removed by sex association test  
The PCA results ([plink.eigenvec](https://www.cog-genomics.org/plink/1.9/formats#eigenvec), plink.eigenval).

# VCF Cleanup

Applied to each VCF file independently

## Normalize the VCF to a reference genome

This splits multiallelic variants into biallelic variants, and updates the reference allele to the one used in the fasta.

```
bcftools norm \
-m -any \
-f /path/to/GRCh38.fasta.gz \
-Oz -o mydata.ref_norm.vcf.gz \
mydata.vcf.gz
```

When run successfully, there will be a summary of the actions taken (capture to a file?)  
Lines total/split/realigned/skipped: 306231/18903/22504/0

##  Make the VCF IDs consistent

Update all IDs to have the same encoding.  This will be used to validate there are no duplicate IDs.

```
bcftools annotate \
    -x ID \
    -I '%CHROM:%POS:%REF:%ALT' \
    -Ob \
    -o "${annotatedBcf}" \
    "${inputBcf}"
```

## Record and remove duplicate variant IDs

If the duplicateCounts file is empty, then no duplicate standardized IDs were found. If it is non-empty, all records whose standardized IDs appear in that file should be excluded before fixploidy so unique records and non-conflicting split alleles can continue downstream.

```
duplicateCounts="${outputDir}/duplicate_id_counts.txt"
duplicateIds="${outputDir}/duplicate_ids.txt"

bcftools query -f '%ID\n' "${annotatedBcf}" \
    | sort \
    | uniq -c \
    | awk '$1 > 1 { count = $1; $1 = ""; sub(/^[[:space:]]+/, ""); print count "\t" $0 }' \
    > "${duplicateCounts}"

cut -f 2- "${duplicateCounts}" > "${duplicateIds}"

if [ -s "${duplicateIds}" ]; then
    bcftools view \
        -e "ID=@${duplicateIds}" \
        -Ob \
        -o "${filteredBcf}" \
        "${annotatedBcf}"
else
    cp "${annotatedBcf}" "${filteredBcf}"
fi
```

## Fix any ploidy issues

Technically this could be run on just chrX, but it’s safe to run on all contigs.  
This writes an index file which is needed for bcftools isec

```
bcftools +fixploidy \
${filteredBcf} \
-Ob \
-o $outputVcf \
--write-index \
-- -f 2
```

# Merge the VCFs

For each chromosome, find the markers that are in common and merge.  
The first step generates new files in the output directory, one for each of the inputs, intersected to the matching sites.  
This explicitly forces matching on chromosome / position / reference allele /alt allele.  
VCF indexes are written at this step to support the merge step.

```
bcftools isec \
-c none \
-n=2 \
-Ob \
"$kgVcf" \
"$queryVcf" \
--write-index \
-p "$outputDir"
```

Then take those two outputs and merge them.

```
kgIsec="${outputDir}/0000.bcf"
queryIsec="${outputDir}/0001.bcf"

bcftools merge \
-Ob \
-o "${mergedBcf}" \
"${queryIsec}" \
"${kgIsec}"
```

The result is a single BCF file per chromosome.

# Filter the merged VCF

## Remove non-passing and low frequency SNPs (\<0.05 MAF)

Perform this step AFTER the merger so that the full population of query \+ 1kg is taken into consideration

Remove existing annotations that might be stale

```
bcftools annotate \
-x INFO/AC,INFO/AN,INFO/AF,INFO/MAF \
-Oz -o "${clean_info_vcf}" \
"${mergedBcf}"
```

Recompute the tags

```
bcftools +fill-tags \
"${clean_info_vcf}" \
-Oz -o "${filled_tags_vcf}" \
-- -t AC,AN,AF,MAF
```

Filter non-passing sites, restrict to biallelic SNPs, trim unused alleles,  
and retain common variants using the recomputed cohort-level INFO/MAF tag.

```
bcftools view \
-f .,PASS \
-a \
-v snps \
-m2 -M2 \
-i 'INFO/MAF >= 0.05' \
-Oz \
-o "$common_vcf" \
"$filled_tags_vcf"
```

# Merge VCFs into a single file

Changes:  
Emit VCF.gz instead of BCF, don’t emit index (which isn’t used by plink)  
The order of the input files must match the genomic order, not the string order (avoid: chr1, chr10, chr11, ..., chr2)

```
bcftools concat \
-Oz \
-o "$outVcf" \
"$inputVcfChr1" \
"$inputVcfChr2"
```

# Convert to Plink

VCF should already be somewhat filtered, marker names should be unique and formatted the same way.  
Note that the split-x coordinates will need to be parameterized.

```
plink \
    --vcf "$inputVcf" \
    --keep-allele-order \
    --vcf-idspace-to _ \
    --const-fid \
    --allow-extra-chr 0 \
    --split-x 2781479 155701383 no-fail \
    --make-bed \
    --out "$outputPlink"
```

# Marker QC

This is run as a multi-step process:

1. Identify markers that should be removed   
2. Concatenate all markers to be removed  
3. Remove markers from input plink file in a single pass

A more careful marker QC process would exclude markers at each step \- for example, drop high missing markers from the HWE calculations.  This filtering process should be sufficient for the end goal of ancestry calculations.

## Drop markers with high degrees of missingness

```
# identifies markers with too elevated levels of missingness
plink \
--bfile "$in" \
--keep-allele-order \
--missing \
--out "$out"
```

```
# Compute summary stats on missingness
awk -v f=$lmiss 'NR>1 && $5>=f {print $2}' $out.lmiss | sort > $out.miss.ex
```

This is a “nice to have” to be published at the end of the pipeline.

```
# generates historgrams of missingness for individuals and for markers
awk 'NR>1 {x[$3]++} END {for (i in x) print i"\t"x[i]}' $out.lmiss | sort -k1,1n | awk '{SUM+=$2; print $0"\t"SUM}' > $out.lhist
awk 'NR>1 {x[$4]++} END {for (i in x) print i"\t"x[i]}' $out.imiss | sort -k1,1n | awk '{SUM+=$2; print $0"\t"SUM}' > $out.ihist
```

## HWE Filter

```
# identifies markers failing Hardy Weinberg equilibrium test due to excess heterozygousness
plink --bfile $in --keep-allele-order --hardy --out $out
```

```
# Gather markers that fail HWE 
# Threshold will be set upstream by pipeline.
hwe_pval="1e-6"

awk -v hwe_pval="${hwe_pval}" \
    'NR>1 && $3~"ALL" && ($9 < hwe_pval && $7 > $8) {print $2}' \
    "$out.hwe" \
    | sort \
    > "$out.hwe.ex"
```

## Remove variants in long range LD

We’re performing this in plink because the marker contigs in the long range file are coded 1,2,3 which will match the plink contig coding

```
# generate list of markers falling within long range regions
plink --bfile $in --make-set $ld --write-set --out $out
```

```
grep -v "^LD$\|^END$\|^$" $out.set | sort > $out.ld.ex
```

## Create the marker filtering list.

Merge the filter outputs into a single file of sorted unique markers.

```
# Create QC exclusion list
cat \
"$out.miss.ex" \
"$out.hwe.ex" \
"$out.ld.ex" \
| sort \
| uniq \
> "$out.ex"
```

## LD prune results using the QC marker list

This filters in 50 variant window, shift 5 variants at a time, R2 filter of 0.2  
This generates a list of markers to filter from the data $out.prune.in  
This is switched from the old approach of \--indep 50 5 2

```
plink --bfile $in --keep-allele-order --exclude $out.ex --indep-pairwise 50 5 0.2 --out $out
```

## Create the (almost) final data set for analysis

This includes the variants that pass LD pruning and excludes the QC exclusion list  
It may be faster to perform this pruning once (given LD filters most variants) than  
to run multiple plink steps that need to scan the full data set.

```
plink \
--bfile "$in" \
--keep-allele-order \
--exclude "$out.ex" \
--extract "$out.prune.in" \
--make-bed \
--out "$out.qc_pruned"
```

# Impute sex

We want the imputed sex so we can remove autosomal markers that associate with sex  
These thresholds are conservative \- we’ll use a subset of samples that we’re confident in to find markers  
Later on, a user can visualize the full distribution of F statistic scores and move these thresholds around  
to test the correlation between F-stat and donor sex metadata

```
plink \
--bfile "$out.qc_pruned" \
--keep-allele-order \
--impute-sex 0.2 0.8 \
--make-bed \
--out "$out.sex_imputed"
```

## Get the donors with confident imputed sex assignments

The `SNPSEX` column is the inferred sex code: `1 = male`, `2 = female`, `0 = unknown`

`sexcheck file format`

```
FID          IID       PEDSEX       SNPSEX       STATUS            F
   0      HG00096            0            1      PROBLEM            1
   0      HG00097            0            2      PROBLEM       0.2364
```

`Filter to confident assignments:`

```
awk 'NR>1 && ($4==1 || $4==2) {print $1, $2}' \
"$out.sex_imputed.sexcheck" \
> "$out.sex_confident.keep"
```

## Use those donors to test associations on the autosomes \+ XY/PAR-coded markers

```
plink \
--bfile "$out.sex_imputed" \
--keep-allele-order \
--keep "$out.sex_confident.keep" \
--autosome-xy \
--pheno "$out.sex_imputed.fam" \
--mpheno 3 \
--assoc fisher \
--out "$out.sex"
```

## Create the last list of markers to drop from the data before PCA

```
sexAssocP="1e-6"

awk -v p="$sexAssocP" \
'NR>1 && $8!="NA" && $8 < p {print $2}' \
"$out.sex.assoc.fisher" \
| sort \
> "$out.sex.ex"

gzip -f "$out.sex.assoc.fisher"
```

## PCA Ancestry

uses out.sex\_imputed and excludes sex associations [out.sex.ex](http://out.sex.ex)

```
plink \
--bfile "$out.sex_imputed" \
--keep-allele-order \
--autosome \
--exclude "$out.sex.ex" \
--pca header \
--out "$out.pca"
```

## Analysis of PCA Ancestry

It would be nice to have plots of PCA, and the linear regression of ancestry   
There are two main scripts that would be bundled into a public R package AncestryPCA

There would need to be more work done to understand what the other file formats are that drive these scripts,  
since it’s not just the eigenvector files, but also population and ancestry labels that appear static for the 1kg population and a list of query samples (is that all samples in the plink file?)

```
/broad/mccarroll/yooolivi/projects/bican/embed_donors_with_kgp/scripts/plot_pca_embedding.R/broad/mccarroll/yooolivi/projects/bican/embed_donors_with_kgp/scripts/pc2anc.R
```

## 