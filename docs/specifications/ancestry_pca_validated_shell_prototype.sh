#!/usr/bin/env bash

# Validated local prototype for the ancestry PCA Nextflow pipeline.
#
# Purpose:
#   This script is a specification/reference implementation for the
#   Nextflow pipeline. It is not intended to be called directly by the
#   production workflow.
#
# Validated behavior:
#   - Merges query WGS genotypes with 1KG using exact allele matches.
#   - Removes stale INFO allele tags after merge.
#   - Recomputes cohort-level AC, AN, AF, and MAF.
#   - Filters common biallelic SNPs using INFO/MAF >= 0.05.
#   - Converts to PLINK, performs QC, LD pruning, sex imputation,
#     sex-associated marker filtering, and PCA.

set -euo pipefail

usage() {
    cat <<EOF
Usage:
  pipeline_prototype.sh \\
      --kg-dir DIR \\
      --query-dir DIR \\
      --reference FASTA \\
      --ld-bed BED \\
      --out-dir DIR \\
      [--lmiss 0.02] \\
      [--hwe-pval 1e-6] \\
      [--sex-assoc-p 1e-6] \\
      [--split-x-start 2781479] \\
      [--split-x-end 155701383]

Required:
  --kg-dir         Directory containing 1KG per-contig BCF/VCF.gz files.
  --query-dir      Directory containing query per-contig BCF/VCF.gz files.
  --reference      GRCh38 FASTA used by bcftools norm.
  --ld-bed         Long-range LD BED file.
  --out-dir        Output directory.

Optional:
  --lmiss          Site missingness threshold. Default: 0.02
  --hwe-pval       HWE p-value threshold. Default: 1e-6
  --sex-assoc-p    Sex association p-value threshold. Default: 1e-6
  --split-x-start  GRCh38 PAR split start coordinate. Default: 2781479
  --split-x-end    GRCh38 PAR split end coordinate. Default: 155701383

Input naming:
  Files must contain contig names like chr1, chr2, chrX in the filename.

Supported input suffixes:
  .bcf
  .vcf.gz
EOF
}

kg_dir=""
query_dir=""
reference=""
ld_bed=""
out_dir=""
lmiss="0.02"
hwe_pval="1e-6"
sex_assoc_p="1e-6"
split_x_start="2781479"
split_x_end="155701383"

while [ "$#" -gt 0 ]; do
    case "$1" in
        --kg-dir)
            kg_dir="$2"
            shift 2
            ;;
        --query-dir)
            query_dir="$2"
            shift 2
            ;;
        --reference)
            reference="$2"
            shift 2
            ;;
        --ld-bed)
            ld_bed="$2"
            shift 2
            ;;
        --out-dir)
            out_dir="$2"
            shift 2
            ;;
        --lmiss)
            lmiss="$2"
            shift 2
            ;;
        --hwe-pval)
            hwe_pval="$2"
            shift 2
            ;;
        --sex-assoc-p)
            sex_assoc_p="$2"
            shift 2
            ;;
        --split-x-start)
            split_x_start="$2"
            shift 2
            ;;
        --split-x-end)
            split_x_end="$2"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

if [ -z "$kg_dir" ] || [ -z "$query_dir" ] || [ -z "$reference" ] || [ -z "$ld_bed" ] || [ -z "$out_dir" ]; then
    echo "Missing required argument." >&2
    usage >&2
    exit 1
fi

for cmd in bcftools plink awk sort uniq grep gzip sed find basename mkdir xargs date comm head; do
    command -v "$cmd" >/dev/null 2>&1 || {
        echo "Required command not found: $cmd" >&2
        exit 1
    }
done

bcftools plugin -l | grep -Fx "fill-tags" >/dev/null 2>&1 || {
    echo "Required bcftools plugin not found: fill-tags" >&2
    echo "Check BCFTOOLS_PLUGINS or your bcftools installation." >&2
    exit 1
}

[ -d "$kg_dir" ] || { echo "Missing kg directory: $kg_dir" >&2; exit 1; }
[ -d "$query_dir" ] || { echo "Missing query directory: $query_dir" >&2; exit 1; }
[ -f "$reference" ] || { echo "Missing reference FASTA: $reference" >&2; exit 1; }
[ -f "$ld_bed" ] || { echo "Missing LD BED: $ld_bed" >&2; exit 1; }

mkdir -p "$out_dir"

cleanup_dir="${out_dir}/01_cleanup"
isec_dir="${out_dir}/02_isec"
merged_dir="${out_dir}/03_merged"
concat_dir="${out_dir}/04_concat"
plink_dir="${out_dir}/05_plink"
qc_dir="${out_dir}/06_qc"
pca_dir="${out_dir}/07_pca"
logs_dir="${out_dir}/logs"

mkdir -p \
    "$cleanup_dir" \
    "$isec_dir" \
    "$merged_dir" \
    "$concat_dir" \
    "$plink_dir" \
    "$qc_dir" \
    "$pca_dir" \
    "$logs_dir"

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2
}

contig_from_file() {
    base=$(basename "$1")
    printf "%s\n" "$base" \
        | grep -Eo 'chr([0-9]+|X|Y|MT|M)([^0-9A-Za-z]|$)' \
        | head -n 1 \
        | grep -Eo 'chr([0-9]+|X|Y|MT|M)'
}

find_contig_file() {
    dir="$1"
    target_contig="$2"

    matches=$(
        find "$dir" -maxdepth 1 \( -type f -o -type l \) \
            \( -name "*.bcf" -o -name "*.vcf.gz" \) \
            | while read -r f; do
                file_contig=$(contig_from_file "$f" || true)
                if [ "$file_contig" = "$target_contig" ]; then
                    printf "%s\n" "$f"
                fi
            done \
            | sort
    )

    count=$(printf "%s\n" "$matches" | awk 'NF > 0 {n++} END {print n+0}')

    if [ "$count" -eq 0 ]; then
        echo "No file found for contig $target_contig in $dir" >&2
        exit 1
    fi

    if [ "$count" -gt 1 ]; then
        echo "Multiple files found for contig $target_contig in $dir:" >&2
        printf "%s\n" "$matches" >&2
        exit 1
    fi

    printf "%s\n" "$matches"
}

normalize_contig_order_key() {
    contig="$1"

    case "$contig" in
        chr[0-9]*)
            printf "%03d_%s\n" "${contig#chr}" "$contig"
            ;;
        chrX)
            printf "023_chrX\n"
            ;;
        chrY)
            printf "024_chrY\n"
            ;;
        chrM|chrMT)
            printf "025_%s\n" "$contig"
            ;;
        *)
            printf "999_%s\n" "$contig"
            ;;
    esac
}

discover_contigs() {
    tmp_kg="${out_dir}/kg_contigs.tmp"
    tmp_query="${out_dir}/query_contigs.tmp"
    tmp_common="${out_dir}/common_contigs.tmp"

    : > "$tmp_kg"
    : > "$tmp_query"

    find "$kg_dir" -maxdepth 1 \( -type f -o -type l \) \
        \( -name "*.bcf" -o -name "*.vcf.gz" \) \
        | while read -r f; do
            contig=$(contig_from_file "$f" || true)
            if [ -n "$contig" ]; then
                printf "%s\n" "$contig"
            fi
        done \
        | sort -u \
        > "$tmp_kg"

    find "$query_dir" -maxdepth 1 \( -type f -o -type l \) \
        \( -name "*.bcf" -o -name "*.vcf.gz" \) \
        | while read -r f; do
            contig=$(contig_from_file "$f" || true)
            if [ -n "$contig" ]; then
                printf "%s\n" "$contig"
            fi
        done \
        | sort -u \
        > "$tmp_query"

    comm -12 "$tmp_kg" "$tmp_query" \
        | while read -r contig; do
            key=$(normalize_contig_order_key "$contig")
            printf "%s\t%s\n" "$key" "$contig"
        done \
        | sort -k1,1 \
        | awk '{print $2}' \
        > "$tmp_common"

    if [ ! -s "$tmp_common" ]; then
        echo "No shared contigs found between input directories." >&2
        exit 1
    fi

    missing_from_query=$(comm -23 "$tmp_kg" "$tmp_query" || true)
    missing_from_kg=$(comm -13 "$tmp_kg" "$tmp_query" || true)

    if [ -n "$missing_from_query" ] || [ -n "$missing_from_kg" ]; then
        echo "Contig sets differ between kg and query directories." >&2
        if [ -n "$missing_from_query" ]; then
            echo "Contigs in kg but not query:" >&2
            printf "%s\n" "$missing_from_query" >&2
        fi
        if [ -n "$missing_from_kg" ]; then
            echo "Contigs in query but not kg:" >&2
            printf "%s\n" "$missing_from_kg" >&2
        fi
        exit 1
    fi

    cat "$tmp_common"
}

common_vcf_list="${concat_dir}/common_vcfs.list"
contigs_file="${out_dir}/contigs.txt"

: > "$common_vcf_list"
discover_contigs > "$contigs_file"

log "Discovered contigs:"
cat "$contigs_file" >&2

while read -r contig; do
    [ -n "$contig" ] || continue

    log "Processing ${contig}"

    kg_input=$(find_contig_file "$kg_dir" "$contig")
    query_input=$(find_contig_file "$query_dir" "$contig")

    contig_cleanup_dir="${cleanup_dir}/${contig}"
    contig_isec_dir="${isec_dir}/${contig}"
    contig_merged_dir="${merged_dir}/${contig}"

    mkdir -p "$contig_cleanup_dir" "$contig_isec_dir" "$contig_merged_dir"

    kg_norm="${contig_cleanup_dir}/kg.${contig}.norm.vcf.gz"
    query_norm="${contig_cleanup_dir}/query.${contig}.norm.vcf.gz"

    kg_annotated="${contig_cleanup_dir}/kg.${contig}.annotated.bcf"
    query_annotated="${contig_cleanup_dir}/query.${contig}.annotated.bcf"
    kg_filtered="${contig_cleanup_dir}/kg.${contig}.filtered.bcf"
    query_filtered="${contig_cleanup_dir}/query.${contig}.filtered.bcf"
    kg_duplicate_ids="${contig_cleanup_dir}/kg.${contig}.duplicate_ids.txt"
    query_duplicate_ids="${contig_cleanup_dir}/query.${contig}.duplicate_ids.txt"

    kg_fixed="${contig_cleanup_dir}/kg.${contig}.fixed.bcf"
    query_fixed="${contig_cleanup_dir}/query.${contig}.fixed.bcf"

    log "Normalize kg ${contig}"
    bcftools norm \
        -m -any \
        -f "$reference" \
        -Oz \
        -o "$kg_norm" \
        "$kg_input" \
        2> "${logs_dir}/kg.${contig}.norm.log"

    log "Normalize query ${contig}"
    bcftools norm \
        -m -any \
        -f "$reference" \
        -Oz \
        -o "$query_norm" \
        "$query_input" \
        2> "${logs_dir}/query.${contig}.norm.log"

    log "Standardize IDs for kg ${contig}"
    bcftools annotate \
        -x ID \
        -I '%CHROM:%POS:%REF:%ALT' \
        -Ob \
        -o "$kg_annotated" \
        "$kg_norm"

    log "Standardize IDs for query ${contig}"
    bcftools annotate \
        -x ID \
        -I '%CHROM:%POS:%REF:%ALT' \
        -Ob \
        -o "$query_annotated" \
        "$query_norm"

    log "Check duplicate IDs for kg ${contig}"
    bcftools query -f '%ID\n' "$kg_annotated" \
        | sort \
        | uniq -c \
        | awk '$1 > 1 { count = $1; $1 = ""; sub(/^[[:space:]]+/, ""); print count "\t" $0 }' \
        > "${contig_cleanup_dir}/kg.${contig}.duplicate_id_counts.txt"
    cut -f 2- "${contig_cleanup_dir}/kg.${contig}.duplicate_id_counts.txt" > "$kg_duplicate_ids"

    log "Check duplicate IDs for query ${contig}"
    bcftools query -f '%ID\n' "$query_annotated" \
        | sort \
        | uniq -c \
        | awk '$1 > 1 { count = $1; $1 = ""; sub(/^[[:space:]]+/, ""); print count "\t" $0 }' \
        > "${contig_cleanup_dir}/query.${contig}.duplicate_id_counts.txt"
    cut -f 2- "${contig_cleanup_dir}/query.${contig}.duplicate_id_counts.txt" > "$query_duplicate_ids"

    log "Remove duplicate standardized IDs for kg ${contig}"
    if [ -s "$kg_duplicate_ids" ]; then
        bcftools view \
            -e "ID=@${kg_duplicate_ids}" \
            -Ob \
            -o "$kg_filtered" \
            "$kg_annotated"
    else
        cp "$kg_annotated" "$kg_filtered"
    fi

    log "Remove duplicate standardized IDs for query ${contig}"
    if [ -s "$query_duplicate_ids" ]; then
        bcftools view \
            -e "ID=@${query_duplicate_ids}" \
            -Ob \
            -o "$query_filtered" \
            "$query_annotated"
    else
        cp "$query_annotated" "$query_filtered"
    fi

    log "Fix ploidy for kg ${contig}"
    bcftools +fixploidy \
        "$kg_filtered" \
        -Ob \
        -o "$kg_fixed" \
        -- -f 2

    log "Fix ploidy for query ${contig}"
    bcftools +fixploidy \
        "$query_filtered" \
        -Ob \
        -o "$query_fixed" \
        -- -f 2

    log "Index fixed files for isec ${contig}"
    bcftools index -f "$kg_fixed"
    bcftools index -f "$query_fixed"

    log "Intersect exact allele matches ${contig}"
    bcftools isec \
        -c none \
        -n=2 \
        -Ob \
        --write-index \
        -p "$contig_isec_dir" \
        "$kg_fixed" \
        "$query_fixed"

    kg_isec="${contig_isec_dir}/0000.bcf"
    query_isec="${contig_isec_dir}/0001.bcf"

    if [ ! -f "$kg_isec" ] || [ ! -f "$query_isec" ]; then
        echo "Expected isec outputs not found for ${contig}" >&2
        exit 1
    fi

    merged_bcf="${contig_merged_dir}/${contig}.merged.bcf"

    log "Merge intersected files ${contig}"
    bcftools merge \
        -Ob \
        -o "$merged_bcf" \
        "$query_isec" \
        "$kg_isec"

    clean_info_vcf="${contig_merged_dir}/${contig}.clean_info.vcf.gz"
    filled_tags_vcf="${contig_merged_dir}/${contig}.filled_tags.vcf.gz"
    common_vcf="${contig_merged_dir}/${contig}.common.vcf.gz"

    log "Remove stale INFO allele count/frequency tags ${contig}"
    bcftools annotate \
        -x INFO/AC,INFO/AN,INFO/AF,INFO/MAF \
        -Oz \
        -o "$clean_info_vcf" \
        "$merged_bcf"

    log "Fill fresh cohort-level allele tags ${contig}"
    bcftools +fill-tags \
        "$clean_info_vcf" \
        -Oz \
        -o "$filled_tags_vcf" \
        -- -t AC,AN,AF,MAF

    log "Filter common biallelic SNPs ${contig}"
    bcftools view \
        -f .,PASS \
        -a \
        -v snps \
        -m2 -M2 \
        -i 'INFO/MAF >= 0.05' \
        -Oz \
        -o "$common_vcf" \
        "$filled_tags_vcf"

    printf "%s\n" "$common_vcf" >> "$common_vcf_list"

done < "$contigs_file"

log "Concatenate per-contig VCFs"
merged_all_vcf="${concat_dir}/merged.common.all_contigs.vcf.gz"

xargs bcftools concat \
    -Oz \
    -o "$merged_all_vcf" \
    < "$common_vcf_list"

log "Convert VCF to PLINK"
plink_prefix="${plink_dir}/ancestry"

plink \
    --vcf "$merged_all_vcf" \
    --keep-allele-order \
    --vcf-idspace-to _ \
    --const-fid \
    --allow-extra-chr 0 \
    --split-x "$split_x_start" "$split_x_end" no-fail \
    --make-bed \
    --out "$plink_prefix"

log "Compute marker missingness"
qc_prefix="${qc_dir}/ancestry_qc"

plink \
    --bfile "$plink_prefix" \
    --keep-allele-order \
    --missing \
    --out "$qc_prefix"

awk -v f="$lmiss" 'NR>1 && $5 >= f {print $2}' \
    "${qc_prefix}.lmiss" \
    | sort \
    > "${qc_prefix}.miss.ex"

awk 'NR>1 {x[$3]++} END {for (i in x) print i"\t"x[i]}' \
    "${qc_prefix}.lmiss" \
    | sort -k1,1n \
    | awk '{SUM += $2; print $0"\t"SUM}' \
    > "${qc_prefix}.lhist"

awk 'NR>1 {x[$4]++} END {for (i in x) print i"\t"x[i]}' \
    "${qc_prefix}.imiss" \
    | sort -k1,1n \
    | awk '{SUM += $2; print $0"\t"SUM}' \
    > "${qc_prefix}.ihist"

log "Compute HWE filter"
plink \
    --bfile "$plink_prefix" \
    --keep-allele-order \
    --hardy \
    --out "$qc_prefix"

awk -v hwe_pval="$hwe_pval" \
    'NR>1 && $3 ~ "ALL" && ($9 < hwe_pval && $7 > $8) {print $2}' \
    "${qc_prefix}.hwe" \
    | sort \
    > "${qc_prefix}.hwe.ex"

log "Compute long-range LD region exclusion list"
plink \
    --bfile "$plink_prefix" \
    --keep-allele-order \
    --make-set "$ld_bed" \
    --write-set \
    --out "$qc_prefix"

grep -v "^LD$\|^END$\|^$" "${qc_prefix}.set" \
    | sort \
    > "${qc_prefix}.ld.ex"

log "Create QC exclusion list"
cat \
    "${qc_prefix}.miss.ex" \
    "${qc_prefix}.hwe.ex" \
    "${qc_prefix}.ld.ex" \
    | sort \
    | uniq \
    > "${qc_prefix}.ex"

log "LD prune"
plink \
    --bfile "$plink_prefix" \
    --keep-allele-order \
    --exclude "${qc_prefix}.ex" \
    --indep-pairwise 50 5 0.2 \
    --out "$qc_prefix"

log "Create QC-pruned PLINK dataset"
qc_pruned_prefix="${qc_dir}/ancestry_qc_pruned"

plink \
    --bfile "$plink_prefix" \
    --keep-allele-order \
    --exclude "${qc_prefix}.ex" \
    --extract "${qc_prefix}.prune.in" \
    --make-bed \
    --out "$qc_pruned_prefix"

log "Impute sex"
sex_imputed_prefix="${pca_dir}/ancestry_sex_imputed"

plink \
    --bfile "$qc_pruned_prefix" \
    --keep-allele-order \
    --impute-sex 0.2 0.8 \
    --make-bed \
    --out "$sex_imputed_prefix"

log "Extract donors with confident inferred sex assignments"
awk 'NR>1 && ($4==1 || $4==2) {print $1, $2}' \
    "${sex_imputed_prefix}.sexcheck" \
    > "${sex_imputed_prefix}.sex_confident.keep"

awk 'NR>1 && $4==0 {print $1, $2, $6}' \
    "${sex_imputed_prefix}.sexcheck" \
    > "${sex_imputed_prefix}.sex_ambiguous.samples"

log "Run sex association test"
sex_assoc_prefix="${pca_dir}/ancestry_sex_assoc"

plink \
    --bfile "$sex_imputed_prefix" \
    --keep-allele-order \
    --keep "${sex_imputed_prefix}.sex_confident.keep" \
    --autosome-xy \
    --pheno "${sex_imputed_prefix}.fam" \
    --mpheno 3 \
    --assoc fisher \
    --out "$sex_assoc_prefix"

awk -v p="$sex_assoc_p" \
    'NR>1 && $8 != "NA" && $8 < p {print $2}' \
    "${sex_assoc_prefix}.assoc.fisher" \
    | sort \
    > "${sex_assoc_prefix}.sex.ex"

gzip -f "${sex_assoc_prefix}.assoc.fisher"

log "Run PCA"
pca_prefix="${pca_dir}/ancestry_pca"

plink \
    --bfile "$sex_imputed_prefix" \
    --keep-allele-order \
    --autosome \
    --exclude "${sex_assoc_prefix}.sex.ex" \
    --pca header \
    --out "$pca_prefix"

log "Pipeline finished"
log "Main outputs:"
log "  PLINK sex-imputed dataset: ${sex_imputed_prefix}.bed/.bim/.fam"
log "  Sexcheck file: ${sex_imputed_prefix}.sexcheck"
log "  Confident sex donor list: ${sex_imputed_prefix}.sex_confident.keep"
log "  Ambiguous sex donor list: ${sex_imputed_prefix}.sex_ambiguous.samples"
log "  Sex-associated marker list: ${sex_assoc_prefix}.sex.ex"
log "  PCA eigenvec: ${pca_prefix}.eigenvec"
log "  PCA eigenval: ${pca_prefix}.eigenval"
