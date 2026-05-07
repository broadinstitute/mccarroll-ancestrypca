#!/usr/bin/env bash
set -euo pipefail

fixture_dir="$(cd "$(dirname "$0")" && pwd)"
repo_root="$(cd "${fixture_dir}/../../.." && pwd)"
work_dir="$(mktemp -d)"
trap 'rm -rf "$work_dir"' EXIT

for required_tool in plink bcftools bgzip tabix samtools; do
    if ! command -v "$required_tool" >/dev/null 2>&1; then
        echo "Missing required tool: $required_tool" >&2
        exit 1
    fi
done

panel_prefix="$work_dir/integration_panel"
map_path="$panel_prefix.map"
ped_path="$panel_prefix.ped"
kg_keep="$work_dir/kg.keep"
query_keep="$work_dir/query.keep"

group_index() {
    case "$1" in
        A) echo 0 ;;
        B) echo 1 ;;
        C) echo 2 ;;
        D) echo 3 ;;
        *) echo "Unsupported group: $1" >&2; exit 1 ;;
    esac
}

allele_pair() {
    local dosage="$1"
    local allele_a="$2"
    local allele_b="$3"

    case "$dosage" in
        0) printf '%s %s' "$allele_a" "$allele_a" ;;
        1) printf '%s %s' "$allele_a" "$allele_b" ;;
        2) printf '%s %s' "$allele_b" "$allele_b" ;;
        *) echo "Unsupported dosage: $dosage" >&2; exit 1 ;;
    esac
}

dosage_pc1() {
    local group="$1"
    local member="$2"
    local marker="$3"
    local dosage=0

    if [[ "$group" == "C" || "$group" == "D" ]]; then
        dosage=2
    fi

    if [[ "$dosage" -eq 0 && $((marker % 6)) -eq 0 && "$member" -ge 3 ]]; then
        dosage=1
    fi

    if [[ "$dosage" -eq 2 && $((marker % 5)) -eq 0 && "$member" -le 2 ]]; then
        dosage=1
    fi

    echo "$dosage"
}

dosage_pc2() {
    local group="$1"
    local member="$2"
    local marker="$3"
    local dosage=0

    if [[ "$group" == "B" || "$group" == "D" ]]; then
        dosage=2
    fi

    if [[ "$dosage" -eq 0 && $((marker % 7)) -eq 0 && "$member" -le 2 ]]; then
        dosage=1
    fi

    if [[ "$dosage" -eq 2 && $((marker % 4)) -eq 0 && "$member" -ge 3 ]]; then
        dosage=1
    fi

    echo "$dosage"
}

dosage_background() {
    local group="$1"
    local member="$2"
    local marker="$3"
    local offset
    offset="$(group_index "$group")"

    echo $(((marker + member + offset) % 3))
}

dosage_sex_autosomal() {
    local group="$1"
    local member="$2"
    local marker="$3"
    local offset
    offset="$(group_index "$group")"

    if (( member % 2 == 1 )); then
        echo $((((marker + offset) % 2) + 1))
    else
        echo $((((marker + offset) % 2)))
    fi
}

dosage_x() {
    local group="$1"
    local member="$2"
    local marker="$3"
    local offset
    offset="$(group_index "$group")"

    if (( member % 2 == 1 )); then
        echo $((((marker + offset) % 2) + 1))
    else
        echo $((((marker + member + offset) % 2) * 2))
    fi
}

write_marker_map() {
    : > "$map_path"

    for idx in $(seq 1 40); do
        printf '1\tpc1_%03d\t0\t%d\n' "$idx" "$((1000 + idx))" >> "$map_path"
    done

    for idx in $(seq 1 40); do
        printf '2\tpc2_%03d\t0\t%d\n' "$idx" "$((2000 + idx))" >> "$map_path"
    done

    for idx in $(seq 1 32); do
        printf '10\tbg_%03d\t0\t%d\n' "$idx" "$((3000 + idx))" >> "$map_path"
    done

    for idx in $(seq 1 8); do
        printf '10\tsx_%03d\t0\t%d\n' "$idx" "$((3100 + idx))" >> "$map_path"
    done

    for idx in $(seq 1 8); do
        printf '23\tx_%03d\t0\t%d\n' "$idx" "$((3000000 + idx))" >> "$map_path"
    done
}

write_samples() {
    : > "$ped_path"
    : > "$kg_keep"
    : > "$query_keep"

    for group in A B C D; do
        for member in $(seq 1 4); do
            sample_id="${group}${member}"
            genotype_fields=()

            if [[ "$member" -le 2 ]]; then
                printf '%s %s\n' "$sample_id" "$sample_id" >> "$kg_keep"
            else
                printf '%s %s\n' "$sample_id" "$sample_id" >> "$query_keep"
            fi

            for marker in $(seq 1 40); do
                dosage="$(dosage_pc1 "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" A G) )
            done

            for marker in $(seq 1 40); do
                dosage="$(dosage_pc2 "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" C T) )
            done

            for marker in $(seq 1 32); do
                dosage="$(dosage_background "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" G T) )
            done

            for marker in $(seq 1 8); do
                dosage="$(dosage_sex_autosomal "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" C G) )
            done

            for marker in $(seq 1 8); do
                dosage="$(dosage_x "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" A C) )
            done

            printf '%s %s 0 0 0 -9 %s\n' "$sample_id" "$sample_id" "${genotype_fields[*]}" >> "$ped_path"
        done
    done
}

rewrite_vcf_contig() {
    local input_vcf="$1"
    local contig_name="$2"
    local output_vcf="$3"
    local contig_length

    contig_length="$(awk 'BEGIN { max = 0 } !/^#/ && $2 > max { max = $2 } END { if (max > 5000) print max; else print 5000 }' "$input_vcf")"

    awk -v contig_name="$contig_name" -v contig_length="$contig_length" '
        BEGIN {
            OFS = "\t"
        }
        /^##/ {
            print
            next
        }
        /^#CHROM/ {
            print "##contig=<ID=" contig_name ",length=" contig_length ">"
            print
            next
        }
        {
            $1 = contig_name
            print
        }
    ' "$input_vcf" > "$output_vcf"
}

build_reference_fasta() {
    local output_fasta="$1"
    local query_input="$2"
    local positions_tsv

    positions_tsv="$(mktemp "${TMPDIR:-/tmp}/ancestrypca_reference_positions.XXXXXX.tsv")"

    : > "$positions_tsv"
    for vcf in "$query_input"/*_chr*.vcf.gz; do
        bcftools query -f '%CHROM\t%POS\t%REF\n' "$vcf" >> "$positions_tsv"
    done

    : > "$output_fasta"

    for contig in chr1 chr2 chr10 chrX; do
        local contig_length

        contig_length="$(awk -v contig="$contig" 'BEGIN { max = 0 } $1 == contig && $2 > max { max = $2 } END { if (max > 5000) print max; else print 5000 }' "$positions_tsv")"

        {
            printf '>%s\n' "$contig"
            awk -v contig="$contig" -v contig_length="$contig_length" '
                BEGIN {
                    while ((getline < ARGV[1]) > 0) {
                        if ($1 == contig) {
                            ref[$2] = $3
                        }
                    }
                    close(ARGV[1])
                    ARGV[1] = ""

                    for (idx = 1; idx <= contig_length; idx++) {
                        printf "%s", (idx in ref ? ref[idx] : "A")
                        if (idx % 60 == 0) {
                            printf "\n"
                        }
                    }

                    if (contig_length % 60 != 0) {
                        printf "\n"
                    }
                }
            ' "$positions_tsv"
        } >> "$output_fasta"
    done

    samtools faidx "$output_fasta"
    rm -f "$positions_tsv"
}

write_requested_contigs() {
    cat > "$fixture_dir/requested_contigs.txt" <<'EOF'
chr1
chr2
chr10
chrX
EOF
}

write_ld_bed() {
    cat > "$fixture_dir/ld_regions.bed" <<'EOF'
1	500	550	LD
10	3500	3550	LD
EOF
}

write_manifest() {
    cat > "$fixture_dir/source_manifest.csv" <<EOF
source,vcf,tbi
kg,tests/fixtures/integration_pipeline/kg_chr1.vcf.gz,tests/fixtures/integration_pipeline/kg_chr1.vcf.gz.tbi
kg,tests/fixtures/integration_pipeline/kg_chr2.vcf.gz,tests/fixtures/integration_pipeline/kg_chr2.vcf.gz.tbi
kg,tests/fixtures/integration_pipeline/kg_chr10.vcf.gz,tests/fixtures/integration_pipeline/kg_chr10.vcf.gz.tbi
kg,tests/fixtures/integration_pipeline/kg_chrX.vcf.gz,tests/fixtures/integration_pipeline/kg_chrX.vcf.gz.tbi
query,tests/fixtures/integration_pipeline/query_chr1.vcf.gz,tests/fixtures/integration_pipeline/query_chr1.vcf.gz.tbi
query,tests/fixtures/integration_pipeline/query_chr2.vcf.gz,tests/fixtures/integration_pipeline/query_chr2.vcf.gz.tbi
query,tests/fixtures/integration_pipeline/query_chr10.vcf.gz,tests/fixtures/integration_pipeline/query_chr10.vcf.gz.tbi
query,tests/fixtures/integration_pipeline/query_chrX.vcf.gz,tests/fixtures/integration_pipeline/query_chrX.vcf.gz.tbi
EOF
}

write_marker_map
write_samples

plink --file "$panel_prefix" --make-bed --allow-no-sex --out "$work_dir/integration_panel" >/dev/null

rm -f "$fixture_dir"/*.vcf.gz "$fixture_dir"/*.vcf.gz.tbi "$fixture_dir"/reference.fa "$fixture_dir"/reference.fa.fai "$fixture_dir"/source_manifest.csv "$fixture_dir"/requested_contigs.txt "$fixture_dir"/ld_regions.bed

for contig_num in 1 2 10 23; do
    case "$contig_num" in
        1) contig_name="chr1" ;;
        2) contig_name="chr2" ;;
        10) contig_name="chr10" ;;
        23) contig_name="chrX" ;;
    esac

    full_prefix="$work_dir/full_${contig_name}"
    rewritten_vcf="$work_dir/${contig_name}.vcf"
    compressed_full_vcf="$work_dir/${contig_name}.vcf.gz"

    plink \
        --bfile "$work_dir/integration_panel" \
        --keep-allele-order \
        --chr "$contig_num" \
        --recode vcf-iid \
        --out "$full_prefix" >/dev/null

    rewrite_vcf_contig "$full_prefix.vcf" "$contig_name" "$rewritten_vcf"
    bgzip -c "$rewritten_vcf" > "$compressed_full_vcf"
    tabix -f -p vcf "$compressed_full_vcf"

    bcftools view -Oz -s "A1,A2,B1,B2,C1,C2,D1,D2" "$compressed_full_vcf" > "$fixture_dir/kg_${contig_name}.vcf.gz"
    tabix -f -p vcf "$fixture_dir/kg_${contig_name}.vcf.gz"

    bcftools view -Oz -s "A3,A4,B3,B4,C3,C4,D3,D4" "$compressed_full_vcf" > "$fixture_dir/query_${contig_name}.vcf.gz"
    tabix -f -p vcf "$fixture_dir/query_${contig_name}.vcf.gz"
done

build_reference_fasta "$fixture_dir/reference.fa" "$fixture_dir"
write_requested_contigs
write_ld_bed
write_manifest

echo "Generated integration fixture in $fixture_dir"
du -h "$fixture_dir"/*