#!/usr/bin/env bash
set -euo pipefail

fixture_dir="$(cd "$(dirname "$0")" && pwd)"
work_dir="$(mktemp -d)"
trap 'rm -rf "$work_dir"' EXIT

prefix="$work_dir/pca_panel"
map_path="$prefix.map"
ped_path="$prefix.ped"

cat_groups=(A B C D)

write_marker_map() {
    : > "$map_path"

    for idx in $(seq 1 40); do
        printf '1\tpc1_%03d\t0\t%d\n' "$idx" "$((1000 + idx))" >> "$map_path"
    done

    for idx in $(seq 1 40); do
        printf '2\tpc2_%03d\t0\t%d\n' "$idx" "$((2000 + idx))" >> "$map_path"
    done

    for idx in $(seq 1 40); do
        printf '3\tbg_%03d\t0\t%d\n' "$idx" "$((3000 + idx))" >> "$map_path"
    done

    for idx in $(seq 1 8); do
        printf '23\tx_%03d\t0\t%d\n' "$idx" "$((4000 + idx))" >> "$map_path"
    done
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

group_index() {
    case "$1" in
        A) echo 0 ;;
        B) echo 1 ;;
        C) echo 2 ;;
        D) echo 3 ;;
        *) echo "Unsupported group: $1" >&2; exit 1 ;;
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

dosage_x() {
    local group="$1"
    local member="$2"
    local marker="$3"
    local offset
    offset="$(group_index "$group")"

    echo $(((marker + member + offset + 1) % 3))
}

write_samples() {
    : > "$ped_path"

    for group in "${cat_groups[@]}"; do
        for member in $(seq 1 4); do
            sample_id="${group}${member}"
            genotype_fields=()

            for marker in $(seq 1 40); do
                dosage="$(dosage_pc1 "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" A G) )
            done

            for marker in $(seq 1 40); do
                dosage="$(dosage_pc2 "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" C T) )
            done

            for marker in $(seq 1 40); do
                dosage="$(dosage_background "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" G T) )
            done

            for marker in $(seq 1 8); do
                dosage="$(dosage_x "$group" "$member" "$marker")"
                genotype_fields+=( $(allele_pair "$dosage" A C) )
            done

            printf '%s %s 0 0 0 -9 %s\n' "$sample_id" "$sample_id" "${genotype_fields[*]}" >> "$ped_path"
        done
    done
}

write_exclusion_lists() {
    cat > "$fixture_dir/sex.ex" <<'EOF'
bg_004
bg_009
bg_017
bg_022
bg_031
bg_034
bg_037
bg_040
EOF

    : > "$fixture_dir/empty.sex.ex"

    cat > "$fixture_dir/non_autosomal.sex.ex" <<'EOF'
x_001
x_002
x_003
x_004
x_005
x_006
x_007
x_008
EOF

    : > "$fixture_dir/all_autosomal.sex.ex"
    for idx in $(seq 1 40); do
        printf 'pc1_%03d\n' "$idx" >> "$fixture_dir/all_autosomal.sex.ex"
    done
    for idx in $(seq 1 40); do
        printf 'pc2_%03d\n' "$idx" >> "$fixture_dir/all_autosomal.sex.ex"
    done
    for idx in $(seq 1 40); do
        printf 'bg_%03d\n' "$idx" >> "$fixture_dir/all_autosomal.sex.ex"
    done
}

write_marker_map
write_samples
write_exclusion_lists

plink_bin="$(command -v plink)"
"$plink_bin" \
    --file "$prefix" \
    --make-bed \
    --allow-no-sex \
    --out "$fixture_dir/pca_panel"

rm -f "$fixture_dir/pca_panel.nosex" "$fixture_dir/pca_panel.log"

echo "Generated PCA fixture in $fixture_dir"
