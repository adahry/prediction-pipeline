#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# 02_run_predictions.sh
#
# Run ensemble predictions on all FASTA files produced by 01_prepare_datasets.py
#
# Works for:
#   • A single strategy output dir   (shuffle / snp_N)
#   • A snp_scan tree                (automatically recurses into snp_1/ snp_2/ ...)
#
# Usage:
#   bash 02_run_predictions.sh [INPUT_ROOT] [OUTPUT_ROOT]
#
#   INPUT_ROOT  – top-level dir containing mutated_*.fa / random_*.fa files
#                 (or snp_N/ subdirectories for a scan)
#   OUTPUT_ROOT – where averaged CSV predictions will be written
# ─────────────────────────────────────────────────────────────────────────────
set -euo pipefail

# ── EDIT THESE ──────────────────────────────────────────────────────────────
ROOT="/home/ada_h/human_legnet/empra_data/only_human_filtered/data_filtered_enhancers_not/cv10_huber_loss"
PREDICT_SCRIPT="/home/ada_h/human_legnet/human_legnet-main/fasta_predict.py"
CONFIG="$ROOT/config.json"
THRESHOLD=0.6
# ─────────────────────────────────────────────────────────────────────────────

INPUT_ROOT="${1:-./datasets}"
OUTPUT_ROOT="${2:-./predictions}"

mkdir -p "$OUTPUT_ROOT"

# ── Find valid checkpoints once ──────────────────────────────────────────────
echo "Finding models with Pearson >= $THRESHOLD ..."
VALID_CKPTS=()
while read -r ckpt; do
    score=$(echo "$ckpt" | sed -E 's/.*val_pearson=([0-9.]+)\.ckpt/\1/')
    keep=$(awk -v s="$score" -v t="$THRESHOLD" 'BEGIN {print (s+0 >= t+0) ? 1 : 0}')
    [[ "$keep" -eq 1 ]] && VALID_CKPTS+=("$ckpt")
done < <(find "$ROOT" -type f -name "pearson-epoch=*-val_pearson=*.ckpt")
echo "Found ${#VALID_CKPTS[@]} valid model checkpoints."

# ── Average predictions from multiple checkpoints ────────────────────────────
average_predictions() {
    local tmp_dir="$1"
    local output_csv="$2"

    python3 - <<PYEOF
import pandas as pd, glob, re, os

files  = glob.glob('${tmp_dir}/*.txt')
if not files:
    print("  [warn] no output files found in ${tmp_dir}")
    exit()

all_dfs = []
pattern = r'(\S+)\t([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)'

for f in files:
    with open(f) as fh:
        content = fh.read()
    matches = re.findall(pattern, content)
    if not matches:
        print(f"  [warn] no matches in {f}")
        continue
    df = pd.DataFrame(matches, columns=['seq_id', 'prediction'])
    df['prediction'] = pd.to_numeric(df['prediction'])
    df = df.groupby('seq_id').mean()
    all_dfs.append(df)

if all_dfs:
    avg = pd.concat(all_dfs, axis=1).mean(axis=1)
    avg.to_csv('${output_csv}', header=['avg_prediction'])
    print(f"  Saved → ${output_csv}")
PYEOF
}

# ── Process one directory of .fa files ───────────────────────────────────────
process_fasta_dir() {
    local fasta_dir="$1"
    local pred_dir="$2"

    mkdir -p "$pred_dir"

    for fasta_file in "$fasta_dir"/*.fa; do
        [[ -f "$fasta_file" ]] || continue
        base_name=$(basename "$fasta_file" .fa)
        output_csv="$pred_dir/pred_${base_name}.csv"

        # Skip if already done
        if [[ -f "$output_csv" ]]; then
            echo "  [skip] $base_name (already predicted)"
            continue
        fi

        echo "--- $base_name ---"
        tmp_dir=$(mktemp -d)

        for ckpt in "${VALID_CKPTS[@]}"; do
            ckpt_name=$(basename "$ckpt" .ckpt)
            python "$PREDICT_SCRIPT" \
                --config "$CONFIG" \
                --model  "$ckpt" \
                --fasta  "$fasta_file" \
                --out_path "$tmp_dir/${ckpt_name}.txt" \
                --device 0
        done

        average_predictions "$tmp_dir" "$output_csv"
        rm -rf "$tmp_dir"
    done
}

# ── Main: handle flat dir or snp_scan tree ───────────────────────────────────
if ls "$INPUT_ROOT"/snp_*/mutated_*.fa &>/dev/null 2>&1; then
    # snp_scan tree
    echo "Detected snp_scan layout under $INPUT_ROOT"
    for snp_dir in "$INPUT_ROOT"/snp_*/; do
        snp_label=$(basename "$snp_dir")
        echo "=== $snp_label ==="
        process_fasta_dir "$snp_dir" "$OUTPUT_ROOT/$snp_label"
    done
else
    # flat layout
    echo "Processing flat dataset dir: $INPUT_ROOT"
    process_fasta_dir "$INPUT_ROOT" "$OUTPUT_ROOT"
fi

echo "All predictions done. Results in $OUTPUT_ROOT"
