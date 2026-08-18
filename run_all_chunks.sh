#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# run_pipeline.sh
#
# Scalable motif perturbation pipeline using:
#
#   • precomputed chunked FIMO outputs
#   • chunked MEME databases
#   • parallel execution
#   • resumable jobs
#   • global stats merging
#   • global FDR correction
#
# ---------------------------------------------------------------------------
# Expected directory structure
#
# meme_chunks/
#   chunk_001.meme
#   chunk_002.meme
#
# fimo_chunks/
#   chunk_001/fimo.tsv
#   chunk_002/fimo.tsv
#
# ---------------------------------------------------------------------------
#
# Usage:
#
#   bash run_pipeline.sh shuffle
#
#   bash run_pipeline.sh snp --n_snps 1
#
#   N_JOBS=8 bash run_pipeline.sh snp_scan --max_snps 5
#
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail

# ── USER CONFIG ──────────────────────────────────────────────────────────────

FASTA="/home/ada_h/atac-seq/huberloss_cv10/human_atac_sequence_220_enhancers.fasta"

BASELINE="/home/ada_h/atac-seq/huberloss_cv10/atac_seq_huberlosscv10_averaged_filtered_predictions.txt"

MEME_CHUNK_DIR="/home/ada_h/all_motifs/motif_chunks"

FIMO_CHUNK_DIR="/home/ada_h/atac-seq/huberloss_cv10/fimo_chunks"

WORK_DIR="/home/ada_h/atac-seq/huberloss_cv10/pipeline_results/pipeline_run_allvertebrates"


STRATEGY="${1:-shuffle}"
shift || true

N_JOBS="${N_JOBS:-8}"

CHUNK_GLOB="chunk_*.meme"

mkdir -p "$WORK_DIR"

echo "======================================================="
echo "PIPELINE START"
echo "Strategy : $STRATEGY"
echo "Jobs     : $N_JOBS"
echo "======================================================="


# ─────────────────────────────────────────────────────────────
# SINGLE CHUNK RUNNER (IMPORTANT: independent process)
# ─────────────────────────────────────────────────────────────

run_chunk() {

    MEME_FILE="$1"

    CHUNK_NAME=$(basename "$MEME_FILE" .meme)

    FIMO_FILE="$FIMO_CHUNK_DIR/$CHUNK_NAME/fimo.tsv"

    if [[ ! -f "$FIMO_FILE" ]]; then
        echo "[ERROR] Missing FIMO: $FIMO_FILE"
        exit 1
    fi

    CHUNK_DIR="$WORK_DIR/$CHUNK_NAME"

    DATASET_DIR="$CHUNK_DIR/datasets_${STRATEGY}"
    PRED_DIR="$CHUNK_DIR/predictions_${STRATEGY}"
    ANALYSIS_DIR="$CHUNK_DIR/analysis_${STRATEGY}"

    mkdir -p "$DATASET_DIR" "$PRED_DIR" "$ANALYSIS_DIR"

    LOG="$CHUNK_DIR/log.txt"

    echo ""
    echo "======================================================="
    echo "START $CHUNK_NAME"
    echo "LOG: $LOG"
    echo "======================================================="

    {

        echo "STEP 1: dataset prep"

        python3 01_prepare_datasets.py \
            --fasta "$FASTA" \
            --fimo "$FIMO_FILE" \
            --meme "$MEME_FILE" \
            --output_dir "$DATASET_DIR" \
            --strategy "$STRATEGY" \
            --resume

        echo "STEP 2: predictions"

        bash 02_run_predictions.sh \
            "$DATASET_DIR" \
            "$PRED_DIR"

        echo "STEP 3: analysis"

        python3 03_analyse_predictions.py \
            --baseline "$BASELINE" \
            --pred_dir "$PRED_DIR" \
            --output_dir "$ANALYSIS_DIR" \
            --fimo "$FIMO_FILE" \
            --resume

        echo "DONE $CHUNK_NAME"

    } &> "$LOG"

}

export -f run_chunk
export FASTA BASELINE FIMO_CHUNK_DIR WORK_DIR STRATEGY


# ─────────────────────────────────────────────────────────────
# PARALLEL EXECUTION (SAFE)
# ─────────────────────────────────────────────────────────────

echo ""
echo "Launching parallel jobs..."

find "$MEME_CHUNK_DIR" -name "$CHUNK_GLOB" | sort | \
    xargs -n 1 -P "$N_JOBS" bash -c 'run_chunk "$@"' _


# ─────────────────────────────────────────────────────────────
# MERGE RESULTS
# ─────────────────────────────────────────────────────────────

echo ""
echo "Merging results..."

MERGED_DIR="$WORK_DIR/final_${STRATEGY}"
mkdir -p "$MERGED_DIR"

OUT="$MERGED_DIR/all_stats_raw.csv"

FIRST=1

for f in "$WORK_DIR"/chunk_*/analysis_${STRATEGY}/stats.csv; do
    [[ -f "$f" ]] || continue

    if [[ $FIRST -eq 1 ]]; then
        cat "$f" > "$OUT"
        FIRST=0
    else
        tail -n +2 "$f" >> "$OUT"
    fi
done

echo "Saved merged stats: $OUT"


# ─────────────────────────────────────────────────────────────
# GLOBAL FDR
# ─────────────────────────────────────────────────────────────

python3 << EOF

import pandas as pd
from statsmodels.stats.multitest import multipletests

df = pd.read_csv("$OUT")

print("Rows:", len(df))

reject, padj, _, _ = multipletests(df["p_value"], method="fdr_bh")

df["global_p_adj"] = padj
df["global_significant"] = reject

df = df.sort_values(["global_p_adj", "effect_size"], ascending=[True, False])

final_out = "$MERGED_DIR/all_stats_global_fdr.csv"
df.to_csv(final_out, index=False)

print(df.head(20).to_string(index=False))
print("\nSaved:", final_out)

EOF


echo ""
echo "PIPELINE COMPLETE"