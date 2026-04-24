#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# run_pipeline.sh  —  master script: datasets → predictions → analysis
#
# Usage examples:
#
#   # Shuffle (original behaviour)
#   bash run_pipeline.sh shuffle
#
#   # Single SNP per motif
#   bash run_pipeline.sh snp --n_snps 1
#
#   # SNP dosage scan 1..5 SNPs per motif
#   bash run_pipeline.sh snp_scan --max_snps 5
#
# ─────────────────────────────────────────────────────────────────────────────
set -euo pipefail

# ── EDIT THESE ────────────────────────────────────────────────────────────────
FASTA="/home/ada_h/TF_motifs/augmented_bottom30_test_dataset.fasta"
FIMO="/home/ada_h/TF_motifs/augumented_test_train_bottom/fimo_deduplicated.tsv"
MEME_FILES=(
    "/home/ada_h/TF_motifs/bottom30_TF.meme"
)
TF_LIST_FILES=(
    "/home/ada_h/TF_motifs/bottom_30_TF.txt"
)
BASELINE="/home/ada_h/TF_motifs/predictions_augmented_bottom30_test_dataset/ensemble_avg_averaged.txt"

WORK_DIR="/mnt/chr14/People/ada/cv10_huber_loss/predictions/pipeline_run_bottom"
# ─────────────────────────────────────────────────────────────────────────────

STRATEGY="${1:-shuffle}"
shift || true
EXTRA_ARGS="$@"

DATASET_DIR="$WORK_DIR/datasets_${STRATEGY}"
PRED_DIR="$WORK_DIR/predictions_${STRATEGY}"
ANALYSIS_DIR="$WORK_DIR/analysis_${STRATEGY}"

echo "======================================================="
echo "  Strategy : $STRATEGY"
echo "  Datasets : $DATASET_DIR"
echo "  Preds    : $PRED_DIR"
echo "  Analysis : $ANALYSIS_DIR"
echo "======================================================="

# ── Step 1: prepare datasets ─────────────────────────────────────────────────
echo ""
echo "=== STEP 1: preparing perturbed datasets ==="
python3 01_prepare_datasets.py \
    --fasta      "$FASTA" \
    --fimo       "$FIMO" \
    --meme       "${MEME_FILES[@]}" \
    --tf_list    "${TF_LIST_FILES[@]}" \
    --output_dir "$DATASET_DIR" \
    --strategy   "$STRATEGY" \
    --resume \
    $EXTRA_ARGS

# ── Step 2: run predictions ──────────────────────────────────────────────────
echo ""
echo "=== STEP 2: running ensemble predictions ==="
bash 02_run_predictions.sh "$DATASET_DIR" "$PRED_DIR"

# ── Step 3: analyse ──────────────────────────────────────────────────────────
echo ""
echo "=== STEP 3: analysing results ==="
python3 03_analyse_predictions.py \
    --baseline    "$BASELINE" \
    --pred_dir    "$PRED_DIR" \
    --output_dir  "$ANALYSIS_DIR" \
    --fimo        "$FIMO" \
    --resume 

echo ""
echo "Pipeline complete. Outputs in $WORK_DIR"
