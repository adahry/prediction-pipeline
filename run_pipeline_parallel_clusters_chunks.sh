#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────
# Parallel cluster × motif chunk pipeline
#
# Runs:
#   cluster_fasta
#       +
#   fimo_results/cluster_X/chunk_YYY
#
# in parallel.
#
# Usage:
#
#   bash run_pipeline_parallel_clusters_chunks.sh shuffle
#
#   N_JOBS=16 bash run_pipeline_parallel_clusters_chunks.sh snp --n_snps 1
#
# ─────────────────────────────────────────────────────────────


set -euo pipefail


# ============================================================
# PATHS
# ============================================================


BASE_DIR="/home/ada_h/atac-seq/clusters_analysis_8"


FASTA_DIR="$BASE_DIR/cluster_fasta"

FIMO_DIR="$BASE_DIR/fimo_results"

BASELINE_DIR="$BASE_DIR/predictions"


WORK_DIR="$BASE_DIR/pipeline_parallel_results"



MEME_DIR="/home/ada_h/all_motifs/motif_chunks"



MEME_GLOB="chunk_*.meme"



# ============================================================
# PARAMETERS
# ============================================================


STRATEGY="${1:-shuffle}"
shift || true


EXTRA_ARGS="$@"


N_JOBS="${N_JOBS:-8}"



mkdir -p "$WORK_DIR"



echo "======================================================="
echo "PIPELINE START"
echo "Strategy : $STRATEGY"
echo "Jobs     : $N_JOBS"
echo "======================================================="



# ============================================================
# SINGLE WORKER
# ============================================================


run_job() {


    CLUSTER="$1"
    FASTA="$2"
    CHUNK="$3"


    FIMO_FILE="$FIMO_DIR/$CLUSTER/$CHUNK/fimo.tsv"


    if [[ ! -f "$FIMO_FILE" ]]; then

        echo "Missing FIMO:"
        echo "$FIMO_FILE"

        return 1
    fi



    MEME_FILE="$MEME_DIR/$CHUNK.meme"


    if [[ ! -f "$MEME_FILE" ]]; then

        echo "Missing MEME:"
        echo "$MEME_FILE"

        return 1
    fi



    BASELINE=$(find "$BASELINE_DIR" \
        -path "*${CLUSTER}*" \
        -name "pred_${CLUSTER}.csv" \
        | head -n 1)


    if [[ ! -f "$BASELINE" ]]; then

        echo "Missing baseline:"
        echo "$BASELINE"

        return 1
    fi




    OUT="$WORK_DIR/$CLUSTER/$CHUNK"



    DATASET_DIR="$OUT/datasets_${STRATEGY}"

    PRED_DIR="$OUT/predictions_${STRATEGY}"

    ANALYSIS_DIR="$OUT/analysis_${STRATEGY}"



    mkdir -p \
        "$DATASET_DIR" \
        "$PRED_DIR" \
        "$ANALYSIS_DIR"



    LOG="$OUT/run.log"



    {


    echo "======================================"
    echo "Cluster : $CLUSTER"
    echo "Chunk   : $CHUNK"
    echo "======================================"


    echo "STEP 1: prepare datasets"



    python3 01_prepare_datasets.py \
        --fasta "$FASTA" \
        --fimo "$FIMO_FILE" \
        --meme "$MEME_FILE" \
        --output_dir "$DATASET_DIR" \
        --strategy "$STRATEGY" \
        --resume \
        $EXTRA_ARGS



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



    echo "DONE"



    } &> "$LOG"



}



export -f run_job

export BASE_DIR
export FIMO_DIR
export BASELINE_DIR
export WORK_DIR
export MEME_DIR
export STRATEGY
export EXTRA_ARGS



# ============================================================
# CREATE JOB LIST
# ============================================================


JOB_FILE="$WORK_DIR/jobs.txt"


rm -f "$JOB_FILE"



for FASTA in "$FASTA_DIR"/*.fasta
do

    CLUSTER=$(basename "$FASTA" .fasta)


    for CHUNK_DIR in "$FIMO_DIR/$CLUSTER"/chunk_*
    do

        CHUNK=$(basename "$CHUNK_DIR")


        echo "$CLUSTER $FASTA $CHUNK" >> "$JOB_FILE"

    done


done



echo ""
echo "Jobs created:"
wc -l "$JOB_FILE"



# ============================================================
# RUN PARALLEL
# ============================================================


echo ""
echo "Launching workers..."



cat "$JOB_FILE" | \
xargs -n3 -P "$N_JOBS" \
bash -c 'run_job "$@"' _



echo ""
echo "ALL JOBS FINISHED"



# ============================================================
# MERGE STATS
# ============================================================


FINAL_DIR="$WORK_DIR/final_${STRATEGY}"

mkdir -p "$FINAL_DIR"



RAW="$FINAL_DIR/all_stats_raw.csv"



FIRST=1



for FILE in \
"$WORK_DIR"/cluster_*/chunk_*/analysis_${STRATEGY}/stats.csv
do


    [[ -f "$FILE" ]] || continue


    if [[ $FIRST -eq 1 ]]
    then

        cat "$FILE" > "$RAW"

        FIRST=0

    else

        tail -n +2 "$FILE" >> "$RAW"

    fi


done



echo ""
echo "Merged:"
echo "$RAW"



# ============================================================
# GLOBAL FDR
# ============================================================


python3 << EOF


import pandas as pd
from statsmodels.stats.multitest import multipletests


df=pd.read_csv("$RAW")


print("Rows:",len(df))


reject,padj,_,_=multipletests(
    df["p_value"],
    method="fdr_bh"
)


df["global_p_adj"]=padj

df["global_significant"]=reject



df=df.sort_values(
    ["global_p_adj","effect_size"],
    ascending=[True,False]
)



OUT="$FINAL_DIR/all_stats_global_fdr.csv"


df.to_csv(
    OUT,
    index=False
)



print(df.head(20))

print()
print("Saved:")
print(OUT)


EOF



echo ""
echo "PIPELINE COMPLETE"