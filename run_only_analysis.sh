#!/usr/bin/env bash

BASELINE="/home/ada_h/atac-seq/huberloss_cv10/atac_seq_huberlosscv10_averaged_filtered_predictions.txt"

# Process chunks 0-9 with format chunk_00X
for i in $(seq -w 0 9); do
    python 03_analyse_predictions.py \
        --baseline "$BASELINE" \
        --pred_dir "/home/ada_h/atac-seq/huberloss_cv10/pipeline_results/pipeline_run_allvertebrates/chunk_00${i}/predictions_snp" \
        --output_dir "/home/ada_h/atac-seq/huberloss_cv10/pipeline_results/pipeline_run_allvertebrates/chunk_00${i}/analysis_snp" \
        --fimo "/home/ada_h/atac-seq/huberloss_cv10/fimo_chunks/chunk_00${i}/fimo.tsv"
done

# Process chunks 10-17 with format chunk_0XY
for i in $(seq 10 17); do
    python 03_analyse_predictions.py \
        --baseline "$BASELINE" \
        --pred_dir "/home/ada_h/atac-seq/huberloss_cv10/pipeline_results/pipeline_run_allvertebrates/chunk_0${i}/predictions_snp" \
        --output_dir "/home/ada_h/atac-seq/huberloss_cv10/pipeline_results/pipeline_run_allvertebrates/chunk_0${i}/analysis_snp" \
        --fimo "/home/ada_h/atac-seq/huberloss_cv10/fimo_chunks/chunk_0${i}/fimo.tsv"
done