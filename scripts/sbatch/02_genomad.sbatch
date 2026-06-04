#!/bin/bash
#SBATCH --job-name=fl_genomad
#SBATCH --array=0-7%8
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --account=a_obrien
#SBATCH --partition=general
#SBATCH --output=/QRISdata/Q8083/basespace_runs/project_10179169/logs/genomad_%A_%a.out
#SBATCH --error=/QRISdata/Q8083/basespace_runs/project_10179169/logs/genomad_%A_%a.err

set -euo pipefail
source /sw/auto/rocky9a/epyc3/software/Anaconda3/2023.09-0/etc/profile.d/conda.sh
conda activate /QRISdata/Q6837/envs/genomad

ROOT=/QRISdata/Q8083/basespace_runs/project_10179169
TSV=${ROOT}/flood_samples.tsv
LINE=$((SLURM_ARRAY_TASK_ID + 2))
SAMPLE=$(sed -n "${LINE}p" "$TSV" | cut -f1)
CONTIGS=$(sed -n "${LINE}p" "$TSV" | cut -f2)
FINAL_OUT=${ROOT}/genomad_output/${SAMPLE}
DB=/QRISdata/Q9526/databases/genomad_db

LOCAL=/scratch/user/uqnzhai/genomad_run_${SAMPLE}_${SLURM_JOB_ID}
mkdir -p $LOCAL $FINAL_OUT

echo "[$(date)] Staging input to /scratch..."
cp "$CONTIGS" $LOCAL/input.fasta

echo "[$(date)] Running geNomad end-to-end..."
genomad end-to-end --cleanup --threads 16 \
  $LOCAL/input.fasta \
  $LOCAL/out \
  $DB

echo "[$(date)] Copying results to /QRISdata..."
cp -r $LOCAL/out/* $FINAL_OUT/

rm -rf $LOCAL
echo "[$(date)] Done: $SAMPLE"
