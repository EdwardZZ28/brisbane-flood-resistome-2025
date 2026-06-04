#!/bin/bash
# Filter metaSPAdes contigs to length >= 1000 bp
# metaSPAdes header format: >NODE_X_length_Y_cov_Z
# We extract Y from the header and keep contigs with Y >= 1000

#SBATCH --job-name=fl_filter1kb
#SBATCH --array=0-7%8
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --account=a_obrien
#SBATCH --partition=general
#SBATCH --output=/QRISdata/Q8083/basespace_runs/project_10179169/logs/filter_%A_%a.out
#SBATCH --error=/QRISdata/Q8083/basespace_runs/project_10179169/logs/filter_%A_%a.err

set -euo pipefail

ROOT=/QRISdata/Q8083/basespace_runs/project_10179169
SAMPLES=(35_S3_L001 35w_S7_L001 38_S1_L001 38w_S5_L001 \
         310_S4_L001 310w_S6_L001 314_S2_L001 314w_S8_L001)
SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID]}

IN=${ROOT}/spades_output/${SAMPLE}/contigs.fasta
OUT_DIR=${ROOT}/contigs_min1000
OUT=${OUT_DIR}/${SAMPLE}.min1000.fasta
mkdir -p $OUT_DIR

echo "[$(date)] Filtering $SAMPLE contigs to >=1000 bp..."
# Stage to /scratch to avoid GPFS IO hang
LOCAL=/scratch/user/uqnzhai/filter_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p $LOCAL
cp $IN $LOCAL/in.fasta

awk '
  /^>/ {
    # Parse length from header: >NODE_X_length_Y_cov_Z
    match($0, /length_([0-9]+)/, arr)
    keep = (arr[1] >= 1000)
    if (keep) print $0
    next
  }
  { if (keep) print $0 }
' $LOCAL/in.fasta > $LOCAL/out.fasta

cp $LOCAL/out.fasta $OUT
rm -rf $LOCAL

n=$(grep -c "^>" $OUT)
echo "[$(date)] $SAMPLE: $n contigs >=1 kb retained"
