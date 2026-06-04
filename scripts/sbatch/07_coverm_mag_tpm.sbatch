#!/bin/bash
#SBATCH --job-name=fl_cov_arr
#SBATCH --array=0-5%6
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --account=a_obrien
#SBATCH --partition=general
#SBATCH --output=/QRISdata/Q8083/basespace_runs/project_10179169/logs/coverm_arr_%A_%a.out
#SBATCH --error=/QRISdata/Q8083/basespace_runs/project_10179169/logs/coverm_arr_%A_%a.err

set -euo pipefail
ROOT=/QRISdata/Q8083/basespace_runs/project_10179169
SAMPLES=(38_S1_L001 38w_S5_L001 310_S4_L001 310w_S6_L001 314_S2_L001 314w_S8_L001)
SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID]}

OUT=${ROOT}/coverm_output/${SAMPLE}_mag_tpm.tsv

# Skip 有效输出(防中断重跑)
if [ -s "$OUT" ] && [ $(wc -l < "$OUT") -gt 100 ]; then
  echo "[$(date)] SKIP $SAMPLE (valid output exists)"
  exit 0
fi

# 清掉 0-byte 残留
rm -f $OUT

# 全部 stage 到 /scratch
WORK=/scratch/user/uqnzhai/coverm_work_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p $WORK/mags

echo "[$(date)] Staging MAGs to /scratch..."
cp ${ROOT}/mags_passing/*.fa $WORK/mags/

echo "[$(date)] Staging reads for $SAMPLE..."
cp ${ROOT}/all_reads/${SAMPLE}_R1_001.fastq.gz $WORK/R1.fq.gz
cp ${ROOT}/all_reads/${SAMPLE}_R2_001.fastq.gz $WORK/R2.fq.gz

source /sw/auto/rocky9a/epyc3/software/Anaconda3/2023.09-0/etc/profile.d/conda.sh
conda activate /scratch/user/uqnzhai/conda_envs/coverm

echo "[$(date)] CoverM TPM for $SAMPLE..."
coverm genome \
  -1 $WORK/R1.fq.gz -2 $WORK/R2.fq.gz \
  --genome-fasta-directory $WORK/mags --genome-fasta-extension fa \
  --methods tpm \
  --min-read-percent-identity 0.95 \
  --min-read-aligned-percent 0.75 \
  -t 32 \
  -o $WORK/output.tsv

# 拷回 /QRISdata
cp $WORK/output.tsv $OUT
echo "[$(date)] $SAMPLE done: $(wc -l < $OUT) lines"

rm -rf $WORK
