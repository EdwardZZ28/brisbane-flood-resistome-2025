#!/bin/bash
#SBATCH --job-name=fl_checkm2
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --account=a_obrien
#SBATCH --partition=general
#SBATCH --output=/QRISdata/Q8083/basespace_runs/project_10179169/logs/checkm2_%j.out
#SBATCH --error=/QRISdata/Q8083/basespace_runs/project_10179169/logs/checkm2_%j.err

set -euo pipefail

ROOT=/QRISdata/Q8083/basespace_runs/project_10179169

# === Step 1: 集中所有 bins(加样本前缀防冲突)===
MAG_DIR=${ROOT}/all_mags
mkdir -p "$MAG_DIR"

echo "[$(date)] Collecting bins..."
for s in $(ls ${ROOT}/metabat2_output/); do
  for b in ${ROOT}/metabat2_output/${s}/${s}_bin.*.fa; do
    [ -f "$b" ] || continue
    target="${MAG_DIR}/${s}_$(basename $b)"
    [ ! -f "$target" ] && cp "$b" "$target"
  done
done
TOTAL_MAGS=$(ls ${MAG_DIR}/*.fa 2>/dev/null | wc -l)
echo "[$(date)] Total raw MAGs collected: ${TOTAL_MAGS}"

# === Step 2: 转到 /scratch 加速 IO ===
LOCAL_MAGS=/scratch/user/uqnzhai/magqc_${SLURM_JOB_ID}/mags
mkdir -p $LOCAL_MAGS
echo "[$(date)] Staging MAGs to /scratch..."
cp ${MAG_DIR}/*.fa $LOCAL_MAGS/

# === Step 3: 跑 CheckM2 ===
source /sw/auto/rocky9a/epyc3/software/Anaconda3/2023.09-0/etc/profile.d/conda.sh
conda activate /QRISdata/Q9526/envs/checkm2

CHECKM2_OUT=${ROOT}/checkm2_output
mkdir -p $CHECKM2_OUT

echo "[$(date)] Running CheckM2 on ${TOTAL_MAGS} MAGs..."
checkm2 predict --threads 32 \
  --input $LOCAL_MAGS \
  --extension fa \
  --output-directory ${CHECKM2_OUT} \
  --database_path /QRISdata/Q9526/databases/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd \
  --force

conda deactivate

# === Step 4: 输出 medium-quality+ 名单 ===
awk -F'\t' 'NR>1 && $2>=50 && $3<10 {print $1}' \
  ${CHECKM2_OUT}/quality_report.tsv > ${CHECKM2_OUT}/passing_mags.txt
PASS=$(wc -l < ${CHECKM2_OUT}/passing_mags.txt)
echo "[$(date)] Medium-quality+ MAGs (completeness≥50, contamination<10): ${PASS} / ${TOTAL_MAGS}"

# 也输出 high-quality 数量统计
HQ=$(awk -F'\t' 'NR>1 && $2>=90 && $3<5' ${CHECKM2_OUT}/quality_report.tsv | wc -l)
echo "[$(date)] High-quality MAGs (completeness≥90, contamination<5): ${HQ}"

# 清理 scratch
rm -rf /scratch/user/uqnzhai/magqc_${SLURM_JOB_ID}

echo "[$(date)] CheckM2 done. Next: GTDB-Tk + CoverM on passing MAGs."
