#!/bin/bash
#SBATCH --job-name=fl_gtdb_cov
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=12:00:00
#SBATCH --account=a_obrien
#SBATCH --partition=general
#SBATCH --output=/QRISdata/Q8083/basespace_runs/project_10179169/logs/gtdbtk_coverm_%j.out
#SBATCH --error=/QRISdata/Q8083/basespace_runs/project_10179169/logs/gtdbtk_coverm_%j.err

set -euo pipefail
ROOT=/QRISdata/Q8083/basespace_runs/project_10179169

# === Stage 0: 把 156 个 passing MAGs 集中到 mags_passing/ ===
PASS_DIR=${ROOT}/mags_passing
mkdir -p $PASS_DIR

if [ $(ls $PASS_DIR/*.fa 2>/dev/null | wc -l) -lt 100 ]; then
  echo "[$(date)] Copying passing MAGs..."
  while read m; do
    [ -z "$m" ] && continue
    src=${ROOT}/all_mags/${m}.fa
    [ -f "$src" ] && cp "$src" "${PASS_DIR}/${m}.fa"
  done < ${ROOT}/checkm2_output/passing_mags.txt
fi
NPASS=$(ls $PASS_DIR/*.fa 2>/dev/null | wc -l)
echo "[$(date)] Passing MAGs in $PASS_DIR: $NPASS"

# === Stage 1: GTDB-Tk classify_wf ===
GTDB_OUT=${ROOT}/gtdbtk_output
mkdir -p $GTDB_OUT

module purge
module load gtdb-tk/2.4.0-foss-2023a
export GTDBTK_DATA_PATH=/scratch/opendata/genomics/GTDB/release220

echo "[$(date)] GTDB DB at: $GTDBTK_DATA_PATH"
ls $GTDBTK_DATA_PATH | head
[ ! -d "$GTDBTK_DATA_PATH/markers" ] && echo "ERROR: GTDB DB markers/ missing!" && exit 1

gtdbtk --version

mkdir -p /scratch/user/uqnzhai/gtdb_tmp_${SLURM_JOB_ID}
echo "[$(date)] Running GTDB-Tk classify_wf..."
gtdbtk classify_wf \
  --genome_dir ${PASS_DIR} --extension fa \
  --out_dir ${GTDB_OUT} \
  --cpus 32 \
  --skip_ani_screen \
  --tmpdir /scratch/user/uqnzhai/gtdb_tmp_${SLURM_JOB_ID} \
  --force

module unload gtdb-tk

# === Stage 2: CoverM(用 all_reads/ 里 raw reads + minimap2)===
COVERM_OUT=${ROOT}/coverm_output
mkdir -p $COVERM_OUT

source /sw/auto/rocky9a/epyc3/software/Anaconda3/2023.09-0/etc/profile.d/conda.sh
conda activate /scratch/user/uqnzhai/conda_envs/coverm

READS_DIR=${ROOT}/all_reads

for s in 35_S3_L001 35w_S7_L001 38_S1_L001 38w_S5_L001 310_S4_L001 310w_S6_L001 314_S2_L001 314w_S8_L001; do
  r1=${READS_DIR}/${s}_R1_001.fastq.gz
  r2=${READS_DIR}/${s}_R2_001.fastq.gz
  [ ! -f "$r1" ] || [ ! -f "$r2" ] && echo "WARN: reads missing for $s" && continue
  
  echo "[$(date)] CoverM TPM for ${s}..."
  coverm genome \
    -1 "$r1" -2 "$r2" \
    --genome-fasta-directory ${PASS_DIR} --genome-fasta-extension fa \
    --methods tpm \
    --min-read-percent-identity 0.95 \
    --min-read-aligned-percent 0.75 \
    -t 32 \
    -o ${COVERM_OUT}/${s}_mag_tpm.tsv
done

conda deactivate

# === Cleanup ===
rm -rf /scratch/user/uqnzhai/gtdb_tmp_${SLURM_JOB_ID}

echo "[$(date)] Stage 4b complete."
echo "GTDB-Tk output: ${GTDB_OUT}/gtdbtk.bac120.summary.tsv"
echo "CoverM output: ${COVERM_OUT}/*_mag_tpm.tsv"
