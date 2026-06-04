#!/bin/bash
#SBATCH --job-name=fl_rgi
#SBATCH --array=0-7%8
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --account=a_obrien
#SBATCH --partition=general
#SBATCH --output=/QRISdata/Q8083/basespace_runs/project_10179169/logs/rgi_main_%A_%a.out
#SBATCH --error=/QRISdata/Q8083/basespace_runs/project_10179169/logs/rgi_main_%A_%a.err

set -euo pipefail
source /sw/auto/rocky9a/epyc3/software/Anaconda3/2023.09-0/etc/profile.d/conda.sh

# ch4_tools 提供 diamond/blast+/prodigal/hmmsearch
conda activate /home/uqnzhai/envs/ch4_tools
# rgi_venv stack 上来提供 rgi 命令
source /QRISdata/Q6837/envs/rgi_venv/bin/activate

ROOT=/QRISdata/Q8083/basespace_runs/project_10179169
TSV=${ROOT}/flood_samples.tsv
LINE=$((SLURM_ARRAY_TASK_ID + 2))
SAMPLE=$(sed -n "${LINE}p" "$TSV" | cut -f1)
CONTIGS=$(sed -n "${LINE}p" "$TSV" | cut -f2)
FINAL_OUT=${ROOT}/rgi_main_output/${SAMPLE}

LOCAL=/scratch/user/uqnzhai/rgi_run_${SAMPLE}_${SLURM_JOB_ID}
mkdir -p $LOCAL $FINAL_OUT

echo "Tools check:"
which rgi diamond makeblastdb prodigal blastn

echo "[$(date)] Staging localDB + input..."
cp -r /scratch/user/uqnzhai/rgi_workdir/localDB $LOCAL/
cp "$CONTIGS" $LOCAL/input.fasta

cd $LOCAL
echo "[$(date)] Running RGI main..."
rgi main \
  -i input.fasta \
  -o ${SAMPLE}_rgi \
  -t contig \
  -a DIAMOND \
  --clean \
  --local \
  -n 8

echo "[$(date)] Copying results to /QRISdata..."
cp ${SAMPLE}_rgi.txt ${SAMPLE}_rgi.json $FINAL_OUT/

rm -rf $LOCAL
echo "[$(date)] Done: $SAMPLE"
