#!/bin/bash
#SBATCH --job-name=fl_metabat
#SBATCH --array=0-7%8
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --account=a_obrien
#SBATCH --partition=general
#SBATCH --output=/QRISdata/Q8083/basespace_runs/project_10179169/logs/metabat_%A_%a.out
#SBATCH --error=/QRISdata/Q8083/basespace_runs/project_10179169/logs/metabat_%A_%a.err

set -euo pipefail
source /sw/auto/rocky9a/epyc3/software/Anaconda3/2023.09-0/etc/profile.d/conda.sh
conda activate /QRISdata/Q8083/envs/tools

ROOT=/QRISdata/Q8083/basespace_runs/project_10179169
TSV=${ROOT}/flood_samples.tsv
LINE=$((SLURM_ARRAY_TASK_ID + 2))
SAMPLE=$(sed -n "${LINE}p" "$TSV" | cut -f1)
CONTIGS=$(sed -n "${LINE}p" "$TSV" | cut -f2)
BAM=$(sed -n "${LINE}p" "$TSV" | cut -f3)
OUTDIR=${ROOT}/metabat2_output/${SAMPLE}

mkdir -p "$OUTDIR"

jgi_summarize_bam_contig_depths \
  --outputDepth ${OUTDIR}/${SAMPLE}_depth.txt "$BAM"

metabat2 \
  -i "$CONTIGS" \
  -a ${OUTDIR}/${SAMPLE}_depth.txt \
  -o ${OUTDIR}/${SAMPLE}_bin \
  -m 1500 -t 16 --seed 42

echo "Bins for $SAMPLE: $(ls ${OUTDIR}/${SAMPLE}_bin.*.fa 2>/dev/null | wc -l)"
echo "Done: $SAMPLE @ $(date)"
