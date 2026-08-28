#!/bin/bash
#SBATCH --job-name=wmgs_read_filter_stats
#SBATCH --output=logs/wmgs_read_filter_stats_%j.out
#SBATCH --error=logs/wmgs_read_filter_stats_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G

set -euo pipefail

# Edit these paths before running on the HPC.
RAW_DIR="/path/to/metagenomics/fastq"
CLEAN_DIR="/path/to/metagenomics_pipelines/QC"
OUTDIR="/path/to/metagenomics_pipelines/final pipeline_outputs/read_filtering_stats"

mkdir -p logs "${OUTDIR}"

python3 scripts/slurm/31_count_raw_and_clean_fastq_reads.py \
  --raw-dir "${RAW_DIR}" \
  --clean-dir "${CLEAN_DIR}" \
  --raw-r1-pattern "*/*_1.fastq*" \
  --clean-r1-pattern "*/*_1.fastq*" \
  --outdir "${OUTDIR}"
