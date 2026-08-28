#!/bin/bash
#SBATCH --job-name=kraken2_build_bins
#SBATCH --output=/path/to/metagenomics_pipelines/logs/k2_build.log
#SBATCH --cpus-per-task=64
#SBATCH --mem=512G
#SBATCH --time=3-00:00:00
#SBATCH --partition=gpu  # adjust based on your HPC


source ~/miniconda3/etc/profile.d/conda.sh

# Load modules or activate conda
conda activate metawrap-env  # or: source activate kraken2_env

# Path settings
DB_PATH=/path/to/metagenomics/db/k2

# Build the database
echo "Building Kraken2 database..."
kraken2-build --build --db "$DB_PATH" --threads $SLURM_CPUS_PER_TASK

echo "Kraken2 database build completed!"
