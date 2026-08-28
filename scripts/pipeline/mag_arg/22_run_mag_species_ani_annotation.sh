#!/bin/bash
#SBATCH --job-name=mag_ani_species
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=3-00:00:00
#SBATCH --output=mag_ani_species_%j.out

set -euo pipefail
MAGS_AND_WORK_DIR="/path/to/metagenomics_pipelines/new_speices_MAGs"
SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"

CONDA_ENV="${CONDA_ENV:-mag-ani-annotation}"
# Make conda activation available in a non-interactive Slurm shell.
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"
python "${SCRIPT_DIR}/23_annotate_putative_novel_mag_species.py" \
  --mags-dir "${MAGS_AND_WORK_DIR}" \
  --work-dir "${MAGS_AND_WORK_DIR}" \
  --threads "${SLURM_CPUS_PER_TASK}" \
  --genera Prevotella \
  --step ani   \
  --force
