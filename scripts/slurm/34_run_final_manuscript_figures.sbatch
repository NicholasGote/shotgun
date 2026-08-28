#!/bin/bash
#SBATCH --job-name=wmgs_final_pipeline_figures
#SBATCH --output=logs/wmgs_final_pipeline_figures_%j.out
#SBATCH --error=logs/wmgs_final_pipeline_figures_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G

set -euo pipefail

# Run from the repository root on the HPC.
# Optional: activate the R environment that has data.table/ggplot2/dplyr/tidyr installed.
# source "$(conda info --base)/etc/profile.d/conda.sh"
# conda activate wmgs-r

INPUT_DIR="${INPUT_DIR:-data/interim}"
OUTDIR="${OUTDIR:-results_LRTI136/figures}"
MAASLIN_RESULTS="${MAASLIN_RESULTS:-results_LRTI136/species/maaslin2_age_hospitalization/hospitalization_adjusted_for_age/all_results.tsv}"

mkdir -p logs "${OUTDIR}"

bash scripts/figures/33_run_final_manuscript_figures.sh \
  "${INPUT_DIR}" \
  "${OUTDIR}" \
  "${MAASLIN_RESULTS}"
