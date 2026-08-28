#!/bin/bash
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/path/to/metagenomics_pipelines}"

python3 scripts/pipeline/mag_reconstruction/09_prepare_ltri136_mag_catalogue.py \
  --bins-hq "${PROJECT_ROOT}/Bins_HQ" \
  --bin-summary "${PROJECT_ROOT}/data/interim/bin_sum_tax.csv" \
  --arg-summary "${PROJECT_ROOT}/data/interim/bin_ARG_species_summary.filtered.csv" \
  --excluded-libraries "${PROJECT_ROOT}/config/excluded_non_ltri_libraries.txt" \
  --output-root "${PROJECT_ROOT}/results_LRTI136/mag"
