#!/bin/bash
set -euo pipefail

INPUT_DIR="${1:-data/interim}"
OUTDIR="${2:-results/figures}"
MAASLIN_RESULTS="${3:-}"
COLOR_MAP_FILE="${4:-}"

mkdir -p "${OUTDIR}"

EXTRA_ARGS=()
if [[ -n "${COLOR_MAP_FILE}" ]]; then
  EXTRA_ARGS+=(--color-map-file "${COLOR_MAP_FILE}")
fi

if [[ -n "${MAASLIN_RESULTS}" ]]; then
  Rscript scripts/figures/32_generate_final_manuscript_figures.R \
    --input-dir "${INPUT_DIR}" \
    --outdir "${OUTDIR}" \
    --maaslin-results "${MAASLIN_RESULTS}" "${EXTRA_ARGS[@]}"
else
  Rscript scripts/figures/32_generate_final_manuscript_figures.R \
    --input-dir "${INPUT_DIR}" \
    --outdir "${OUTDIR}" "${EXTRA_ARGS[@]}"
fi
