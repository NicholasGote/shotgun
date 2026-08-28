#!/bin/bash
#SBATCH --job-name=mag_phylogeny
#SBATCH --output=logs/mag_phylogeny_%j.out
#SBATCH --error=logs/mag_phylogeny_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=3-00:00:00

set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/path/to/metagenomics_pipelines}"
MAGS_DIR="${MAGS_DIR:-${PROJECT_ROOT}/Bins_HQ}"
OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_ROOT}/results/mag_phylogeny}"
EXT="${EXT:-fa}"
THREADS="${SLURM_CPUS_PER_TASK:-32}"
mkdir -p logs "${OUTPUT_DIR}/gtotree_out" "${OUTPUT_DIR}/iqtree_out"

command -v GToTree >/dev/null || { echo "GToTree is not available in the active conda environment" >&2; exit 1; }
command -v iqtree >/dev/null || { echo "iqtree is not available in the active conda environment" >&2; exit 1; }

find "${MAGS_DIR}" -maxdepth 1 -type f -name "*.${EXT}" -print | sort > "${OUTPUT_DIR}/fasta_list.txt"
N_MAGS=$(wc -l < "${OUTPUT_DIR}/fasta_list.txt" | tr -d ' ')
if [[ "${N_MAGS}" -ne 103 ]]; then
  echo "Expected 103 HQ MAG FASTA files, found ${N_MAGS}; stopping before tree construction." >&2
  exit 1
fi

{
  echo -e "date\t$(date -u +%FT%TZ)"
  echo -e "n_mags\t${N_MAGS}"
  echo -e "marker_set\tGToTree Bacteria: 119 bacterial single-copy core genes"
  echo -e "alignment\tconcatenated amino-acid alignment"
  echo -e "tree\tIQ-TREE ModelFinder Plus with 1000 ultrafast bootstrap replicates"
  echo -e "branch_length\texpected amino-acid substitutions per site under selected model"
  echo -e "GToTree_version\t$(GToTree --version 2>&1 | head -1)"
  echo -e "IQ_TREE_version\t$(iqtree --version 2>&1 | head -1)"
} > "${OUTPUT_DIR}/run_manifest.tsv"

GToTree \
  -f "${OUTPUT_DIR}/fasta_list.txt" \
  -H Bacteria \
  -j "${THREADS}" \
  -o "${OUTPUT_DIR}/gtotree_out"

MSA_FILE="${OUTPUT_DIR}/gtotree_out/Aligned_SCGs.faa"
[[ -s "${MSA_FILE}" ]] || { echo "Missing or empty GToTree alignment: ${MSA_FILE}" >&2; exit 1; }

iqtree \
  -s "${MSA_FILE}" \
  -m MFP \
  -B 1000 \
  -T AUTO \
  --threads-max "${THREADS}" \
  -pre "${OUTPUT_DIR}/iqtree_out/mags_tree"

echo "Tree: ${OUTPUT_DIR}/iqtree_out/mags_tree.treefile"
