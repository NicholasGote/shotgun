#! /bin/bash
#SBATCH --job-name=DeepARG_ARG
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=3-00:00:00
#SBATCH --mem=100G
#SBATCH --output=deeparg_%j.out

# =====================
# Environment
# =====================
# Uncomment ONE of these depending on your setup

# Conda
# source ~/miniconda3/etc/profile.d/conda.sh
# conda activate deeparg

# OR module
# module load deeparg

# =====================
# Paths
# =====================
GENE_PATH="HQ_genes"
ANN_PATH="HQ_gene_annotation"
ARG_PATH="${ANN_PATH}/ARG_annotation"

DEEPARG_DB="/path/to/metagenomics/db/arg/database/v2"   # must contain features.dmnd
THREADS=64

mkdir -p ${ARG_PATH}

# =====================
# Run DeepARG
# =====================
for faa in ${GENE_PATH}/*.faa; do
    name=$(basename ${faa} .faa)
    out_prefix="${ARG_PATH}/${name}"

    echo "[$(date)] Running DeepARG on ${name}"

    deeparg predict \
	--type prot \
	--data "/path/to/metagenomics/db/arg" \
        --model SS \
        --input ${faa} \
        --output ${out_prefix}
done
