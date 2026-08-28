#! /bin/bash
#SBATCH --job-name=humann
#SBATCH --output=/path/to/metagenomics_pipelines/logs/humann/humann_%A_%a.out
#SBATCH --time=3-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=64G
#SBATCH --partition=work
#SBATCH --array=0-146%64

source activate biobakery4

INDIR="/path/to/metagenomics_pipelines/QC"
OUTDIR="/path/to/metagenomics_pipelines/HUMANN3"
SAMPLE_LIST="/path/to/metagenomics_pipelines/scr/samples_R1.list"

mkdir $OUTDIR

THREADS=64

# Get R1 file for this array task
R1=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ${SAMPLE_LIST})
echo $R1
# Safety check
if [ -z "$R1" ]; then
    echo "No R1 file found for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

SAMPLE=$(basename ${R1} | sed 's/_1.fastq//')
R2=$(dirname ${R1})/${SAMPLE}_2.fastq

if [ ! -f "$R2" ]; then
    echo "R2 not found for ${SAMPLE}, exiting"
    exit 1
fi

echo ">>> Processing sample: ${SAMPLE}"

# Per-sample output directory
SAMPLE_OUTDIR=${OUTDIR}/${SAMPLE}
mkdir -p ${SAMPLE_OUTDIR}

# Merge FASTQs (HUMAnN requires single input)
MERGED_FASTQ=${SAMPLE_OUTDIR}/${SAMPLE}_merged.fastq
cat ${R1} ${R2} > ${MERGED_FASTQ}

# Run HUMAnN
humann \
    --input ${MERGED_FASTQ} \
    --output ${SAMPLE_OUTDIR} \
    --threads ${THREADS} \
    --output-basename ${SAMPLE} \
    --metaphlan-options "--index mpa_vOct22_CHOCOPhlAnSGB_202403 -t rel_ab_w_read_stats"

echo ">>> Finished ${SAMPLE}"
