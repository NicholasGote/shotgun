#!/bin/bash
#SBATCH --job-name=mqc        # Job name
#SBATCH --output=/path/to/metagenomics_pipelines/logs/qc.out   # Standard output (%j expands to jobId)
#SBATCH --time=3-00:00:00         # Time limit (HH:MM:SS)
#SBATCH --nodes=1               # Number of nodes
#SBATCH --ntasks=1              # Total number of tasks
#SBATCH --cpus-per-task=64       # Number of CPU cores per task
#SBATCH --mem=128G               # Total memory
#SBATCH --partition=work    # Partition/queue name

source activate py2
# Input directories
BASE_DIR="/path/to/metagenomics/fastq"
FQ_PATH=$BASE_DIR

# QC output directory (separate base dir)
QC_PATH="/path/to/metagenomics_pipelines/QC"

# Create QC directory if it doesn't exist
mkdir -p $QC_PATH

for fq in "$FQ_PATH"/*_1.fastq*; do
    echo "Full file: $fq"

    # Remove path
    fname=$(basename "$fq")

    # Remove _1.fastq or _1.fastq.gz suffix to get sample name
    sample=${fname%%_1.fastq*}

    echo "Sample: $sample"

    # Paired files
    s1="$FQ_PATH/${sample}_1.fastq.gz"
    s2="$FQ_PATH/${sample}_2.fastq.gz"

    # Define output directory
    output="$QC_PATH/$sample"

    # Skip if already processed
    if [ -f "$output/final_pure_reads_1.fastq" ]; then
        echo "Skipping $sample (already processed)"
        continue
    fi

    echo "Processing $sample"
    metawrap read_qc \
        -1 "$s1" -2 "$s2" \
        -o "$output" \
        -t 64
done
