#!/bin/bash
#SBATCH --job-name=assembly_array
#SBATCH --output=logs/assembly_%A_%a.out
#SBATCH --error=logs/assembly_%A_%a.err
#SBATCH --array=1-147%30
#SBATCH --time=3-00:00:00
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G

source activate wrap

# ====== CONFIGURATION ======
QC_PATH="/scratch/user/uqyzhu19/metagenomics_pipelines/QC"
OUTPUT_PATH="/scratch/user/uqyzhu19/metagenomics_pipelines/Assembly"

module load metawrap/1.3

# ====== MAIN ======

# 获取样本列表
samples=($(ls -d ${QC_PATH}/*/ | xargs -n 1 basename))

# 根据 SLURM_ARRAY_TASK_ID 确定处理的样本
sample=${samples[$((SLURM_ARRAY_TASK_ID-1))]}

output_dir="${OUTPUT_PATH}/${sample}"

# 如果输出文件夹已经存在，跳过
if [ -d "${output_dir}" ]; then
    echo "Sample ${sample} already processed. Skipping..."
    exit 0
fi

echo "Starting assembly for sample: ${sample}"
echo "SLURM_ARRAY_TASK_ID = ${SLURM_ARRAY_TASK_ID}"

# 输入文件
ns1="${QC_PATH}/${sample}/${sample}_1.fastq"
ns2="${QC_PATH}/${sample}/${sample}_2.fastq"

# 创建输出文件夹
mkdir -p "${output_dir}"

# 运行 MetaWRAP assembly
cmd="metawrap assembly -1 ${ns1} -2 ${ns2} -o ${output_dir} -t 64 -m 128 --metaspades"
echo "Running command: ${cmd}"
eval ${cmd}

echo "Assembly finished for sample: ${sample}"
