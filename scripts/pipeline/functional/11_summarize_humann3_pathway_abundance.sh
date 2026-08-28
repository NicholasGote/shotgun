#!/bin/bash
# HUMAnN3: Summarize pathway abundance across all samples (no species info)

# Paths
HUMANN_DIR="/path/to/metagenomics_pipelines/HUMANN3"
ALL_PATHS_DIR="${HUMANN_DIR}/all_pathabundance"
SUMMARY_DIR="${HUMANN_DIR}/summary"

# 1. Create directories
mkdir -p ${ALL_PATHS_DIR}
mkdir -p ${SUMMARY_DIR}

# 2. Copy all *_pathabundance.tsv files from each sample folder
echo "Copying pathabundance files..."
for SAMPLE_DIR in ${HUMANN_DIR}/*/; do
    cp ${SAMPLE_DIR}/*_pathabundance.tsv ${ALL_PATHS_DIR}/
done

# 3. Join all pathabundance tables
echo "Joining tables..."
humann_join_tables \
    --input ${ALL_PATHS_DIR} \
    --output ${SUMMARY_DIR}/all_samples_pathabundance.tsv

# 4. Split stratified/unstratified (remove species info)
echo "Removing species stratification..."
humann_split_stratified_table \
    --input ${SUMMARY_DIR}/all_samples_pathabundance.tsv \
    --output ${SUMMARY_DIR}/split_pathways

# 5. Normalize unstratified table to CPM
echo "Normalizing table..."
humann_renorm_table \
    --input ${SUMMARY_DIR}/split_pathways/all_samples_pathabundance_unstratified.tsv \
    --units cpm \
    --output ${SUMMARY_DIR}/all_samples_pathabundance_cpm.tsv

echo "✅ Summary complete!"
echo "Output file: ${SUMMARY_DIR}/all_samples_pathabundance_cpm.tsv"
