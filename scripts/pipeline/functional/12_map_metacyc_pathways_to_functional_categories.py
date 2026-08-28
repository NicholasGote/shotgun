import pandas as pd
from pathlib import Path

# -----------------------------
# Input files
# -----------------------------
pathway_file = Path(
    "/path/to/metagenomics_pipelines/HUMANN3/summary/all_samples_pathabundance_cpm.tsv"
)

repository_root = Path(__file__).resolve().parents[3]
mapping_file = repository_root / "references" / "metacyc_pathways_info_prokaryotes_top_level.tsv"

# Output file (same folder as input CPM file)
output_file = pathway_file.parent / "all_samples_pathabundance_cpm_top_level.tsv"

# -----------------------------
# Load HUMAnN3 pathway CPM table
# -----------------------------
df_path = pd.read_csv(pathway_file, sep="\t", index_col=0)

# Extract MetaCyc pathway ID
# "PWY66-399: gluconeogenesis III" -> "PWY66-399"
df_path["pathway_id"] = df_path.index.str.split(":", n=1).str[0]

# -----------------------------
# Load mapping file
# -----------------------------
df_map = pd.read_csv(mapping_file, sep="\t")

# Expect columns like:
# pathway_id | top_level_function
df_map.columns = ["pathway_id", "top_level_function"]

# -----------------------------
# Merge and aggregate CPM
# -----------------------------
df_merged = df_map.merge(
    df_path,
    on="pathway_id",
    how="inner"   # drop unmapped pathways
)

sample_cols = df_path.columns.drop("pathway_id")

df_top_level = (
    df_merged
    .groupby("top_level_function")[sample_cols]
    .sum()
)

# -----------------------------
# Save output
# -----------------------------
df_top_level.to_csv(output_file, sep="\t")

# -----------------------------
# Report
# -----------------------------
print("MetaCyc pathway aggregation complete")
print(f"Input pathways: {df_path.shape[0]}")
print(f"Mapped pathways: {df_merged['pathway_id'].nunique()}")
print(f"Top-level functions: {df_top_level.shape[0]}")
print(f"Output saved to: {output_file}")
