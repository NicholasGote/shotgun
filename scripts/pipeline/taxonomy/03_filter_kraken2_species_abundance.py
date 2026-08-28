import pandas as pd
import numpy as np

# Input and output
input_file = "/path/to/metagenomics_pipelines/kraken2_reads_0.5/table_reads_confidence_0.5.csv"
output_file = input_file.replace(".csv", "_relab_filtered.csv")
meta = pd.read_csv("/path/to/metagenomics_pipelines/inputs_adv_ana/JCVI_Metadata_CapeTown_shipment2_FTD_results.csv", index_col=0)
# -----------------------------
# Read counts table
# -----------------------------
df_counts = pd.read_csv(input_file, index_col=0)
print(f"Original shape: {df_counts.shape}")
df_counts.index = df_counts.index.astype(str)  # Ensure species names are strings
df_counts = df_counts.drop(columns=["125517_2"])
df_counts = df_counts.rename(columns={"125517_1": "125517"})
meta.index = meta.index.astype(str)  # Ensure sample IDs are strings
df_counts = df_counts.loc[:, df_counts.columns.isin(meta.index)]
diff_meta = meta.index.difference(df_counts.columns)
print(f"Samples in metadata but not in counts: {diff_meta}")
# -----------------------------
# Remove samples with total reads < 100
# -----------------------------
min_sample_reads = 100
sample_keep = df_counts.sum(axis=0) >= min_sample_reads
df_counts = df_counts.loc[:, sample_keep]

print(f"Samples removed (total reads < {min_sample_reads}): {np.sum(~sample_keep)}")
print(f"Remaining samples: {df_counts.shape[1]}")

# -----------------------------
# Optional: Remove species with total counts < 100 across all samples
# -----------------------------
min_species_reads = 100
species_keep = df_counts.sum(axis=1) >= min_species_reads
df_counts = df_counts.loc[species_keep, :]

print(f"Species removed (total counts < {min_species_reads}): {np.sum(~species_keep)}")
print(f"Remaining species: {df_counts.shape[0]}")

# -----------------------------
# Convert to relative abundance per sample
# -----------------------------
df_relab = df_counts.div(df_counts.sum(axis=0), axis=1)

# -----------------------------
# Save relative abundance table
# -----------------------------
df_relab.to_csv(output_file)

print(f"Output saved to: {output_file}")
