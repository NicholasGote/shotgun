import pandas as pd
import glob
import os

# -----------------------------
# Paths
# -----------------------------
arg_dir = "/path/to/metagenomics_pipelines/HQ_gene_annotation/ARG_annotation/"
bin_tax_file = "/path/to/metagenomics_pipelines/output_tables/bin_sum_tax.csv"

output_file = os.path.join(
    arg_dir,
    "bin_ARG_species_summary.filtered.csv"
)

# -----------------------------
# Load bin → species table
# -----------------------------
df_tax = pd.read_csv(bin_tax_file)

# Column positions (1-based → 0-based)
BIN_COL = 0     # 1st column
SPECIES_COL = 7 # 8th column

df_tax = df_tax.iloc[:, [BIN_COL, SPECIES_COL]]
df_tax.columns = ["Bin", "Species"]
df_tax["Bin"] = df_tax["Bin"].astype(str)

# -----------------------------
# Parse ARG annotation files
# -----------------------------
records = []

arg_files = glob.glob(os.path.join(arg_dir, "*.mapping.ARG"))

for f in arg_files:
    bin_name = os.path.basename(f).replace(".mapping.ARG", "")

    try:
        df_arg = pd.read_csv(f, sep="\t", header=None)
    except Exception as e:
        print(f"Skipping {f}: {e}")
        continue

    for _, row in df_arg.iterrows():
        records.append({
            "Bin": bin_name,
            "ARG": row[0],       # 1st column
            "ARG_type": row[4]   # 5th column
        })

df_arg_long = pd.DataFrame(records)

# -----------------------------
# Filter out predicted ARG classes
# -----------------------------
df_arg_long = df_arg_long[
    df_arg_long["ARG_type"] != "predicted_ARG-class"
]

# -----------------------------
# Merge ARGs with species
# -----------------------------
df_final = df_arg_long.merge(
    df_tax,
    on="Bin",
    how="left"
)

# Reorder columns
df_final = df_final[["Bin", "Species", "ARG", "ARG_type"]]


# -----------------------------
# Analysis: ARGs in at least 3 samples
# -----------------------------

# 1. Extract Sample ID from Bin name
# (Assuming Bin name is 'SampleID_binX'. Adjust the split if your naming is different)
df_final["Sample"] = df_final["Bin"].str.split('_').str[0]

# 2. Count unique samples per ARG
# We group by the ARG name and count how many unique Samples it appears in
arg_sample_counts = df_final.groupby("ARG")["Sample"].nunique()

# 3. Filter for ARGs present in >= 3 samples
args_in_at_least_3 = arg_sample_counts[arg_sample_counts >= 3]

# 4. Print the results
print("-" * 30)
print(f"Number of unique ARGs found in >= 3 samples: {len(args_in_at_least_3)}")
print("Top 10 ARGs by sample frequency:")
print(args_in_at_least_3.sort_values(ascending=False).head(10))
print("-" * 30)

# Optional: If you want to save a list of only these frequent ARGs
# frequent_args_df = df_final[df_final["ARG"].isin(args_in_at_least_3.index)]
# frequent_args_df.to_csv(output_file.replace(".csv", ".frequent_3_samples.csv"), index=False)

# -----------------------------
# Save output (CSV)
# -----------------------------
df_final.to_csv(output_file, index=False)

print("Filtered summary table written to:")
print(output_file)
print(f"Total ARG records (after filtering): {df_final.shape[0]}")
