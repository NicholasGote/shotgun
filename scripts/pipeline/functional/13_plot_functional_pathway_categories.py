import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from pathlib import Path
import numpy as np

# -----------------------------
# Input files
# -----------------------------
top_level_file = "/path/to/metagenomics_pipelines/HUMANN3/summary/all_samples_pathabundance_cpm_top_level.tsv"
detailed_file = "/path/to/metagenomics_pipelines/HUMANN3/summary/all_samples_pathabundance_cpm.tsv"
meta_file = "/path/to/metagenomics_pipelines/inputs_adv_ana/JCVI_Metadata_CapeTown_shipment2_FTD_results.csv"

outdir = Path(top_level_file).parent

# -----------------------------
# Load data
# -----------------------------
df_top = pd.read_csv(top_level_file, sep="\t", index_col=0)
df_det = pd.read_csv(detailed_file, sep="\t", index_col=0)
df_meta = pd.read_csv(meta_file, index_col=0)
df_det = df_det.drop(columns=['125517_2_Abundance'])

# -----------------------------
# Clean sample names
# -----------------------------
def clean_samples(df):
    df = df.copy()
    df.columns = df.columns.str.split("_").str[0].astype(str)
    return df

df_top = clean_samples(df_top)
df_det = clean_samples(df_det)
df_meta.index = df_meta.index.astype(str)

# -----------------------------
# Keep common samples
# -----------------------------
common_samples = (
    set(df_top.columns)
    & set(df_det.columns)
    & set(df_meta.index)
)

df_top = df_top[list(common_samples)]
df_det = df_det[list(common_samples)]
df_meta = df_meta.loc[list(common_samples)]

# -----------------------------
# Remove UNMAPPED / UNINTEGRATED
# -----------------------------
df_det = df_det.loc[
    ~df_det.index.isin(["UNMAPPED", "UNINTEGRATED"])
]

# -----------------------------
# Log transform CPM (log10(CPM + 1))
# -----------------------------
df_top = np.log10(df_top + 1)
df_det = np.log10(df_det + 1)

# -----------------------------
# Age binning (3-letter labels)
# -----------------------------
df_meta["AgeGroup"] = pd.cut(
    df_meta["age_at_spec_coll_days"],
    bins=[0, 180, 365, 1e9],
    labels=["0-6M", "7-12M", ">12M"],
    right=False
)

# Hospitalization short labels
df_meta["HospGroup"] = df_meta["hosp"].map({
    "Hospitalised": "HOS",
    "Ambulatory": "NOH",
}).fillna(df_meta["hosp"].astype(str).str[:3])

# -----------------------------
# 1️⃣ Boxplot – top-level pathways (rows = samples)
# -----------------------------
df_top_long = (
    df_top
    .T                       # samples as rows
    .reset_index()
    .melt(id_vars="index", var_name="Pathway", value_name="logCPM")
    .rename(columns={"index": "Sample"})
)

plt.figure(figsize=(14, 8))
sns.boxplot(
    data=df_top_long,
    y="Pathway",  # pathways on y-axis
    x="logCPM"
)
plt.yticks(rotation=0)     # pathways are rows, so no need to rotate
plt.xlabel("log10(CPM + 1)")
plt.ylabel("Pathway")
plt.tight_layout()

plt.savefig(outdir / "top_level_pathways_boxplot.png", dpi=300)
plt.savefig(outdir / "top_level_pathways_boxplot.svg")
plt.close()

# -----------------------------
# Select top 30 detailed pathways
# -----------------------------
top30 = (
    df_det.mean(axis=1)
    .sort_values(ascending=False)
    .head(30)
    .index
)

df_det_top30 = df_det.loc[top30]

# -----------------------------
# 2️⃣ Clustermap – Age groups (wide)
# -----------------------------
df_age_mean = (
    df_det_top30
    .T
    .join(df_meta["AgeGroup"])
    .groupby("AgeGroup")
    .mean()
    .T
)

sns.clustermap(
    df_age_mean,
    cmap="viridis",
    figsize=(12, 10)
)

plt.savefig(outdir / "detailed_pathways_age_clustermap.png", dpi=300)
plt.savefig(outdir / "detailed_pathways_age_clustermap.svg")
plt.close()

# -----------------------------
# 3️⃣ Clustermap – Hospitalization (wide)
# -----------------------------
df_hosp_mean = (
    df_det_top30
    .T
    .join(df_meta["HospGroup"])
    .groupby("HospGroup")
    .mean()
    .T
)

sns.clustermap(
    df_hosp_mean,
    cmap="viridis",
    figsize=(12, 10)
)

plt.savefig(outdir / "detailed_pathways_hospitalization_clustermap.png", dpi=300)
plt.savefig(outdir / "detailed_pathways_hospitalization_clustermap.svg")
plt.close()

print("All plots generated successfully.")
