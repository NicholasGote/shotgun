import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# -----------------------------
# File paths
# -----------------------------
relab_file = "/path/to/metagenomics_pipelines/HUMANN3/summary/all_samples_pathabundance_cpm.tsv"
metadata_file = "/path/to/metagenomics_pipelines/inputs_adv_ana/JCVI_Metadata_CapeTown_shipment2_FTD_results.csv"
output_file_png = relab_file.replace(".tsv", "_detailed_heatmap_top30.png")
output_file_svg = relab_file.replace(".tsv", "_detailed_heatmap_top30.svg")

# -----------------------------
# Parameters
# -----------------------------
top_n_pathways = 30  # top detailed pathways by mean CPM

# -----------------------------
# Load data
# -----------------------------
df_cpm = pd.read_csv(relab_file, sep='\t', index_col=0)

# Remove "UNMAPPED" and "UNINTEGRATED"
df_cpm = df_cpm.drop(["UNMAPPED","UNINTEGRATED"], errors='ignore')
df_cpm = df_cpm.drop(columns=['125517_2_Abundance'])

# Log10 transform: log10(CPM + 1)
df_log = np.log10(df_cpm + 1)

# Metadata
df_meta = pd.read_csv(metadata_file, index_col=0)
df_meta = df_meta.rename(columns={"hosp": "Hospitalization", "age_at_spec_coll_days": "Age"})
df_meta = df_meta[["Hospitalization", "Age"]]
df_meta.index = df_meta.index.astype(str)

# -----------------------------
# Match samples between table and metadata
# -----------------------------
df_log.columns = df_log.columns.str.split("_").str[0].astype(str)
common_samples = df_log.columns.intersection(df_meta.index)
df_log = df_log[common_samples]
df_meta = df_meta.loc[common_samples]

# -----------------------------
# Select top N detailed pathways
# -----------------------------
top_pathways = df_log.mean(axis=1).sort_values(ascending=False).head(top_n_pathways).index
df_top = df_log.loc[top_pathways]

# -----------------------------
# Create Age groups and colors
# -----------------------------
bins = [0, 180, 365, np.inf]
labels = ['0-6M','7-12M','>12M']
df_meta['Age_group'] = pd.cut(df_meta['Age'], bins=bins, labels=labels, right=False)
age_palette = {'0-6M':'lightblue','7-12M':'orange','>12M':'green'}
age_colors = df_meta['Age_group'].map(age_palette)

# Hospitalization colors
hosp_palette = {'Hospitalised':'red','Ambulatory':'blue', np.nan:'grey'}
hosp_colors = df_meta['Hospitalization'].map(hosp_palette)

# Combine column colors for seaborn
col_colors = pd.DataFrame({
    'Hospitalization': hosp_colors,
    'Age': age_colors
}, index=df_meta.index)
col_colors = col_colors[~col_colors.index.duplicated(keep='first')]

# -----------------------------
# Custom colormap: white for 0
# -----------------------------
viridis = plt.cm.viridis
colors = [(1,1,1)] + [viridis(i) for i in range(1, 256)]
cmap_white0 = LinearSegmentedColormap.from_list("viridis_white0", colors, N=256)

# -----------------------------
# Draw clustermap
# -----------------------------
sns.set(style="white")
cg = sns.clustermap(
    df_top,                    # rows=pathways, columns=samples
    col_cluster=True,
    row_cluster=True,
    cmap=cmap_white0,
    figsize=(16, 10),          # wider for pathway names
    col_colors=col_colors,
    xticklabels=False,
    yticklabels=True,
    linewidths=0.5,
    linecolor='white'
)

plt.title("Top 30 Detailed Pathways (log10 CPM)", pad=50)

# -----------------------------
# Save figure
# -----------------------------
cg.savefig(output_file_png, dpi=300, bbox_inches='tight')
cg.savefig(output_file_svg, dpi=300, bbox_inches='tight')
plt.close()
