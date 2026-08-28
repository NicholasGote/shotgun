# ================================
# ARG-MAG FIGURE SCRIPT
# Nature / ISME / Microbiome style
# Updated Fig B: single landscape heatmap
# ================================

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os
import textwrap
from matplotlib.lines import Line2D

# ----------------
# Global style
# ----------------
sns.set_style("white")
plt.rcParams.update({
    "font.size": 9,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

# ----------------
# Input / Output
# ----------------
in_fp = "/path/to/metagenomics_pipelines/HQ_gene_annotation/ARG_annotation/bin_ARG_species_summary.filtered.csv"
out_dir = "/path/to/metagenomics_pipelines/HQ_gene_annotation/ARG_Plot_final/"

os.makedirs(out_dir, exist_ok=True)

df_all = pd.read_csv(in_fp)

# ----------------
# Merge species suffixes like _E / _F into one species
# ----------------
df_all["Species"] = df_all["Species"].astype(str).str.strip()

# remove trailing "_X" (single capital letter) at end of species name
# Example: "Haemophilus influenzae_E" -> "Haemophilus influenzae"
df_all["Species_clean"] = df_all["Species"].str.replace(r"_[A-Z]$", "", regex=True)

# ----------------
# ARG label map
# ----------------
arg_label_map = {
    # ----------------------------
    # Enzymatic resistance genes
    # ----------------------------
    "BACA": "bacA",
    "PENA": "penA",
    "DFRA3": "dfrA3",
    "TET35": "tet(35)",
    "TET34": "tet(34)",
    "OLEB": "oleB",
    "VGAA": "vgaA",
    "UGD": "ugd",
    "KSGB": "ksgB",
    "KSBA": "ksgA",

    # ----------------------------
    # Efflux / transporters
    # ----------------------------
    "ACRB": "acrB",
    "MACB": "macB",
    "EMRB": "emrB",
    "ADEJ": "adeJ",
    "ABES": "abeS",
    "MEXI": "mexI",
    "MIDTK": "mdtK",
    "MULTIDRUG_ABC_TRANSPORTER": "ABC transporter",

    # ----------------------------
    # Regulatory / stress response
    # (shown but not true ARGs)
    # ----------------------------
    "TRANSCRIPTIONAL_REGULATORY_PROTEIN_CPXR_CPXR": "cpxR",
    "CAMP-REGULATORY_PROTEIN": "crp",
    "DNA-BINDING_PROTEIN_H-NS": "hns",
    "TRUNCATED_PUTATIVE_RESPONSE_REGULATOR_ARLR": "arlR",
    "HRMR": "hrmR",

    # ----------------------------
    # Species / system-specific
    # ----------------------------
    "MORAXELLA_CATARRHALIS_M35": "M35",
    "ICR-MC": "icr-Mc",
    "BPR-1A": "bpr-1a",
    "KSGA": "ksgA",
    "KASUGAMYCIN_RESISTANCE_PROTEIN_KSGA": "ksgA"
}

# ----------------
# ARG class colors (Nature-like)
# ----------------
class_colors = {
    "Aminoglycoside": "#8c510a",        # brown
    "Tetracycline": "#d73027",          # red
    "Beta-lactam": "#1b7837",           # dark green
    "Fluoroquinolone": "#fddc00",       # yellow
    "Macrolide": "#762a83",             # purple
    "Mls": "#f4a582",                   # salmon
    "Sulfonamide": "#4575b4",           # blue
    "Nitroimidazole": "#542788",        # dark purple
    "Diaminopyrimidine": "#74add1",     # light blue
    "Peptide": "#1fa187",               # teal
    "Bacitracin": "#01665e",            # dark teal
    "Multidrug": "#000000",             # black
    "Unclassified": "#bdbdbd",
    "Aminoglycoside:aminocoumarin": "#8c510a",
    "Rifamycin": "#e6ab02",
    "Fosmidomycin": "#66a61e"
}

# ================================
# Data prep used by all figures
# ================================
df = df_all.copy()

# Standardize ARG_type formatting
df["ARG_type"] = df["ARG_type"].astype(str).str.strip().str.capitalize()

# Apply ARG name mapping for plotting
df["ARG"] = df["ARG"].astype(str).str.strip().replace(arg_label_map)

# ----------------
# FIG A - ARG prevalence (across ALL MAGs; not limited to selected species)
# ----------------
total_mags = df["Bin"].nunique()

arg_prev = (
    df[["Bin", "ARG", "ARG_type"]]
    .drop_duplicates()
    .groupby(["ARG", "ARG_type"])["Bin"]
    .nunique()
    .reset_index(name="MAG_count")
)

# keep your threshold
arg_prev = arg_prev[arg_prev["MAG_count"] > 3].copy()

arg_prev["Prevalence"] = 100 * arg_prev["MAG_count"] / total_mags
arg_prev = arg_prev.sort_values("Prevalence", ascending=True)

# Save ARG order for Fig B
arg_order = arg_prev["ARG"].tolist()

missing_classes = set(arg_prev["ARG_type"].unique()) - set(class_colors.keys())
print("ARG classes without colors:", missing_classes)

# Plot Fig A
fig, ax = plt.subplots(figsize=(6.2, 8))

ax.barh(
    arg_prev["ARG"],
    arg_prev["Prevalence"],
    color=arg_prev["ARG_type"].map(class_colors),
    edgecolor="black",
    linewidth=0.4
)

ax.set_xlabel("Prevalence (%) in high-quality MAGs")
ax.set_ylabel("Antimicrobial resistance gene")
ax.set_xlim(0, 100)

# Color y-axis labels by ARG class
for label in ax.get_yticklabels():
    arg = label.get_text()
    hit = arg_prev[arg_prev["ARG"] == arg]
    if len(hit) == 1:
        arg_class = hit["ARG_type"].values[0]
        label.set_color(class_colors.get(arg_class, "#000000"))

# Legend
handles = [Line2D([0], [0], color=c, lw=5, label=k) for k, c in class_colors.items()]
ax.legend(
    handles=handles,
    title="Class",
    frameon=False,
    bbox_to_anchor=(1.02, 1),
    loc="upper left"
)

sns.despine()
plt.tight_layout()
plt.savefig(out_dir + "FigA_ARG_prevalence.svg")
plt.savefig(out_dir + "FigA_ARG_prevalence.png", dpi=300)
plt.close()

# ----------------
# FIG B - Single landscape ARG presence/absence heatmap
# ARGs appear once on the left; species are grouped across the top.
# Each narrow column is one MAG/bin.
# ----------------

# Order species by number of bins, keeping only species with >1 MAG
bins_per_species = (
    df[["Species_clean", "Bin"]]
    .drop_duplicates()
    .groupby("Species_clean")["Bin"]
    .nunique()
    .sort_values(ascending=False)
)

bins_per_species = bins_per_species[bins_per_species > 1]
species_list = bins_per_species.index.tolist()

# Order columns by species group, then by bin name within species
col_info = (
    df[df["Species_clean"].isin(species_list)][["Species_clean", "Bin"]]
    .drop_duplicates()
    .copy()
)

col_info["Species_clean"] = pd.Categorical(
    col_info["Species_clean"],
    categories=species_list,
    ordered=True
)

col_info = col_info.sort_values(["Species_clean", "Bin"])
bin_order = col_info["Bin"].tolist()

# Build one ARG x Bin presence/absence matrix
mat = (
    df[df["Species_clean"].isin(species_list)][["ARG", "Bin"]]
    .drop_duplicates()
    .assign(Present=1)
    .pivot(index="ARG", columns="Bin", values="Present")
    .reindex(index=arg_order, columns=bin_order)
    .fillna(0)
)

# Landscape sizing: narrow columns but enough room for species labels
fig_w = max(12, 0.18 * mat.shape[1])
fig_h = max(6, 0.28 * mat.shape[0])

fig, ax = plt.subplots(figsize=(fig_w, fig_h))

sns.heatmap(
    mat,
    cmap=["#f7f7cf", "#7f0000"],
    cbar=False,
    linewidths=0.25,
    linecolor="white",
    yticklabels=True,
    xticklabels=False,
    ax=ax
)

ax.set_ylabel("Antimicrobial resistance gene")
ax.set_xlabel("MAGs grouped by species")
ax.tick_params(axis="y", labelsize=8)

# Color ARG labels by ARG class
for label in ax.get_yticklabels():
    arg = label.get_text()
    hit = arg_prev[arg_prev["ARG"] == arg]
    if len(hit) == 1:
        arg_class = hit["ARG_type"].values[0]
        label.set_color(class_colors.get(arg_class, "#000000"))

# Add horizontal species labels across the top.
# The first 3 labels share one row; every later label gets its own row.
# Leader lines point each label to the center of the corresponding species block.
species_counts = col_info.groupby("Species_clean", observed=True)["Bin"].nunique()
top_label_y = -2.0
extra_label_start_y = -3.8
extra_label_step = 1.55
lowest_label_y = top_label_y

start = 0
for i, sp in enumerate(species_list):
    n = int(species_counts.loc[sp])
    center = start + n / 2
    if i < 3:
        label_y = top_label_y
    else:
        label_y = extra_label_start_y - (i - 3) * extra_label_step
    lowest_label_y = min(lowest_label_y, label_y)

    wrapped_sp = "\n".join(textwrap.wrap(sp, width=22, break_long_words=False))
    label_text = f"{wrapped_sp}\n(n={n})"

    ax.text(
        center,
        label_y,
        label_text,
        ha="center",
        va="bottom",
        fontsize=8,
        fontweight="bold",
        linespacing=0.95
    )

    ax.plot(
        [center, center],
        [0, label_y + 0.15],
        color="0.25",
        linewidth=0.45,
        clip_on=False
    )

    ax.vlines(start, ymin=0, ymax=mat.shape[0], color="black", linewidth=0.6)
    start += n

ax.vlines(start, ymin=0, ymax=mat.shape[0], color="black", linewidth=0.6)

# Make room above the heatmap for species names
ax.set_ylim(mat.shape[0], lowest_label_y - 1.6)

sns.despine(left=True, bottom=True)
plt.tight_layout()
plt.savefig(out_dir + "FigB_ARG_presence_single_landscape.svg")
plt.savefig(out_dir + "FigB_ARG_presence_single_landscape.png", dpi=300)
plt.close()

# ----------------
# FIG C - Unique ARGs per species (VERTICAL)
# Species on Y-axis, ARG counts on X-axis
# ONLY species with >1 MAG
# Ordered by n (number of MAGs per species)
# Each dot = one MAG (bin); all numbers visible
# ----------------

# Count unique ARGs per bin per species
per_bin = (
    df[["Species_clean", "Bin", "ARG"]]
    .drop_duplicates()
    .groupby(["Species_clean", "Bin"])["ARG"]
    .nunique()
    .reset_index(name="Unique_ARGs")
)

# Number of MAGs per species
n_bins = (
    per_bin
    .groupby("Species_clean")["Bin"]
    .nunique()
)

# ---------
# FILTER: keep species with >1 MAG
# ---------
valid_species = n_bins[n_bins > 1].sort_values(ascending=False)
species_order = valid_species.index.tolist()

per_bin = per_bin[per_bin["Species_clean"].isin(species_order)].copy()

per_bin["Species_clean"] = pd.Categorical(
    per_bin["Species_clean"],
    categories=species_order,
    ordered=True
)

# Y-axis labels with n
ytick_labels = [f"{sp} (n={int(valid_species.loc[sp])})" for sp in species_order]

xmax = int(per_bin["Unique_ARGs"].max())
xticks = list(range(0, xmax + 1))

# Wider figure for readability
fig_h = max(5.0, 0.38 * len(species_order))
fig, ax = plt.subplots(figsize=(9.5, fig_h))

# Box outline (distribution summary)
sns.boxplot(
    data=per_bin,
    y="Species_clean",
    x="Unique_ARGs",
    order=species_order,
    orient="h",
    width=0.55,
    showfliers=False,
    whis=(0, 100),
    boxprops=dict(facecolor="white", edgecolor="black", linewidth=0.8),
    whiskerprops=dict(color="black", linewidth=0.8),
    capprops=dict(color="black", linewidth=0.8),
    medianprops=dict(color="black", linewidth=1.1),
    ax=ax
)

# Swarm dots (each dot = one MAG)
sns.swarmplot(
    data=per_bin,
    y="Species_clean",
    x="Unique_ARGs",
    order=species_order,
    orient="h",
    size=3.8,
    color="black",
    edgecolor="white",
    linewidth=0.3,
    ax=ax
)

# Annotate ALL dots with integer ARG count
points = ax.collections[-1]
for (x, y) in points.get_offsets():
    ax.text(
        x + 0.15, y, f"{int(x)}",
        va="center", ha="left",
        fontsize=6.5,
        color="black",
        clip_on=True
    )

ax.set_ylabel("Species")
ax.set_xlabel("Unique ARGs per MAG (bin)")

ax.set_yticklabels(ytick_labels)
ax.set_xlim(-0.5, xmax + 1.8)
ax.set_xticks(xticks)

# Light gridlines for integer readability
ax.xaxis.grid(True, linewidth=0.3, color="0.85")
ax.set_axisbelow(True)

sns.despine()
plt.tight_layout()
plt.savefig(out_dir + "FigC_unique_ARGs_per_species_VERTICAL_by_n_gt2MAGs.svg")
plt.savefig(out_dir + "FigC_unique_ARGs_per_species_VERTICAL_by_n_gt2MAGs.png", dpi=300)
plt.close()

# ----------------
# (REQ 1) Print total unique ARGs at the END
# ----------------
# Count across ALL MAGs (all species), using ORIGINAL df_all ARG codes vs mapped names
total_unique_args_raw = df_all["ARG"].dropna().astype(str).str.strip().nunique()
total_unique_args_mapped = (
    df_all["ARG"]
    .dropna()
    .astype(str).str.strip()
    .replace(arg_label_map)
    .nunique()
)

print("\n========== REQ1 RESULTS ==========")
print(f"Total unique ARGs across ALL MAGs (raw):    {total_unique_args_raw}")
print(f"Total unique ARGs across ALL MAGs (mapped): {total_unique_args_mapped}")

with open(out_dir + "ARG_unique_counts.txt", "w") as f:
    f.write(f"Total unique ARGs across ALL MAGs (raw): {total_unique_args_raw}\n")
    f.write(f"Total unique ARGs across ALL MAGs (mapped): {total_unique_args_mapped}\n")
