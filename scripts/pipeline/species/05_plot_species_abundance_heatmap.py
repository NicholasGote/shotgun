#!/usr/bin/env python3
import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Patch

# =========================
# USER SETTINGS
# =========================
relab_file = "/path/to/metagenomics_pipelines/kraken2_reads_0.5/table_reads_confidence_0.5_relab_filtered.csv"
metadata_file = "/path/to/metagenomics_pipelines/inputs_adv_ana/JCVI_Metadata_CapeTown_shipment2_FTD_results.csv"
out_dir = re.sub(r"\.csv$", "_heatmap_py", relab_file)

# Drop these samples (matching your previous workflow)
drop_cols = {"125517_2"}

# Metadata columns
meta_hosp_col = "hosp"
meta_age_col = "age_at_spec_coll_days"

# =========================
# HELPERS (From your original script)
# =========================
def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)

def load_relab(relab_path: str) -> pd.DataFrame:
    df = pd.read_csv(relab_path)
    df = df.set_index(df.columns[0])
    df.columns = [c.replace("_1", "") for c in df.columns]
    drop = [c for c in df.columns if c in drop_cols]
    if drop:
        df = df.drop(columns=drop)
    df = df.apply(pd.to_numeric, errors="coerce")
    return df

def load_meta(meta_path: str) -> pd.DataFrame:
    df = pd.read_csv(meta_path, index_col=0)
    # Binning Age into the 3 requested groups
    df['Age_Group'] = pd.cut(df[meta_age_col],
                             bins=[0, 180, 365, 10000],
                             labels=["0-6 months", "7-12 months", ">12 months"])
    return df

# =========================
# MAIN PLOTTING LOGIC
# =========================
def main():
    ensure_dir(out_dir)

    # 1. Load and Harmonize
    df_relab = load_relab(relab_file)
    df_meta = load_meta(metadata_file)
    common = df_relab.columns.intersection(df_meta.index)
    df_relab = df_relab[common]
    df_meta = df_meta.loc[common]

    # 2. Select Top Taxa and Log Transform
    # Selecting top 20 for visibility
    top_taxa = df_relab.mean(axis=1).sort_values(ascending=False).head(20).index
    plot_df = np.log10(df_relab.loc[top_taxa] + 1e-6)

    # 3. Define Colors
    # Age Colors: Light to Dark Blue
    age_color_map = {"0-6 months": "#DEEBF7", "7-12 months": "#9ECAE1", ">12 months": "#084594"}
    # Hosp Colors: Yellow to Red
    hosp_color_map = {"Ambulatory": "#FFEDA0", "Hospitalised": "#E31A1C", "No LRTI": "#D9D9D9"}

    # Map colors to the samples
    col_colors = pd.DataFrame({
        "Age": df_meta["Age_Group"].map(age_color_map),
        "Hospitalization": df_meta[meta_hosp_col].map(hosp_color_map)
    }, index=df_meta.index)

    # 4. Create Clustered Heatmap
    g = sns.clustermap(
        plot_df,
        col_colors=col_colors,
        cmap="RdBu_r",
        center=0,
        figsize=(12, 8),
        xticklabels=False,
        yticklabels=True,
        cbar_pos=(0.02, 0.8, 0.03, 0.15) # Position of the legend
    )

    # 5. Add "Relative Abundance" Title on top of Legend
    g.ax_cbar.set_title("Relative\nAbundance", fontsize=10, pad=10)
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontstyle='italic')

    # Add Discrete Legends for the top bars
    legend_elements = [Patch(facecolor=c, label=k) for k, c in age_color_map.items()] + \
                      [Patch(facecolor=c, label=k) for k, c in hosp_color_map.items() if k != "nan"]

    plt.legend(handles=legend_elements, title="Clinical Groups",
               bbox_to_anchor=(1.2, 1), loc='upper left', borderaxespad=0)

    # 6. Save
    out_path = os.path.join(out_dir, "Taxa_Heatmap_Clinical.png")
    plt.savefig(out_path, dpi=300, bbox_inches='tight')

    # 7. PRINT INFORMATION
    print("\n" + "="*50)
    print("HEATMAP GENERATION COMPLETE")
    print(f"File saved to: {out_path}")
    print("-" * 50)
    print(f"The column bar 'Age' shows:")
    print(f"  - 0-6 months:  {age_color_map['0-6 months']}")
    print(f"  - 7-12 months: {age_color_map['7-12 months']}")
    print(f"  - >12 months:  {age_color_map['>12 months']}")
    print("-" * 50)
    print(f"The column bar 'Hospitalization' shows:")
    print(f"  - Ambulatory:   {hosp_color_map['Ambulatory']}")
    print(f"  - Hospitalised: {hosp_color_map['Hospitalised']}")
    print("="*50 + "\n")

if __name__ == "__main__":
    main()