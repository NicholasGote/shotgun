import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import os
from typing import List, Dict, Tuple

# -----------------------------
# Helper: compute mean relab per category
# -----------------------------
def mean_relab_by_category(df_rel: pd.DataFrame, meta: pd.DataFrame, cat_col: str) -> pd.DataFrame:
    """
    Returns: means (rows=features, cols=category levels)
    """
    # df_rel: features x samples
    # meta[cat_col]: indexed by sample id, aligned to df_rel columns
    df_t = df_rel.T.copy()
    df_t[cat_col] = meta.loc[df_rel.columns, cat_col].values
    means_t = df_t.groupby(cat_col, dropna=False).mean(numeric_only=True)  # categories x features
    means = means_t.T  # features x categories
    return means


# -----------------------------
# Helper: pick top_n features for a given means table
# -----------------------------
def top_features_from_means(means: pd.DataFrame, top_n: int) -> List[str]:
    return (
        means.mean(axis=1)
        .sort_values(ascending=False)
        .head(top_n)
        .index.astype(str)
        .tolist()
    )


# -----------------------------
# Global color map builder (shared across plots)
# -----------------------------
def build_global_color_map(features: List[str], cmap_name: str = "tab20") -> Dict[str, Tuple[float, float, float, float]]:
    """
    Build a stable global mapping: feature -> RGBA color.
    If features > colormap size, it will cycle (still consistent, but colors will repeat).
    """
    cmap = plt.get_cmap(cmap_name)
    n = getattr(cmap, "N", 20)  # tab20 has N=20
    colors = [cmap(i % n) for i in range(len(features))]
    return dict(zip(features, colors))


# -----------------------------
# Legend writer (separate file)
# -----------------------------
def save_shared_legend(
    feature_order: List[str],
    color_map: Dict[str, Tuple[float, float, float, float]],
    output_prefix: str,
    include_others: bool = True,
    others_color: str = "grey",
    ncol: int = 1,
    fontsize: int = 10,
) -> List[str]:
    """
    Saves two legends:
      1) black text
      2) colored text matching patch colors
    Returns list of saved prefixes (without extension).
    """
    legend_features = feature_order.copy()
    if include_others:
        legend_features.append("Others")

    handles = []
    for f in legend_features:
        if f == "Others":
            handles.append(mpatches.Patch(color=others_color, label=f))
        else:
            handles.append(mpatches.Patch(color=color_map[f], label=f))

    saved = []
    for mode in ["black_text", "colored_text"]:
        fig = plt.figure(figsize=(6, max(2, 0.25 * len(legend_features))))
        ax = fig.add_subplot(111)
        ax.axis("off")

        leg = ax.legend(
            handles=handles,
            loc="center",
            frameon=False,
            ncol=ncol,
            fontsize=fontsize,
        )

        if mode == "colored_text":
            # Set each label text to match its handle color
            texts = leg.get_texts()
            for txt, h in zip(texts, handles):
                # Patch facecolor is RGBA
                txt.set_color(h.get_facecolor())

        fig.tight_layout()

        out_base = f"{output_prefix}_{mode}"
        for ext in ["png", "svg"]:
            fig.savefig(f"{out_base}.{ext}", dpi=300, bbox_inches="tight")
        plt.close(fig)
        saved.append(out_base)

    return saved


# -----------------------------
# Stacked barplot (uses provided feature list + global colors)
# -----------------------------
def stacked_bar_fixed_features(
    df_rel: pd.DataFrame,
    meta: pd.DataFrame,
    cat_col: str,
    features_to_show: List[str],
    color_map: Dict[str, Tuple[float, float, float, float]],
    title: str = "",
    output_prefix: str = "",
    save: bool = True,
) -> str:
    """
    Draw stacked barplot per category (mean relative abundance).
    Uses a fixed feature list and a global color_map.
    Merges remaining into 'Others' so each bar sums to 1.
    """
    means = mean_relab_by_category(df_rel, meta, cat_col=cat_col)

    # Keep only requested features that actually exist
    features_present = [f for f in features_to_show if f in means.index]

    df_plot = means.loc[features_present].copy()
    df_plot.loc["Others"] = 1 - df_plot.sum(axis=0)

    # Build color list aligned to df_plot rows
    color_list = []
    for f in df_plot.index:
        if f == "Others":
            color_list.append("grey")
        else:
            color_list.append(color_map[f])

    ax = df_plot.T.plot(kind="bar", stacked=True, color=color_list, figsize=(10, 6), legend=False)
    plt.ylabel("Mean relative abundance")
    plt.title(title)
    plt.xlabel("")
    plt.tight_layout()

    if save:
        for ext in ["png", "svg"]:
            filename = f"{output_prefix}_stacked_bar.{ext}"
            plt.savefig(filename, dpi=300)
        plt.close()
        return f"{output_prefix}_stacked_bar"
    else:
        return ""


# -----------------------------
# Pipeline: compute union of top features across plots, build global palette, draw plots, save shared legend
# -----------------------------
def plot_rel_abundance_bars_pipeline(
    df_rel: pd.DataFrame,
    meta: pd.DataFrame,
    top_n: int = 10,
    output_dir: str = "output",
    cmap_name: str = "tab20",
) -> Dict[str, List[str]]:
    """
    Returns dict with keys: 'plots', 'legends'
    """
    os.makedirs(output_dir, exist_ok=True)

    # Decide features to color consistently:
    # union of top_n from each plot type (age_group and hosp)
    means_age = mean_relab_by_category(df_rel, meta, "age_group")
    means_hosp = mean_relab_by_category(df_rel, meta, "hosp")

    top_age = top_features_from_means(means_age, top_n=top_n)
    top_hosp = top_features_from_means(means_hosp, top_n=top_n)

    # Global feature order (stable): overall mean across ALL samples (not category means)
    overall_order = (
        df_rel.mean(axis=1).sort_values(ascending=False).index.astype(str).tolist()
    )
    union_set = set(top_age) | set(top_hosp)
    global_features = [f for f in overall_order if f in union_set]

    # Build global color map
    color_map = build_global_color_map(global_features, cmap_name=cmap_name)

    saved_plots = []
    # Age plot
    saved_plots.append(
        stacked_bar_fixed_features(
            df_rel, meta, cat_col="age_group",
            features_to_show=global_features,  # use same set for all plots (consistent colors + comparable legend)
            color_map=color_map,
            title="Mean composition by Age group",
            output_prefix=os.path.join(output_dir, "relab_age"),
        )
    )

    # Hosp plot
    saved_plots.append(
        stacked_bar_fixed_features(
            df_rel, meta, cat_col="hosp",
            features_to_show=global_features,  # same feature list
            color_map=color_map,
            title="Mean composition by Hospitalization group",
            output_prefix=os.path.join(output_dir, "relab_hosp"),
        )
    )

    # Save shared legend (two versions)
    legend_prefix = os.path.join(output_dir, "relab_shared_legend")
    saved_legends = save_shared_legend(
        feature_order=global_features,
        color_map=color_map,
        output_prefix=legend_prefix,
        include_others=True,
        others_color="grey",
        ncol=1 if len(global_features) <= 20 else 2,
        fontsize=10,
    )

    return {"plots": saved_plots, "legends": saved_legends}


# -----------------------------
# Example usage
# -----------------------------
if __name__ == "__main__":
    # Input relative abundance table (already relative, rows=features, columns=samples)
    df = pd.read_csv(
        "/path/to/metagenomics_pipelines/kraken2_reads_0.5/table_reads_confidence_0.5_relab_filtered.csv",
        index_col=0
    )

    # Metadata table
    meta = pd.read_csv(
        "/path/to/metagenomics_pipelines/inputs_adv_ana/JCVI_Metadata_CapeTown_shipment2_FTD_results.csv",
        index_col=0
    )

    # Remove duplicate metadata rows
    meta = meta[~meta.index.duplicated(keep="first")]

    # Drop problematic columns first (BEFORE renaming columns)
   # df = df.drop(columns=["129934", "125517_2"], errors="ignore")

    # Clean df sample names: keep only part before '_' and convert to str
    df.columns = df.columns.astype(str).str.split("_").str[0]
    meta.index = meta.index.astype(str)

    # Align meta to df columns
    meta = meta.loc[df.columns]

    # -----------------------------
    # Create 3 age groups
    # -----------------------------
    bins = [0, 180, 365, np.inf]  # 0-6M, 7-12M, >12M in days
    labels = ["0-6M", "7-12M", ">12M"]
    meta["age_group"] = pd.cut(
        meta["age_at_spec_coll_days"],
        bins=bins,
        labels=labels,
        right=False
    )

    # Ensure 'hosp' column exists
    if "hosp" not in meta.columns:
        raise ValueError("Metadata must contain 'hosp' column")

    # Output folder
    output_dir = "/path/to/metagenomics_pipelines/barplots"

    # Run pipeline
    outputs = plot_rel_abundance_bars_pipeline(df, meta, top_n=10, output_dir=output_dir, cmap_name="tab20")
    print("Saved stacked barplots:", outputs["plots"])
    print("Saved legends (two versions):", outputs["legends"])
