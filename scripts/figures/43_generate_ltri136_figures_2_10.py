#!/usr/bin/env python3
"""Regenerate manuscript Figures 2 and 10 for the final 136-LRTI set.

Figure 2 is a clustered species-abundance heatmap with age and hospitalization
annotations. Figure 10 contains MetaCyc top-level pathway boxplots and a
clustered heatmap of the 30 most abundant detailed pathways.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SPECIES = ROOT / "data/interim/table_reads_confidence_0.5_relab_filtered.csv"
DEFAULT_METADATA = ROOT / "results_LRTI136/metadata/analysis_metadata_LRTI136.csv"
DEFAULT_PATHWAYS = ROOT / "results_LRTI136/functional/all_samples_pathabundance_cpm_LRTI136.tsv"
DEFAULT_MAP = ROOT / "references/metacyc_pathways_info_prokaryotes_top_level.tsv"
DEFAULT_OUT = ROOT / "results_LRTI136/final_manuscript_figures"


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.size": 8,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.facecolor": "white",
    }
)
sns.set_theme(style="white")

AGE_COLORS = {"0-6M": "#56B4E9", "7-12M": "#E69F00", ">12M": "#009E73"}
HOSP_COLORS = {"Hospitalised": "#D55E00", "Ambulatory": "#0072B2"}
TOP_LEVEL_ORDER = [
    "Biosynthesis",
    "Degradation/Utilization/Assimilation",
    "Detoxification",
    "Generation of Precursor Metabolite and Energy",
    "Glycan Pathways",
    "Macromolecule Modification",
    "Superpathways",
]
TOP_LEVEL_COLORS = {
    "Biosynthesis": "#0072B2",
    "Degradation/Utilization/Assimilation": "#D55E00",
    "Detoxification": "#009E73",
    "Generation of Precursor Metabolite and Energy": "#E69F00",
    "Glycan Pathways": "#56B4E9",
    "Macromolecule Modification": "#CC79A7",
    "Superpathways": "#4D4D4D",
}


def clean_sample_id(value: object) -> str:
    value = str(value).strip()
    value = re.sub(r"^X(?=\d)", "", value)
    value = value.split("_")[0]
    return value


def age_group(days: pd.Series) -> pd.Series:
    return pd.cut(
        pd.to_numeric(days, errors="coerce"),
        bins=[0, 180, 365, np.inf],
        labels=["0-6M", "7-12M", ">12M"],
        right=False,
    )


def save_figure(fig: mpl.figure.Figure, base: Path, dpi: int = 600) -> None:
    base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{base}.svg", bbox_inches="tight")
    fig.savefig(f"{base}.pdf", bbox_inches="tight")
    fig.savefig(f"{base}.png", dpi=dpi, bbox_inches="tight")
    fig.savefig(f"{base}.tiff", dpi=dpi, bbox_inches="tight")


def save_cluster_grid(grid: sns.matrix.ClusterGrid, base: Path, dpi: int = 600) -> None:
    base.parent.mkdir(parents=True, exist_ok=True)
    grid.savefig(f"{base}.svg", bbox_inches="tight")
    grid.savefig(f"{base}.pdf", bbox_inches="tight")
    grid.savefig(f"{base}.png", dpi=dpi, bbox_inches="tight")
    grid.savefig(f"{base}.tiff", dpi=dpi, bbox_inches="tight")


def load_metadata(path: Path) -> pd.DataFrame:
    metadata = pd.read_csv(path, index_col=0)
    metadata.index = [clean_sample_id(x) for x in metadata.index]
    metadata = metadata[~metadata.index.duplicated(keep="first")].copy()
    # Use the day-scale age field for the 0-6, 7-12 and >12 month bins.
    metadata["Age_group"] = age_group(metadata["age_at_spec_coll_days"])
    return metadata


def load_species(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, index_col=0)
    table.columns = [clean_sample_id(x) for x in table.columns]
    table = table.loc[:, ~table.columns.duplicated()].apply(pd.to_numeric, errors="coerce").fillna(0)
    return table


def load_pathways(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", index_col=0)
    table.columns = [clean_sample_id(x) for x in table.columns]
    table = table.loc[:, ~table.columns.duplicated()].apply(pd.to_numeric, errors="coerce").fillna(0)
    return table.drop(index=["UNMAPPED", "UNINTEGRATED"], errors="ignore")


def annotation_colors(metadata: pd.DataFrame, samples: list[str]) -> pd.DataFrame:
    age = metadata.loc[samples, "Age_group"].map(AGE_COLORS).fillna("#D9D9D9")
    hosp = metadata.loc[samples, "hosp"].map(HOSP_COLORS).fillna("#D9D9D9")
    return pd.DataFrame({"Hospitalization": hosp, "Age": age}, index=samples)


def add_annotation_labels(grid: sns.matrix.ClusterGrid) -> None:
    ax = grid.ax_col_colors
    ax.text(1.01, 0.25, "Hospitalization", transform=ax.transAxes, va="center", fontsize=8)
    ax.text(1.01, 0.75, "Age", transform=ax.transAxes, va="center", fontsize=8)


def add_clinical_legend(grid: sns.matrix.ClusterGrid) -> None:
    handles = [
        Patch(facecolor=AGE_COLORS[label], edgecolor="none", label=label)
        for label in ["0-6M", "7-12M", ">12M"]
    ] + [
        Patch(facecolor=HOSP_COLORS[label], edgecolor="none", label=label)
        for label in ["Hospitalised", "Ambulatory"]
    ]
    grid.fig.legend(
        handles=handles,
        title="Clinical Groups",
        loc="upper left",
        bbox_to_anchor=(0.82, 0.98),
        frameon=True,
        fontsize=8,
        title_fontsize=9,
    )


def make_figure2(species: pd.DataFrame, metadata: pd.DataFrame, outdir: Path) -> dict[str, object]:
    samples = [sample for sample in species.columns if sample in metadata.index]
    if len(samples) != 136:
        raise ValueError(f"Figure 2 expected 136 matched samples, found {len(samples)}")
    species = species.loc[:, samples]
    top = species.mean(axis=1).sort_values(ascending=False).head(30).index
    plot = species.loc[top, samples]
    colors = annotation_colors(metadata, samples)

    grid = sns.clustermap(
        plot,
        row_cluster=True,
        col_cluster=True,
        cmap="viridis",
        vmin=0,
        col_colors=colors,
        figsize=(18, 14),
        xticklabels=False,
        yticklabels=True,
        linewidths=0.15,
        linecolor="white",
        cbar_pos=(0.02, 0.78, 0.025, 0.16),
    )
    grid.ax_heatmap.set_xlabel("136 LRTI samples", labelpad=10)
    grid.ax_heatmap.set_ylabel("")
    for tick in grid.ax_heatmap.get_yticklabels():
        tick.set_fontstyle("italic")
        tick.set_fontsize(8)
    grid.ax_cbar.set_title("Relative Abundance", fontsize=9, pad=8)
    add_clinical_legend(grid)
    grid.fig.suptitle(
        "Figure 2. Species abundance across the final 136-LRTI analysis set",
        x=0.02,
        y=1.01,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    base = outdir / "Figure_2_LRTI136_species_abundance_clustered_heatmap"
    save_cluster_grid(grid, base)
    plt.close(grid.fig)

    top_table = plot.copy()
    top_table.insert(0, "species", top_table.index)
    top_table.to_csv(f"{base}_data.tsv", sep="\t", index=False)
    return {"n_samples": len(samples), "n_species": len(top), "data": f"{base}_data.tsv"}


def make_figure10(pathways: pd.DataFrame, metadata: pd.DataFrame, mapping_path: Path, outdir: Path) -> dict[str, object]:
    samples = [sample for sample in pathways.columns if sample in metadata.index]
    if len(samples) != 136:
        raise ValueError(f"Figure 10 expected 136 matched samples, found {len(samples)}")
    pathways = pathways.loc[:, samples]

    mapping = pd.read_csv(mapping_path, sep="\t", header=None, names=["pathway_id", "category"])
    pathway_ids = pd.Series(pathways.index.astype(str), index=pathways.index).str.split(":", n=1).str[0]
    category_by_row = pathway_ids.map(mapping.drop_duplicates("pathway_id").set_index("pathway_id")["category"])
    mapped = pathways.loc[category_by_row.notna()].copy()
    mapped["_category"] = category_by_row[category_by_row.notna()].values
    category_values = mapped.groupby("_category", sort=False)[samples].sum()
    category_values = category_values.reindex([x for x in TOP_LEVEL_ORDER if x in category_values.index])
    category_values.to_csv(outdir / "Figure_10a_LRTI136_top_level_pathways_data.tsv", sep="\t")

    long = category_values.T.reset_index(names="sample").melt(
        id_vars="sample", var_name="Pathway", value_name="CPM"
    )
    long["log10_CPM_plus_1"] = np.log10(long["CPM"] + 1)
    fig, ax = plt.subplots(figsize=(8.2, 5.6))
    sns.boxplot(
        data=long,
        x="log10_CPM_plus_1",
        y="Pathway",
        order=list(category_values.index),
        hue="Pathway",
        palette=TOP_LEVEL_COLORS,
        legend=False,
        width=0.58,
        fliersize=2.5,
        linewidth=0.8,
        linecolor="#263238",
        ax=ax,
    )
    ax.set_xlabel("log10(CPM + 1)")
    ax.set_ylabel("Pathway")
    ax.set_title("Figure 10A. MetaCyc pathway superclasses", loc="left", fontweight="bold", fontsize=10)
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.5)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save_figure(fig, outdir / "Figure_10a_LRTI136_top_level_pathways")
    plt.close(fig)

    log_pathways = np.log10(pathways + 1)
    top = log_pathways.mean(axis=1).sort_values(ascending=False).head(30).index
    plot = log_pathways.loc[top, samples]
    colors = annotation_colors(metadata, samples)
    white_blue_green = LinearSegmentedColormap.from_list(
        "white_blue_green",
        ["#FFFFFF", "#EAF4F4", "#B7D8D6", "#66B2B2", "#2C7F8D", "#155D74", "#0B3954"],
    )
    grid = sns.clustermap(
        plot,
        row_cluster=True,
        col_cluster=True,
        cmap=white_blue_green,
        vmin=0,
        col_colors=colors,
        figsize=(17, 11),
        xticklabels=False,
        yticklabels=True,
        linewidths=0.15,
        linecolor="white",
        cbar_pos=(0.02, 0.80, 0.025, 0.14),
    )
    grid.ax_heatmap.set_xlabel("136 LRTI samples", labelpad=10)
    grid.ax_heatmap.set_ylabel("")
    grid.ax_cbar.set_title("log10(CPM + 1)", fontsize=9, pad=8)
    add_clinical_legend(grid)
    grid.fig.suptitle(
        "Figure 10B. Top 30 detailed MetaCyc pathways",
        x=0.02,
        y=1.01,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    base = outdir / "Figure_10b_LRTI136_top_detailed_pathways_heatmap"
    save_cluster_grid(grid, base)
    plt.close(grid.fig)

    top_table = plot.copy()
    top_table.insert(0, "pathway", top_table.index)
    top_table.to_csv(f"{base}_data.tsv", sep="\t", index=False)
    return {
        "n_samples": len(samples),
        "n_top_level_categories": len(category_values),
        "n_detailed_pathways": len(top),
        "data_top_level": "Figure_10a_LRTI136_top_level_pathways_data.tsv",
        "data_detailed": f"{base}_data.tsv",
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species", type=Path, default=DEFAULT_SPECIES)
    parser.add_argument("--metadata", type=Path, default=DEFAULT_METADATA)
    parser.add_argument("--pathways", type=Path, default=DEFAULT_PATHWAYS)
    parser.add_argument("--top-level-map", type=Path, default=DEFAULT_MAP)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    metadata = load_metadata(args.metadata)
    species = load_species(args.species)
    pathways = load_pathways(args.pathways)
    fig2 = make_figure2(species, metadata, args.outdir)
    fig10 = make_figure10(pathways, metadata, args.top_level_map, args.outdir)
    pd.DataFrame(
        [
            {"figure": "Figure 2", "n_samples": fig2["n_samples"], "n_features": fig2["n_species"]},
            {"figure": "Figure 10A", "n_samples": fig10["n_samples"], "n_features": fig10["n_top_level_categories"]},
            {"figure": "Figure 10B", "n_samples": fig10["n_samples"], "n_features": fig10["n_detailed_pathways"]},
        ]
    ).to_csv(args.outdir / "Figures_2_10_LRTI136_QA_summary.tsv", sep="\t", index=False)
    print(f"Figure 2 written to {args.outdir}")
    print(f"Figure 10 written to {args.outdir}")


if __name__ == "__main__":
    main()
