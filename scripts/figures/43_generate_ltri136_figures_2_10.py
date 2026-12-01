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
from matplotlib.cm import ScalarMappable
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


def _kraken_report_rate(path: Path) -> tuple[float, int, int]:
    """Return classified fraction, classified reads, and total reads from a Kraken2 report."""
    root_reads = None
    unclassified_reads = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                fields = line.split()
            if len(fields) < 6:
                continue
            try:
                clade_reads = int(fields[1])
            except ValueError:
                continue
            rank = fields[3]
            name = " ".join(fields[5:]).strip().lower()
            if rank == "U" or name == "unclassified":
                unclassified_reads += clade_reads
            elif rank == "R" or name == "root":
                root_reads = clade_reads
    if root_reads is None:
        raise ValueError(f"Could not find a Kraken2 root row in {path}")
    total_reads = root_reads + unclassified_reads
    if total_reads <= 0:
        raise ValueError(f"Kraken2 report has no readable reads: {path}")
    classified_reads = root_reads
    return classified_reads / total_reads, classified_reads, total_reads


def load_kraken2_mapping_rates(path: Path) -> pd.Series:
    """Load sample-level Kraken2 mapping rates from a CSV or a report directory.

    A CSV must contain ``sample`` and either ``mapping_rate`` (fraction or percent),
    or ``classified_reads`` and ``total_reads``. A directory is scanned recursively
    for ``*.report`` files; the parent directory name is used as the sample ID.
    """
    if path.is_file():
        table = pd.read_csv(path)
        if "sample" not in table.columns:
            raise ValueError("Kraken2 rate CSV must contain a sample column.")
        table["sample"] = table["sample"].map(clean_sample_id)
        if "mapping_rate" in table.columns:
            rates = pd.to_numeric(table["mapping_rate"], errors="coerce")
            if rates.max(skipna=True) > 1:
                rates = rates / 100.0
        elif {"classified_reads", "total_reads"}.issubset(table.columns):
            classified = pd.to_numeric(table["classified_reads"], errors="coerce")
            total = pd.to_numeric(table["total_reads"], errors="coerce")
            rates = classified / total
        else:
            raise ValueError(
                "Kraken2 rate CSV must contain mapping_rate, or classified_reads and total_reads."
            )
        return pd.Series(rates.to_numpy(), index=table["sample"]).dropna()

    if not path.is_dir():
        raise FileNotFoundError(f"Kraken2 input not found: {path}")
    rows = []
    reports = sorted(path.rglob("*.report"))
    if not reports:
        raise FileNotFoundError(f"No *.report files found under {path}")
    for report in reports:
        rate, classified, total = _kraken_report_rate(report)
        rows.append(
            {
                "sample": clean_sample_id(report.parent.name),
                "mapping_rate": rate,
                "classified_reads": classified,
                "total_reads": total,
            }
        )
    table = pd.DataFrame(rows).drop_duplicates("sample", keep="first")
    return pd.Series(table["mapping_rate"].to_numpy(), index=table["sample"])


def annotation_colors(
    metadata: pd.DataFrame,
    samples: list[str],
    read_depth: pd.Series | None = None,
    mapping_rate: pd.Series | None = None,
    pathway_signal: pd.Series | None = None,
) -> tuple[pd.DataFrame, object | None, object | None, object | None]:
    age = metadata.loc[samples, "Age_group"].astype(object).map(AGE_COLORS).fillna("#D9D9D9")
    hosp = metadata.loc[samples, "hosp"].astype(object).map(HOSP_COLORS).fillna("#D9D9D9")
    colors = pd.DataFrame({"Hospitalization": hosp, "Age": age}, index=samples)
    depth_norm = None
    mapping_norm = None
    pathway_norm = None
    if read_depth is not None:
        depth = pd.to_numeric(read_depth.loc[samples], errors="coerce")
        if depth.isna().any() or (depth <= 0).any():
            raise ValueError("Read-depth annotation contains missing or non-positive values.")
        depth_log = np.log10(depth)
        depth_norm = mpl.colors.Normalize(vmin=float(depth_log.min()), vmax=float(depth_log.max()))
        depth_cmap = mpl.colormaps["magma"]
        colors["Read depth"] = depth_log.map(lambda value: mpl.colors.to_hex(depth_cmap(depth_norm(value))))
    if mapping_rate is not None:
        rates = pd.to_numeric(mapping_rate.loc[samples], errors="coerce")
        if rates.isna().any() or ((rates < 0) | (rates > 1)).any():
            raise ValueError("Kraken2 mapping-rate annotation must be between 0 and 1.")
        mapping_norm = mpl.colors.Normalize(vmin=0, vmax=1)
        mapping_cmap = mpl.colormaps["YlGnBu"]
        colors["Kraken2 mapping"] = rates.map(lambda value: mpl.colors.to_hex(mapping_cmap(mapping_norm(value))))
    if pathway_signal is not None:
        signal = pd.to_numeric(pathway_signal.loc[samples], errors="coerce")
        if signal.isna().any() or (signal < 0).any():
            raise ValueError("Pathway-assigned signal annotation contains missing or negative values.")
        pathway_norm = mpl.colors.Normalize(vmin=float(signal.min()), vmax=float(signal.max()))
        pathway_cmap = mpl.colormaps["YlOrRd"]
        colors["Pathway signal"] = signal.map(lambda value: mpl.colors.to_hex(pathway_cmap(pathway_norm(value))))
    return colors, depth_norm, mapping_norm, pathway_norm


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


def add_read_depth_legend(grid: sns.matrix.ClusterGrid, norm: object) -> None:
    cmap = mpl.colormaps["magma"]
    sm = ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cax = grid.fig.add_axes([0.82, 0.845, 0.14, 0.018])
    cbar = grid.fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.ax.set_title("Read depth (log10 pairs)", fontsize=7, pad=3)
    cbar.ax.tick_params(labelsize=6, length=2, pad=1)


def add_mapping_rate_legend(grid: sns.matrix.ClusterGrid, norm: object) -> None:
    cmap = mpl.colormaps["YlGnBu"]
    sm = ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cax = grid.fig.add_axes([0.82, 0.805, 0.14, 0.018])
    cbar = grid.fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.ax.set_title("Kraken2 classified reads", fontsize=7, pad=3)
    cbar.ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0, decimals=0))
    cbar.ax.tick_params(labelsize=6, length=2, pad=1)


def add_pathway_signal_legend(grid: sns.matrix.ClusterGrid, norm: object) -> None:
    cmap = mpl.colormaps["YlOrRd"]
    sm = ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cax = grid.fig.add_axes([0.82, 0.765, 0.14, 0.018])
    cbar = grid.fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.ax.set_title("Pathway-assigned signal (%)", fontsize=7, pad=3)
    cbar.ax.tick_params(labelsize=6, length=2, pad=1)


def make_figure2(species: pd.DataFrame, metadata: pd.DataFrame, outdir: Path) -> dict[str, object]:
    samples = [sample for sample in species.columns if sample in metadata.index]
    if len(samples) != 136:
        raise ValueError(f"Figure 2 expected 136 matched samples, found {len(samples)}")
    species = species.loc[:, samples]
    top = species.mean(axis=1).sort_values(ascending=False).head(30).index
    plot = species.loc[top, samples]
    colors, _, _, _ = annotation_colors(metadata, samples)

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
        "Fig. 2",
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


def make_figure10(
    pathways: pd.DataFrame,
    metadata: pd.DataFrame,
    mapping_path: Path,
    outdir: Path,
    read_depth: pd.Series | None = None,
    mapping_rate: pd.Series | None = None,
    pathway_signal: pd.Series | None = None,
) -> dict[str, object]:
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
    ax.set_xlabel(r"MetaCyc pathway abundance, $\log_{10}(\mathrm{CPM} + 1)$")
    ax.set_ylabel("Pathway")
    ax.set_title("Fig. 10a", loc="left", fontweight="bold", fontsize=10)
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.5)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save_figure(fig, outdir / "Figure_10a_LRTI136_top_level_pathways")
    plt.close(fig)

    log_pathways = np.log10(pathways + 1)
    top = log_pathways.mean(axis=1).sort_values(ascending=False).head(30).index
    plot = log_pathways.loc[top, samples]
    colors, depth_norm, mapping_norm, pathway_norm = annotation_colors(
        metadata, samples, read_depth, mapping_rate, pathway_signal
    )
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
    if depth_norm is not None:
        add_read_depth_legend(grid, depth_norm)
    if mapping_norm is not None:
        add_mapping_rate_legend(grid, mapping_norm)
    if pathway_norm is not None:
        add_pathway_signal_legend(grid, pathway_norm)
    grid.fig.suptitle(
        "Fig. 10b",
        x=0.02,
        y=1.01,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    base = outdir / "Figure_10b_LRTI136_top_detailed_pathways_heatmap"
    save_cluster_grid(grid, base)
    if read_depth is not None:
        clustered_samples = [samples[i] for i in grid.dendrogram_col.reordered_ind]
        pd.DataFrame(
            {
                "cluster_position": range(1, len(clustered_samples) + 1),
                "sample": clustered_samples,
                "clean_read_pairs": [read_depth.loc[sample] for sample in clustered_samples],
            }
        ).to_csv(
            outdir / "Figure_10b_LRTI136_clustered_sample_order_read_depth.tsv",
            sep="\t",
            index=False,
        )
    plt.close(grid.fig)

    top_table = plot.copy()
    top_table.insert(0, "pathway", top_table.index)
    top_table.to_csv(f"{base}_data.tsv", sep="\t", index=False)
    if read_depth is not None:
        read_depth.loc[samples].rename("clean_read_pairs").to_csv(
            outdir / "Figure_10b_LRTI136_read_depth_annotation.tsv", sep="\t", header=True
        )
    if mapping_rate is not None:
        mapping_rate.loc[samples].rename("kraken2_mapping_rate").to_csv(
            outdir / "Figure_10b_LRTI136_kraken2_mapping_annotation.tsv", sep="\t", header=True
        )
    if pathway_signal is not None:
        pathway_signal.loc[samples].rename("pathway_assigned_signal_percent").to_csv(
            outdir / "Figure_10b_LRTI136_pathway_signal_annotation.tsv", sep="\t", header=True
        )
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
    parser.add_argument(
        "--read-depth",
        type=Path,
        help="Optional CSV with sample and read_pairs columns for the heatmap annotation bar.",
    )
    parser.add_argument(
        "--figure10-only",
        action="store_true",
        help="Regenerate only Figure 10 outputs and leave Figure 2 unchanged.",
    )
    parser.add_argument(
        "--kraken2-rates",
        type=Path,
        help="Kraken2 report directory or CSV with sample and mapping_rate/classified_reads/total_reads.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    metadata = load_metadata(args.metadata)
    species = load_species(args.species)
    pathways = load_pathways(args.pathways)
    read_depth = None
    if args.read_depth:
        depth_table = pd.read_csv(args.read_depth)
        if not {"sample", "read_pairs"}.issubset(depth_table.columns):
            raise ValueError("--read-depth must contain sample and read_pairs columns.")
        depth_table["sample"] = depth_table["sample"].map(clean_sample_id)
        read_depth = (
            pd.to_numeric(depth_table.drop_duplicates("sample").set_index("sample")["read_pairs"], errors="coerce")
        )
    mapping_rate = None
    if args.kraken2_rates:
        mapping_rate = load_kraken2_mapping_rates(args.kraken2_rates)
    # HUMAnN CPM is scaled per million; convert the summed pathway CPM to a
    # percentage-like pathway-assigned signal for the annotation bar.
    pathway_signal = pathways.sum(axis=0) / 10_000.0
    fig2 = None if args.figure10_only else make_figure2(species, metadata, args.outdir)
    fig10 = make_figure10(
        pathways, metadata, args.top_level_map, args.outdir, read_depth, mapping_rate, pathway_signal
    )
    rows = []
    if fig2 is not None:
        rows.append({"figure": "Figure 2", "n_samples": fig2["n_samples"], "n_features": fig2["n_species"]})
    rows.extend(
        [
            {"figure": "Figure 10A", "n_samples": fig10["n_samples"], "n_features": fig10["n_top_level_categories"]},
            {"figure": "Figure 10B", "n_samples": fig10["n_samples"], "n_features": fig10["n_detailed_pathways"]},
        ]
    )
    pd.DataFrame(rows).to_csv(args.outdir / "Figures_2_10_LRTI136_QA_summary.tsv", sep="\t", index=False)
    print(f"Figure 2 written to {args.outdir}")
    print(f"Figure 10 written to {args.outdir}")


if __name__ == "__main__":
    main()
