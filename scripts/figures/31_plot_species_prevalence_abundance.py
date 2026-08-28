#!/usr/bin/env python3
"""
Create a prevalence-abundance bubble plot for the manuscript final analysis pipeline.

This addresses the collaborator request to replace separate "top abundance" and
"top prevalence" barplots with one figure showing both dimensions.

Expected relative-abundance table:
  rows = species/features
  columns = samples
  values = relative abundance as proportions (0-1) or percentages (0-100)
"""

from __future__ import annotations

import argparse
from pathlib import Path

pd = None
np = None
plt = None


def load_dependencies() -> None:
    global pd, np, plt
    try:
        import matplotlib.pyplot as _plt
        import numpy as _np
        import pandas as _pd
    except ImportError as exc:
        raise SystemExit(
            "Missing Python dependency. Install pandas, numpy, and matplotlib "
            "in the environment where you run this script."
        ) from exc
    pd = _pd
    np = _np
    plt = _plt


def read_feature_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    return df


def load_group_table(path: Path | None, feature_col: str, group_col: str) -> pd.Series:
    if path is None:
        return pd.Series(dtype=str)
    group_df = pd.read_csv(path)
    missing = {feature_col, group_col} - set(group_df.columns)
    if missing:
        raise ValueError(f"Missing columns in group table: {', '.join(sorted(missing))}")
    return group_df.drop_duplicates(feature_col).set_index(feature_col)[group_col].astype(str)


def scale_abundance(values: pd.Series) -> pd.Series:
    """Return values as percentages for plotting."""
    vmax = values.max()
    if vmax <= 1.0:
        return values * 100.0
    return values


def build_summary(df: pd.DataFrame, prevalence_cutoff: float, top_n: int) -> pd.DataFrame:
    mean_abundance = df.mean(axis=1)
    prevalence = (df > prevalence_cutoff).sum(axis=1) / df.shape[1]
    detected_n = (df > prevalence_cutoff).sum(axis=1)

    summary = pd.DataFrame(
        {
            "feature": df.index.astype(str),
            "mean_relative_abundance": mean_abundance.values,
            "mean_relative_abundance_percent": scale_abundance(mean_abundance).values,
            "prevalence": prevalence.values,
            "prevalence_percent": prevalence.values * 100.0,
            "detected_sample_count": detected_n.values,
            "total_sample_count": df.shape[1],
        }
    )
    summary = summary.sort_values("mean_relative_abundance", ascending=False).head(top_n)
    return summary.reset_index(drop=True)


def plot_bubble(
    summary: pd.DataFrame,
    out_prefix: Path,
    group_col: str = "group",
    label_top: int = 15,
    title: str = "",
) -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 10,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.8,
        }
    )

    groups = summary[group_col].fillna("Unclassified").astype(str)
    unique_groups = sorted(groups.unique())
    cmap = plt.get_cmap("tab20")
    colors = {g: cmap(i % cmap.N) for i, g in enumerate(unique_groups)}

    y = summary["mean_relative_abundance_percent"].to_numpy()
    x = summary["prevalence_percent"].to_numpy()
    sizes = 40 + 760 * np.sqrt(np.maximum(y, 0) / max(y.max(), 1e-12))

    fig, ax = plt.subplots(figsize=(7.2, 5.8))
    for group in unique_groups:
        idx = groups == group
        ax.scatter(
            x[idx],
            y[idx],
            s=sizes[idx],
            color=colors[group],
            alpha=0.78,
            edgecolor="black",
            linewidth=0.35,
            label=group,
        )

    label_df = summary.sort_values("mean_relative_abundance", ascending=False).head(label_top)
    for i, row in label_df.iterrows():
        ax.annotate(
            row["feature"],
            (row["prevalence_percent"], row["mean_relative_abundance_percent"]),
            xytext=(4, 3),
            textcoords="offset points",
            fontsize=8,
            fontstyle="italic",
            color="black",
        )

    ax.set_xlabel("Prevalence across samples (%)")
    ax.set_ylabel("Mean relative abundance (%)")
    ax.set_xlim(left=-2, right=102)
    ax.set_ylim(bottom=0)
    if title:
        ax.set_title(title)
    ax.grid(True, linewidth=0.35, color="0.86")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    if len(unique_groups) <= 16:
        ax.legend(
            title=group_col.replace("_", " ").title(),
            frameon=False,
            bbox_to_anchor=(1.02, 1),
            loc="upper left",
            fontsize=8,
            title_fontsize=9,
        )

    fig.tight_layout()
    fig.savefig(out_prefix.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--relab", required=True, type=Path, help="Species relative-abundance CSV.")
    parser.add_argument("--outdir", required=True, type=Path, help="Output directory.")
    parser.add_argument("--top-n", type=int, default=50, help="Top N by mean relative abundance.")
    parser.add_argument(
        "--prevalence-cutoff",
        type=float,
        default=1e-5,
        help="Abundance threshold used to call a species present.",
    )
    parser.add_argument("--group-table", type=Path, help="Optional feature group table, e.g. phylum.")
    parser.add_argument("--feature-col", default="feature", help="Feature column in group table.")
    parser.add_argument("--group-col", default="phylum", help="Group/color column in group table.")
    parser.add_argument("--label-top", type=int, default=15, help="Number of species labels to draw.")
    parser.add_argument(
        "--title",
        default="Prevalence and mean abundance of the 50 most abundant species",
    )
    args = parser.parse_args()
    load_dependencies()

    args.outdir.mkdir(parents=True, exist_ok=True)
    df = read_feature_table(args.relab)
    summary = build_summary(df, args.prevalence_cutoff, args.top_n)

    groups = load_group_table(args.group_table, args.feature_col, args.group_col)
    if not groups.empty:
        summary[args.group_col] = summary["feature"].map(groups).fillna("Unclassified")
    else:
        summary[args.group_col] = "Species"

    table_path = args.outdir / "prevalence_abundance_bubble_table.csv"
    summary.to_csv(table_path, index=False)

    plot_bubble(
        summary=summary,
        out_prefix=args.outdir / "prevalence_abundance_bubble",
        group_col=args.group_col,
        label_top=args.label_top,
        title=args.title,
    )
    print(f"Wrote {table_path}")
    print(f"Wrote {args.outdir / 'prevalence_abundance_bubble.png'}")


if __name__ == "__main__":
    main()
