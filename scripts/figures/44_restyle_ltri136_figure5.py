#!/usr/bin/env python3
"""Create a publication-style effect-size plot for the final 136-sample Figure 5."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "results_LRTI136/final_manuscript_figures/Figure_5_LRTI136_hospitalization_MaAsLin2_data.tsv"
OUT = ROOT / "results_LRTI136/final_manuscript_figures/Figure_5_LRTI136_hospitalization_MaAsLin2"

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

POSITIVE = "#0072B2"
NEGATIVE = "#D55E00"
GRID = "#D9E2E8"


def save_figure(fig: mpl.figure.Figure) -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{OUT}.svg", bbox_inches="tight")
    fig.savefig(f"{OUT}.pdf", bbox_inches="tight")
    fig.savefig(f"{OUT}.png", dpi=600, bbox_inches="tight")
    fig.savefig(f"{OUT}.tiff", dpi=600, bbox_inches="tight")


def main() -> None:
    data = pd.read_csv(DATA, sep="\t")
    data["coef"] = pd.to_numeric(data["coef"], errors="coerce")
    data["stderr"] = pd.to_numeric(data["stderr"], errors="coerce")
    data["qval"] = pd.to_numeric(data["qval"], errors="coerce")
    data["full_species"] = (
        data["species"].astype(str)
        .str.replace(r"\s+", " ", regex=True)
        .str.strip()
        .str.replace(r"\bsp\s+", "sp. ", regex=True)
    )
    data["ci_low"] = data["coef"] - 1.96 * data["stderr"]
    data["ci_high"] = data["coef"] + 1.96 * data["stderr"]
    data = data.sort_values("coef", ascending=True).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(8.2, 4.7))
    y = range(len(data))
    for i, row in data.iterrows():
        colour = POSITIVE if row["coef"] >= 0 else NEGATIVE
        ax.errorbar(
            row["coef"],
            i,
            xerr=[[row["coef"] - row["ci_low"]], [row["ci_high"] - row["coef"]]],
            fmt="o",
            markersize=6,
            markerfacecolor=colour,
            markeredgecolor="white",
            markeredgewidth=0.8,
            ecolor=colour,
            elinewidth=1.5,
            capsize=3,
            zorder=3,
        )

    x_min = min(data["ci_low"].min(), 0)
    x_max = max(data["ci_high"].max(), 0)
    span = x_max - x_min
    pad = span * 0.08
    ax.set_xlim(x_min - pad, x_max + pad * 2.3)
    label_x = x_max + pad * 0.45
    for i, row in data.iterrows():
        ax.text(label_x, i, f"q = {row['qval']:.3f}", va="center", ha="left", fontsize=8, color="#263238")

    ax.axvline(0, color="#263238", linewidth=1.0, zorder=1)
    ax.axhline(-0.5, color=GRID, linewidth=0.6)
    ax.set_yticks(list(y))
    ax.set_yticklabels(data["full_species"].tolist(), fontstyle="italic")
    ax.set_xlabel("MaAsLin2 coefficient (Hospitalised vs Ambulatory; adjusted for age)")
    ax.set_ylabel("")
    ax.set_title(
        "Figure 5. Age-adjusted hospitalization associations",
        loc="left",
        fontsize=10,
        fontweight="bold",
        pad=16,
    )
    ax.grid(axis="x", color=GRID, linewidth=0.55)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save_figure(fig)
    plt.close(fig)


if __name__ == "__main__":
    main()
