#!/usr/bin/env python3
"""Compare same-species qPCR detection with shotgun detection thresholds."""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.metrics import accuracy_score

PAIRS = {
    "Moraxella catarrhalis": "M_catarrhalis",
    "Haemophilus influenzae": "H_influenzae_spp",
    "Streptococcus pneumoniae": "S_pneumoniae",
    "Staphylococcus aureus": "S_aureus",
    "Klebsiella pneumoniae": "k_pneumoniae",
}
THRESHOLDS = [0, 1e-4, 1e-3, 1e-2, 1e-1]


def clean_id(value):
    return re.sub(r"_1$", "", str(value).strip())


def find_taxon(table, species):
    hits = [c for c in table.columns if c.lower().strip() == species.lower()]
    if not hits:
        genus, epithet = species.lower().split()[:2]
        hits = [c for c in table.columns if genus in c.lower() and epithet in c.lower()]
    if not hits:
        raise ValueError(f"Species not found in abundance table: {species}")
    return table[hits].sum(axis=1)


def resolve_column(table, requested):
    """Return a metadata column while preserving compatibility with lower-case source headers."""
    lookup = {str(column).strip().lower(): column for column in table.columns}
    column = lookup.get(requested.lower())
    if column is None:
        raise ValueError(f"FTD column missing: {requested}")
    return column


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--abundance", required=True, help="Relative abundance CSV: species rows, sample columns")
    p.add_argument("--metadata", required=True, help="Corrected metadata CSV containing FTD Positive/Negative calls")
    p.add_argument("--output-dir", required=True)
    args = p.parse_args()
    out = Path(args.output_dir); out.mkdir(parents=True, exist_ok=True)

    abundance = pd.read_csv(args.abundance, index_col=0).apply(pd.to_numeric, errors="coerce").fillna(0).T
    abundance.index = [clean_id(x) for x in abundance.index]
    abundance = abundance.loc[~abundance.index.duplicated(keep="first")]
    meta = pd.read_csv(args.metadata, dtype={0: str})
    meta.index = [clean_id(x) for x in meta.iloc[:, 0]]
    meta = meta.loc[~meta.index.duplicated(keep="first")]
    hosp_col = "Hospitalization" if "Hospitalization" in meta else "hosp"
    meta = meta[meta[hosp_col].isin(["Ambulatory", "Hospitalised"])]
    common = abundance.index.intersection(meta.index)
    if len(common) != 136:
        raise ValueError(f"Expected 136 matched LRTI samples; found {len(common)}")
    abundance, meta = abundance.loc[common], meta.loc[common]

    rows, heat_rows, labels = [], [], []
    for species, ftd_col in PAIRS.items():
        source_column = resolve_column(meta, ftd_col)
        y = meta[source_column].map({"Positive": 1, "Negative": 0}).dropna().astype(int)
        x = find_taxon(abundance.loc[y.index], species)
        values = []
        for threshold in THRESHOLDS:
            pred = (x > threshold).astype(int)
            agreement = accuracy_score(y, pred)
            rows.append({"species": species, "ftd_target": ftd_col, "threshold": threshold,
                         "agreement": agreement, "n": len(y), "n_ftd_positive": int(y.sum())})
            values.append(agreement)
        heat_rows.append(values); labels.append(species)

    result = pd.DataFrame(rows)
    result.to_csv(out / "same_species_agreement_by_threshold.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    sns.heatmap(np.array(heat_rows), annot=True, fmt=".2f", vmin=0, vmax=1,
                cmap="viridis", linewidths=.5, cbar_kws={"label": "Proportion of samples with matching detection calls"}, ax=ax)
    ax.set_yticklabels([x.replace(" ", "\n", 1) for x in labels], rotation=0, fontstyle="italic")
    ax.set_xticklabels(["Any detected reads", ">0.01%", ">0.1%", ">1%", ">10%"], rotation=0)
    ax.set_xlabel("Shotgun relative-abundance threshold used to call a species present")
    ax.set_ylabel("Species measured by both shotgun sequencing and FTD qPCR")
    fig.tight_layout()
    fig.savefig(out / "same_species_agreement_heatmap.pdf", bbox_inches="tight")
    fig.savefig(out / "same_species_agreement_heatmap.png", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
