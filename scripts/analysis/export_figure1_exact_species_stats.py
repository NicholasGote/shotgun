#!/usr/bin/env python3
"""Export exact abundance and prevalence values for Figure 1a and 1b species."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SPECIES = ROOT / "data/interim/table_reads_confidence_0.5_relab_filtered.csv"
FIGURES = ROOT / "results_LRTI136/final_manuscript_figures"
OUT = FIGURES / "Figure_1_exact_species_stats_LRTI136"
SUMMARY_OUT = FIGURES / "Figure_1a_other_unassigned_summary_LRTI136"


def main() -> None:
    table = pd.read_csv(SPECIES, index_col=0)
    table.columns = table.columns.astype(str)
    table = table.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    n_samples = table.shape[1]

    rows = []
    for panel, filename in [
        ("Figure 1a", "Figure_1a_LRTI136_top_abundant_species_data.csv"),
        ("Figure 1b", "Figure_1b_LRTI136_top_prevalent_species_data.csv"),
    ]:
        panel_data = pd.read_csv(FIGURES / filename)
        for rank, species in enumerate(panel_data["species"], start=1):
            values = table.loc[species]
            rows.append(
                {
                    "figure_panel": panel,
                    "rank_in_panel": rank,
                    "species": species,
                    "genus": panel_data.loc[panel_data["species"] == species, "genus"].iloc[0],
                    "mean_relative_abundance_percent": values.mean() * 100,
                    "prevalence_threshold": ">=0.1% relative abundance",
                    "prevalence_samples_ge_0.1pct": int((values >= 0.001).sum()),
                    "prevalence_percent_ge_0.1pct": (values >= 0.001).mean() * 100,
                    "any_positive_samples": int((values > 0).sum()),
                    "any_positive_percent": (values > 0).mean() * 100,
                    "n_samples": n_samples,
                }
            )

    output = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(f"{OUT}.csv", index=False, float_format="%.6f")
    output.to_csv(f"{OUT}.tsv", sep="\t", index=False, float_format="%.6f")

    # The input is a closed relative-abundance table: each sample sums to 1.
    # Report the Figure 1a top-30 remainder separately from the numerical
    # residual, which is not an estimate of raw unassigned reads.
    top30 = pd.read_csv(
        FIGURES / "Figure_1a_LRTI136_top_abundant_species_data.csv"
    )["species"].tolist()
    top30 = [species for species in top30 if species in table.index]
    top30_mean = table.loc[top30].sum(axis=0).mean() * 100
    other_mean = table.drop(index=top30).sum(axis=0).mean() * 100
    summary = pd.DataFrame(
        [
            {
                "component": "Figure 1a top 30 species",
                "n_species": len(top30),
                "mean_relative_abundance_percent": top30_mean,
                "interpretation": "Species included in Figure 1a",
            },
            {
                "component": "All other species in the normalized table",
                "n_species": int(table.shape[0] - len(top30)),
                "mean_relative_abundance_percent": other_mean,
                "interpretation": "Species in the table but outside the Figure 1a top 30",
            },
            {
                "component": "Unassigned/unclassified reads",
                "n_species": None,
                "mean_relative_abundance_percent": None,
                "interpretation": "Not available from normalized species table; requires original Kraken2 reports. Do not report as zero.",
            },
        ]
    )
    summary.to_csv(f"{SUMMARY_OUT}.csv", index=False, float_format="%.6f")
    summary.to_csv(f"{SUMMARY_OUT}.tsv", sep="\t", index=False, float_format="%.6f")
    with Path(f"{OUT}_README.txt").open("w") as handle:
        handle.write("Figure 1a/1b exact species statistics for the final 136-sample table.\n")
        handle.write("Current Figure 1 prevalence uses relative abundance >=0.1%.\n")
        handle.write("any_positive_* columns show the older >0 detection rule for comparison.\n")
        handle.write("The old values 103/136 and 69/136 for C. pseudodiphtheriticum and C. propinquum correspond to any-positive detection, not the current >=0.1% prevalence rule.\n")
        handle.write("The separate Figure 1a summary reports other retained species. Unassigned reads cannot be estimated from this normalized table and must not be reported as zero.\n")
    print(f"Wrote {OUT}.csv")
    print(f"Wrote {OUT}.tsv")
    print(f"Wrote {SUMMARY_OUT}.csv")
    print(f"Wrote {SUMMARY_OUT}.tsv")


if __name__ == "__main__":
    main()
