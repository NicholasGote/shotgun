# Current figure validation

Validated on 2026-12-01 against the local final 136-sample species matrix.

## Inputs

- `data/interim/table_reads_confidence_0.5_relab_filtered.csv`
- `results_LRTI136/metadata/analysis_metadata_LRTI136.csv`
- `results_LRTI136/mag/tables/bin_sum_tax_LRTI136.csv` (palette construction)
- `results_LRTI136/species/diversity/species_bray_pcoa_LRTI136.tsv`
  (the focused Figure 4 rerun uses the original matched sample order and metadata)

These input files are not included in the public repository.

## Figure 1 and Figure 3

Each of the 136 columns in the 244-species input sums to 1. Relative
abundance uses all retained species within each sample. Means include zeros.
The top species are selected after calculating means; selecting displayed
species does not change the denominator.

Figure 1a: top 30 species together, 93.538154%; remaining 214 retained
species, 6.461846%. Unclassified-read abundance cannot be recovered from
this normalized matrix and is not reported as zero.

Figure 1 prevalence uses relative abundance >=0.1%. The matrix has no values
exactly equal to 0.1%, so harmonizing the figure and export code at the
boundary does not change the present results.

Figure 3 combines non-top-ten species by summing within each sample, then
averaging across samples. The independent validator checks every displayed
segment against the source matrix, top-ten membership and totals of 100%.

| Group | Others (%) |
|---|---:|
| Ambulatory | 20.796515 |
| Hospitalised | 20.350801 |
| 0-6M | 23.739154 |
| 7-12M | 6.672816 |
| >12M | 7.532860 |

Figure 3 uses age bins [0,180), [180,365), [365,infinity). Figure 4 retains
its original age groups (<=182, 183-365, >365 days). These cut points differ
between the existing analyses; the present audit preserves them and does
not claim identical age-group membership across figures.

The fixed palette is stored in `config/manuscript_taxon_colors.csv`.
Regenerating the palette reproduces the current palette exactly, including
brown viral genera. PDF/PNG files in `figures/final/` are the current exports.

## Figure 4

Bray-Curtis PERMANOVA uses `adonis2(..., by="margin")`, 999 permutations,
and seed 136. Each factor is tested conditional on the other model term.

| Factor | Adjustment | R2 | F | P |
|---|---|---:|---:|---:|
| Age group | Hospitalization | 0.0310057 | 2.1344256 | 0.007 |
| Hospitalization | Age in days | 0.00486925 | 0.6747135 | 0.743 |

Earlier whole-model P values must not be interpreted as adjusted
factor-specific tests. The core species diversity pipeline now uses the
same marginal test and seed as the focused rerun.

## Scope

Figure 1/3 exported numbers were independently recalculated, and Figure 4
PERMANOVA was rerun locally. Figure 5/6 and Figure 2/10 plotting scripts
were synchronized from the current local versions; their complete analyses
were not rerun in this audit. Raw-read processing, assembly, MAG annotation
and other HPC analyses were not rerun. This validation does not establish
that all manuscript analyses have been reproduced end to end.
