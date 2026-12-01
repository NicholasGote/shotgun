# Shotgun Metagenomics Analysis Pipeline

Reproducible analysis code for the shotgun metagenomics manuscript and its
final 136-sample LRTI analysis set. The repository is organised for code
review, publication and reuse: private inputs are supplied separately, exact
analysis entry points are documented, and figure outputs are mapped to the
scripts that generated them.

## Current manuscript figures

The current Figure 1a-c and Figure 3a-b exports are in `figures/final/` as
PDF and PNG files. Their calculation and the Figure 4 marginal PERMANOVA
results were checked against the local 136-sample source tables. See
`docs/CURRENT_FIGURE_VALIDATION.md` for the commands, results and validation
scope. Use these entry points for the current figures rather than the older
general figure wrapper below.

```bash
Rscript scripts/pipeline/common/build_genus_species_palette.R
Rscript scripts/figures/41_generate_ltri136_final_species_figures.R
python scripts/analysis/export_figure1_exact_species_stats.py
Rscript scripts/analysis/audit_figure4_permanova.R
python scripts/analysis/verify_figure1234_consistency.py
```

These commands require the approved species table, final metadata, MAG
summary and existing Figure 4 ordination table at the paths documented in
the validation note. Study inputs are supplied separately.

## Repository layout

- `environment.yml`: conda environment specification for table-based analyses
  and publication figures.
- `config/paths.example.env`: template for approved local or HPC inputs.
- `scripts/pipeline/`: core taxonomic, species, MAG/ARG and HUMAnN workflows.
- `scripts/pipeline/qc/`: analysis quality-control and summary scripts.
- `scripts/figures/`: scripts used to redraw manuscript figures.
- `scripts/slurm/`: HPC/Slurm wrappers, including raw-read filtering summaries.
- `results_LRTI136/final_manuscript_figures/`: approved figure exports when
  included in a release; participant-level source tables remain excluded by
  default.
- `docs/`: reproduction guide, script inventory and data-release plan.

## Quick start

Create the reproducible downstream environment:

```bash
conda env create -f environment.yml
conda activate wmgs-ltri136
```

Run the final 136-sample rerun on the HPC with the site-specific environment:

```bash
sbatch scripts/slurm/35_run_final_ltri136_pipeline.sbatch
```

For table-based checks on an approved input directory:

```bash
python3 scripts/pipeline/qc/04_reproduce_analysis_tables_and_qc.py \
  --input-dir /path/to/approved_interim_tables \
  --outdir results/final_pipeline
```

To redraw the final pipeline figures:

```bash
bash scripts/figures/33_run_final_manuscript_figures.sh \
  /path/to/approved_interim_tables \
  results/figures \
  /path/to/maaslin2/all_results.tsv
```

The third argument is optional. Omit it when no MaAsLin2 associations pass the
selected reporting threshold.

The role and current status of every retained script is listed in
`docs/SCRIPT_INVENTORY.md`.

The exact script-to-analysis mapping is in `docs/SCRIPT_INVENTORY.md`; the
release manifest is in `docs/PUBLIC_RELEASE_MANIFEST.tsv`. Superseded
exploratory scripts are not part of the recommended reproduction path.

## Data access and publication

Raw reads, participant-level metadata, barcode-linked tables, private MAG
resources and working Word manuscripts are not stored in this repository.
Before making the repository public or creating a release, review
`docs/DATA_AVAILABILITY.md`, then add the latest metadata filename and the
approved controlled-access procedure.

The current data and code release plan is documented in
`docs/DATA_AVAILABILITY.md`.

## Citation

Update `CITATION.cff` with the final manuscript title, authors, version and
licence before the manuscript is submitted or accepted.
