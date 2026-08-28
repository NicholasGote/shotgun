# Reproduction guide

This repository contains the analysis code for the final 136-sample LRTI
analysis set. It is designed so that the public repository can be cloned
without exposing raw reads, participant-linked metadata or local HPC paths.

## 1. Set up the environment

```bash
conda env create -f environment.yml
conda activate wmgs-ltri136
cp config/paths.example.env config/paths.local.env
```

Edit `config/paths.local.env` with approved input locations. The local file is
ignored by Git.

## 2. Required inputs

The final downstream analyses require:

- a 136-sample species relative-abundance table;
- the approved JCVI metadata table;
- the all-sample HUMAnN pathway table, which is restricted to the same 136
  LRTI samples by `scripts/pipeline/functional/18_prepare_ltri136_pathway_table.R`;
- MaAsLin2 output when an association figure is regenerated;
- existing MAG summaries and a source tree for MAG-specific outputs.

The files are not bundled because they contain participant-linked sample IDs,
are large, or require controlled access. Their required columns and provenance
are described in `docs/DATA_AVAILABILITY.md`.

## 3. Final 136-sample rerun on HPC

From the repository root, activate the existing site-specific environment and
submit the combined job:

```bash
sbatch scripts/slurm/35_run_final_ltri136_pipeline.sbatch
```

Set `PROJECT_ROOT` if the checkout is not at the default path:

```bash
PROJECT_ROOT=/path/to/metagenomics_pipelines \
  sbatch scripts/slurm/35_run_final_ltri136_pipeline.sbatch
```

This job does not rerun Kraken2, raw-read QC, assembly, binning or phylogenetic
inference. It audits metadata, reruns downstream species/functional analyses,
prunes the existing MAG tree, and regenerates the final pipeline outputs.

## 4. Regenerate the publication figures

For the Python figures, run from the repository root after the approved input
tables are available:

```bash
python scripts/figures/43_generate_ltri136_figures_2_10.py
python scripts/figures/44_restyle_ltri136_figure5.py
```

For the R species figures and the Figure 7 iTOL annotation package, use the
combined Slurm job or the command-line arguments documented in each script.

Every figure script writes vector and high-resolution raster outputs where
appropriate, plus source-data tables or audit files. The output directory is
`results_LRTI136/final_manuscript_figures/`.

## 5. Reproduction record

For each release, record the commit or tag, input-file checksums, software
environment, sample count, exclusions, and output file list. Do not upload
raw reads, participant-level metadata, barcode maps, or private logs to GitHub.
