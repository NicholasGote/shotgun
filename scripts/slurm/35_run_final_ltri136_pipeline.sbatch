#!/bin/bash
#SBATCH --job-name=wmgs_final_pipeline
#SBATCH --output=logs/wmgs_final_pipeline_%j.out
#SBATCH --error=logs/wmgs_final_pipeline_%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G

set -euo pipefail
ROOT="${PROJECT_ROOT:-/path/to/metagenomics_pipelines}"
cd "${ROOT}"
mkdir -p logs results_LRTI136

Rscript scripts/pipeline/common/prepare_analysis_metadata.R \
  --project-root "${ROOT}" \
  --output "${ROOT}/results_LRTI136/metadata/analysis_metadata_LRTI136.csv" \
  --audit "${ROOT}/results_LRTI136/metadata/analysis_metadata_audit.tsv"

METADATA="${ROOT}/results_LRTI136/metadata/analysis_metadata_LRTI136.csv"
SPECIES="${ROOT}/kraken2_reads_0.5/table_reads_confidence_0.5_relab_filtered.csv"

Rscript scripts/pipeline/species/06_species_alpha_beta_diversity.R \
  --project-root "${ROOT}" --input "${SPECIES}" --metadata "${METADATA}"
Rscript scripts/pipeline/species/07_species_maaslin2_age_and_hospitalization.R \
  --project-root "${ROOT}" --abundance "${SPECIES}" --metadata "${METADATA}" \
  --output "${ROOT}/results_LRTI136/species/maaslin2_age_hospitalization"
Rscript scripts/pipeline/species/10_compare_species_maaslin_versions.R \
  --project-root "${ROOT}" \
  --new "${ROOT}/results_LRTI136/species/maaslin2_age_hospitalization/hospitalization_adjusted_for_age/all_results.tsv"
Rscript scripts/pipeline/species/08_species_maaslin2_additional_covariates.R \
  --project-root "${ROOT}" --abundance "${SPECIES}" --metadata "${METADATA}" \
  --output "${ROOT}/results_LRTI136/species/maaslin2_risk_factors"
Rscript scripts/pipeline/species/09b_cross_taxon_maaslin2_age_adjusted.R \
  --project-root "${ROOT}" --abundance "${SPECIES}" --metadata "${METADATA}" \
  --output "${ROOT}/results_LRTI136/species/cross_taxon_age_adjusted"

Rscript scripts/pipeline/species/09a_same_species_ftd_agreement_heatmap.R \
  --abundance "${SPECIES}" \
  --metadata "${METADATA}" \
  --output-dir "${ROOT}/results_LRTI136/species/agreement"

Rscript scripts/pipeline/common/build_genus_species_palette.R \
  --project-root "${ROOT}" \
  --output "${ROOT}/results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv"

Rscript scripts/pipeline/functional/18_prepare_ltri136_pathway_table.R \
  --project-root "${ROOT}" --metadata "${METADATA}"
PATHWAYS="${ROOT}/results_LRTI136/functional/all_samples_pathabundance_cpm_LRTI136.tsv"
Rscript scripts/pipeline/functional/15_pathway_beta_diversity.R \
  --project-root "${ROOT}" --input "${PATHWAYS}" --metadata "${METADATA}"
Rscript scripts/pipeline/functional/16_pathway_maaslin2_age_and_hospitalization.R \
  --project-root "${ROOT}" --input "${PATHWAYS}" --metadata "${METADATA}"
Rscript scripts/pipeline/functional/17_pathway_alpha_diversity_maaslin2.R \
  --project-root "${ROOT}" --input "${PATHWAYS}" --metadata "${METADATA}"
Rscript scripts/pipeline/qc/02_check_pathway_read_depth_dependence.R \
  --pathways "${PATHWAYS}" --metadata "${METADATA}" \
  --outdir "${ROOT}/results_LRTI136/functional/read_depth_qc"

bash scripts/figures/33_run_final_manuscript_figures.sh \
  "${ROOT}/data/interim" "${ROOT}/results_LRTI136/figures" \
  "${ROOT}/results_LRTI136/species/maaslin2_age_hospitalization/hospitalization_adjusted_for_age/all_results.tsv" \
  "${ROOT}/results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv"

python3 scripts/pipeline/mag_arg/21_annotate_mag_phylogeny.py \
  --input "${ROOT}/results_LRTI136/mag/tables/bin_ARG_species_summary_LRTI136.csv" \
  --output-dir "${ROOT}/results_LRTI136/mag/phylogeny/itol_annotations" \
  --color-map "${ROOT}/results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv" \
  --exclude-arg-type unclassified \
  --label-dictionary "${ROOT}/results_LRTI136/mag/figures/arg_label_dictionary_LRTI136.tsv"

Rscript scripts/pipeline/mag_arg/24_plot_ltri136_mag_arg_results.R \
  --project-root "${ROOT}" \
  --output "${ROOT}/results_LRTI136/mag/figures"
