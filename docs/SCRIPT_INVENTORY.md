# Script inventory

Script numbers follow the analysis sequence described in the manuscript Methods.
Scripts are grouped by analysis stage and cover the final 136-sample workflow,
quality control, figures and Slurm execution.

| Manuscript analysis | Scripts | Check |
| --- | --- | --- |
| Whole metagenome sequencing, QC and host removal | `01_read_qc_and_host_depletion.sh` | Corresponds to MetaWRAP `read_qc`, Trimmomatic and Bowtie2 host depletion. |
| Kraken2 reference database | `scripts/pipeline/kraken2_database/01_build_custom_kraken2_database.sh`, `02_add_study_mags_to_kraken2_database.sh` | Correspond to the custom Kraken2 database combining standard references with study MAGs. |
| Taxonomic annotation and profiling | `02_kraken2_read_taxonomic_profiling.py`, `kraken2_command_line_arguments.py`, `03_filter_kraken2_species_abundance.py` | Correspond to Kraken2, human-read reclassification, Bracken counts and relative-abundance filtering. |
| Species composition and diversity | `04_plot_species_composition_by_age_and_hospitalization.py` to `06_species_alpha_beta_diversity.R` | The final diversity script is LRTI136-only and produces sample audits, alpha diversity, age/hospitalisation-adjusted PERMANOVA and PCoA. |
| Species differential abundance | `07_species_maaslin2_age_and_hospitalization.R`, `08_species_maaslin2_additional_covariates.R`, `09_plot_species_maaslin2_associations.R` | Correspond to the LRTI-only MaAsLin2 age/hospitalization and risk-factor models. |
| FTD agreement and cross-taxon associations | `09a_same_species_ftd_agreement_heatmap.py`, `09b_cross_taxon_maaslin2_age_adjusted.R` | Produces the same-species detection agreement heatmap and age-adjusted cross-taxon MaAsLin2 results. |
| HUMAnN functional profiling | `10_run_humann3_functional_profiling.sh` to `17_pathway_alpha_diversity_maaslin2.R` | Existing HUMAnN outputs are restricted to LRTI136 before final pathway diversity and MaAsLin2 analyses. |
| Single-sample MAG reconstruction | `scripts/pipeline/mag_reconstruction/01_single_sample_metawrap_assembly.sh` to `08_annotate_mag_genes_with_deeparg.sh`, with `05_assign_mag_taxonomy_with_gtdbtk.py` | Correspond to MetaWRAP assembly, binning/refinement/reassembly, CheckM-based MAG selection, GTDB-Tk annotation, Prodigal and DeepARG. The taxonomy collector is Python despite the historical script numbering. |
| MAG phylogeny and ARG summaries | `18_annotate_mag_antimicrobial_resistance_genes.py` to `23_annotate_putative_novel_mag_species.py` | Correspond to ARG summary tables/figures, MAG phylogeny, tree annotation and ANI-based species assessment. |
| Read-count summaries | `scripts/pipeline/qc/01_summarize_clean_read_counts.py`, `31_count_raw_and_clean_fastq_reads.py`, `32_run_read_filtering_statistics.sbatch` | Computes clean-read summaries and, when raw FASTQs are available, raw-to-clean retention. |
| Figure generation | `scripts/figures/31_plot_species_prevalence_abundance.py`, `scripts/figures/32_generate_final_manuscript_figures.R`, `scripts/figures/33_run_final_manuscript_figures.sh` | Generates the final manuscript figure set. |
| Functional technical QC | `scripts/pipeline/qc/02_check_pathway_read_depth_dependence.py`, `scripts/pipeline/qc/04_reproduce_analysis_tables_and_qc.py` | Quantifies read-depth dependence of pathway richness and total pathway abundance. |
| MAG/ARG catalogue and tree | `scripts/pipeline/qc/03_check_mag_arg_count_consistency.py`, `scripts/pipeline/mag_reconstruction/09_prepare_ltri136_mag_catalogue.py`, `scripts/pipeline/mag_arg/25_prune_mag_phylogeny_to_ltri136.py` | Produces the 95-MAG LRTI catalogue, tree-pruning audit and Figure 7 annotations. |
| Analysis metadata | `scripts/pipeline/common/prepare_analysis_metadata.R` | Applies confirmed metadata corrections, derives canonical fields and stops if modeled LRTI metadata remain unknown. |
| LRTI136 functional input | `scripts/pipeline/functional/18_prepare_ltri136_pathway_table.R` | Restricts the existing 147-library HUMAnN pathway table to the audited 136 LRTI samples. |
| MaAsLin2 comparison | `scripts/pipeline/species/10_compare_species_maaslin_versions.R` | Compares model outputs for quality control. |
| Combined HPC pipeline | `scripts/slurm/35_run_final_ltri136_pipeline.sbatch` | Runs the final 136-sample downstream workflow. |

## Known execution notes

- Use `scripts/slurm/35_run_final_ltri136_pipeline.sbatch` for the LRTI136 rerun.
- Core scripts accept documented command-line arguments or environment
  variables; defaults point to the study HPC project root.
- Superseded exploratory scripts are intentionally absent from this publication
  branch. Git history retains their provenance if an audit is required.
