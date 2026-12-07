# =============================================================================
# _targets.R  —  Palm Oil Soil Metagenomics pipeline (gold-tier)
#   data/source/*.xlsx + wf_*.html -> bronze -> silver -> gold -> QC/normalize
#   -> Dashboard + Analysis output (alpha/beta/relabund/DA), synchronized with
#   the originally-established Goal A/B/C/D + data_counts structure.
# =============================================================================

library(targets)
library(tarchetypes)

tar_option_set(
  # NOTE: ANCOMBC deliberately excluded here -- tar_option_set's packages
  # are library()'d before ANY target runs, so listing an uninstalled
  # package here would break the whole pipeline, not just the DA target.
  # functions_gold_da.R calls it namespaced (ANCOMBC::ancombc2()), which
  # only requires the package to exist when that specific target runs.
  packages = c("tidyverse", "yaml", "vegan", "patchwork", "permute",
               "igraph", "ggraph", "pheatmap", "ggrepel", "readxl",
               "rvest", "xml2", "phyloseq"),
  format   = "rds"     # default for all targets
)

# load all function files
lapply(list.files("R", pattern = "\\.R$", full.names = TRUE), source)

list(

  # ===== STAGE 1 — metadata_prep (TASK 1: source xlsx -> bronze -> silver) ==
  # The list.files() targets below use cue "always": they have no upstream
  # dependencies, so without it targets never re-lists data/source/ and only
  # re-hashes the files found on the first run -- new batch reports or a new
  # metadata workbook would be silently ignored. Re-listing is cheap;
  # downstream targets still rebuild only if the file set or contents change.
  tar_target(source_metadata_files,
             {
               files <- list.files("data/source", pattern = "_metadata\\.xlsx$",
                                   full.names = TRUE)
               # Excel lock files are not readable metadata workbooks.
               files[!startsWith(basename(files), "~$")]
             },
             format = "file", cue = tar_cue(mode = "always")),

  tar_target(source_metadata_raw, compile_source_metadata(source_metadata_files)),

  tar_target(bronze_metadata, build_bronze_metadata(source_metadata_raw)),
  tar_target(bronze_metadata_csv,
             write_bronze_metadata(bronze_metadata,
                                   "data/bronze/bronze_metadata.csv"),
             format = "file"),

  tar_target(silver_metadata, build_silver_metadata(bronze_metadata)),
  tar_target(silver_metadata_16s_csv,
             write_silver_metadata(silver_metadata$metadata_16s,
                                   "data/silver/silver_metadata_16s.csv"),
             format = "file"),
  tar_target(silver_metadata_its_csv,
             write_silver_metadata(silver_metadata$metadata_its,
                                   "data/silver/silver_metadata_its.csv"),
             format = "file"),

  # ===== STAGE 2 — abundance_matrix_prep (TASK 2: wf html -> bronze -> silver)
  tar_target(wf_html_16s_files,
             list.files("data/source", pattern = "^wf_16s_batch_[0-9]+\\.html$",
                        full.names = TRUE),
             format = "file", cue = tar_cue(mode = "always")),
  tar_target(wf_html_its_files,
             list.files("data/source", pattern = "^wf_its_batch_[0-9]+\\.html$",
                        full.names = TRUE),
             format = "file", cue = tar_cue(mode = "always")),

  tar_target(wf_reports_16s, purrr::map(wf_html_16s_files, parse_wf_report)),
  tar_target(wf_reports_its, purrr::map(wf_html_its_files, parse_wf_report)),

  # ---- bronze: wf run stats ------------------------------------------------
  tar_target(bronze_wf_runs_16s, compile_wf_runs(wf_reports_16s)),
  tar_target(bronze_wf_runs_its, compile_wf_runs(wf_reports_its)),
  tar_target(bronze_wf_runs_16s_csv,
             write_csv_out(bronze_wf_runs_16s, "data/bronze/bronze_wf_runs_16s.csv"),
             format = "file"),
  tar_target(bronze_wf_runs_its_csv,
             write_csv_out(bronze_wf_runs_its, "data/bronze/bronze_wf_runs_its.csv"),
             format = "file"),

  # ---- bronze: abundance matrices (superkingdom/phylum/genus/species) -----
  tar_target(bronze_matrix_16s, compile_bronze_matrices(wf_reports_16s)),
  tar_target(bronze_matrix_its, compile_bronze_matrices(wf_reports_its)),

  tar_target(bronze_matrix_16s_superkingdom_csv,
             write_csv_out(bronze_matrix_16s$superkingdom,
                           "data/bronze/bronze_matrix_16s_superkingdom.csv"),
             format = "file"),
  tar_target(bronze_matrix_16s_phylum_csv,
             write_csv_out(bronze_matrix_16s$phylum,
                           "data/bronze/bronze_matrix_16s_phylum.csv"),
             format = "file"),
  tar_target(bronze_matrix_16s_genus_csv,
             write_csv_out(bronze_matrix_16s$genus,
                           "data/bronze/bronze_matrix_16s_genus.csv"),
             format = "file"),
  tar_target(bronze_matrix_16s_species_csv,
             write_csv_out(bronze_matrix_16s$species,
                           "data/bronze/bronze_matrix_16s_species.csv"),
             format = "file"),

  tar_target(bronze_matrix_its_superkingdom_csv,
             write_csv_out(bronze_matrix_its$superkingdom,
                           "data/bronze/bronze_matrix_its_superkingdom.csv"),
             format = "file"),
  tar_target(bronze_matrix_its_phylum_csv,
             write_csv_out(bronze_matrix_its$phylum,
                           "data/bronze/bronze_matrix_its_phylum.csv"),
             format = "file"),
  tar_target(bronze_matrix_its_genus_csv,
             write_csv_out(bronze_matrix_its$genus,
                           "data/bronze/bronze_matrix_its_genus.csv"),
             format = "file"),
  tar_target(bronze_matrix_its_species_csv,
             write_csv_out(bronze_matrix_its$species,
                           "data/bronze/bronze_matrix_its_species.csv"),
             format = "file"),

  # ---- silver: dedup wf runs, sync matrices to survivors --------------------
  tar_target(silver_wf_runs_16s, dedup_wf_runs(bronze_wf_runs_16s)),
  tar_target(silver_wf_runs_its, dedup_wf_runs(bronze_wf_runs_its)),
  tar_target(silver_wf_runs_16s_csv,
             write_csv_out(silver_wf_runs_16s, "data/silver/silver_wf_runs_16s.csv"),
             format = "file"),
  tar_target(silver_wf_runs_its_csv,
             write_csv_out(silver_wf_runs_its, "data/silver/silver_wf_runs_its.csv"),
             format = "file"),

  tar_target(silver_matrix_16s,
             purrr::map(bronze_matrix_16s, sync_matrix_to_silver, silver_wf_runs_16s)),
  tar_target(silver_matrix_its,
             purrr::map(bronze_matrix_its, sync_matrix_to_silver, silver_wf_runs_its)),

  tar_target(silver_matrix_16s_superkingdom_csv,
             write_csv_out(silver_matrix_16s$superkingdom,
                           "data/silver/silver_matrix_16s_superkingdom.csv"),
             format = "file"),
  tar_target(silver_matrix_16s_phylum_csv,
             write_csv_out(silver_matrix_16s$phylum,
                           "data/silver/silver_matrix_16s_phylum.csv"),
             format = "file"),
  tar_target(silver_matrix_16s_genus_csv,
             write_csv_out(silver_matrix_16s$genus,
                           "data/silver/silver_matrix_16s_genus.csv"),
             format = "file"),
  tar_target(silver_matrix_16s_species_csv,
             write_csv_out(silver_matrix_16s$species,
                           "data/silver/silver_matrix_16s_species.csv"),
             format = "file"),

  tar_target(silver_matrix_its_superkingdom_csv,
             write_csv_out(silver_matrix_its$superkingdom,
                           "data/silver/silver_matrix_its_superkingdom.csv"),
             format = "file"),
  tar_target(silver_matrix_its_phylum_csv,
             write_csv_out(silver_matrix_its$phylum,
                           "data/silver/silver_matrix_its_phylum.csv"),
             format = "file"),
  tar_target(silver_matrix_its_genus_csv,
             write_csv_out(silver_matrix_its$genus,
                           "data/silver/silver_matrix_its_genus.csv"),
             format = "file"),
  tar_target(silver_matrix_its_species_csv,
             write_csv_out(silver_matrix_its$species,
                           "data/silver/silver_matrix_its_species.csv"),
             format = "file"),

  # ===== STAGE 3 — metadata_matrix (TASK 3: gold layer) =====================
  tar_target(gold_thresholds_file, "config/gold_qc_thresholds.yaml", format = "file"),
  tar_target(gold_thresholds, load_gold_thresholds(gold_thresholds_file)),

  tar_target(gold_qc_16s, build_gold_qc(silver_metadata$metadata_16s,
                                        silver_wf_runs_16s,
                                        gold_thresholds$reads_cutoff[["16S"]])),
  tar_target(gold_qc_its, build_gold_qc(silver_metadata$metadata_its,
                                        silver_wf_runs_its,
                                        gold_thresholds$reads_cutoff[["ITS"]])),
  tar_target(gold_qc_16s_csv,
             write_csv_out(gold_qc_16s, "data/gold/gold_qc_16s.csv"),
             format = "file"),
  tar_target(gold_qc_its_csv,
             write_csv_out(gold_qc_its, "data/gold/gold_qc_its.csv"),
             format = "file"),

  tar_target(recommendation_16s, build_recommendation(gold_qc_16s)),
  tar_target(recommendation_its, build_recommendation(gold_qc_its)),
  tar_target(recommendation_16s_csv,
             write_csv_out(recommendation_16s, "data/gold/recommendation_16s.csv"),
             format = "file"),
  tar_target(recommendation_its_csv,
             write_csv_out(recommendation_its, "data/gold/recommendation_its.csv"),
             format = "file"),

  tar_target(gold_matrix_16s,
             purrr::map(silver_matrix_16s, gold_matrix_high_pass, gold_qc_16s)),
  tar_target(gold_matrix_its,
             purrr::map(silver_matrix_its, gold_matrix_high_pass, gold_qc_its)),

  tar_target(gold_matrix_16s_superkingdom_csv,
             write_csv_out(gold_matrix_16s$superkingdom,
                           "data/gold/gold_matrix_16s_superkingdom.csv"),
             format = "file"),
  tar_target(gold_matrix_16s_phylum_csv,
             write_csv_out(gold_matrix_16s$phylum,
                           "data/gold/gold_matrix_16s_phylum.csv"),
             format = "file"),
  tar_target(gold_matrix_16s_genus_csv,
             write_csv_out(gold_matrix_16s$genus,
                           "data/gold/gold_matrix_16s_genus.csv"),
             format = "file"),
  tar_target(gold_matrix_16s_species_csv,
             write_csv_out(gold_matrix_16s$species,
                           "data/gold/gold_matrix_16s_species.csv"),
             format = "file"),

  tar_target(gold_matrix_its_superkingdom_csv,
             write_csv_out(gold_matrix_its$superkingdom,
                           "data/gold/gold_matrix_its_superkingdom.csv"),
             format = "file"),
  tar_target(gold_matrix_its_phylum_csv,
             write_csv_out(gold_matrix_its$phylum,
                           "data/gold/gold_matrix_its_phylum.csv"),
             format = "file"),
  tar_target(gold_matrix_its_genus_csv,
             write_csv_out(gold_matrix_its$genus,
                           "data/gold/gold_matrix_its_genus.csv"),
             format = "file"),
  tar_target(gold_matrix_its_species_csv,
             write_csv_out(gold_matrix_its$species,
                           "data/gold/gold_matrix_its_species.csv"),
             format = "file"),

  # ===== DATA AUDIT workbooks (all cohorts, before the cohort gate) ========
  #   Results/dashboard/data_audit.xlsx, low_pass_hypothesis.xlsx,
  #   data_report.xlsx — mismatches, repeat sequencing, LOW PASS follow-up,
  #   coverage. See R/functions_gold_data_audit.R.
  tar_target(data_audit,
             build_data_audit(bronze_metadata, silver_metadata$all,
                              bronze_wf_runs_16s, bronze_wf_runs_its,
                              silver_wf_runs_16s, silver_wf_runs_its,
                              gold_qc_16s, gold_qc_its,
                              gold_thresholds$reads_cutoff)),
  tar_target(data_audit_xlsx, build_data_audit_xlsx(data_audit), format = "file"),
  tar_target(low_pass_xlsx, build_low_pass_xlsx(data_audit), format = "file"),
  tar_target(data_report_xlsx, build_data_report_xlsx(data_audit), format = "file"),

  # ===== COHORT GATE — applied only AFTER complete gold QC =================
  # Gold QC, recommendations, and gold matrices above always cover all data.
  # Everything below this point uses only the configured cohort(s).
  tar_target(analysis_cohorts_file,
             "config/analysis_cohorts.yaml", format = "file"),
  tar_target(analysis_cohorts,
             load_analysis_cohorts(analysis_cohorts_file)),
  tar_target(analysis_fields,
             load_analysis_fields(analysis_cohorts_file)),
  tar_target(combined_kebun,
             load_combined_kebun(analysis_cohorts_file, analysis_cohorts)),
  tar_target(analysis_cohorts_csv,
             write_analysis_cohorts(analysis_cohorts, combined_kebun),
             format = "file"),

  tar_target(selected_gold_qc_16s,
             subset_gold_qc_cohorts(gold_qc_16s, "16S", analysis_cohorts,
                                    analysis_fields)),
  tar_target(selected_gold_qc_its,
             subset_gold_qc_cohorts(gold_qc_its, "ITS", analysis_cohorts,
                                    analysis_fields)),

  tar_target(selected_gold_matrix_16s,
             purrr::map(gold_matrix_16s, gold_matrix_high_pass,
                        selected_gold_qc_16s)),
  tar_target(selected_gold_matrix_its,
             purrr::map(gold_matrix_its, gold_matrix_high_pass,
                        selected_gold_qc_its)),

  # ===== QC — gold -> processed matrix (taxonomic + threshold filter) =======
  #   Independent at genus and species rank (both are DA/co-occurrence
  #   targets downstream); pre-rarefaction (ANCOM-BC wants raw counts).
  tar_target(gold_processing_thresholds_file,
             "config/gold_processing_thresholds.yaml", format = "file"),
  tar_target(gold_processing_thresholds,
             load_gold_processing_thresholds(gold_processing_thresholds_file)),

  tar_target(gold_processed_matrix_16s_genus,
             build_gold_processed_matrix(selected_gold_matrix_16s$genus,
                                         "16S", "genus",
                                         gold_processing_thresholds)),
  tar_target(gold_processed_matrix_16s_species,
             build_gold_processed_matrix(selected_gold_matrix_16s$species,
                                         "16S", "species",
                                         gold_processing_thresholds)),
  tar_target(gold_processed_matrix_its_genus,
             build_gold_processed_matrix(selected_gold_matrix_its$genus,
                                         "ITS", "genus",
                                         gold_processing_thresholds)),
  tar_target(gold_processed_matrix_its_species,
             build_gold_processed_matrix(selected_gold_matrix_its$species,
                                         "ITS", "species",
                                         gold_processing_thresholds)),

  tar_target(gold_processed_matrix_16s_genus_csv,
             write_csv_out(gold_processed_matrix_16s_genus,
                           "data/gold/gold_processed_matrix_16s_genus.csv"),
             format = "file"),
  tar_target(gold_processed_matrix_16s_species_csv,
             write_csv_out(gold_processed_matrix_16s_species,
                           "data/gold/gold_processed_matrix_16s_species.csv"),
             format = "file"),
  tar_target(gold_processed_matrix_its_genus_csv,
             write_csv_out(gold_processed_matrix_its_genus,
                           "data/gold/gold_processed_matrix_its_genus.csv"),
             format = "file"),
  tar_target(gold_processed_matrix_its_species_csv,
             write_csv_out(gold_processed_matrix_its_species,
                           "data/gold/gold_processed_matrix_its_species.csv"),
             format = "file"),

  # ===== NORMALIZE — rarefied species matrix, per universe (marker x stage) =
  tar_target(gold_universe_lookup_16s,
             build_universe_lookup(selected_gold_qc_16s)),
  tar_target(gold_universe_lookup_its,
             build_universe_lookup(selected_gold_qc_its)),

  tar_target(gold_rarefied_species_16s,
             rarefy_species_by_universe(gold_processed_matrix_16s_species,
                                        gold_universe_lookup_16s)),
  tar_target(gold_rarefied_species_its,
             rarefy_species_by_universe(gold_processed_matrix_its_species,
                                        gold_universe_lookup_its)),

  # ===== DASHBOARD ============================================================
  tar_target(plot_style_file, "config/plot_style.yaml", format = "file"),
  tar_target(plot_style, load_plot_style(plot_style_file)),

  # Shared figure keys (treatment codes, biofertilizer contents, timepoint
  # colours) + a caption per image type -> Results/legends/
  tar_target(supplementary_file, "docs/supplementary.md", format = "file"),
  tar_target(legend_files,
             build_legend_folder(supplementary_file, plot_style),
             format = "file"),

  tar_target(dashboard_qc_status_pie,
             build_qc_status_pie(selected_gold_qc_16s, selected_gold_qc_its,
                                 plot_style),
             format = "file"),
  tar_target(dashboard_prepost_depth,
             build_prepost_depth_plot(selected_gold_qc_16s, selected_gold_qc_its,
                                      gold_processed_matrix_16s_species,
                                      gold_processed_matrix_its_species,
                                      plot_style),
             format = "file"),
  tar_target(dashboard_rarefaction_curves,
             build_rarefaction_curves(selected_gold_matrix_16s$species,
                                      gold_universe_lookup_16s,
                                      gold_rarefied_species_16s,
                                      selected_gold_matrix_its$species,
                                      gold_universe_lookup_its,
                                      gold_rarefied_species_its,
                                      style = plot_style),
             format = "file"),
  tar_target(dashboard_pcoa,
             build_pcoa_plots(gold_rarefied_species_16s, gold_universe_lookup_16s,
                              gold_rarefied_species_its, gold_universe_lookup_its,
                              plot_style),
             format = "file"),
  tar_target(dashboard_shannon_barplot,
             build_shannon_dashboard_barplot(alpha_shannon, plot_style),
             format = "file"),
  tar_target(dashboard_xlsx,
             build_dashboard_xlsx(gold_universe_lookup_16s, gold_universe_lookup_its),
             format = "file"),

  # one-sheet final metadata: every sample, analysed or not + reason
  tar_target(final_metadata_xlsx,
             build_final_metadata_xlsx(data_audit, analysis_cohorts,
                                       gold_universe_lookup_16s,
                                       gold_universe_lookup_its,
                                       gold_processed_matrix_16s_species,
                                       gold_processed_matrix_its_species,
                                       selected_gold_matrix_16s,
                                       selected_gold_matrix_its,
                                       gold_processing_thresholds),
             format = "file"),

  # ===== ANALYSIS OUTPUT ======================================================
  tar_target(analysis_thresholds_file, "config/analysis_thresholds.yaml",
             format = "file"),
  tar_target(analysis_thresholds, load_analysis_thresholds(analysis_thresholds_file)),

  # ---- alpha diversity (Shannon only, rarefied species matrix) -------------
  tar_target(alpha_shannon,
             build_alpha_shannon(gold_rarefied_species_16s, gold_universe_lookup_16s,
                                 gold_rarefied_species_its, gold_universe_lookup_its)),
  tar_target(alpha_shannon_plot,
             plot_alpha_shannon(alpha_shannon, plot_style), format = "file"),
  tar_target(alpha_shannon_csv,
             write_alpha_shannon_csv(alpha_shannon), format = "file"),

  # ---- beta diversity (Bray-Curtis only, rarefied species matrix) ----------
  tar_target(beta_analysis,
             build_beta_analysis(gold_rarefied_species_16s, gold_universe_lookup_16s,
                                 gold_rarefied_species_its, gold_universe_lookup_its,
                                 plot_style)),
  tar_target(beta_analysis_plots, beta_analysis$plots, format = "file"),
  tar_target(beta_analysis_permanova_csv, beta_analysis$permanova_csv, format = "file"),

  # ---- data_counts: per kebun + pooled cohort PNG/CSV ----------------------
  tar_target(gold_count_tables,
             build_gold_count_tables(gold_universe_lookup_16s,
                                     gold_universe_lookup_its,
                                     combined_kebun, style = plot_style),
             format = "file"),

  # ---- Goal A/B/C/D alpha report tree (synchronized, Shannon-only) ---------
  #   `comparisons` is declared in the established-pipeline Stage 4 block
  #   below; targets resolves the dependency by reference, not list order.
  tar_target(gold_report_tree,
             build_gold_report_tree(alpha_shannon, comparisons, plot_style,
                                    combined_kebun = combined_kebun),
             format = "file"),

  # ---- Goal B/D beta breakdown (synchronized, Bray-Curtis only) -----------
  tar_target(beta_goal_tree,
             build_gold_beta_goal_tree(gold_rarefied_species_16s, gold_universe_lookup_16s,
                                       gold_rarefied_species_its, gold_universe_lookup_its,
                                       plot_style,
                                       combined_kebun = combined_kebun)),
  tar_target(beta_goal_tree_plots, beta_goal_tree$plots, format = "file"),
  tar_target(beta_goal_tree_permanova_csv, beta_goal_tree$permanova_csv, format = "file"),

  # ---- Goal B/D relative abundance stacked bars (synchronized) -------------
  #   species is the base rank; genus/phylum roll up from it.
  # Product membership feeds stacked bars and the specific ANCOM-BC2 branch.
  tar_target(microbes_file, "config/microbes.yaml", format = "file"),
  tar_target(microbes_mapping, load_microbes_mapping(microbes_file)),
  tar_target(gold_relabund_tree,
             build_gold_relabund_tree(gold_rarefied_species_16s, gold_universe_lookup_16s,
                                      gold_processed_matrix_16s_species,
                                      gold_rarefied_species_its, gold_universe_lookup_its,
                                      gold_processed_matrix_its_species,
                                      plot_style,
                                      combined_kebun = combined_kebun,
                                      microbes = microbes_mapping),
             format = "file"),

  # ---- Temporal DA (ANCOM-BC2): per kebun + pooled cohort -----------------
  # One model per cohort x kebun x rank; export consecutive pairs
  # (T0 vs T1, T1 vs T2, ...) plus initial vs final (e.g. T0 vs T3), and a
  # T0 -> final trajectory panel (top-N taxa), at genus and species levels.
  tar_target(gold_temporal_da,
             build_gold_temporal_da(gold_processed_matrix_16s_genus,
                                    gold_processed_matrix_16s_species,
                                    gold_universe_lookup_16s,
                                    gold_processed_matrix_its_genus,
                                    gold_processed_matrix_its_species,
                                    gold_universe_lookup_its,
                                    analysis_thresholds, plot_style,
                                    combined_kebun = combined_kebun)),
  tar_target(gold_temporal_da_files, gold_temporal_da$files, format = "file"),

  # ---- Specific ANCOM-BC2: filter raw counts to configured microbes first ---
  tar_target(gold_temporal_da_specific,
             build_gold_temporal_da_specific(gold_processed_matrix_16s_genus,
                                             gold_processed_matrix_16s_species,
                                             gold_universe_lookup_16s,
                                             gold_processed_matrix_its_genus,
                                             gold_processed_matrix_its_species,
                                             gold_universe_lookup_its,
                                             analysis_thresholds, plot_style,
                                             combined_kebun = combined_kebun,
                                             microbes = microbes_mapping)),
  tar_target(gold_temporal_da_specific_files, gold_temporal_da_specific$files,
             format = "file"),

  # ---- FAPROTAX functional inference: per kebun + pooled 16S cohort --------
  # FAPROTAX maps prokaryotic taxa, so this branch consumes 16S species only.
  # Scores are normalized per sample before functional collapsing; consecutive
  # timepoints are compared by Wilcoxon rank-sum tests with BH correction.
  tar_target(faprotax_script_file,
             "FAPROTAX_1.2.12/collapse_table.py", format = "file"),
  tar_target(faprotax_database_file,
             "FAPROTAX_1.2.12/FAPROTAX.txt", format = "file"),
  tar_target(faprotax_annotation,
             run_faprotax_annotation(
               gold_processed_matrix_16s_species,
               faprotax_script_file,
               faprotax_database_file,
               analysis_thresholds$faprotax$python_bin %||% "python3")),
  tar_target(faprotax_annotation_files, faprotax_annotation$files,
             format = "file"),
  tar_target(faprotax_temporal,
             build_faprotax_temporal(faprotax_annotation,
                                     gold_universe_lookup_16s,
                                     analysis_thresholds, plot_style,
                                     combined_kebun = combined_kebun)),
  tar_target(faprotax_temporal_files, faprotax_temporal$files, format = "file"),

  # ---- shared config: comparisons.yaml (Goal A/B/C/D definitions) ---------
  #   Read by gold_report_tree above.
  #
  #   The REST of the originally-established data/raw-based pipeline (Stage 2
  #   ingest/validation, Stage 3 taxonomic/threshold filter + rarefy+CLR,
  #   Stage 4 alpha/beta/relabund/count report trees, Stage 5 co-occurrence
  #   networks, raw exports) has been fully synchronized onto the gold-tier
  #   pipeline above and its targets removed from this DAG: data/raw/ no
  #   longer exists in this project (superseded by data/source -> bronze ->
  #   silver -> gold), so list.files() against it always returned character(0),
  #   which propagated to an empty metadata_all/long_counts and a hard
  #   validate_data() stop() -- that aborted the ENTIRE tar_make() run, even
  #   though every gold-tier target above it was otherwise fine on its own.
  #   The original implementations are untouched and still callable directly
  #   (functions_ingest.R, functions_qc.R, functions_qc_apply.R, and the
  #   build_report_tree()/build_beta_tree()/build_relabund_tree()/
  #   build_count_tables()/build_network_tree() drivers) -- they're just no
  #   longer wired into the DAG. Their still-shared building blocks (GOAL_DIR,
  #   fert_palette(), plot_ordination(), plot_stacked_bar(),
  #   render_count_png(), universe_alpha_stats(), etc.) remain in active use
  #   by the gold-tier targets above.
  tar_target(comparisons_file, "config/comparisons.yaml", format = "file"),
  tar_target(comparisons, load_comparisons(comparisons_file))
)
