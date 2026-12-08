# Master Pipeline Runner: NSCLC Promoter Methylation-Expression Coupling
# Usage: Rscript run_all.R (from the repository root directory)

RUN_GDC_DOWNLOADS <- FALSE  # Step 1: Raw TCGA import & GDC copy-number API downloads
RUN_GEO_DOWNLOADS <- FALSE  # Step 2: NCBI GEO dataset retrieval (requires internet)
RUN_CORE_ANALYSIS <- TRUE   # Step 3: Coupling models (M1-M4), replication & master tables

script_dir <- if (dir.exists("scripts")) "scripts" else "."

run_step <- function(script_name) {
  script_path <- file.path(script_dir, script_name)
  if (!file.exists(script_path)) stop("Missing required script: ", script_path)
  cat("\n=== RUNNING:", script_path, "|", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "===\n")
  source(script_path, local = new.env(parent = globalenv()))
  gc(verbose = FALSE)
}

if (!file.exists("00_setup.R")) stop("Run run_all.R from the repository root directory.")

if (RUN_GDC_DOWNLOADS) {
  for (s in c("01_import_cohort.R", "01c_import_full_expression.R", "02_features.R",
              "02b_define_panel.R", "03i_download_copy_number_panel.R")) {
    run_step(s)
  }
}

if (RUN_GEO_DOWNLOADS) {
  for (s in c("12a_geo_inspect_GSE32867.R", "12c_inspect_GSE60645.R")) {
    run_step(s)
  }
}

if (RUN_CORE_ANALYSIS) {
  for (s in c("01b_table1_cohort.R", "03c_coupling_purity.R",
              "03g_coupling_expanded_panel.R", "03h_coupling_adjusted_panel.R",
              "03j_coupling_M3_panel.R", "12b_validate_GSE32867.R",
              "12d_validate_GSE60645.R", "12e_validate_histology_difference.R",
              "13_enrichment_hallmark.R", "14_collect_results.R",
              "15_gene_level_tables_and_scatter.R")) {
    run_step(s)
  }
}
cat("\nPipeline execution completed successfully.\n")

