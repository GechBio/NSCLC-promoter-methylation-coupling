# ==============================================================================
# Script 01: Cohort Assembly — One Cohort, One Flow Diagram
#
# Author:   Getachew Derbew Belay
# Date:     November 2026
# Platform: R 4.5.2
# Contact:  derbew1953@gmail.com / d610113006@tmu.edu.tw
#
# Purpose:  Build the analytic NSCLC cohort used by every downstream script.
#           Reads the GDC clinical TSV, the RNA-seq STAR-count files, and the
#           sesame level-3 beta files, applies strict inclusion criteria, and
#           produces a single matched cohort with non-small cell lung cancer,
#           primary tumours only, complete survival and covariate data, and
#           one sample per patient.
#
#           The cohort is the single source of truth for the entire paper.
#           No downstream script may alter the cohort; all downstream
#           analyses read this saved object.
#
# Output:   data_processed/cohort.rds          (list with cohort + matrices)
#           outputs/tables/flow_counts.csv     (for Figure 1)
#           outputs/tables/stage_qc.csv        (for Table 1)
#           outputs/tables/survival_qc.csv     (excluded patients, with reason)
#
# Depends:  00_setup.R must have been sourced.
#           shared_data/clinical.tsv
#           shared_data/NSCLC_GDC_Sample_Sheet.tsv
#           nsclc_raw_data/**/*.rna_seq.augmented_star_gene_counts.tsv
#           nsclc_raw_data/**/*.methylation_array.sesame.level3betas.txt
#
# Seeds:    none used here (no random operations)
# ==============================================================================

source("00_setup.R")

# ==============================================================================
# MODULE 0: SHARED HELPERS
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 0, BLOCK 1: FIX 8 — TCGA barcode canonicalization
# ------------------------------------------------------------------------------
# Converts any of the following to the standard 12-character patient barcode:
#   TCGA-77-A5GF          -> TCGA-77-A5GF   (already canonical)
#   TCGA.90.A4EE          -> TCGA-90-A4EE   (dots replaced by hyphens)
#   TCGA.90.A4EE.01       -> TCGA-90-A4EE   (regex truncation)
#   TCGA-90-A4EE-01A      -> TCGA-90-A4EE   (regex truncation)
#   anything else         -> unchanged

canonicalize_tcga <- function(x) {
  x <- gsub(".", "-", as.character(x), fixed = TRUE)
  sub("^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}).*$", "\\1", x)
}

# ==============================================================================
# MODULE 1: CLINICAL DATA
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 1: Load raw GDC clinical TSV
# ------------------------------------------------------------------------------
# quote = "" is essential: the "'--" null marker would otherwise be parsed
# as an opening single quote and consume the rest of the row.

cat("\n--- Clinical data ---\n")

clin_raw <- read.delim(
  file.path(SHARED_DATA, "clinical.tsv"),
  header           = TRUE,
  sep              = "\t",
  quote            = "",
  comment.char     = "",
  na.strings       = c("'--", "---", "NA", ""),
  check.names      = FALSE,
  fill             = TRUE,
  stringsAsFactors = FALSE)

cat("  Clinical rows loaded      :", nrow(clin_raw), "\n")
cat("  Clinical columns loaded   :", ncol(clin_raw), "\n")

# FIX 10: rows are not patients. Count unique patients for the flow diagram.
n_raw_rows     <- nrow(clin_raw)
n_raw_patients <- dplyr::n_distinct(canonicalize_tcga(clin_raw$cases.submitter_id))
cat("  Unique patients in file   :", n_raw_patients, "\n")

check_point(nrow(clin_raw) > 0, "clinical.tsv is non-empty", fatal = TRUE)
check_point("diagnoses.diagnosis_is_primary_disease" %in% colnames(clin_raw),
            "diagnosis_is_primary_disease column is present", fatal = TRUE)
check_point("demographic.days_to_death" %in% colnames(clin_raw),
            "days_to_death column is present", fatal = TRUE)
check_point("diagnoses.ajcc_pathologic_stage" %in% colnames(clin_raw),
            "ajcc_pathologic_stage column is present", fatal = TRUE)

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 2: FIX 1 — filter to primary diagnosis
# ------------------------------------------------------------------------------

clin_primary <- clin_raw |>
  dplyr::filter(diagnoses.diagnosis_is_primary_disease %in% c("true", "TRUE", TRUE)) |>
  dplyr::distinct(cases.submitter_id, .keep_all = TRUE)

n_after_primary_filter <- nrow(clin_primary)

cat("  Rows with primary dx      :", n_after_primary_filter, "\n")
cat("  Unique patients           :", length(unique(clin_primary$cases.submitter_id)), "\n")

check_point(n_after_primary_filter > 0,
            "at least one primary-diagnosis row survived", fatal = TRUE)
check_point(!anyDuplicated(clin_primary$cases.submitter_id),
            "one row per patient after primary-diagnosis filter", fatal = TRUE)

# FIX 10: if the filter ever drops patients (e.g. a re-downloaded export),
# the flow diagram needs its second step back. Warn loudly rather than
# silently merging two different numbers.
check_point(n_after_primary_filter == n_raw_patients,
            "every patient in the export has a primary-diagnosis record (flow step merged)")

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 3: Build clean clinical table
# ------------------------------------------------------------------------------

clin <- tibble::tibble(
  patient_id             = canonicalize_tcga(clin_primary$cases.submitter_id),  # FIX 8
  project                = clin_primary$project.project_id,
  age                    = suppressWarnings(as.numeric(clin_primary$demographic.age_at_index)),
  gender                 = tolower(clin_primary$demographic.gender),
  vital_status           = clin_primary$demographic.vital_status,
  days_to_death          = suppressWarnings(as.numeric(clin_primary$demographic.days_to_death)),
  days_to_last_follow_up = suppressWarnings(as.numeric(clin_primary$diagnoses.days_to_last_follow_up)),
  stage_raw              = clin_primary$diagnoses.ajcc_pathologic_stage
) |>
  dplyr::mutate(
    stage_group = parse_stage(stage_raw),                       # FIX 2
    histology   = dplyr::case_when(
      grepl("LUAD", project) ~ "LUAD",
      grepl("LUSC", project) ~ "LUSC",
      TRUE ~ NA_character_),
    os_time  = dplyr::coalesce(days_to_death, days_to_last_follow_up),
    os_event = as.integer(vital_status == "Dead"))

cat("  Patients with LUAD / LUSC :",
    sum(clin$histology == "LUAD", na.rm = TRUE), "/",
    sum(clin$histology == "LUSC", na.rm = TRUE), "\n")

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 4: FIX 7 — survival construction with implausibility QC
# ------------------------------------------------------------------------------

survival_qc <- clin |>
  dplyr::mutate(
    exclude_reason = dplyr::case_when(
      is.na(histology)               ~ "non-LUAD/LUSC histology",
      is.na(age)                     ~ "missing age",
      is.na(gender)                  ~ "missing gender",
      is.na(os_time)                 ~ "missing survival time",
      os_time < 30                   ~ "follow-up < 30 days",
      os_time > 10000                ~ "implausible os_time (> 10000 days)",
      TRUE                           ~ NA_character_
    )
  )

cat("\n--- Survival QC exclusions ---\n")
print(survival_qc |> dplyr::count(exclude_reason) |> tidyr::drop_na())

clin_final <- survival_qc |>
  dplyr::filter(is.na(exclude_reason)) |>
  dplyr::select(-exclude_reason) |>
  dplyr::distinct(patient_id, .keep_all = TRUE)

cat("  After survival QC         :", nrow(clin_final), "\n")

readr::write_csv(
  survival_qc |>
    dplyr::filter(!is.na(exclude_reason)) |>
    dplyr::select(patient_id, histology, stage_group, os_time, os_event,
                  exclude_reason),
  file.path(TABLES, "survival_qc.csv"))

# ==============================================================================
# MODULE 2: MOLECULAR DATA
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 1: Load sample sheet (once, used by both modalities)
# ------------------------------------------------------------------------------

cat("\n--- Molecular data ---\n")

sheet <- read.table(
  file.path(SHARED_DATA, "NSCLC_GDC_Sample_Sheet.tsv"),
  header           = TRUE,
  sep              = "\t",
  stringsAsFactors = FALSE)

check_point(nrow(sheet) > 0, "sample sheet is non-empty", fatal = TRUE)

required_cols <- c("File.ID", "Case.ID", "Data.Type",
                   "Tissue.Type", "Tumor.Descriptor")
missing_cols  <- setdiff(required_cols, colnames(sheet))
if (length(missing_cols) > 0) {
  stop("Sample sheet is missing required columns: ",
       paste(missing_cols, collapse = ", "),
       "\nActual columns: ",
       paste(colnames(sheet), collapse = ", "))
}
cat("  [ok]  sample sheet has required columns\n")

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 2: FIX 3 + 4 + 5 + 8 + 9 — expression from raw STAR files
# ------------------------------------------------------------------------------

expr_sheet <- sheet |>
  dplyr::filter(Data.Type        == "Gene Expression Quantification",
                Tissue.Type      == "Tumor",
                Tumor.Descriptor == "Primary")

cat("  Expression sheet (tumour) :", nrow(expr_sheet), "files\n")

rna_files <- list.files(
  METH_DIR,
  pattern    = "\\.rna_seq\\.augmented_star_gene_counts\\.tsv$",
  recursive  = TRUE,
  full.names = TRUE)

rna_folder_uuids <- basename(dirname(rna_files))
keep_rna         <- rna_folder_uuids %in% expr_sheet$File.ID
rna_files        <- rna_files[keep_rna]
rna_folder_uuids <- rna_folder_uuids[keep_rna]

cat("  Expression files matched  :", length(rna_files), "\n")
check_point(length(rna_files) > 0,
            "at least one expression file matched the sheet", fatal = TRUE)

# Sanity-check the column layout on the first file before the full loop.
first_cols <- colnames(
  data.table::fread(rna_files[1], data.table = FALSE,
                    skip = "gene_id", nrows = 1))
check_point(all(c("gene_name", "tpm_unstranded") %in% first_cols),
            "STAR file has gene_name and tpm_unstranded columns",
            fatal = TRUE)

uuid_to_patient_rna <- setNames(expr_sheet$Case.ID, expr_sheet$File.ID)
rna_patient_ids     <- canonicalize_tcga(uuid_to_patient_rna[rna_folder_uuids])  # FIX 8

# Drop any file whose UUID failed to resolve to a patient (defensive).
valid_rna        <- !is.na(rna_patient_ids) & nzchar(rna_patient_ids)
rna_files        <- rna_files[valid_rna]
rna_patient_ids  <- unname(rna_patient_ids[valid_rna])
cat("  Expression files valid    :", length(rna_files), "\n")

cat("  Reading candidate genes from STAR files...\n")

expr_list <- vector("list", length(rna_files))
n_genes   <- length(candidate_genes)

for (i in seq_along(rna_files)) {
  
  dat <- tryCatch(
    data.table::fread(rna_files[i], data.table = FALSE,
                      skip   = "gene_id",
                      select = c("gene_name", "tpm_unstranded")),
    error = function(e) NULL)
  
  if (is.null(dat) || nrow(dat) == 0) {
    expr_list[[i]] <- setNames(rep(NA_real_, n_genes), candidate_genes)
    next
  }
  
  idx            <- match(candidate_genes, dat$gene_name)
  vals           <- dat$tpm_unstranded[idx]
  names(vals)    <- candidate_genes
  expr_list[[i]] <- vals
  
  if (i %% 200 == 0) cat("    read", i, "of", length(rna_files), "\n")
}

expr_mat <- do.call(cbind, expr_list)
colnames(expr_mat) <- rna_patient_ids

n_missing_per_gene <- rowSums(is.na(expr_mat))
cat("\n  Genes with any NA across samples:\n")
if (any(n_missing_per_gene > 0)) {
  print(n_missing_per_gene[n_missing_per_gene > 0])
} else {
  cat("    none\n")
}

keep_genes <- n_missing_per_gene < ncol(expr_mat)
expr_mat   <- expr_mat[keep_genes, , drop = FALSE]
cat("  Candidate genes with data :", nrow(expr_mat), "of",
    length(candidate_genes), "\n")

expr_mat[is.na(expr_mat)] <- 0
expr_mat <- log2(expr_mat + 1)

# ------------------------------------------------------------------------------
# FIX 9: build patients x genes from the matrix itself (no reliance on
# data.frame row names, which mangle TCGA-XX-XXXX into TCGA.XX.XXXX).
# When canonicalization collapsed multiple samples into one patient, average
# the expression across those samples.
# ------------------------------------------------------------------------------

expr_t <- tibble::as_tibble(t(expr_mat), .name_repair = "minimal")
expr_t$patient_id <- canonicalize_tcga(colnames(expr_mat))

expr_t <- expr_t |>
  dplyr::group_by(patient_id) |>
  dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop") |>
  as.data.frame()

# Re-canonicalize defensively, then verify before anything else uses it.
expr_t$patient_id <- canonicalize_tcga(expr_t$patient_id)
rownames(expr_t)  <- expr_t$patient_id

check_point(all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", expr_t$patient_id)),
            "expression patient IDs are canonical TCGA barcodes",
            fatal = TRUE)
check_point(!anyDuplicated(expr_t$patient_id),
            "one expression row per patient", fatal = TRUE)

present_genes <- setdiff(colnames(expr_t), "patient_id")

cat("  Expression (tumour only)  :",
    length(present_genes), "genes x", nrow(expr_t), "patients\n")

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 3: FIX 3 + 8 — methylation, tumour-primary only
# ------------------------------------------------------------------------------

sheet_meth <- sheet |>
  dplyr::filter(Data.Type        == "Methylation Beta Value",
                Tissue.Type      == "Tumor",
                Tumor.Descriptor == "Primary")

cat("  Methylation sheet (tumour):", nrow(sheet_meth), "files\n")

meth_files <- list.files(
  METH_DIR,
  pattern    = "\\.methylation_array\\.sesame\\.level3betas\\.txt$",
  recursive  = TRUE,
  full.names = TRUE)

meth_folder_uuids <- basename(dirname(meth_files))
keep_meth         <- meth_folder_uuids %in% sheet_meth$File.ID
meth_files        <- meth_files[keep_meth]
meth_folder_uuids <- meth_folder_uuids[keep_meth]

cat("  Methylation files found   :", length(meth_files), "\n")
check_point(length(meth_files) > 0,
            "at least one methylation file matched the sheet", fatal = TRUE)

uuid_to_patient_meth <- setNames(sheet_meth$Case.ID, sheet_meth$File.ID)
meth_patient_ids     <- canonicalize_tcga(uuid_to_patient_meth[meth_folder_uuids])  # FIX 8

valid_meth        <- !is.na(meth_patient_ids) & nzchar(meth_patient_ids)
meth_files        <- meth_files[valid_meth]
meth_patient_ids  <- unname(meth_patient_ids[valid_meth])
cat("  Methylation files valid   :", length(meth_files), "\n")

first_meth <- data.table::fread(meth_files[1], data.table = FALSE)
probe_ids  <- first_meth[[1]]

meth_beta <- matrix(
  NA_real_,
  nrow = length(probe_ids),
  ncol = length(meth_files),
  dimnames = list(probe_ids, meth_patient_ids))

for (i in seq_along(meth_files)) {
  meth_beta[, i] <- data.table::fread(meth_files[i], data.table = FALSE)[[2]]
  if (i %% 100 == 0) cat("    read", i, "of", length(meth_files), "\n")
}

# Deduplicate patients with multiple samples by averaging.
unique_patients <- unique(colnames(meth_beta))
meth_patient <- matrix(
  NA_real_,
  nrow = nrow(meth_beta),
  ncol = length(unique_patients),
  dimnames = list(rownames(meth_beta), unique_patients))

for (p in unique_patients) {
  cols <- which(colnames(meth_beta) == p)
  meth_patient[, p] <- if (length(cols) > 1)
    rowMeans(meth_beta[, cols, drop = FALSE], na.rm = TRUE)
  else meth_beta[, cols]
}
rm(meth_beta)

cat("  Methylation matrix        :",
    nrow(meth_patient), "probes x",
    ncol(meth_patient), "patients\n")

# ==============================================================================
# MODULE 3: COHORT ASSEMBLY
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 3, BLOCK 1: Intersect patients across the three data sources
# ------------------------------------------------------------------------------

common_patients <- Reduce(
  intersect,
  list(clin_final$patient_id,
       expr_t$patient_id,
       colnames(meth_patient)))

cat("\n--- Cohort assembly ---\n")
cat("  Clin ∩ Expr               :",
    length(intersect(clin_final$patient_id, expr_t$patient_id)), "\n")
cat("  Clin ∩ Meth               :",
    length(intersect(clin_final$patient_id, colnames(meth_patient))), "\n")
cat("  Expr ∩ Meth               :",
    length(intersect(expr_t$patient_id, colnames(meth_patient))), "\n")
cat("  Clinical + expression + methylation matched:",
    length(common_patients), "\n")

check_point(length(common_patients) > 100,
            "matched cohort exceeds 100 patients (sanity threshold)",
            fatal = TRUE)

# ------------------------------------------------------------------------------
# MODULE 3, BLOCK 2: Build the joint cohort
# ------------------------------------------------------------------------------

cohort <- clin_final |>
  dplyr::filter(patient_id %in% common_patients) |>
  dplyr::left_join(expr_t, by = "patient_id")

cohort$stage_group <- factor(cohort$stage_group,
                             levels = c("Early", "Advanced", "Not_reported"))
cohort$histology   <- factor(cohort$histology,
                             levels = c("LUAD", "LUSC"))
cohort$gender      <- factor(cohort$gender,
                             levels = c("female", "male"))

cat("  Joint cohort (patients)   :", nrow(cohort), "\n")

# ------------------------------------------------------------------------------
# MODULE 3, BLOCK 3: Save the cohort object
# ------------------------------------------------------------------------------

saveRDS(
  list(cohort          = cohort,
       meth_patient    = meth_patient,
       expr_t          = expr_t,
       present_genes   = present_genes,
       candidate_genes = candidate_genes),
  file.path(DATA_PROC, "cohort.rds"))

cat("  Saved: data_processed/cohort.rds\n")

# ==============================================================================
# MODULE 4: DIAGNOSTIC OUTPUTS
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 4, BLOCK 1: Flow counts (feeds Figure 1)
# ------------------------------------------------------------------------------
# FIX 10: every step counts patients, not rows. The first step already implies
# a primary-diagnosis record for every patient (verified in Module 1, Block 2).

flow <- tibble::tibble(
  step = c(
    "Patients in GDC clinical export (all with a primary diagnosis record)",
    "Patients excluded during survival QC",
    "Final clinical cohort",
    "Expression samples (primary tumour, unique patient)",
    "Methylation samples (primary tumour, unique patient)",
    "Matched joint cohort (clinical + expression + methylation)"
  ),
  n = c(
    n_raw_patients,
    sum(!is.na(survival_qc$exclude_reason)),
    nrow(clin_final),
    nrow(expr_t),
    ncol(meth_patient),
    nrow(cohort)
  ))

readr::write_csv(flow, file.path(TABLES, "flow_counts.csv"))

# ------------------------------------------------------------------------------
# MODULE 4, BLOCK 2: Stage QC (feeds Table 1)
# ------------------------------------------------------------------------------
# If Not_reported still shows a near-100% event rate, the survival fields for
# that group are still wrong and must be investigated before Table 1 is written.
# Note: median_os is the median observed time including censored patients
# (i.e. median follow-up), not Kaplan-Meier median survival.

stage_qc <- cohort |>
  dplyr::group_by(stage_group) |>
  dplyr::summarise(
    n          = dplyr::n(),
    deaths     = sum(os_event),
    event_rate = round(mean(os_event), 3),
    median_os  = median(os_time),
    .groups    = "drop")

readr::write_csv(stage_qc, file.path(TABLES, "stage_qc.csv"))

# ------------------------------------------------------------------------------
# MODULE 4, BLOCK 3: Console summary
# ------------------------------------------------------------------------------

cat("\n")
cat("===============================================================\n")
cat("SCRIPT 01 COMPLETE — COHORT ASSEMBLED\n")
cat("===============================================================\n")
cat("\n--- Flow counts (patients) ---\n")
print(flow, n = nrow(flow))
cat("\n  (Raw clinical rows in export, for methods text only:",
    n_raw_rows, ")\n")
cat("\n--- Stage distribution (Table 1 input) ---\n")
print(stage_qc)
cat("\n--- Histology x stage ---\n")
print(table(cohort$histology, cohort$stage_group, useNA = "always"))
cat("\n--- Median observed time by stage (days, includes censored) ---\n")
print(round(tapply(cohort$os_time, cohort$stage_group, median), 0))
cat("\n--- Total cohort ---\n")
cat("  n =", nrow(cohort), "\n\n")
cat("Outputs written:\n")
cat("  data_processed/cohort.rds\n")
cat("  outputs/tables/flow_counts.csv\n")
cat("  outputs/tables/stage_qc.csv\n")
cat("  outputs/tables/survival_qc.csv\n")
cat("===============================================================\n\n")
