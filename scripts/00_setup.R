# ==============================================================================
# Script 00: Shared Setup — Paths, Packages, Reference Data, Utilities
#
# Author:   Getachew Derbew Belay
# Date:     November 2026
# Platform: R 4.5.2
# Contact:  derbew1953@gmail.com / d610113006@tmu.edu.tw
#
# Purpose:  Establish the shared environment for the entire analysis pipeline.
#           Defines project paths, scaffolds the output directories, installs
#           and loads required packages, defines the 25-gene candidate panel,
#           implements the correct three-level stage parser, and provides
#           utility functions used by every downstream script.
#
#           Every other script (01 through 08) is expected to start with
#           source("00_setup.R"). No downstream script should re-define paths,
#           packages, the candidate gene list, or the stage parser.
#
# Output:   None (side effects: creates output directories, loads packages)
#
# Depends:  None (this is the first script)
#
# Seeds:    split = 123 (set here; used by any downstream script that needs
#                        random sampling)
#
# Notes:    - clinical_final.rds and clinical_covariates.rds in shared_data/
#             are NOT used anywhere in this pipeline. They were constructed
#             under the old dedup logic and are kept only as backup.
#           - clinical.tsv (GDC tab-separated export) is the single
#             authoritative clinical source.
# ==============================================================================

# ==============================================================================
# MODULE 0: PROJECT PATHS AND DIRECTORY SCAFFOLD
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 0, BLOCK 1: Project and data paths
# ------------------------------------------------------------------------------

PROJ_DIR    <- "~/TCGA_Local_Storage/NSCLC_MethExpr_Subtypes"
SHARED_DATA <- "~/TCGA_Local_Storage/shared_data"
METH_DIR    <- "~/TCGA_Local_Storage/nsclc_raw_data"
DATA_PROC   <- file.path(PROJ_DIR, "data_processed")
TABLES      <- file.path(PROJ_DIR, "outputs/tables")
FIGURES     <- file.path(PROJ_DIR, "outputs/figures")

if (!dir.exists(PROJ_DIR)) {
  stop("Project directory not found: ", PROJ_DIR,
       "\nCreate it and re-open R from that directory.")
}

# ------------------------------------------------------------------------------
# MODULE 0, BLOCK 2: Directory scaffold
# ------------------------------------------------------------------------------
# Create output directories if they do not already exist.
# These are where every downstream script writes its outputs.

for (d in c(DATA_PROC, TABLES, FIGURES)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
    cat("  Created:", d, "\n")
  }
}

# ------------------------------------------------------------------------------
# MODULE 0, BLOCK 3: Package installation and loading
# ------------------------------------------------------------------------------
# Only packages actually needed by the pipeline are listed.
# Bioconductor packages (limma, ComplexHeatmap, circlize, the 450K annotation)
# are installed via BiocManager; the rest from CRAN.

required_pkgs <- c(
  # Data manipulation
  "dplyr", "tidyr", "tibble", "purrr", "readr", "stringr", "data.table",
  # Plotting
  "ggplot2", "patchwork", "pheatmap", "RColorBrewer", "scales",
  # Survival (descriptive only in the new paper)
  "survival", "survminer",
  # Unsupervised clustering
  "ConsensusClusterPlus", "cluster", "mclust",
  # Bioconductor
  "limma", "ComplexHeatmap", "circlize",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  # Sampling / stratification
  "caret"
)

bioc_pkgs <- c("limma", "ComplexHeatmap", "circlize",
               "IlluminaHumanMethylation450kanno.ilmn12.hg19")

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat("  Installing:", p, "\n")
    if (p %in% bioc_pkgs) {
      BiocManager::install(p, update = FALSE, ask = FALSE)
    } else {
      install.packages(p)
    }
  }
}

invisible(lapply(required_pkgs, library, character.only = TRUE))

# ------------------------------------------------------------------------------
# MODULE 0, BLOCK 4: Session seed and global options
# ------------------------------------------------------------------------------
# The same seed is used everywhere a random operation occurs. If a downstream
# script needs a different seed for a genuinely independent operation (e.g. a
# bootstrap iteration), it must set it explicitly and document why.

SEED <- 123
set.seed(SEED)

options(stringsAsFactors = FALSE)
options(warn = 1)                # warnings print as they occur, not buffered

# ==============================================================================
# MODULE 1: REFERENCE DATA
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 1: Candidate gene panel
# ------------------------------------------------------------------------------
# Twenty-five genes from the systematic review (BMC Cancer, 2025).
# Twenty-one protein-coding genes plus four miRNA host genes.
# HDGFL3 has no 450K probe on the Illumina manifest; it will be dropped
# from methylation-based analyses automatically.
# MIR124-1 has zero expression variance in TCGA; it will be dropped
# automatically from any expression-based or joint analysis.

candidate_genes <- c(
  # Tumor suppressors
  "APC", "BRMS1", "BTG2", "CDKN2A", "CHRNB4", "DAPK1", "EGLN2",
  "HOXA9", "LRRC3B", "PCDH10", "RASSF1",
  # Epigenetic regulators
  "KDM1A", "KDM2A",
  # DNA repair
  "MGMT",
  # Transcription factors
  "PITX2", "RUNX3", "SHOX2",
  # Signaling molecules
  "TGFBI", "WIF1",
  # Other protein-coding
  "HDGFL3", "SPARC",
  # miRNA host genes
  "MIR34B", "MIR124-1", "MIR124-2", "MIR124-3"
)

stopifnot(length(candidate_genes) == 25)
stopifnot(!anyDuplicated(candidate_genes))

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 2: Three-level stage parser
# ------------------------------------------------------------------------------
# Converts a raw TCGA stage string ("Stage IA", "Stage IIIB", "'--'", NA) to
# one of three labels: Early, Advanced, Not_reported.
#
# Critical: this parser checks IV and III BEFORE II and I. A naive substring
# test like grepl("Stage I", x) matches "Stage IIIA" and "Stage IV" as well,
# which was the bug in the previous pipeline. The order of case_when clauses
# here prevents that.

parse_stage <- function(x) {
  xu <- toupper(trimws(as.character(x)))
  out <- dplyr::case_when(
    grepl("IV",  xu) ~ "Advanced",
    grepl("III", xu) ~ "Advanced",
    grepl("II",  xu) ~ "Early",
    grepl("I",   xu) ~ "Early",
    TRUE ~ "Not_reported"
  )
  factor(out, levels = c("Early", "Advanced", "Not_reported"))
}

# Self-test on a small set of values — fails loudly if the parser regresses.
test_stages <- c("Stage IA", "Stage IIB", "Stage IIIA", "Stage IV",
                 "Stage I",  "Stage II", "Stage III",
                 "'--", NA, "Not Reported")
expected    <- c("Early", "Early", "Advanced", "Advanced",
                 "Early", "Early", "Advanced",
                 "Not_reported", "Not_reported", "Not_reported")
observed    <- as.character(parse_stage(test_stages))
if (!identical(observed, expected)) {
  stop("parse_stage self-test failed. Observed:\n",
       paste0("  ", test_stages, " -> ", observed, collapse = "\n"))
}
rm(test_stages, expected, observed)

# ==============================================================================
# MODULE 2: SHARED UTILITIES
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 1: calc_risk — linear predictor from selected features
# ------------------------------------------------------------------------------
# Used by any downstream script that builds a risk score from a set of
# selected features and their coefficients. Features not present in the data
# are silently dropped; if none are present, returns a vector of NAs.

calc_risk <- function(data, features, coefs) {
  features <- intersect(features, colnames(data))
  if (length(features) == 0) return(rep(NA_real_, nrow(data)))
  cf <- as.numeric(coefs[features])
  if (any(is.na(cf))) {
    stop("calc_risk: missing coefficient for one of the requested features")
  }
  as.numeric(as.matrix(data[, features, drop = FALSE]) %*% cf)
}

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 2: safe_cindex — C-index with graceful failure
# ------------------------------------------------------------------------------
# Wraps survival::concordance so that a singular fit or empty stratum returns
# NA instead of halting the pipeline.

safe_cindex <- function(train_fit, newdata, time, event) {
  lp <- tryCatch(
    predict(train_fit, newdata = newdata, type = "lp"),
    error = function(e) rep(NA_real_, nrow(newdata)))
  if (all(is.na(lp))) return(NA_real_)
  cc <- tryCatch(
    unname(summary(
      survival::coxph(survival::Surv(time, event) ~ lp)
    )$concordance[1]),
    error = function(e) NA_real_)
  as.numeric(cc)
}

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 3: rescale_hr — hazard ratios on a chosen scale
# ------------------------------------------------------------------------------
# Fits that produce a coefficient on the raw feature scale are difficult to
# interpret when the feature has a narrow observed range (e.g. mean beta
# values with IQR ~0.3). rescale_hr re-expresses the HR per one IQR or one SD
# without refitting. Used for the descriptive Cox models in scripts 06 and 08.

rescale_hr <- function(beta, se, scale_factor, scale_label = "per unit") {
  if (!is.numeric(beta) || length(beta) != 1 || is.na(beta))
    stop("rescale_hr: beta must be a single non-NA numeric value")
  if (!is.numeric(se) || length(se) != 1 || is.na(se))
    stop("rescale_hr: se must be a single non-NA numeric value")
  if (!is.numeric(scale_factor) || length(scale_factor) != 1 ||
      is.na(scale_factor) || scale_factor == 0)
    stop("rescale_hr: scale_factor must be a single non-zero numeric value")
  data.frame(
    Scale    = scale_label,
    Factor   = scale_factor,
    HR       = exp(beta * scale_factor),
    CI_lower = exp((beta - 1.96 * se) * scale_factor),
    CI_upper = exp((beta + 1.96 * se) * scale_factor),
    P_value  = 2 * pnorm(-abs(beta / se)),
    stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 4: check_point — diagnostic assertions
# ------------------------------------------------------------------------------
# Lightweight assertion with two modes: a warning message (fatal = FALSE) or
# a hard stop (fatal = TRUE). Used at the top of every script that reads data
# from disk, to confirm the expected object exists and has the expected shape.

check_point <- function(condition, message, fatal = FALSE) {
  if (isTRUE(condition)) {
    cat("  [ok]  ", message, "\n", sep = "")
  } else {
    if (fatal) stop("[FAIL] ", message, call. = FALSE)
    cat("  [warn] ", message, "\n", sep = "")
  }
}

# ==============================================================================
# SCRIPT COMPLETE
# ==============================================================================

cat("\n=== 00_setup.R loaded ===\n")
cat("  Project dir  :", PROJ_DIR, "\n")
cat("  Shared data  :", SHARED_DATA, "\n")
cat("  Methylation  :", METH_DIR, "\n")
cat("  Output dirs  :", paste(basename(c(TABLES, FIGURES)), collapse = ", "), "\n")
cat("  Gene panel   :", length(candidate_genes), "genes\n")
cat("  Seed         :", SEED, "\n\n")