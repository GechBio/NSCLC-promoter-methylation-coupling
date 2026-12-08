# ==============================================================================
# Script 02: Feature Construction — Gene-Level Methylation and Expression
#
# Author:   Getachew Derbew Belay
# Date:     November 2026
# Platform: R 4.5.2
# Contact:  derbew1953@gmail.com / d610113006@tmu.edu.tw
#
# Purpose:  Convert the probe-level 450K matrix from Script 01 into gene-level
#           promoter methylation, pair it with the gene-level expression matrix
#           from the same cohort, drop genes that are uninformative in either
#           layer, and produce the z-scored matrices that Scripts 03 and 04
#           consume.
#
#           This script does not read clinical data. It works exclusively with
#           the cohort object produced by 01_import_cohort.R.
#
# Output:   data_processed/features_gene_meth.rds    genes x patients (raw beta)
#           data_processed/features_gene_expr.rds    genes x patients (log2 TPM+1)
#           data_processed/features_joint.rds        features x patients (z)
#           data_processed/features_meth_only.rds    genes x patients (z)
#           data_processed/features_expr_only.rds    genes x patients (z)
#           data_processed/common_genes.rds          character vector
#           data_processed/promoter_probes.rds       character vector
#           data_processed/gene_to_probes.rds        list (per gene)
#           outputs/tables/feature_counts.csv
#           outputs/tables/gene_probe_summary.csv
#           outputs/tables/correlation_preview.csv
#
# Depends:  00_setup.R must have been sourced.
#           data_processed/cohort.rds produced by 01_import_cohort.R.
#
# Seeds:    none used here (no random operations).
#
# ==============================================================================
# FEATURE CONSTRUCTION LOGIC
# ==============================================================================
#
# Methylation layer:
#   1. Load the 450K manifest via minfi.
#   2. Keep probes whose UCSC_RefGene_Group falls in TSS1500, TSS200, 5'UTR,
#      or 1stExon (promoter region).
#   3. For each candidate gene, collect the probes whose UCSC_RefGene_Name
#      field contains the gene as an exact token (semicolon-separated multi-
#      gene fields split and matched exactly). Exact token matching prevents
#      CDKN2A matching CDKN2A-AS1, or MIR34B matching MIR34A.
#   4. Average beta values across those probes per patient.
#   5. Genes with no promoter probe (HDGFL3) drop out automatically.
#
# Expression layer:
#   1. Extract expr_t from the cohort object (already log2(TPM+1)).
#   2. Drop genes with zero variance (MIR124-1 is the expected casualty).
#
# Joint layer:
#   1. Intersect the genes present in both layers.
#   2. Drop genes with zero variance in either layer.
#   3. Save raw and z-scored matrices.
#
# Expected output for the current cohort (769 patients):
#   - HDGFL3 dropped (no 450K promoter probes)
#   - MIR124-1 dropped (zero expression variance)
#   - MIR124-2 and MIR124-3 may also drop if invariant
#   - 23 (or fewer) genes in the joint set
#   - 46 (or fewer) joint features, one methylation and one expression per gene
# ==============================================================================

source("00_setup.R")

# ==============================================================================
# MODULE 0: LOAD COHORT OBJECT AND ALIGN PATIENTS
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 0, BLOCK 1: Load cohort.rds and extract components
# ------------------------------------------------------------------------------

cat("\n--- Loading cohort ---\n")

cohort_file <- file.path(DATA_PROC, "cohort.rds")
if (!file.exists(cohort_file)) {
  stop("cohort.rds not found. Run 01_import_cohort.R first.")
}

base <- readRDS(cohort_file)

check_point(is.list(base), "cohort.rds is a list", fatal = TRUE)
check_point(all(c("cohort", "meth_patient", "expr_t",
                  "present_genes", "candidate_genes") %in% names(base)),
            "cohort.rds has expected components", fatal = TRUE)

cohort          <- base$cohort
candidate_genes <- base$candidate_genes

cat("  Cohort patients           :", nrow(cohort), "\n")
cat("  Candidate genes           :", length(candidate_genes), "\n")

# ------------------------------------------------------------------------------
# MODULE 0, BLOCK 2: Restrict both molecular layers to the matched cohort
# ------------------------------------------------------------------------------
# Script 01 saved meth_patient for all 827 usable patients and expr_t for all
# 1018 usable patients. Only 769 of those are in the joint cohort. Subset both
# to the same patient order so every downstream feature matrix is aligned.

matched_patients <- cohort$patient_id
n_matched        <- length(matched_patients)

cat("  Matched patients          :", n_matched, "\n")

meth_patient <- base$meth_patient[, matched_patients, drop = FALSE]
check_point(ncol(meth_patient) == n_matched,
            "methylation matrix aligned to matched patients",
            fatal = TRUE)

expr_t <- base$expr_t
check_point(all(matched_patients %in% expr_t$patient_id),
            "every matched patient has expression data",
            fatal = TRUE)

expr_patients <- setdiff(colnames(expr_t), "patient_id")
expr_mat_full <- t(as.matrix(expr_t[, expr_patients, drop = FALSE]))
colnames(expr_mat_full) <- expr_t$patient_id
expr_mat_full <- expr_mat_full[, matched_patients, drop = FALSE]

check_point(ncol(expr_mat_full) == n_matched,
            "expression matrix aligned to matched patients",
            fatal = TRUE)

cat("  Methylation probes        :", nrow(meth_patient), "\n")
cat("  Expression genes          :", nrow(expr_mat_full), "\n")

# Free large unneeded objects before the annotation work.
base$meth_patient <- NULL
base$expr_t       <- NULL

# ==============================================================================
# MODULE 1: GENE-LEVEL METHYLATION
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 1: Load 450K annotation, keep promoter probes in matrix
# ------------------------------------------------------------------------------

cat("\n--- Methylation features ---\n")

if (!requireNamespace("minfi", quietly = TRUE)) {
  stop("Package 'minfi' is required. It is installed as a dependency of ",
       "IlluminaHumanMethylation450kanno.ilmn12.hg19.")
}

anno <- as.data.frame(minfi::getAnnotation(
  IlluminaHumanMethylation450kanno.ilmn12.hg19))

check_point(nrow(anno) > 400000,
            "450K annotation has expected number of probes",
            fatal = TRUE)

promoter_groups <- c("TSS1500", "TSS200", "5'UTR", "1stExon")

is_promoter <- vapply(
  strsplit(as.character(anno$UCSC_RefGene_Group), ";"),
  function(grp) any(grp %in% promoter_groups),
  logical(1))
is_promoter[is.na(is_promoter)] <- FALSE

anno_prom <- anno[is_promoter, c("Name", "UCSC_RefGene_Name")]
anno_prom <- anno_prom[anno_prom$Name %in% rownames(meth_patient), ]

cat("  Promoter probes in matrix :", nrow(anno_prom), "\n")

check_point(nrow(anno_prom) > 0,
            "at least one promoter probe matched the matrix",
            fatal = TRUE)

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 2: Map candidate genes to promoter probes (exact match)
# ------------------------------------------------------------------------------
# Exact-token matching via a (^|;)GENE($|;) regex. Prevents accidental matches
# against prefixes (e.g. CDKN2A vs CDKN2A-AS1, MIR34B vs MIR34BCHG) and
# against suffixes. The UCSC_RefGene_Name field is a semicolon-separated
# list of gene symbols, one per probe.

find_probes_for_gene <- function(gene_symbol) {
  pattern <- paste0("(^|;)", gene_symbol, "($|;)")
  anno_prom$Name[grepl(pattern, anno_prom$UCSC_RefGene_Name)]
}

gene_to_probes <- setNames(
  lapply(candidate_genes, find_probes_for_gene),
  candidate_genes)

n_probes_per_gene <- vapply(gene_to_probes, length, integer(1))

cat("\n  Probes per candidate gene:\n")
print(n_probes_per_gene)

genes_with_no_probes <- names(n_probes_per_gene)[n_probes_per_gene == 0]
if (length(genes_with_no_probes) > 0) {
  cat("\n  Genes with zero promoter probes (dropped from methylation):\n")
  cat("   ", paste(genes_with_no_probes, collapse = ", "), "\n")
}

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 3: Compute mean promoter methylation per gene per patient
# ------------------------------------------------------------------------------

genes_with_probes <- names(gene_to_probes)[n_probes_per_gene > 0]

gene_meth <- matrix(
  NA_real_,
  nrow = length(genes_with_probes),
  ncol = ncol(meth_patient),
  dimnames = list(genes_with_probes, colnames(meth_patient)))

for (g in genes_with_probes) {
  probes <- intersect(gene_to_probes[[g]], rownames(meth_patient))
  if (length(probes) == 0) next
  gene_meth[g, ] <- colMeans(
    meth_patient[probes, , drop = FALSE], na.rm = TRUE)
}

rm(meth_patient)

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 4: Missingness handling
# ------------------------------------------------------------------------------
# Beta values are usually complete after the sesame pipeline. If a patient has
# NA in every probe for a gene, colMeans returns NaN (which is.na treats as
# TRUE). Any gene with > 5% missing is dropped; below that threshold, missing
# values are imputed with the gene mean.

missing_frac <- rowMeans(is.na(gene_meth))

cat("\n  Methylation genes with missing values:\n")
if (any(missing_frac > 0)) {
  print(round(missing_frac[missing_frac > 0], 3))
} else {
  cat("    none\n")
}

drop_missing_meth <- missing_frac > 0.05
if (any(drop_missing_meth)) {
  cat("  Dropping genes with >5% missing methylation:\n")
  cat("   ", paste(names(missing_frac)[drop_missing_meth], collapse = ", "), "\n")
}
gene_meth <- gene_meth[!drop_missing_meth, , drop = FALSE]

for (i in seq_len(nrow(gene_meth))) {
  na_idx <- which(is.na(gene_meth[i, ]))
  if (length(na_idx) > 0) {
    gene_meth[i, na_idx] <- mean(gene_meth[i, ], na.rm = TRUE)
  }
}

cat("  Methylation genes retained:", nrow(gene_meth), "\n")

# ------------------------------------------------------------------------------
# MODULE 1, BLOCK 5: Drop genes with zero methylation variance
# ------------------------------------------------------------------------------
# A gene whose promoter is uniformly unmethylated (or uniformly methylated)
# across every patient cannot contribute to clustering and cannot be
# correlated with expression meaningfully. Drop it.

meth_var  <- apply(gene_meth, 1, var)
meth_zero <- names(meth_var)[meth_var < 1e-8]

if (length(meth_zero) > 0) {
  cat("  Genes with zero variance in methylation (dropped):\n")
  cat("   ", paste(meth_zero, collapse = ", "), "\n")
  gene_meth <- gene_meth[!colnames(gene_meth) %in% character(0), , drop = FALSE]
  gene_meth <- gene_meth[!rownames(gene_meth) %in% meth_zero, , drop = FALSE]
}

cat("  Methylation genes retained:", nrow(gene_meth), "\n")

# ==============================================================================
# MODULE 2: GENE-LEVEL EXPRESSION
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 1: Restrict to methylation-layer genes
# ------------------------------------------------------------------------------

cat("\n--- Expression features ---\n")

expr_mat <- expr_mat_full[intersect(rownames(expr_mat_full), rownames(gene_meth)), ,
                          drop = FALSE]
rm(expr_mat_full)

cat("  Expression genes matched  :", nrow(expr_mat), "\n")

# ------------------------------------------------------------------------------
# MODULE 2, BLOCK 2: Drop zero-variance genes
# ------------------------------------------------------------------------------
# MIR124-1 is the expected casualty (invariant in TCGA). Other small RNAs may
# follow if they are uniformly low or uniform across patients.

expr_var <- apply(expr_mat, 1, var)
expr_zero <- names(expr_var)[expr_var < 1e-8]

if (length(expr_zero) > 0) {
  cat("  Genes with zero variance in expression (dropped):\n")
  cat("   ", paste(expr_zero, collapse = ", "), "\n")
}

expr_mat <- expr_mat[expr_var >= 1e-8, , drop = FALSE]

cat("  Expression genes retained :", nrow(expr_mat), "\n")

# ==============================================================================
# MODULE 3: JOINT FEATURE MATRIX
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 3, BLOCK 1: Intersect genes present in both layers
# ------------------------------------------------------------------------------

cat("\n--- Joint feature matrix ---\n")

common_genes <- sort(intersect(rownames(gene_meth), rownames(expr_mat)))

cat("  Genes in both layers      :", length(common_genes), "\n")

if (length(common_genes) < 5) {
  stop("Fewer than 5 genes common to both layers. ",
       "Investigate gene-to-probe mapping before proceeding.")
}

gene_meth <- gene_meth[common_genes, , drop = FALSE]
expr_mat  <- expr_mat[common_genes, , drop = FALSE]

# ------------------------------------------------------------------------------
# MODULE 3, BLOCK 2: Z-score each layer across patients
# ------------------------------------------------------------------------------
# For a features x patients matrix, t(scale(t(m))) centers and scales each
# row (feature) across columns (patients). scale() attaches attributes; they
# are stripped so the result is a plain numeric matrix.

zscore_rows <- function(m) {
  z <- t(scale(t(m)))
  attr(z, "scaled:center") <- NULL
  attr(z, "scaled:scale")  <- NULL
  z
}

gene_meth_z <- zscore_rows(gene_meth)
expr_mat_z  <- zscore_rows(expr_mat)

# ------------------------------------------------------------------------------
# MODULE 3, BLOCK 3: Build the joint feature matrix
# ------------------------------------------------------------------------------
# Features are named METH_<GENE> and EXPR_<GENE> so heatmaps in Scripts 04 and
# 08 can annotate rows by layer without tracking row order separately.

joint_z <- rbind(gene_meth_z, expr_mat_z)
rownames(joint_z) <- c(paste0("METH_", common_genes),
                       paste0("EXPR_", common_genes))

cat("  Joint matrix dimensions   :",
    nrow(joint_z), "features x", ncol(joint_z), "patients\n")

# ==============================================================================
# MODULE 4: DIAGNOSTIC — correlation preview
# ==============================================================================
# A light per-gene Spearman correlation check. This is not the full stratified
# correlation analysis (that is Script 03); it is here so that any gene whose
# expression values are silent (flat, zero, or misaligned) is caught before
# clustering runs.

cor_preview <- tibble::tibble(
  gene = common_genes,
  rho  = vapply(common_genes, function(g) {
    suppressWarnings(cor(gene_meth[g, ], expr_mat[g, ],
                         method = "spearman"))
  }, numeric(1)),
  meth_sd = apply(gene_meth, 1, sd),
  expr_sd = apply(expr_mat,  1, sd)
) |>
  dplyr::arrange(rho)

cat("\n--- Correlation preview (overall cohort) ---\n")
print(cor_preview, n = nrow(cor_preview))

readr::write_csv(cor_preview,
                 file.path(TABLES, "correlation_preview.csv"))

# ==============================================================================
# MODULE 5: SAVE OUTPUTS
# ==============================================================================

# ------------------------------------------------------------------------------
# MODULE 5, BLOCK 1: Save all matrices
# ------------------------------------------------------------------------------

saveRDS(gene_meth,   file.path(DATA_PROC, "features_gene_meth.rds"))
saveRDS(expr_mat,    file.path(DATA_PROC, "features_gene_expr.rds"))
saveRDS(joint_z,     file.path(DATA_PROC, "features_joint.rds"))
saveRDS(gene_meth_z, file.path(DATA_PROC, "features_meth_only.rds"))
saveRDS(expr_mat_z,  file.path(DATA_PROC, "features_expr_only.rds"))
saveRDS(common_genes, file.path(DATA_PROC, "common_genes.rds"))
saveRDS(gene_to_probes[common_genes],
        file.path(DATA_PROC, "gene_to_probes.rds"))

all_probes_used <- unique(unlist(gene_to_probes[common_genes]))
saveRDS(all_probes_used, file.path(DATA_PROC, "promoter_probes.rds"))

cat("\n  Saved feature matrices to data_processed/\n")

# ------------------------------------------------------------------------------
# MODULE 5, BLOCK 2: Feature count summary (Methods paragraph input)
# ------------------------------------------------------------------------------

feature_counts <- tibble::tibble(
  step = c(
    "Candidate genes (systematic review panel)",
    "Genes with promoter probes on 450K",
    "Genes with non-zero methylation variance",
    "Genes with non-zero expression variance",
    "Genes present in both layers (joint set)",
    "Joint matrix features (methylation + expression)"
  ),
  n = c(
    length(candidate_genes),
    length(setdiff(candidate_genes, genes_with_no_probes)),
    nrow(gene_meth),
    nrow(expr_mat),
    length(common_genes),
    nrow(joint_z)
  ))

readr::write_csv(feature_counts,
                 file.path(TABLES, "feature_counts.csv"))

# ------------------------------------------------------------------------------
# MODULE 5, BLOCK 3: Gene-probe summary (supplementary table input)
# ------------------------------------------------------------------------------

gene_probe_summary <- tibble::tibble(
  gene     = candidate_genes,
  n_probes = as.integer(n_probes_per_gene[candidate_genes]),
  in_meth  = candidate_genes %in% rownames(gene_meth),
  in_expr  = candidate_genes %in% rownames(expr_mat),
  in_joint = candidate_genes %in% common_genes)

readr::write_csv(gene_probe_summary,
                 file.path(TABLES, "gene_probe_summary.csv"))

# ------------------------------------------------------------------------------
# MODULE 5, BLOCK 4: Console summary
# ------------------------------------------------------------------------------

cat("\n")
cat("===============================================================\n")
cat("SCRIPT 02 COMPLETE — FEATURES CONSTRUCTED\n")
cat("===============================================================\n")
cat("\n--- Feature counts ---\n")
print(feature_counts)
cat("\n--- Gene inclusion ---\n")
print(gene_probe_summary, n = nrow(gene_probe_summary))
cat("\n--- Joint matrix ---\n")
cat("  Dimensions :", nrow(joint_z), "features x",
    ncol(joint_z), "patients\n")
cat("  Genes used :", paste(common_genes, collapse = ", "), "\n\n")
cat("Outputs written:\n")
cat("  data_processed/features_gene_meth.rds\n")
cat("  data_processed/features_gene_expr.rds\n")
cat("  data_processed/features_joint.rds\n")
cat("  data_processed/features_meth_only.rds\n")
cat("  data_processed/features_expr_only.rds\n")
cat("  data_processed/common_genes.rds\n")
cat("  data_processed/promoter_probes.rds\n")
cat("  data_processed/gene_to_probes.rds\n")
cat("  outputs/tables/feature_counts.csv\n")
cat("  outputs/tables/gene_probe_summary.csv\n")
cat("  outputs/tables/correlation_preview.csv\n")
cat("===============================================================\n\n")