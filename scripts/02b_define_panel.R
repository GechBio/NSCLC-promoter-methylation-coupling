# ==============================================================================
# Script 02b: Define the expanded gene panel (applies protocol v1.1 filters)
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Builds gene-level promoter methylation and expression for every
#           protein-coding gene, applies the filters F1-F5 of
#           protocol/gene_panel_protocol_v1.1.md, and saves the panel.
#           NO correlation between methylation and expression is computed here.
#
# Output:   data_processed/panel_meth_raw.rds    genes x patients (mean beta)
#           data_processed/panel_expr_log2tpm.rds genes x patients (log2 TPM+1)
#           data_processed/panel_genes.rds         character vector (Tier 2)
#           data_processed/panel_gene_to_probes.rds
#           outputs/tables/panel_filter_flags.csv  one row per gene, all flags
#           outputs/tables/panel_filter_counts.csv genes remaining after each filter
#
# Depends:  00_setup.R, 01 (cohort.rds), 01c (expr_full_log2tpm.rds)
# Seeds:    none
# Memory:   ~6-8 GB peak (cohort.rds holds the full 450K matrix); restart R first
# ==============================================================================

source("00_setup.R")

PROTOCOL <- "protocol/gene_panel_protocol_v1.1.md"
if (file.exists(PROTOCOL)) {
  cat("  Protocol file md5:", unname(tools::md5sum(PROTOCOL)), "\n")
} else {
  cat("  [warn] protocol file not found at", PROTOCOL,
      "- copy it into the project folder and record its md5.\n")
}

EXPR_MIN_LOG2 <- log2(0.5 + 1)   # F3
METH_SD_MIN   <- 0.03            # F4
MISS_MAX      <- 0.05            # F2
MIN_N         <- 50              # F5

base    <- readRDS(file.path(DATA_PROC, "cohort.rds"))
cohort  <- base$cohort
ids     <- cohort$patient_id
hist    <- cohort$histology
cat("  Cohort:", length(ids), "patients;",
    paste(names(table(hist)), table(hist), collapse = ", "), "\n")

expr_full <- readRDS(file.path(DATA_PROC, "expr_full_log2tpm.rds"))
check_point(all(ids %in% colnames(expr_full)), "all matched patients have full expression", fatal = TRUE)
expr_full <- expr_full[, ids, drop = FALSE]

# ---------------- Methylation: gene-level mean over promoter probes ----------------
# Memory-lean order: find promoter probes from the (small) annotation first, then
# keep only those rows and the matched patients, so the full 450K matrix is never copied.
anno <- as.data.frame(minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))
promoter_groups <- c("TSS1500", "TSS200", "5'UTR", "1stExon")
is_prom <- vapply(strsplit(as.character(anno$UCSC_RefGene_Group), ";"),
                  function(g) any(g %in% promoter_groups), logical(1))
is_prom[is.na(is_prom)] <- FALSE
ap <- anno[is_prom, c("Name", "UCSC_RefGene_Name")]
rm(anno, is_prom); invisible(gc())

meth <- base$meth_patient
base$meth_patient <- NULL
if (!is.matrix(meth)) meth <- as.matrix(meth)
invisible(gc())
keep_rows <- rownames(meth) %in% ap$Name
meth <- meth[keep_rows, ids, drop = FALSE]
invisible(gc())
ap <- ap[ap$Name %in% rownames(meth), ]
cat("  Promoter probes in matrix:", nrow(ap), "\n")

# probe -> gene tokens (exact symbol match, same rule as script 02)
tok <- strsplit(as.character(ap$UCSC_RefGene_Name), ";")
pg  <- data.frame(probe = rep(ap$Name, lengths(tok)), gene = unlist(tok),
                  stringsAsFactors = FALSE)
pg  <- unique(pg[nzchar(pg$gene), ])
gene_to_probes_all <- split(pg$probe, pg$gene)

# F1: protein-coding symbols with expression data
genes_f1 <- rownames(expr_full)
flags <- data.frame(gene = genes_f1, F1_protein_coding = TRUE, stringsAsFactors = FALSE)
flags$n_probes <- lengths(gene_to_probes_all[genes_f1])
flags$n_probes[is.na(flags$n_probes)] <- 0L
flags$F2a_has_probe <- flags$n_probes > 0

genes_f2 <- flags$gene[flags$F2a_has_probe]
cat("  Genes with >= 1 promoter probe:", length(genes_f2), "of", length(genes_f1), "\n")

gm <- matrix(NA_real_, length(genes_f2), length(ids), dimnames = list(genes_f2, ids))
for (g in genes_f2) gm[g, ] <- colMeans(meth[gene_to_probes_all[[g]], , drop = FALSE], na.rm = TRUE)
rm(meth); invisible(gc())

miss <- rowMeans(is.na(gm))             # NaN counts as NA
flags$meth_missing_frac <- miss[flags$gene]
flags$F2b_missing_ok <- flags$F2a_has_probe & !is.na(flags$meth_missing_frac) & flags$meth_missing_frac <= MISS_MAX
ok2 <- flags$gene[flags$F2b_missing_ok]
gm  <- gm[ok2, , drop = FALSE]
for (i in seq_len(nrow(gm))) {                     # mean imputation (< 5% missing), as script 02
  na <- which(is.na(gm[i, ])); if (length(na)) gm[i, na] <- mean(gm[i, ], na.rm = TRUE)
}

# ---------------- F3, F4, F5 ----------------
ex <- expr_full[ok2, , drop = FALSE]
med_by <- function(m, idx) apply(m[, idx, drop = FALSE], 1, median)
flags$med_expr_LUAD <- flags$med_expr_LUSC <- NA_real_
flags$med_expr_LUAD[match(ok2, flags$gene)] <- med_by(ex, which(hist == "LUAD"))
flags$med_expr_LUSC[match(ok2, flags$gene)] <- med_by(ex, which(hist == "LUSC"))
flags$F3_expressed <- !is.na(flags$med_expr_LUAD) &
  (flags$med_expr_LUAD > EXPR_MIN_LOG2 | flags$med_expr_LUSC > EXPR_MIN_LOG2)

flags$meth_sd <- NA_real_
flags$meth_sd[match(ok2, flags$gene)] <- apply(gm, 1, sd)
flags$F4_meth_variable <- !is.na(flags$meth_sd) & flags$meth_sd >= METH_SD_MIN

ev <- apply(ex, 1, var)
flags$expr_var <- NA_real_; flags$expr_var[match(ok2, flags$gene)] <- ev
flags$F5_expr_nonconstant <- !is.na(flags$expr_var) & flags$expr_var >= 1e-8
flags$F5_n_ok <- !is.na(flags$meth_sd)   # complete data (no NA) in all patients after imputation rule

flags$tier1_original <- flags$gene %in% base$candidate_genes
flags$in_panel <- with(flags, F1_protein_coding & F2a_has_probe & F2b_missing_ok &
                         F3_expressed & F4_meth_variable & F5_expr_nonconstant & F5_n_ok)

# ---------------- Counts after each step ----------------
cnt <- tibble::tibble(
  step = c("Protein-coding genes with expression (F1)",
           "... with >= 1 promoter probe on 450K (F2a)",
           "... and <= 5% missing methylation (F2b)",
           "... and expressed, median log2(TPM+1) > 0.585 in LUAD or LUSC (F3)",
           "... and methylation SD >= 0.03 (F4)",
           "... and non-constant expression (F5) = Tier 2 panel"),
  n = c(sum(flags$F1_protein_coding),
        sum(flags$F1_protein_coding & flags$F2a_has_probe),
        sum(flags$F2b_missing_ok),
        sum(flags$F2b_missing_ok & flags$F3_expressed),
        sum(flags$F2b_missing_ok & flags$F3_expressed & flags$F4_meth_variable),
        sum(flags$in_panel)))
print(as.data.frame(cnt), row.names = FALSE)

panel <- flags$gene[flags$in_panel]
cat("\n  Tier 1 genes (original) in the Tier 2 panel:",
    sum(flags$tier1_original & flags$in_panel), "of", sum(flags$tier1_original), "\n")
cat("  Tier 1 genes that fail a filter (reported, not rescued):\n")
print(flags[flags$tier1_original & !flags$in_panel,
            c("gene", "n_probes", "F3_expressed", "F4_meth_variable")], row.names = FALSE)

# Consistency check vs script 02 for Tier 1 probe sets
g2p_old <- readRDS(file.path(DATA_PROC, "gene_to_probes.rds"))
same <- vapply(intersect(names(g2p_old), names(gene_to_probes_all)),
               function(g) setequal(g2p_old[[g]], gene_to_probes_all[[g]]), logical(1))
check_point(all(same), paste0("probe sets match script 02 for ", length(same), " original genes"))

saveRDS(gm[panel, , drop = FALSE],  file.path(DATA_PROC, "panel_meth_raw.rds"))
saveRDS(ex[panel, , drop = FALSE],  file.path(DATA_PROC, "panel_expr_log2tpm.rds"))
saveRDS(panel,                      file.path(DATA_PROC, "panel_genes.rds"))
saveRDS(gene_to_probes_all[panel],  file.path(DATA_PROC, "panel_gene_to_probes.rds"))
readr::write_csv(flags, file.path(TABLES, "panel_filter_flags.csv"))
readr::write_csv(cnt,   file.path(TABLES, "panel_filter_counts.csv"))

cat("\n=== SCRIPT 02b COMPLETE: PANEL DEFINED (no coupling computed) ===\n")
cat("  Tier 2 panel size:", length(panel), "genes\n")
cat("  Send me the printed counts and outputs/tables/panel_filter_counts.csv\n")