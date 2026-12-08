# ==============================================================================
# Script 01c: Full-transcriptome expression (protein-coding genes) for the
#             expanded-panel analysis (protocol: protocol/gene_panel_protocol_v1.md)
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Script 01 kept only the 25 candidate genes from the raw STAR files.
#           This script re-reads the SAME files with the SAME rules (primary
#           tumour only, canonical TCGA IDs, log2(TPM+1), mean over repeated
#           samples of one patient) but keeps ALL protein-coding genes.
#           No filtering on outcome or on methylation is done here.
#
# Output:   data_processed/expr_full_log2tpm.rds   genes x patients (log2 TPM+1)
#           data_processed/expr_full_gene_annotation.csv
#
# Depends:  00_setup.R, data_processed/cohort.rds (script 01)
# Runtime:  ~10-30 min (1,000+ files); progress printed every 100 files.
# Check:    the 25 candidate genes must reproduce cohort.rds$expr_t exactly.
# ==============================================================================

source("00_setup.R")

canonicalize_tcga <- function(x) {
  x <- gsub(".", "-", as.character(x), fixed = TRUE)
  sub("^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}).*$", "\\1", x)
}

base  <- readRDS(file.path(DATA_PROC, "cohort.rds"))
expr_t_old <- base$expr_t
cat("  Existing expression patients:", nrow(expr_t_old), "\n")

sheet <- read.table(file.path(SHARED_DATA, "NSCLC_GDC_Sample_Sheet.tsv"),
                    header = TRUE, sep = "\t", quote = "", comment.char = "",
                    stringsAsFactors = FALSE)   # same reader settings as script 01 (check.names = TRUE)

expr_sheet <- sheet |>
  dplyr::filter(Data.Type        == "Gene Expression Quantification",
                Tissue.Type      == "Tumor",
                Tumor.Descriptor == "Primary")

rna_files <- list.files(METH_DIR,
                        pattern = "\\.rna_seq\\.augmented_star_gene_counts\\.tsv$",
                        recursive = TRUE, full.names = TRUE)
uuid <- basename(dirname(rna_files))
keep <- uuid %in% expr_sheet$File.ID
rna_files <- rna_files[keep]; uuid <- uuid[keep]
pid <- canonicalize_tcga(setNames(expr_sheet$Case.ID, expr_sheet$File.ID)[uuid])
ok  <- !is.na(pid) & nzchar(pid)
rna_files <- rna_files[ok]; pid <- unname(pid[ok])
cat("  STAR files used:", length(rna_files), "\n")

# gene annotation from the first file
first <- data.table::fread(rna_files[1], data.table = FALSE, skip = "gene_id")
stopifnot(all(c("gene_id", "gene_name", "gene_type", "tpm_unstranded") %in% colnames(first)))
ann <- first[, c("gene_id", "gene_name", "gene_type")]
ann <- ann[ann$gene_type == "protein_coding", ]
cat("  Protein-coding rows in STAR file:", nrow(ann), "\n")

mat <- matrix(NA_real_, nrow(ann), length(rna_files),
              dimnames = list(ann$gene_id, pid))
for (i in seq_along(rna_files)) {
  d <- tryCatch(data.table::fread(rna_files[i], data.table = FALSE, skip = "gene_id",
                                  select = c("gene_id", "tpm_unstranded")),
                error = function(e) NULL)
  if (!is.null(d)) mat[, i] <- d$tpm_unstranded[match(ann$gene_id, d$gene_id)]
  if (i %% 100 == 0) cat("    read", i, "of", length(rna_files), "\n")
}
mat[is.na(mat)] <- 0          # same convention as script 01
mat <- log2(mat + 1)

# Average repeated samples of one patient (same rule as script 01)
u   <- unique(colnames(mat))
mat <- vapply(u, function(p) rowMeans(mat[, colnames(mat) == p, drop = FALSE]),
              numeric(nrow(mat)))
rownames(mat) <- ann$gene_id

# Keep the patients already in cohort.rds (same 1,018)
mat <- mat[, intersect(expr_t_old$patient_id, colnames(mat)), drop = FALSE]
cat("  Matrix:", nrow(mat), "genes x", ncol(mat), "patients\n")

# Collapse duplicate gene symbols: keep the Ensembl row with the highest median
# expression (a fixed, outcome-independent rule). Recorded in the annotation file.
ann$median_expr <- apply(mat, 1, median)
ann <- ann[order(ann$gene_name, -ann$median_expr), ]
ann$kept <- !duplicated(ann$gene_name)
cat("  Duplicate-symbol rows removed:", sum(!ann$kept), "\n")
mat <- mat[ann$gene_id[ann$kept], , drop = FALSE]
rownames(mat) <- ann$gene_name[ann$kept]

# --- Reproduction check against script 01 for the 25 candidates --------------
cand <- intersect(colnames(expr_t_old), rownames(mat))
old  <- t(as.matrix(expr_t_old[, cand, drop = FALSE]))
colnames(old) <- expr_t_old$patient_id
new  <- mat[cand, colnames(old), drop = FALSE]
d <- max(abs(old - new))
cat("  Candidate genes compared:", length(cand), "| max abs difference:", signif(d, 3), "\n")
check_point(d < 1e-6, "candidate genes reproduce script 01 expression", fatal = TRUE)

saveRDS(mat, file.path(DATA_PROC, "expr_full_log2tpm.rds"))
readr::write_csv(ann, file.path(DATA_PROC, "expr_full_gene_annotation.csv"))
cat("\n=== SCRIPT 01c COMPLETE ===\n")
cat("  genes x patients:", paste(dim(mat), collapse = " x "), "\n")
cat("  Send me the printed lines above (counts and the max-difference check).\n")