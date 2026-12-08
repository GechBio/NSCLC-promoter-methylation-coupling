# ==============================================================================
# Script 12e: Replication of the LUAD-vs-LUSC difference in GSE60645
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  protocol amendment v1.5 has been Implemented before analysis.
#           For each gene, d = atanh(rho_LUAD) - atanh(rho_LUSC) in TCGA
#           (unadjusted) and in GSE60645 (77 LUAD, 22 LUSC).
#             Metric 1: % of genes with TCGA het FDR < 0.05 that have the same
#                       sign of d in GSE60645 (comparison: TCGA het FDR >= 0.5)
#             Metric 2: Spearman correlation of d across all genes in common
#           Significance by permuting the LUAD/LUSC labels across the 99
#           GSE60645 tumours (sizes 77/22 kept), 500 permutations, seed 123.
#           Sensitivity: genes with het FDR < 0.05 under the fully adjusted M3.
#
# Output:   outputs/tables/table_validation_histology_difference.csv
#           outputs/tables/table_validation_histology_difference_summary.csv
#           outputs/figures/fig_validation_histology_difference.pdf
#
# Depends:  00_setup.R, 02b, 03g, 03j, 12c (GSE60645_eset.rds)
# ==============================================================================

source("00_setup.R")
suppressPackageStartupMessages({ library(Biobase); library(GEOquery) })
options(timeout = 3600)
N_PERM <- 500

geo_dir <- file.path(SHARED_DATA, "geo")
g <- readRDS(file.path(geo_dir, "GSE60645_eset.rds"))
x_es <- g[[which(vapply(g, annotation, "") == "GPL10558")]]
m_es <- g[[which(vapply(g, annotation, "") == "GPL13534")]]

# ---------------- same sample matching and gene-level data as script 12d ----------------
px <- pData(x_es); pm <- pData(m_es)
x_id <- sub("_gene_expression$", "", px$title)
x_h  <- sub("^histological subtype: ", "", px$characteristics_ch1)
m_tumour <- pm$source_name_ch1 == "Lung tumor"
keepx <- x_h %in% c("AC", "SqCC")
cv <- data.frame(id = x_id[keepx], hist = ifelse(x_h[keepx] == "AC", "LUAD", "LUSC"),
                 x_col = which(keepx), stringsAsFactors = FALSE)
cv$m_col <- which(m_tumour)[match(cv$id, pm$title[m_tumour])]
cv <- cv[!is.na(cv$m_col), ]
cat("  Matched tumours: LUAD", sum(cv$hist == "LUAD"), "| LUSC", sum(cv$hist == "LUSC"), "\n")

g2p <- readRDS(file.path(DATA_PROC, "panel_gene_to_probes.rds"))
B <- exprs(m_es)[, cv$m_col, drop = FALSE]
have <- vapply(g2p, function(p) sum(p %in% rownames(B)), integer(1))
gB <- t(vapply(names(g2p)[have > 0],
               function(gn) colMeans(B[intersect(g2p[[gn]], rownames(B)), , drop = FALSE], na.rm = TRUE),
               numeric(ncol(B))))

gpl <- Table(getGEO("GPL10558", destdir = geo_dir))
sym_col <- intersect(c("Symbol", "ILMN_Gene"), colnames(gpl))[1]
sym <- gpl[[sym_col]][match(rownames(x_es), gpl$ID)]
E <- log2(pmax(exprs(x_es)[, cv$x_col, drop = FALSE], 1))
okx <- !is.na(sym) & nzchar(as.character(sym))
E <- E[okx, ]; sym <- as.character(sym[okx])
ord <- order(sym, -rowMeans(E)); E <- E[ord, ]; sym <- sym[ord]
gE <- E[!duplicated(sym), , drop = FALSE]; rownames(gE) <- sym[!duplicated(sym)]

disc <- readr::read_csv(file.path(TABLES, "table_panel_coupling.csv"), show_col_types = FALSE)
m3   <- readr::read_csv(file.path(TABLES, "table_panel_coupling_M3.csv"), show_col_types = FALSE)
genes <- Reduce(intersect, list(rownames(gB), rownames(gE), disc$gene))
cat("  Genes in common:", length(genes), "\n")
gB <- gB[genes, , drop = FALSE]; gE <- gE[genes, , drop = FALSE]

# ---------------- vectorised Spearman by group ----------------
row_ranks_z <- function(m) { r <- t(apply(m, 1, rank)); r <- r - rowMeans(r); r / sqrt(rowSums(r^2)) }
rho_rows <- function(m, e) pmax(pmin(rowSums(row_ranks_z(m) * row_ranks_z(e)), 1), -1)
d_val_fun <- function(lab) {
  a <- which(lab == "LUAD"); s <- which(lab == "LUSC")
  atanh(rho_rows(gB[, a], gE[, a])) - atanh(rho_rows(gB[, s], gE[, s]))
}

d_tcga <- atanh(disc$rho_LUAD[match(genes, disc$gene)]) - atanh(disc$rho_LUSC[match(genes, disc$gene)])
het_u  <- disc$het_fdr[match(genes, disc$gene)]
het_m3 <- m3$het_fdr_M3[match(genes, m3$gene)]
sig_u  <- het_u < 0.05; sig_m3 <- !is.na(het_m3) & het_m3 < 0.05; nul <- het_u >= 0.5

# genes whose values are constant within a group have an undefined rho (NaN); they are left out of every metric
metrics <- function(d) c(conc_sig    = mean(sign(d[sig_u]) == sign(d_tcga[sig_u]), na.rm = TRUE),
                         conc_sig_m3 = mean(sign(d[sig_m3]) == sign(d_tcga[sig_m3]), na.rm = TRUE),
                         conc_null   = mean(sign(d[nul]) == sign(d_tcga[nul]), na.rm = TRUE),
                         cor_all     = suppressWarnings(cor(d, d_tcga, method = "spearman",
                                                            use = "pairwise.complete.obs")))

lab <- cv$hist
obs_d <- d_val_fun(lab); obs <- metrics(obs_d)
cat("  Genes with undefined d in GSE60645 (constant values in a group):", sum(is.na(obs_d)), "of", length(obs_d), "\n")

set.seed(SEED)
perm <- t(vapply(seq_len(N_PERM), function(b) metrics(d_val_fun(sample(lab))), numeric(4)))
pval <- vapply(names(obs), function(k) (1 + sum(perm[, k] >= obs[k], na.rm = TRUE)) / (1 + N_PERM), numeric(1))

sm <- data.frame(
  metric = c("Same sign of d: TCGA het FDR < 0.05 (primary 1)",
             "Same sign of d: TCGA het FDR < 0.05 under M3 (sensitivity)",
             "Same sign of d: TCGA het FDR >= 0.5 (comparison)",
             "Spearman correlation of d, all genes (primary 2)"),
  n_genes  = c(sum(sig_u & !is.na(obs_d)), sum(sig_m3 & !is.na(obs_d)), sum(nul & !is.na(obs_d)), sum(!is.na(obs_d))),
  observed = round(unname(obs), 3),
  perm_mean = round(colMeans(perm, na.rm = TRUE), 3),
  perm_95th = round(apply(perm, 2, quantile, 0.95, na.rm = TRUE), 3),
  perm_p   = signif(unname(pval), 3))
readr::write_csv(sm, file.path(TABLES, "table_validation_histology_difference_summary.csv"))
readr::write_csv(data.frame(gene = genes, d_tcga = d_tcga, d_val = obs_d, het_fdr_tcga = het_u,
                            het_fdr_M3 = het_m3), file.path(TABLES, "table_validation_histology_difference.csv"))

p1 <- ggplot2::ggplot(data.frame(d_tcga, d_val = obs_d, sig = sig_u),
                      ggplot2::aes(d_tcga, d_val, colour = sig)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey70") + ggplot2::geom_vline(xintercept = 0, colour = "grey70") +
  ggplot2::geom_point(alpha = 0.4, size = 0.8) +
  ggplot2::scale_colour_manual(values = c("TRUE" = "#1F78B4", "FALSE" = "grey50"),
                               labels = c("TRUE" = "differs in TCGA (FDR < 0.05)", "FALSE" = "other"), name = NULL) +
  ggplot2::labs(x = "d = z(rho LUAD) - z(rho LUSC), TCGA", y = "d, GSE60645 (77 LUAD, 22 LUSC)") +
  ggplot2::theme_bw(base_size = 11)
ggplot2::ggsave(file.path(FIGURES, "fig_validation_histology_difference.pdf"), p1, width = 6, height = 5)

cat("\n=== SCRIPT 12e COMPLETE: REPLICATION OF THE LUAD-vs-LUSC DIFFERENCE ===\n\n")
print(sm, row.names = FALSE)
cat("\nPermutations:", N_PERM, "(labels shuffled across the", length(lab), "tumours, sizes 77/22 kept)\n")
cat("\nSend me the printed output and outputs/tables/table_validation_histology_difference_summary.csv\n")