# ==============================================================================
# Script 12b: External validation of the LUAD coupling in GSE32867
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Validates the TCGA-LUAD methylation-expression coupling in an
#           independent cohort (Selamat et al., Genome Res 2012): 58 lung
#           adenocarcinomas with Illumina 27K methylation (GSE32861) and
#           Illumina WG-6 v3 expression (GSE32863) from the same tumours.
#           Rules fixed in protocol/amendment_v1.2_replication.md, written
#           before these data were analysed:
#             Primary 1: sign concordance of rho (validation vs TCGA-LUAD)
#                        among genes coupled in the TCGA-LUAD discovery
#                        analysis (script 03g), binomial test against 50%.
#             Primary 2: Spearman correlation of TCGA-LUAD rho with validation
#                        rho across all genes in common.
#             Secondary: per-gene replication = same sign, nominal p < 0.05,
#                        |rho| >= 0.20 in the validation cohort.
#           Additional fixed made before running: methylation probes
#           with |Distance_to_TSS| <= 1500 bp; gene methylation = mean beta of
#           those probes; for genes with several expression probes the probe
#           with the highest mean expression is used; tumour samples only,
#           matched by subject ID. LUSC is not validated (no cohort found).
#           Discovery calls are the UNADJUSTED primary calls (the validation
#           cohort has no purity estimate); calls under M2 are a sensitivity.
#
# Output:   outputs/tables/table_validation_GSE32867.csv
#           outputs/tables/table_validation_summary.csv
#           outputs/figures/fig_validation_GSE32867.pdf
#
# Depends:  00_setup.R, 12a (shared_data/geo/*_eset.rds), 03g, 03h
# ==============================================================================

source("00_setup.R")
suppressPackageStartupMessages(library(Biobase))

geo_dir <- file.path(SHARED_DATA, "geo")
m_es <- readRDS(file.path(geo_dir, "GSE32861_eset.rds"))[[1]]
x_es <- readRDS(file.path(geo_dir, "GSE32863_eset.rds"))[[1]]
MAX_DIST <- 1500
RHO_MIN  <- 0.20

# ---------------- tumour samples matched by subject ----------------
# titles look like "Lung adenocarcinoma 05L12_T (methylation)"; subject IDs are not all of the 05L12 form
subj <- function(es) sub("^.* ([^ ]+)_([NT]) \\(.*$", "\\1", pData(es)$title)
typ  <- function(es) sub("^.* ([^ ]+)_([NT]) \\(.*$", "\\2", pData(es)$title)
mt <- which(typ(m_es) == "T"); xt <- which(typ(x_es) == "T")
sm <- subj(m_es)[mt]; sx <- subj(x_es)[xt]
common <- intersect(sm, sx)
cat("  Tumours: methylation", length(sm), "| expression", length(sx), "| matched", length(common), "\n")
check_point(length(common) >= 50, "at least 50 matched tumours", fatal = TRUE)

B <- exprs(m_es)[, mt[match(common, sm)], drop = FALSE]; colnames(B) <- common
E <- exprs(x_es)[, xt[match(common, sx)], drop = FALSE]; colnames(E) <- common
cat("  Methylation value range:", signif(range(B, na.rm = TRUE), 3), "(expect 0-1 beta)\n")
cat("  Expression value range :", signif(range(E, na.rm = TRUE), 3), "\n")
if (max(E, na.rm = TRUE) > 100) { E <- log2(pmax(E, 1)); cat("  Expression log2-transformed (values were on a raw scale)\n") }
check_point(max(B, na.rm = TRUE) <= 1.0001 && min(B, na.rm = TRUE) >= -0.0001,
            "methylation values are on the beta (0-1) scale", fatal = TRUE)

# ---------------- gene-level matrices ----------------
fm <- fData(m_es)[rownames(B), ]
dist <- suppressWarnings(as.numeric(fm$Distance_to_TSS))
ok <- !is.na(dist) & abs(dist) <= MAX_DIST & !is.na(fm$Symbol) & nzchar(as.character(fm$Symbol))
cat("  27K probes kept (|Distance_to_TSS| <=", MAX_DIST, "and a gene symbol):", sum(ok), "of", nrow(B), "\n")
Bk  <- B[ok, , drop = FALSE]
grp <- split(seq_len(nrow(Bk)), as.character(fm$Symbol[ok]))
gB  <- t(vapply(grp, function(i) colMeans(Bk[i, , drop = FALSE], na.rm = TRUE), numeric(ncol(Bk))))
colnames(gB) <- colnames(B)

fx <- fData(x_es)[rownames(E), ]
okx <- !is.na(fx$Symbol) & nzchar(as.character(fx$Symbol))
Ex <- E[okx, ]; sy <- as.character(fx$Symbol[okx])
ord <- order(sy, -rowMeans(Ex)); Ex <- Ex[ord, ]; sy <- sy[ord]
gE <- Ex[!duplicated(sy), ]; rownames(gE) <- sy[!duplicated(sy)]

# ---------------- validation correlations ----------------
disc <- readr::read_csv(file.path(TABLES, "table_panel_coupling.csv"), show_col_types = FALSE)
adj  <- readr::read_csv(file.path(TABLES, "table_panel_coupling_adjusted.csv"), show_col_types = FALSE)
genes <- Reduce(intersect, list(rownames(gB), rownames(gE), disc$gene))
cat("  Panel genes present in the validation data:", length(genes), "of", nrow(disc), "\n")
check_point(length(genes) >= 200, "at least 200 genes in common", fatal = TRUE)

rho <- p <- numeric(length(genes))
for (i in seq_along(genes)) {
  ct <- suppressWarnings(cor.test(gB[genes[i], ], gE[genes[i], ], method = "spearman", exact = FALSE))
  rho[i] <- unname(ct$estimate); p[i] <- ct$p.value
}
n_val <- length(common)
v <- data.frame(gene = genes, n_val = n_val, rho_val = rho, p_val = p)
v$rho_tcga <- disc$rho_LUAD[match(genes, disc$gene)]
v$call_tcga <- disc$call_LUAD[match(genes, disc$gene)]
v$call_tcga_M2 <- adj$call_M2_CPE_LUMP_LUAD[match(genes, adj$gene)]
v$same_sign <- sign(v$rho_val) == sign(v$rho_tcga)
v$replicated <- v$same_sign & v$p_val < 0.05 & abs(v$rho_val) >= RHO_MIN
readr::write_csv(v, file.path(TABLES, "table_validation_GSE32867.csv"))

# ---------------- summary metrics ----------------
conc <- function(d, label) {
  k <- sum(d$same_sign); n <- nrow(d)
  bt <- binom.test(k, n, 0.5)
  data.frame(set = label, n_genes = n, same_sign = k, pct_same_sign = round(100 * k / n, 1),
             binom_p = signif(bt$p.value, 3), ci_lo = round(100 * bt$conf.int[1], 1), ci_hi = round(100 * bt$conf.int[2], 1),
             replicated_n = sum(d$replicated), replicated_pct = round(100 * mean(d$replicated), 1))
}
sets <- rbind(
  conc(v[v$call_tcga != "none", ],                 "TCGA-LUAD coupled (primary)"),
  conc(v[v$call_tcga == "neg", ],                  "  of which negative"),
  conc(v[v$call_tcga == "pos", ],                  "  of which positive"),
  conc(v[v$call_tcga_M2 != "none", ],              "TCGA-LUAD coupled after CPE+LUMP (sensitivity)"),
  conc(v[v$call_tcga == "none", ],                 "TCGA-LUAD not coupled (comparison)"),
  conc(v[abs(v$rho_tcga) < 0.05, ],                "TCGA-LUAD |rho| < 0.05 (comparison)"))
ct_all <- suppressWarnings(cor.test(v$rho_tcga, v$rho_val, method = "spearman", exact = FALSE))
ct_cpl <- with(v[v$call_tcga != "none", ], suppressWarnings(cor.test(rho_tcga, rho_val, method = "spearman", exact = FALSE)))
readr::write_csv(sets, file.path(TABLES, "table_validation_summary.csv"))

# ---------------- figure ----------------
p1 <- ggplot2::ggplot(v, ggplot2::aes(rho_tcga, rho_val, colour = call_tcga != "none")) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey70") + ggplot2::geom_vline(xintercept = 0, colour = "grey70") +
  ggplot2::geom_point(alpha = 0.4, size = 0.8) +
  ggplot2::scale_colour_manual(values = c("TRUE" = "#1F78B4", "FALSE" = "grey50"),
                               labels = c("TRUE" = "coupled in TCGA-LUAD", "FALSE" = "not coupled"), name = NULL) +
  ggplot2::labs(x = "Spearman rho, TCGA-LUAD (n = 425)", y = paste0("Spearman rho, GSE32867 (n = ", n_val, ")")) +
  ggplot2::theme_bw(base_size = 11)
ggplot2::ggsave(file.path(FIGURES, "fig_validation_GSE32867.pdf"), p1, width = 6, height = 5)

cat("\n=== SCRIPT 12b COMPLETE: VALIDATION IN GSE32867 (LUAD, n =", n_val, ") ===\n")
cat("\nGenes in common:", length(genes), "\n\nSign concordance and per-gene replication:\n")
print(sets, row.names = FALSE)
cat("\nSpearman correlation of rho (TCGA vs GSE32867): all genes rho =", round(unname(ct_all$estimate), 3),
    "(p =", signif(ct_all$p.value, 3), "); coupled genes rho =", round(unname(ct_cpl$estimate), 3), "\n")
cat("\nOriginal genes:\n")
print(v[v$gene %in% disc$gene[disc$tier1_original],
        c("gene", "rho_tcga", "rho_val", "p_val", "replicated")], digits = 3, row.names = FALSE)
cat("\nSend me the printed output and outputs/tables/table_validation_summary.csv\n")