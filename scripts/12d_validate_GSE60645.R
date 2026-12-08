# ==============================================================================
# Script 12d: Second external validation of the coupling in GSE60645
#             (Karlsson et al. 2014): 450K methylation + HumanHT-12 v4
#             expression; LUAD (histology label "AC") and LUSC ("SqCC").
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Applies the metrics of protocol v1.2 / amendment v1.3 (written
#           before these data were analysed):
#             1. sign concordance of rho among genes coupled in the matching
#                TCGA histology (script 03g), binomial test against 50%, with
#                comparison sets (TCGA not-coupled genes; |rho| < 0.05);
#             2. Spearman correlation of TCGA rho with validation rho across
#                all genes in common;
#             secondary: per-gene replication (same sign, nominal p < 0.05,
#                |rho| >= 0.20); interpreted for LUAD only (LUSC n is small).
#           Methylation: mean beta over the SAME promoter probes used in TCGA
#           (data_processed/panel_gene_to_probes.rds from script 02b).
#           Expression: probes mapped by gene symbol (platform GPL10558); for
#           genes with several probes the probe with the highest mean
#           expression. Matching: methylation title "LU14" <-> expression
#           title "LU14_gene_expression". Histology labels come from the
#           expression series.
#
# Output:   outputs/tables/table_validation_GSE60645.csv
#           outputs/tables/table_validation_GSE60645_summary.csv
#           outputs/figures/fig_validation_GSE60645.pdf
#
# Depends:  00_setup.R, 02b, 03g, 03h, 12c (shared_data/geo/GSE60645_eset.rds)
# ==============================================================================

source("00_setup.R")
suppressPackageStartupMessages({ library(Biobase); library(GEOquery) })
options(timeout = 3600)

geo_dir <- file.path(SHARED_DATA, "geo")
g <- readRDS(file.path(geo_dir, "GSE60645_eset.rds"))
x_es <- g[[which(vapply(g, annotation, "") == "GPL10558")]]
m_es <- g[[which(vapply(g, annotation, "") == "GPL13534")]]
RHO_MIN <- 0.20

# ---------------- matching and histology ----------------
px <- pData(x_es); pm <- pData(m_es)
x_id <- sub("_gene_expression$", "", px$title)
x_h  <- sub("^histological subtype: ", "", px$characteristics_ch1)
m_id <- pm$title
m_tumour <- pm$source_name_ch1 == "Lung tumor"
cat("  Expression samples by histology:\n"); print(table(x_h))
keepx <- x_h %in% c("AC", "SqCC")
cohort_v <- data.frame(id = x_id[keepx], hist = ifelse(x_h[keepx] == "AC", "LUAD", "LUSC"),
                       x_col = which(keepx), stringsAsFactors = FALSE)
cohort_v$m_col <- match(cohort_v$id, m_id[m_tumour] )
cohort_v$m_col <- which(m_tumour)[cohort_v$m_col]
cohort_v <- cohort_v[!is.na(cohort_v$m_col), ]
cat("  Matched tumours: LUAD", sum(cohort_v$hist == "LUAD"), "| LUSC", sum(cohort_v$hist == "LUSC"), "\n")
check_point(sum(cohort_v$hist == "LUAD") >= 50, "at least 50 matched LUAD", fatal = TRUE)
check_point(sum(cohort_v$hist == "LUSC") >= 10, "at least 10 matched LUSC", fatal = TRUE)

# ---------------- methylation: TCGA promoter probes ----------------
panel <- readRDS(file.path(DATA_PROC, "panel_genes.rds"))
g2p   <- readRDS(file.path(DATA_PROC, "panel_gene_to_probes.rds"))
B <- exprs(m_es)[, cohort_v$m_col, drop = FALSE]
cat("  Methylation value range:", signif(range(B, na.rm = TRUE), 3), "\n")
check_point(max(B, na.rm = TRUE) <= 1.0001, "methylation values are betas (0-1)", fatal = TRUE)
have <- vapply(g2p, function(p) sum(p %in% rownames(B)), integer(1))
gB <- t(vapply(names(g2p)[have > 0],
               function(gn) colMeans(B[intersect(g2p[[gn]], rownames(B)), , drop = FALSE], na.rm = TRUE),
               numeric(ncol(B))))
colnames(gB) <- cohort_v$id

# ---------------- expression: gene symbols from the platform file ----------------
gpl <- Table(getGEO("GPL10558", destdir = geo_dir))
sym_col <- intersect(c("Symbol", "ILMN_Gene"), colnames(gpl))[1]
cat("  Platform symbol column used:", sym_col, "\n")
sym <- gpl[[sym_col]][match(rownames(x_es), gpl$ID)]
E <- exprs(x_es)[, cohort_v$x_col, drop = FALSE]
cat("  Expression value range (raw):", signif(range(E, na.rm = TRUE), 3), "\n")
E <- log2(pmax(E, 1))                 # Spearman is unaffected; used for the probe-choice mean only
okx <- !is.na(sym) & nzchar(as.character(sym))
E <- E[okx, ]; sym <- as.character(sym[okx])
ord <- order(sym, -rowMeans(E)); E <- E[ord, ]; sym <- sym[ord]
gE <- E[!duplicated(sym), , drop = FALSE]; rownames(gE) <- sym[!duplicated(sym)]
colnames(gE) <- cohort_v$id

# ---------------- discovery tables ----------------
disc <- readr::read_csv(file.path(TABLES, "table_panel_coupling.csv"), show_col_types = FALSE)
adj  <- readr::read_csv(file.path(TABLES, "table_panel_coupling_adjusted.csv"), show_col_types = FALSE)
genes <- Reduce(intersect, list(rownames(gB), rownames(gE), disc$gene))
cat("  Panel genes present in the validation data:", length(genes), "of", nrow(disc), "\n")
check_point(length(genes) >= 1000, "at least 1,000 genes in common", fatal = TRUE)

conc <- function(d, label) {
  k <- sum(d$same_sign); n <- nrow(d); bt <- binom.test(k, n, 0.5)
  data.frame(set = label, n_genes = n, same_sign = k, pct_same_sign = round(100 * k / n, 1),
             binom_p = signif(bt$p.value, 3), ci_lo = round(100 * bt$conf.int[1], 1),
             ci_hi = round(100 * bt$conf.int[2], 1), replicated_n = sum(d$replicated),
             replicated_pct = round(100 * mean(d$replicated), 1))
}

all_v <- list(); all_s <- list(); cors <- list()
for (h in c("LUAD", "LUSC")) {
  ii <- which(cohort_v$hist == h)
  rho <- p <- numeric(length(genes))
  for (i in seq_along(genes)) {
    ct <- suppressWarnings(cor.test(gB[genes[i], ii], gE[genes[i], ii], method = "spearman", exact = FALSE))
    rho[i] <- unname(ct$estimate); p[i] <- ct$p.value
  }
  v <- data.frame(histology = h, gene = genes, n_val = length(ii), rho_val = rho, p_val = p,
                  rho_tcga = disc[[paste0("rho_", h)]][match(genes, disc$gene)],
                  call_tcga = disc[[paste0("call_", h)]][match(genes, disc$gene)],
                  call_tcga_M2 = adj[[paste0("call_M2_CPE_LUMP_", h)]][match(genes, adj$gene)])
  v$same_sign  <- sign(v$rho_val) == sign(v$rho_tcga)
  v$replicated <- v$same_sign & v$p_val < 0.05 & abs(v$rho_val) >= RHO_MIN
  s <- rbind(
    conc(v[v$call_tcga != "none", ],    "TCGA coupled (primary)"),
    conc(v[v$call_tcga == "neg", ],     "  of which negative"),
    conc(v[v$call_tcga == "pos", ],     "  of which positive"),
    conc(v[v$call_tcga_M2 != "none", ], "TCGA coupled after CPE+LUMP (sensitivity)"),
    conc(v[v$call_tcga == "none", ],    "TCGA not coupled (comparison)"),
    conc(v[abs(v$rho_tcga) < 0.05, ],   "TCGA |rho| < 0.05 (comparison)"))
  s <- cbind(histology = h, n_val = length(ii), s)
  ca <- suppressWarnings(cor.test(v$rho_tcga, v$rho_val, method = "spearman", exact = FALSE))
  cc <- with(v[v$call_tcga != "none", ], suppressWarnings(cor.test(rho_tcga, rho_val, method = "spearman", exact = FALSE)))
  cors[[h]] <- c(all = unname(ca$estimate), coupled = unname(cc$estimate))
  all_v[[h]] <- v; all_s[[h]] <- s
}
V <- do.call(rbind, all_v); S <- do.call(rbind, all_s)
readr::write_csv(V, file.path(TABLES, "table_validation_GSE60645.csv"))
readr::write_csv(S, file.path(TABLES, "table_validation_GSE60645_summary.csv"))

p1 <- ggplot2::ggplot(V, ggplot2::aes(rho_tcga, rho_val, colour = call_tcga != "none")) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey70") + ggplot2::geom_vline(xintercept = 0, colour = "grey70") +
  ggplot2::geom_point(alpha = 0.4, size = 0.8) + ggplot2::facet_wrap(~ histology) +
  ggplot2::scale_colour_manual(values = c("TRUE" = "#1F78B4", "FALSE" = "grey50"),
                               labels = c("TRUE" = "coupled in TCGA", "FALSE" = "not coupled"), name = NULL) +
  ggplot2::labs(x = "Spearman rho, TCGA", y = "Spearman rho, GSE60645") + ggplot2::theme_bw(base_size = 11)
ggplot2::ggsave(file.path(FIGURES, "fig_validation_GSE60645.pdf"), p1, width = 9, height = 4.5)

cat("\n=== SCRIPT 12d COMPLETE: VALIDATION IN GSE60645 ===\n")
cat("\nGenes in common:", length(genes), "\n")
print(S[, c("histology", "n_val", "set", "n_genes", "same_sign", "pct_same_sign", "binom_p",
            "ci_lo", "ci_hi", "replicated_n", "replicated_pct")], row.names = FALSE)
for (h in names(cors)) cat(h, ": Spearman correlation of rho (TCGA vs GSE60645): all genes =",
                           round(cors[[h]][["all"]], 3), "| coupled genes =", round(cors[[h]][["coupled"]], 3), "\n")
cat("\nOriginal genes (LUAD):\n")
print(V[V$histology == "LUAD" & V$gene %in% disc$gene[disc$tier1_original],
        c("gene", "rho_tcga", "rho_val", "p_val", "replicated")], digits = 3, row.names = FALSE)
cat("\nOriginal genes (LUSC):\n")
print(V[V$histology == "LUSC" & V$gene %in% disc$gene[disc$tier1_original],
        c("gene", "rho_tcga", "rho_val", "p_val")], digits = 3, row.names = FALSE)
cat("\nSend me the printed output and outputs/tables/table_validation_GSE60645_summary.csv\n")