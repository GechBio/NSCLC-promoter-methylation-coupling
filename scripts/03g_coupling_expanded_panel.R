# ==============================================================================
# Script 03g: Within-histology methylation-expression coupling, expanded panel
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Applies the primary analysis of script 03b to every gene in the
#           Tier 2 panel defined by script 02b (protocol v1.1), with BH-FDR
#           across ALL panel genes within each histology.
#             Coupled = FDR < 0.05 AND |rho| >= 0.20   (same as script 03b)
#           Also: (a) reproduction check against script 03b for the original
#           genes, (b) a permutation calibration (expression shuffled within
#           histology) to confirm the FDR procedure does not call coupling
#           where none exists, (c) LUAD-vs-LUSC difference test across the panel.
#           Adjusted models (CPE, LUMP, copy number) are NOT run here; they are
#           a separate sensitivity step on the genes coupled here.
#
# Output:   outputs/tables/table_panel_coupling.csv        all genes, both histologies
#           outputs/tables/table_panel_coupling_summary.csv counts of coupled genes
#           outputs/tables/table_panel_null_calibration.csv permutation results
#
# Depends:  00_setup.R, 02b_define_panel.R (panel_*.rds), cohort.rds
# Seeds:    SEED (123) for the permutation calibration
# ==============================================================================

source("00_setup.R")

FDR_CUT <- 0.05
RHO_MIN <- 0.20
N_PERM  <- 20

cohort <- readRDS(file.path(DATA_PROC, "cohort.rds"))$cohort
meth   <- readRDS(file.path(DATA_PROC, "panel_meth_raw.rds"))
expr   <- readRDS(file.path(DATA_PROC, "panel_expr_log2tpm.rds"))
panel  <- readRDS(file.path(DATA_PROC, "panel_genes.rds"))

check_point(identical(colnames(meth), cohort$patient_id) &&
              identical(colnames(expr), cohort$patient_id),
            "panel matrices are aligned with the cohort", fatal = TRUE)
check_point(identical(rownames(meth), panel) && identical(rownames(expr), panel),
            "panel matrices have the panel genes in the same order", fatal = TRUE)
cat("  Panel genes:", length(panel), "| patients:", ncol(meth), "\n")

# ---------------- vectorised Spearman (rows = genes) ----------------
# Spearman = Pearson on midranks; the p-value uses the same t approximation as
# cor.test(method = "spearman", exact = FALSE) in script 03b.
row_ranks_z <- function(m) {
  r <- t(apply(m, 1, rank))
  r <- r - rowMeans(r)
  r / sqrt(rowSums(r^2))
}
spearman_rows <- function(m, e) {
  n   <- ncol(m)
  rho <- rowSums(row_ranks_z(m) * row_ranks_z(e))
  rho <- pmax(pmin(rho, 1), -1)
  t   <- rho * sqrt((n - 2) / (1 - rho^2))
  p   <- 2 * pt(-abs(t), df = n - 2)
  z   <- atanh(rho); se <- sqrt(1.06 / (n - 3)); q <- qnorm(0.975)
  data.frame(n = n, rho = rho, ci_lo = tanh(z - q * se), ci_hi = tanh(z + q * se),
             p = p, fdr = p.adjust(p, "BH"))
}

strat <- function(h) which(cohort$histology == h)
idx <- list(LUAD = strat("LUAD"), LUSC = strat("LUSC"))

res <- lapply(names(idx), function(h) {
  r <- spearman_rows(meth[, idx[[h]]], expr[, idx[[h]]])
  names(r) <- paste0(names(r), "_", h)
  r
})
tab <- data.frame(gene = panel, res[[1]], res[[2]], check.names = FALSE)

tab$call_LUAD <- with(tab, ifelse(fdr_LUAD < FDR_CUT & abs(rho_LUAD) >= RHO_MIN,
                                  ifelse(rho_LUAD < 0, "neg", "pos"), "none"))
tab$call_LUSC <- with(tab, ifelse(fdr_LUSC < FDR_CUT & abs(rho_LUSC) >= RHO_MIN,
                                  ifelse(rho_LUSC < 0, "neg", "pos"), "none"))
tab$het_z   <- with(tab, (atanh(rho_LUAD) - atanh(rho_LUSC)) /
                      sqrt(1.06 / (n_LUAD - 3) + 1.06 / (n_LUSC - 3)))
tab$het_p   <- 2 * pnorm(-abs(tab$het_z))
tab$het_fdr <- p.adjust(tab$het_p, "BH")
tab$tier1_original <- tab$gene %in% readRDS(file.path(DATA_PROC, "cohort.rds"))$candidate_genes
tab$pattern <- with(tab, dplyr::case_when(
  call_LUAD == "neg"  & call_LUSC == "neg"  ~ "Negative in both",
  call_LUAD == "pos"  & call_LUSC == "pos"  ~ "Positive in both",
  call_LUAD != "none" & call_LUSC != "none" & call_LUAD != call_LUSC ~ "Opposite directions",
  call_LUAD == "neg"  & call_LUSC == "none" ~ "Negative in LUAD only",
  call_LUAD == "none" & call_LUSC == "neg"  ~ "Negative in LUSC only",
  call_LUAD == "pos"  & call_LUSC == "none" ~ "Positive in LUAD only",
  call_LUAD == "none" & call_LUSC == "pos"  ~ "Positive in LUSC only",
  TRUE ~ "Not coupled"))
tab <- tab[order(tab$p_LUAD + tab$p_LUSC), ]
readr::write_csv(tab, file.path(TABLES, "table_panel_coupling.csv"))

# ---------------- Reproduction check vs script 03b (original genes) ----------------
f03b <- file.path(TABLES, "table2_coupling_primary.csv")
if (file.exists(f03b)) {
  old <- readr::read_csv(f03b, show_col_types = FALSE)
  g <- intersect(old$gene, tab$gene)
  d <- max(abs(old$rho_LUAD[match(g, old$gene)] - tab$rho_LUAD[match(g, tab$gene)]),
           abs(old$rho_LUSC[match(g, old$gene)] - tab$rho_LUSC[match(g, tab$gene)]))
  check_point(is.finite(d) && d < 1e-8,
              paste0("rho reproduces script 03b for ", length(g), " original genes (max diff ",
                     signif(d, 2), ")"))
}

# ---------------- Summary ----------------
cnt <- function(x) c(neg = sum(x == "neg"), pos = sum(x == "pos"), none = sum(x == "none"))
sm <- data.frame(
  histology = c("LUAD", "LUSC"),
  rbind(cnt(tab$call_LUAD), cnt(tab$call_LUSC)),
  fdr_only = c(sum(tab$fdr_LUAD < FDR_CUT), sum(tab$fdr_LUSC < FDR_CUT)),
  n_panel  = nrow(tab))
sm$coupled <- sm$neg + sm$pos
sm$pct_coupled <- round(100 * sm$coupled / sm$n_panel, 1)
readr::write_csv(sm, file.path(TABLES, "table_panel_coupling_summary.csv"))

# ---------------- Permutation calibration ----------------
# Shuffle expression across patients WITHIN histology (breaks any real coupling,
# keeps each gene's distribution). The same calling rule should find ~0 genes.
set.seed(SEED)
perm <- do.call(rbind, lapply(seq_len(N_PERM), function(b) {
  sapply(names(idx), function(h) {
    ii <- idx[[h]]
    e  <- expr[, ii][, sample(length(ii))]
    r  <- spearman_rows(meth[, ii], e)
    c(fdr_only = sum(r$fdr < FDR_CUT), coupled = sum(r$fdr < FDR_CUT & abs(r$rho) >= RHO_MIN))
  }) |> as.vector()
}))
colnames(perm) <- c("LUAD_fdr_only", "LUAD_coupled", "LUSC_fdr_only", "LUSC_coupled")
perm_sum <- data.frame(statistic = colnames(perm),
                       mean = colMeans(perm), max = apply(perm, 2, max))
readr::write_csv(perm_sum, file.path(TABLES, "table_panel_null_calibration.csv"))

cat("\n=== SCRIPT 03g COMPLETE: EXPANDED-PANEL COUPLING ===\n")
cat("\nCoupled genes (FDR < 0.05 and |rho| >= 0.20) among", nrow(tab), "panel genes:\n")
print(sm, row.names = FALSE)
cat("\nPattern across histologies:\n"); print(table(tab$pattern))
cat("\nLUAD vs LUSC difference: genes with het FDR < 0.05 =", sum(tab$het_fdr < 0.05), "\n")
cat("\nPermutation calibration (", N_PERM, " shuffles; expected ~0):\n", sep = "")
print(perm_sum, row.names = FALSE)
cat("\nOriginal genes in the panel:\n")
print(tab[tab$tier1_original, c("gene", "rho_LUAD", "fdr_LUAD", "rho_LUSC", "fdr_LUSC", "pattern")],
      digits = 3, row.names = FALSE)
cat("\nSend me the printed output and outputs/tables/table_panel_coupling_summary.csv\n")