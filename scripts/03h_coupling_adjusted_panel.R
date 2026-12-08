# ==============================================================================
# Script 03h: Purity-adjusted coupling, expanded panel (all 7,382 genes)
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Repeats the within-histology coupling of script 03g with partial
#           Spearman correlation, for ALL panel genes (not only the genes that
#           were coupled before, so no selection step is involved):
#             M1: adjusted for tumour purity (CPE)
#             M2: adjusted for CPE + LUMP (methylation-based leukocyte fraction)
#           BH-FDR across all panel genes within each histology and model;
#           coupled = FDR < 0.05 and |rho| >= 0.20 (as before). Also reports
#           how many unadjusted-coupled genes remain coupled, and the LUAD-vs-
#           LUSC difference test under M2.
#           Copy-number adjustment (M3) needs a new gene-level copy-number
#           download for the whole panel and is a later step.
#
# Output:   outputs/tables/table_panel_coupling_adjusted.csv
#           outputs/tables/table_panel_adjusted_summary.csv
#
# Depends:  00_setup.R, 02b (panel_*.rds), 03g (table_panel_coupling.csv),
#           03c (data_processed/purity_by_patient.rds)
# ==============================================================================

source("00_setup.R")

FDR_CUT <- 0.05
RHO_MIN <- 0.20

cohort <- readRDS(file.path(DATA_PROC, "cohort.rds"))$cohort
meth   <- readRDS(file.path(DATA_PROC, "panel_meth_raw.rds"))
expr   <- readRDS(file.path(DATA_PROC, "panel_expr_log2tpm.rds"))
panel  <- readRDS(file.path(DATA_PROC, "panel_genes.rds"))
purity <- readRDS(file.path(DATA_PROC, "purity_by_patient.rds"))
base_tab <- readr::read_csv(file.path(TABLES, "table_panel_coupling.csv"), show_col_types = FALSE)

purity <- purity[match(cohort$patient_id, purity$patient_id), ]
check_point(identical(purity$patient_id, cohort$patient_id), "purity rows aligned with cohort", fatal = TRUE)
check_point(all(c("CPE", "LUMP") %in% names(purity)), "purity table has CPE and LUMP", fatal = TRUE)
cat("  Patients with CPE:", sum(!is.na(purity$CPE)), "| with CPE and LUMP:",
    sum(complete.cases(purity[, c("CPE", "LUMP")])), "of", nrow(cohort), "\n")

# Partial Spearman for all genes at once (same covariates for every gene):
# rank genes and covariates within the stratum, residualise on the covariates,
# correlate residuals. df = n - 2 - k, same as script 03c/03d.
partial_rows <- function(m, e, cov) {
  n <- ncol(m); k <- ncol(cov)
  X <- cbind(1, apply(cov, 2, rank))
  Q <- qr.Q(qr(X))
  resid_rank <- function(a) {
    r <- t(apply(a, 1, rank))
    r - (r %*% Q) %*% t(Q)
  }
  rm_ <- resid_rank(m); re_ <- resid_rank(e)
  rho <- rowSums(rm_ * re_) / sqrt(rowSums(rm_^2) * rowSums(re_^2))
  rho <- pmax(pmin(rho, 1), -1)
  df  <- n - 2 - k
  t   <- rho * sqrt(df / (1 - rho^2))
  p   <- 2 * pt(-abs(t), df)
  data.frame(n = n, rho = rho, p = p, fdr = p.adjust(p, "BH"))
}

models <- list(M1_CPE = "CPE", M2_CPE_LUMP = c("CPE", "LUMP"))
out <- data.frame(gene = panel)
for (mod in names(models)) {
  for (h in c("LUAD", "LUSC")) {
    ii  <- which(cohort$histology == h & complete.cases(purity[, models[[mod]], drop = FALSE]))
    cov <- as.matrix(purity[ii, models[[mod]], drop = FALSE])
    r   <- partial_rows(meth[, ii], expr[, ii], cov)
    names(r) <- paste0(names(r), "_", mod, "_", h)
    out <- cbind(out, r)
  }
}

# calls and histology-difference under each model
call_fun <- function(rho, fdr) ifelse(fdr < FDR_CUT & abs(rho) >= RHO_MIN, ifelse(rho < 0, "neg", "pos"), "none")
for (mod in names(models)) {
  for (h in c("LUAD", "LUSC"))
    out[[paste0("call_", mod, "_", h)]] <-
      call_fun(out[[paste0("rho_", mod, "_", h)]], out[[paste0("fdr_", mod, "_", h)]])
  nA <- out[[paste0("n_", mod, "_LUAD")]]; nS <- out[[paste0("n_", mod, "_LUSC")]]
  k  <- length(models[[mod]])
  z  <- (atanh(out[[paste0("rho_", mod, "_LUAD")]]) - atanh(out[[paste0("rho_", mod, "_LUSC")]])) /
    sqrt(1.06 / (nA - 3 - k) + 1.06 / (nS - 3 - k))
  p  <- 2 * pnorm(-abs(z))
  out[[paste0("het_p_", mod)]]   <- p
  out[[paste0("het_fdr_", mod)]] <- p.adjust(p, "BH")
}

m <- match(out$gene, base_tab$gene)
out$rho_LUAD_unadj <- base_tab$rho_LUAD[m]; out$rho_LUSC_unadj <- base_tab$rho_LUSC[m]
out$call_unadj_LUAD <- base_tab$call_LUAD[m]; out$call_unadj_LUSC <- base_tab$call_LUSC[m]
out$tier1_original <- out$gene %in% readRDS(file.path(DATA_PROC, "cohort.rds"))$candidate_genes
readr::write_csv(out, file.path(TABLES, "table_panel_coupling_adjusted.csv"))

# summary
rows <- list()
for (mod in c("unadj", names(models))) for (h in c("LUAD", "LUSC")) {
  cl <- out[[paste0("call_", mod, "_", h)]]
  un <- out[[paste0("call_unadj_", h)]]
  rows[[length(rows) + 1]] <- data.frame(
    model = mod, histology = h, coupled = sum(cl != "none"), neg = sum(cl == "neg"), pos = sum(cl == "pos"),
    pct_of_panel = round(100 * mean(cl != "none"), 1),
    retained_from_unadj = if (mod == "unadj") NA else sum(cl != "none" & un != "none"),
    pct_retained = if (mod == "unadj") NA else round(100 * sum(cl != "none" & un != "none") / sum(un != "none"), 1),
    new_vs_unadj = if (mod == "unadj") NA else sum(cl != "none" & un == "none"))
}
sm <- do.call(rbind, rows)
readr::write_csv(sm, file.path(TABLES, "table_panel_adjusted_summary.csv"))

cat("\n=== SCRIPT 03h COMPLETE: PURITY-ADJUSTED COUPLING, EXPANDED PANEL ===\n\n")
print(sm, row.names = FALSE)
cat("\nLUAD-vs-LUSC difference (het FDR < 0.05): unadjusted =",
    sum(base_tab$het_fdr < 0.05), "| M1 =", sum(out$het_fdr_M1_CPE < 0.05),
    "| M2 =", sum(out$het_fdr_M2_CPE_LUMP < 0.05), "\n")
both <- with(out, call_M2_CPE_LUMP_LUAD == "neg" & call_M2_CPE_LUMP_LUSC == "neg")
cat("Negative in both histologies after M2:", sum(both), "genes\n")
cat("\nOriginal genes (M2):\n")
print(out[out$tier1_original, c("gene", "rho_LUAD_unadj", "rho_M2_CPE_LUMP_LUAD", "fdr_M2_CPE_LUMP_LUAD",
                                "rho_LUSC_unadj", "rho_M2_CPE_LUMP_LUSC", "fdr_M2_CPE_LUMP_LUSC")],
      digits = 3, row.names = FALSE)
cat("\nSend me the printed output and outputs/tables/table_panel_adjusted_summary.csv\n")