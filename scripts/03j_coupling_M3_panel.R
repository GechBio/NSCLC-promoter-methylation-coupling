# ==============================================================================
# Script 03j: Copy-number-adjusted coupling, expanded panel (models M3 and M4)
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Implements protocol amendment v1.4 for all 7,382 panel genes,
#           within LUAD and LUSC:
#             M3: partial Spearman adjusted for CPE, LUMP, gene-level copy
#                 number (percentile rank within copy-number caller) and the
#                 caller (factor)
#             M4: as M3 but ASCAT3 patients only, raw copy number, no caller term
#           Patients with a missing covariate for a gene are dropped for that
#           gene. Genes with < 30 complete patients or constant copy number in
#           a histology are not tested under that model (counted and reported).
#           BH-FDR across tested genes within histology and model; coupled =
#           FDR < 0.05 and |rho| >= 0.20 (unchanged). Also the LUAD-vs-LUSC
#           difference test under M3.
#
# Output:   outputs/tables/table_panel_coupling_M3.csv
#           outputs/tables/table_panel_M3_summary.csv
#
# Depends:  00_setup.R, 02b (panel_*.rds), 03g, 03h, 03c (purity_by_patient.rds),
#           03i (cnv_panel_matrix.rds, cnv_workflow_by_patient_panel.csv)
# ==============================================================================

source("00_setup.R")

FDR_CUT <- 0.05
RHO_MIN <- 0.20
MIN_N_GENE <- 30

canonicalize_tcga <- function(x) {
  x <- gsub(".", "-", as.character(x), fixed = TRUE)
  sub("^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}).*$", "\\1", x)
}

cohort <- readRDS(file.path(DATA_PROC, "cohort.rds"))$cohort
ids    <- cohort$patient_id
meth   <- readRDS(file.path(DATA_PROC, "panel_meth_raw.rds"))
expr   <- readRDS(file.path(DATA_PROC, "panel_expr_log2tpm.rds"))
panel  <- readRDS(file.path(DATA_PROC, "panel_genes.rds"))
purity <- readRDS(file.path(DATA_PROC, "purity_by_patient.rds"))
purity <- purity[match(ids, purity$patient_id), ]
check_point(identical(colnames(meth), ids) && identical(rownames(meth), panel),
            "panel matrices aligned with the cohort", fatal = TRUE)

# ---------------- copy number and caller ----------------
cnv <- readRDS(file.path(DATA_PROC, "cnv_panel_matrix.rds"))          # patients x genes
cn_mat <- matrix(NA_real_, length(ids), length(panel), dimnames = list(ids, panel))
pp <- intersect(ids, rownames(cnv))
cn_mat[pp, ] <- cnv[pp, panel]
cat("  Patients with any copy-number value:", sum(rowSums(!is.na(cn_mat)) > 0), "of", length(ids), "\n")
cat("  Median per-gene coverage:", round(median(colMeans(!is.na(cn_mat))), 3), "\n")

wf <- readr::read_csv(file.path(TABLES, "cnv_workflow_by_patient_panel.csv"), show_col_types = FALSE)
w  <- wf$workflow[match(ids, canonicalize_tcga(wf$patient_id))]
caller <- factor(ifelse(is.na(w), NA_character_,
                        ifelse(w == "ASCAT3", "ASCAT3", ifelse(w == "ABSOLUTE LiftOver", "ABSOLUTE", "Other"))))
cat("  Copy-number caller per patient:\n"); print(table(caller, useNA = "ifany"))

# percentile ranks of copy number within caller (scales differ between callers)
cn_w <- cn_mat
for (lv in levels(caller)) {
  ii <- which(caller == lv)
  cn_w[ii, ] <- apply(cn_mat[ii, , drop = FALSE], 2, function(v)
    rank(v, na.last = "keep", ties.method = "average") / sum(!is.na(v)))
}
cn_w[is.na(caller), ] <- NA_real_

# ---------------- partial Spearman for one gene ----------------
partial_gene <- function(m, e, cov) {
  cov <- as.data.frame(lapply(cov, function(x) if (is.numeric(x)) rank(x) else droplevels(factor(x))))
  keep <- vapply(cov, function(x) if (is.numeric(x)) stats::sd(x) > 0 else nlevels(x) > 1, logical(1))
  cov <- cov[, keep, drop = FALSE]
  X   <- stats::model.matrix(~ ., data = cov)
  k   <- qr(X)$rank - 1L
  r_m <- lm.fit(X, rank(m))$residuals
  r_e <- lm.fit(X, rank(e))$residuals
  r   <- stats::cor(r_m, r_e)
  n   <- length(m); df <- n - 2 - k
  t   <- r * sqrt(df / (1 - r^2))
  c(n = n, k = k, rho = r, p = 2 * stats::pt(-abs(t), df))
}

make_M3 <- function(g) data.frame(CPE = purity$CPE, LUMP = purity$LUMP, cn = cn_w[, g], caller = caller)
make_M4 <- function(g) data.frame(CPE = purity$CPE, LUMP = purity$LUMP,
                                  cn = ifelse(caller == "ASCAT3", cn_mat[, g], NA_real_))

run_model <- function(h, make_cov) {
  idx <- which(cohort$histology == h)
  res <- t(vapply(panel, function(g) {
    cv <- make_cov(g)[idx, , drop = FALSE]
    ok <- stats::complete.cases(cv)
    ii <- idx[ok]; cv <- cv[ok, , drop = FALSE]
    if (length(ii) < MIN_N_GENE || isTRUE(stats::sd(cv$cn) == 0) || is.na(stats::sd(cv$cn)))
      return(c(n = length(ii), k = NA_real_, rho = NA_real_, p = NA_real_))
    partial_gene(meth[g, ii], expr[g, ii], cv)
  }, numeric(4)))
  res <- as.data.frame(res)
  res$fdr <- p.adjust(res$p, "BH")
  res
}

models <- list(M3_CPE_LUMP_CN = make_M3, M4_ASCAT3_only = make_M4)
out <- data.frame(gene = panel)
for (mod in names(models)) for (h in c("LUAD", "LUSC")) {
  cat("  running", mod, h, "...\n")
  r <- run_model(h, models[[mod]])
  names(r) <- paste0(names(r), "_", mod, "_", h)
  out <- cbind(out, r)
}

call_fun <- function(rho, fdr) ifelse(is.na(rho) | is.na(fdr), NA_character_,
                                      ifelse(fdr < FDR_CUT & abs(rho) >= RHO_MIN, ifelse(rho < 0, "neg", "pos"), "none"))
for (mod in names(models)) for (h in c("LUAD", "LUSC"))
  out[[paste0("call_", mod, "_", h)]] <- call_fun(out[[paste0("rho_", mod, "_", h)]], out[[paste0("fdr_", mod, "_", h)]])

# LUAD-vs-LUSC difference under M3 (effective n reduced by the covariates)
nA <- out$n_M3_CPE_LUMP_CN_LUAD - out$k_M3_CPE_LUMP_CN_LUAD
nS <- out$n_M3_CPE_LUMP_CN_LUSC - out$k_M3_CPE_LUMP_CN_LUSC
z  <- (atanh(out$rho_M3_CPE_LUMP_CN_LUAD) - atanh(out$rho_M3_CPE_LUMP_CN_LUSC)) /
  sqrt(1.06 / (nA - 3) + 1.06 / (nS - 3))
out$het_p_M3   <- 2 * pnorm(-abs(z))
out$het_fdr_M3 <- p.adjust(out$het_p_M3, "BH")

# bring in earlier calls
base_tab <- readr::read_csv(file.path(TABLES, "table_panel_coupling.csv"), show_col_types = FALSE)
adj      <- readr::read_csv(file.path(TABLES, "table_panel_coupling_adjusted.csv"), show_col_types = FALSE)
m1 <- match(out$gene, base_tab$gene); m2 <- match(out$gene, adj$gene)
out$call_unadj_LUAD <- base_tab$call_LUAD[m1]; out$call_unadj_LUSC <- base_tab$call_LUSC[m1]
out$call_M2_LUAD <- adj$call_M2_CPE_LUMP_LUAD[m2]; out$call_M2_LUSC <- adj$call_M2_CPE_LUMP_LUSC[m2]
out$het_fdr_M2 <- adj$het_fdr_M2_CPE_LUMP[m2]
out$tier1_original <- out$gene %in% base_tab$gene[base_tab$tier1_original]
readr::write_csv(out, file.path(TABLES, "table_panel_coupling_M3.csv"))

# ---------------- summary ----------------
rows <- list()
for (h in c("LUAD", "LUSC")) {
  for (mod in c("unadj", "M2", names(models))) {
    cl <- out[[ if (mod %in% c("unadj", "M2")) paste0("call_", mod, "_", h) else paste0("call_", mod, "_", h) ]]
    tested <- !is.na(cl)
    ref <- out[[paste0("call_M2_", h)]]
    rows[[length(rows) + 1]] <- data.frame(
      histology = h, model = mod, tested = sum(tested), coupled = sum(cl %in% c("neg", "pos")),
      neg = sum(cl == "neg", na.rm = TRUE), pos = sum(cl == "pos", na.rm = TRUE),
      pct_of_tested = round(100 * mean(cl[tested] %in% c("neg", "pos")), 1),
      M2_coupled_kept = if (grepl("^M[34]", mod)) sum(cl %in% c("neg", "pos") & ref %in% c("neg", "pos")) else NA,
      pct_of_M2_coupled_tested = if (grepl("^M[34]", mod)) round(100 * sum(cl %in% c("neg", "pos") & ref %in% c("neg", "pos")) /
                                                                   sum(ref %in% c("neg", "pos") & tested), 1) else NA)
  }
}
sm <- do.call(rbind, rows)
readr::write_csv(sm, file.path(TABLES, "table_panel_M3_summary.csv"))

cat("\n=== SCRIPT 03j COMPLETE: COPY-NUMBER-ADJUSTED COUPLING, EXPANDED PANEL ===\n\n")
print(sm, row.names = FALSE)
cat("\nGenes not tested under M3 (LUAD / LUSC):",
    sum(is.na(out$rho_M3_CPE_LUMP_CN_LUAD)), "/", sum(is.na(out$rho_M3_CPE_LUMP_CN_LUSC)), "\n")
cat("Median n under M3 (LUAD / LUSC):", median(out$n_M3_CPE_LUMP_CN_LUAD), "/", median(out$n_M3_CPE_LUMP_CN_LUSC), "\n")
cat("\nLUAD-vs-LUSC difference (het FDR < 0.05): M2 =", sum(out$het_fdr_M2 < 0.05, na.rm = TRUE),
    "| M3 =", sum(out$het_fdr_M3 < 0.05, na.rm = TRUE), "\n")
both <- with(out, call_M3_CPE_LUMP_CN_LUAD == "neg" & call_M3_CPE_LUMP_CN_LUSC == "neg")
cat("Negative in both histologies after M3:", sum(both, na.rm = TRUE), "genes\n")
cat("\nOriginal genes (M3):\n")
print(out[out$tier1_original, c("gene", "rho_M3_CPE_LUMP_CN_LUAD", "fdr_M3_CPE_LUMP_CN_LUAD",
                                "rho_M3_CPE_LUMP_CN_LUSC", "fdr_M3_CPE_LUMP_CN_LUSC")], digits = 3, row.names = FALSE)
cat("\nSend me the printed output and outputs/tables/table_panel_M3_summary.csv\n")