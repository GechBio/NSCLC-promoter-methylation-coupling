# ==============================================================================
# Script 03c: Tumour-Purity Adjustment of the Within-Histology Coupling
#
# Author:   Getachew Derbew Belay
# Date:     November 2026
# Platform: R 4.5.2
#
# Purpose:  Both data layers come from bulk tumour tissue, so stromal and immune
#           content can create apparent methylation-expression coupling without
#           any gene-specific regulation (SPARC, TGFBI and WIF1 are classic
#           stromal genes). This script re-estimates the within-histology
#           coupling from script 03b after partialling out tumour purity
#           (partial Spearman) and reports which couplings survive.
#
#           PRIMARY purity measure : CPE, the consensus purity estimate of
#                                    Aran et al., Nat Commun 2015 (median of
#                                    ESTIMATE, ABSOLUTE, LUMP and IHC).
#           SENSITIVITY measures   : ESTIMATE, ABSOLUTE, LUMP (each used only if
#                                    available for >= MIN_COVERAGE of patients).
#           Caveat: ESTIMATE is derived from expression and LUMP from
#           methylation, so adjusting for them partly removes the layers being
#           correlated. ABSOLUTE (copy-number based) is independent of both
#           layers and is the cleanest sensitivity check.
#
#           "Coupled" uses the same definition as script 03b:
#             BH-FDR < FDR_CUT AND |rho| >= RHO_MIN
#           To make the comparison fair, the unadjusted rho is recomputed on the
#           SAME patients that have a purity value, so any change comes from the
#           adjustment, not from losing patients.
#
# Purity source (first found is used):
#   1. shared_data/tumor_purity.csv with a column  sample_id  (TCGA sample
#      barcode, e.g. TCGA-05-4244-01) and a purity column named CPE (optional
#      extra columns ESTIMATE, ABSOLUTE, LUMP). A column named "purity" is
#      accepted as CPE.
#   2. The purity table shipped with the TCGAbiolinks package (Tumor.purity).
#   Otherwise the script stops and says how to get the file (Aran et al.,
#   Nat Commun 2015;6:8971, supplementary data).
#
# Output:   outputs/tables/table2b_coupling_purity_adjusted.csv
#           outputs/tables/table2b_sensitivity_purity_measures.csv
#           outputs/figures/fig3c_purity_adjustment.pdf
#           data_processed/purity_by_patient.rds
#
# Depends:  00_setup.R, data_processed/cohort.rds, features_*_only.rds,
#           common_genes.rds (script 02), shared_data/NSCLC_GDC_Sample_Sheet.tsv
# Seeds:    none used here
# ==============================================================================

source("00_setup.R")

FDR_CUT      <- 0.05
RHO_MIN      <- 0.20
MIN_COVERAGE <- 0.50     # minimum fraction of patients with a purity value
PRIMARY      <- "CPE"

canonicalize_tcga <- function(x) {
  x <- gsub(".", "-", as.character(x), fixed = TRUE)
  sub("^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}).*$", "\\1", x)
}

# ==============================================================================
# MODULE 1: LOAD COHORT AND FEATURES
# ==============================================================================

cohort <- readRDS(file.path(DATA_PROC, "cohort.rds"))$cohort
meth   <- readRDS(file.path(DATA_PROC, "features_meth_only.rds"))
expr   <- readRDS(file.path(DATA_PROC, "features_expr_only.rds"))
genes  <- readRDS(file.path(DATA_PROC, "common_genes.rds"))

# Orientation guard: accept feature files saved either patients x genes or genes x patients
orient <- function(m, ids, genes = NULL) {
  if (sum(colnames(m) %in% ids) > sum(rownames(m) %in% ids)) m <- t(m)   # genes x patients -> patients x genes
  if (all(ids %in% rownames(m)))   m <- m[ids, , drop = FALSE]            # same patient order as the cohort
  if (!is.null(genes) && all(genes %in% colnames(m))) m <- m[, genes, drop = FALSE]
  m
}
meth <- orient(meth, cohort$patient_id, genes)
expr <- orient(expr, cohort$patient_id, genes)
cat("  feature matrices after orientation:", paste(dim(meth), collapse = " x "), "(meth);", paste(dim(expr), collapse = " x "), "(expr)\n")
cat("  rows match cohort order:", identical(rownames(meth), cohort$patient_id), "| first IDs:", paste(head(rownames(meth), 2), collapse = ", "), "\n")

check_point(identical(rownames(meth), cohort$patient_id) &&
              identical(rownames(expr), cohort$patient_id),
            "feature rows are aligned with cohort$patient_id", fatal = TRUE)
check_point(identical(colnames(meth), genes) && identical(colnames(expr), genes),
            "feature columns match common_genes", fatal = TRUE)

idx_luad <- which(cohort$histology == "LUAD")
idx_lusc <- which(cohort$histology == "LUSC")

# ==============================================================================
# MODULE 2: PURITY TABLE
# ==============================================================================

to_num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))

load_purity_table <- function() {
  f <- file.path(SHARED_DATA, "tumor_purity.csv")
  if (file.exists(f)) {
    tab <- as.data.frame(readr::read_csv(f, show_col_types = FALSE))
    src <- f
  } else {
    tab <- NULL
    if (requireNamespace("TCGAbiolinks", quietly = TRUE)) {
      tab <- tryCatch(TCGAbiolinks::Tumor.purity, error = function(e) NULL)
      if (is.null(tab)) {
        e <- new.env()
        tryCatch(utils::data("Tumor.purity", package = "TCGAbiolinks", envir = e),
                 error = function(err) NULL, warning = function(w) NULL)
        if (exists("Tumor.purity", envir = e, inherits = FALSE))
          tab <- get("Tumor.purity", envir = e)
      }
      tab <- if (is.null(tab)) NULL else as.data.frame(tab)
      src <- "TCGAbiolinks::Tumor.purity"
    }
    if (is.null(tab)) {
      stop("No purity table found.\n",
           "Either install TCGAbiolinks (BiocManager::install('TCGAbiolinks')),\n",
           "or save a CSV as ", f, " with columns sample_id and CPE\n",
           "(consensus purity estimates: Aran et al., Nat Commun 2015;6:8971,\n",
           "supplementary data).")
    }
  }
  if ("Sample.ID" %in% names(tab) && !"sample_id" %in% names(tab))
    names(tab)[names(tab) == "Sample.ID"] <- "sample_id"
  if ("purity" %in% names(tab) && !"CPE" %in% names(tab))
    names(tab)[names(tab) == "purity"] <- "CPE"
  stopifnot("sample_id" %in% names(tab), PRIMARY %in% names(tab))
  
  measures <- intersect(c("CPE", "ESTIMATE", "ABSOLUTE", "LUMP"), names(tab))
  tab$sample_id <- substr(trimws(as.character(tab$sample_id)), 1, 15)
  for (m in measures) tab[[m]] <- to_num(tab[[m]])
  # Some tables repeat samples; keep the mean per 15-character sample ID.
  tab <- tab |>
    dplyr::group_by(sample_id) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(measures),
                                   ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
                     .groups = "drop")
  list(table = tab, measures = measures, source = src)
}

cat("\n--- Purity data ---\n")
pur <- load_purity_table()
cat("  Source                    :", pur$source, "\n")
cat("  Measures available        :", paste(pur$measures, collapse = ", "), "\n")

# Patient -> primary-tumour sample IDs from the GDC sample sheet.
sheet <- read.table(file.path(SHARED_DATA, "NSCLC_GDC_Sample_Sheet.tsv"),
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)
check_point(all(c("Case.ID", "Sample.ID", "Tissue.Type", "Tumor.Descriptor") %in% colnames(sheet)),
            "sample sheet has Case.ID and Sample.ID", fatal = TRUE)

sample_map <- sheet |>
  dplyr::filter(Tissue.Type == "Tumor", Tumor.Descriptor == "Primary") |>
  dplyr::transmute(patient_id = canonicalize_tcga(Case.ID),
                   sample_id  = substr(trimws(sub(",.*$", "", Sample.ID)), 1, 15)) |>
  dplyr::distinct() |>
  dplyr::filter(patient_id %in% cohort$patient_id)

cat("  Tumour samples mapped     :", nrow(sample_map), "for",
    dplyr::n_distinct(sample_map$patient_id), "patients\n")

# One value per patient: mean over the patient's primary-tumour samples, which
# mirrors how replicate samples were averaged in script 01.
purity <- sample_map |>
  dplyr::left_join(pur$table, by = "sample_id") |>
  dplyr::group_by(patient_id) |>
  dplyr::summarise(dplyr::across(dplyr::all_of(pur$measures),
                                 ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
                   .groups = "drop")
purity <- tibble::tibble(patient_id = cohort$patient_id) |>
  dplyr::left_join(purity, by = "patient_id")

coverage <- vapply(pur$measures, function(m) mean(!is.na(purity[[m]])), numeric(1))
cat("  Coverage (fraction of", nrow(cohort), "patients):\n")
print(round(coverage, 3))

check_point(coverage[[PRIMARY]] >= MIN_COVERAGE,
            sprintf("primary purity measure (%s) covers >= %.0f%% of patients",
                    PRIMARY, 100 * MIN_COVERAGE), fatal = TRUE)
check_point(coverage[[PRIMARY]] >= 0.80,
            "primary purity coverage >= 80% (otherwise state the loss in the methods)")

saveRDS(purity, file.path(DATA_PROC, "purity_by_patient.rds"))

# ==============================================================================
# MODULE 3: ESTIMATION HELPERS
# ==============================================================================

fisher_ci <- function(rho, n, conf = 0.95) {
  z  <- atanh(rho)
  se <- sqrt(1.06 / (n - 3))
  q  <- qnorm(1 - (1 - conf) / 2)
  c(lo = tanh(z - q * se), hi = tanh(z + q * se))
}

spearman_one <- function(m, e) {
  ct <- suppressWarnings(cor.test(m, e, method = "spearman", exact = FALSE))
  tibble::tibble(n = length(m), rho = unname(ct$estimate), p = ct$p.value)
}

# Partial Spearman: rank everything, residualise both layers on the (ranked)
# covariates, correlate the residuals. cov is a data.frame without NAs;
# numeric columns are ranked, factors are left as they are.
partial_one <- function(m, e, cov) {
  cov <- as.data.frame(lapply(cov, function(x) if (is.numeric(x)) rank(x) else x))
  X   <- stats::model.matrix(~ ., data = cov)
  k   <- ncol(X) - 1L
  r_m <- lm.fit(X, rank(m))$residuals
  r_e <- lm.fit(X, rank(e))$residuals
  r   <- cor(r_m, r_e)
  n   <- length(m)
  df  <- n - 2 - k
  t   <- r * sqrt(df / (1 - r^2))
  ci  <- fisher_ci(r, n - k)
  tibble::tibble(n = n, rho = r, ci_lo = ci[["lo"]], ci_hi = ci[["hi"]],
                 p = 2 * pt(-abs(t), df))
}

call_dir <- function(rho, fdr) {
  dplyr::case_when(
    fdr < FDR_CUT & abs(rho) >= RHO_MIN & rho < 0 ~ "neg",
    fdr < FDR_CUT & abs(rho) >= RHO_MIN & rho > 0 ~ "pos",
    TRUE ~ "none")
}

# Within one set of patients: unadjusted vs purity-adjusted coupling.
run_adjusted <- function(idx, col) {
  pv  <- purity[[col]]
  idx <- idx[!is.na(pv[idx])]
  res <- purrr::map_dfr(genes, function(g) {
    u <- spearman_one(meth[idx, g], expr[idx, g])
    a <- partial_one(meth[idx, g], expr[idx, g], data.frame(purity = pv[idx]))
    tibble::tibble(gene = g, n = a$n,
                   rho_unadj = u$rho, p_unadj = u$p,
                   rho_adj = a$rho, ci_lo = a$ci_lo, ci_hi = a$ci_hi, p_adj = a$p)
  })
  res$fdr_unadj  <- p.adjust(res$p_unadj, method = "BH")
  res$fdr_adj    <- p.adjust(res$p_adj,   method = "BH")
  res$call_unadj <- call_dir(res$rho_unadj, res$fdr_unadj)
  res$call_adj   <- call_dir(res$rho_adj,   res$fdr_adj)
  res$status <- dplyr::case_when(
    res$call_unadj != "none" & res$call_adj == res$call_unadj ~ "Survives",
    res$call_unadj != "none" & res$call_adj == "none"         ~ "Lost after adjustment",
    res$call_unadj != "none" & res$call_adj != "none"         ~ "Reverses",
    res$call_unadj == "none" & res$call_adj != "none"         ~ "Emerges after adjustment",
    TRUE                                                      ~ "Not coupled")
  res$retained <- res$rho_adj / res$rho_unadj
  res
}

with_suffix <- function(df, s) {
  names(df)[names(df) != "gene"] <- paste0(names(df)[names(df) != "gene"], "_", s)
  df
}

# ==============================================================================
# MODULE 4: PRIMARY ANALYSIS (CPE)
# ==============================================================================

cat("\n--- Purity distribution by histology (", PRIMARY, ") ---\n", sep = "")
print(cohort |>
        dplyr::mutate(purity = purity[[PRIMARY]]) |>
        dplyr::group_by(histology) |>
        dplyr::summarise(n = dplyr::n(), n_with_purity = sum(!is.na(purity)),
                         median = median(purity, na.rm = TRUE),
                         q1 = quantile(purity, 0.25, na.rm = TRUE),
                         q3 = quantile(purity, 0.75, na.rm = TRUE),
                         .groups = "drop"))

luad <- run_adjusted(idx_luad, PRIMARY)
lusc <- run_adjusted(idx_lusc, PRIMARY)

# How strongly does purity track each layer within histology?
purity_rel <- function(idx) {
  pv <- purity[[PRIMARY]]
  tibble::tibble(
    gene = genes,
    rho_purity_expr = vapply(genes, function(g)
      suppressWarnings(cor(pv[idx], expr[idx, g], method = "spearman",
                           use = "complete.obs")), numeric(1)),
    rho_purity_meth = vapply(genes, function(g)
      suppressWarnings(cor(pv[idx], meth[idx, g], method = "spearman",
                           use = "complete.obs")), numeric(1)))
}

# Pooled: histology only vs histology + purity, on the same patients.
all_idx <- which(!is.na(purity[[PRIMARY]]))
pooled <- purrr::map_dfr(genes, function(g) {
  h  <- partial_one(meth[all_idx, g], expr[all_idx, g],
                    data.frame(histology = cohort$histology[all_idx]))
  hp <- partial_one(meth[all_idx, g], expr[all_idx, g],
                    data.frame(histology = cohort$histology[all_idx],
                               purity    = purity[[PRIMARY]][all_idx]))
  tibble::tibble(gene = g, rho_hist = h$rho, rho_hist_purity = hp$rho,
                 p_hist_purity = hp$p)
})
pooled$fdr_hist_purity <- p.adjust(pooled$p_hist_purity, method = "BH")

tab <- with_suffix(luad, "LUAD") |>
  dplyr::left_join(with_suffix(lusc, "LUSC"), by = "gene") |>
  dplyr::left_join(with_suffix(purity_rel(idx_luad), "LUAD"), by = "gene") |>
  dplyr::left_join(with_suffix(purity_rel(idx_lusc), "LUSC"), by = "gene") |>
  dplyr::left_join(pooled, by = "gene") |>
  dplyr::arrange(rho_adj_LUAD + rho_adj_LUSC)

readr::write_csv(tab, file.path(TABLES, "table2b_coupling_purity_adjusted.csv"))

# ==============================================================================
# MODULE 5: SENSITIVITY TO THE PURITY MEASURE
# ==============================================================================

sens_measures <- setdiff(pur$measures, PRIMARY)
sens_measures <- sens_measures[coverage[sens_measures] >= MIN_COVERAGE]
cat("\n--- Sensitivity purity measures used ---\n")
cat("  ", if (length(sens_measures)) paste(sens_measures, collapse = ", ") else "none", "\n")

sens <- purrr::map_dfr(c(PRIMARY, sens_measures), function(m) {
  dplyr::bind_rows(
    dplyr::mutate(run_adjusted(idx_luad, m), histology = "LUAD", measure = m),
    dplyr::mutate(run_adjusted(idx_lusc, m), histology = "LUSC", measure = m)) |>
    dplyr::select(measure, histology, gene, n, rho_unadj, rho_adj, fdr_adj,
                  call_adj, status)
})
readr::write_csv(sens, file.path(TABLES, "table2b_sensitivity_purity_measures.csv"))

# ==============================================================================
# MODULE 6: FIGURE 3c — unadjusted vs purity-adjusted rho
# ==============================================================================

status_levels <- c("Survives", "Lost after adjustment", "Reverses",
                   "Emerges after adjustment", "Not coupled")
status_cols   <- c("Survives" = "#2C7BB6", "Lost after adjustment" = "#D7191C",
                   "Reverses" = "#7B3294", "Emerges after adjustment" = "#FDAE61",
                   "Not coupled" = "grey65")

plot_df <- dplyr::bind_rows(dplyr::mutate(luad, histology = "LUAD"),
                            dplyr::mutate(lusc, histology = "LUSC")) |>
  dplyr::mutate(status = factor(status, levels = status_levels))

p <- ggplot2::ggplot(plot_df, ggplot2::aes(rho_unadj, rho_adj, colour = status)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey85") +
  ggplot2::geom_vline(xintercept = 0, colour = "grey85") +
  ggplot2::geom_point(size = 2) +
  ggplot2::geom_text(ggplot2::aes(label = gene), size = 2.6, vjust = -0.8,
                     check_overlap = TRUE, show.legend = FALSE) +
  ggplot2::facet_wrap(~ histology) +
  ggplot2::scale_colour_manual(values = status_cols, name = NULL, drop = FALSE) +
  ggplot2::labs(x = "Spearman rho, unadjusted",
                y = sprintf("Partial Spearman rho, adjusted for purity (%s)", PRIMARY),
                title = "Effect of tumour-purity adjustment on coupling",
                subtitle = "Points below the dashed line moved toward zero after adjustment") +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(legend.position = "bottom")

ggplot2::ggsave(file.path(FIGURES, "fig3c_purity_adjustment.pdf"), p,
                width = 9, height = 5)

# ==============================================================================
# MODULE 7: CONSOLE SUMMARY
# ==============================================================================

cat("\n===============================================================\n")
cat("SCRIPT 03c COMPLETE — PURITY-ADJUSTED COUPLING\n")
cat("===============================================================\n")
cat("\n--- Status of each gene after purity adjustment (", PRIMARY, ") ---\n", sep = "")
print(as.data.frame(
  dplyr::bind_rows(dplyr::mutate(luad, histology = "LUAD"),
                   dplyr::mutate(lusc, histology = "LUSC")) |>
    dplyr::count(histology, status) |>
    tidyr::pivot_wider(names_from = histology, values_from = n, values_fill = 0L)))
cat("\n--- Per-gene results (sorted by mean adjusted rho) ---\n")
print(as.data.frame(tab[, c("gene", "rho_unadj_LUAD", "rho_adj_LUAD", "status_LUAD",
                            "rho_unadj_LUSC", "rho_adj_LUSC", "status_LUSC",
                            "rho_hist", "rho_hist_purity")]), digits = 2)
cat("\n--- Does the picture hold across purity measures? ---\n")
print(as.data.frame(
  sens |> dplyr::filter(status == "Survives") |>
    dplyr::count(measure, histology, name = "n_surviving") |>
    tidyr::pivot_wider(names_from = histology, values_from = n_surviving,
                       values_fill = 0L)))
cat("===============================================================\n\n")
