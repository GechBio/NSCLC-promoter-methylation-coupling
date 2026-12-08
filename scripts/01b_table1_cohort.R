# ==============================================================================
# Script 01b: Table 1, Cohort Characteristics by Histology
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Builds Table 1 of the manuscript (age, sex, smoking, stage, deaths
#           and follow-up by histology) for the 769-patient analysis cohort.
#
# Output:   outputs/tables/table1_cohort_characteristics.csv
#           (also printed to the console)
#
# Depends:  00_setup.R, data_processed/cohort.rds (script 01),
#           shared_data/clinical.tsv (the GDC clinical export used by script 01)
#
# Notes:    - Age: median (IQR); Wilcoxon rank-sum test between histologies.
#           - Categorical variables: n (%) of non-missing values, with the
#             missing count shown; chi-square test (Fisher if any expected
#             count < 5).
#           - Median follow-up uses the reverse Kaplan-Meier method (censoring
#             treated as the event of interest), the usual estimator for
#             median follow-up; median overall survival is the Kaplan-Meier
#             median. Both are in months (days / 30.4375).
#           - Smoking is not in cohort.rds, so it is read from clinical.tsv.
#             The script looks for any columns whose names contain
#             "tobacco", "smok" or "pack_year" and prints them. If none exist,
#             the smoking rows are left out and a message says so.
# ==============================================================================

source("00_setup.R")

cohort <- readRDS(file.path(DATA_PROC, "cohort.rds"))$cohort
cohort$histology <- droplevels(factor(cohort$histology))
cat("  Cohort:", nrow(cohort), "patients;",
    paste(names(table(cohort$histology)), table(cohort$histology), collapse = ", "), "\n")

canonicalize_tcga <- function(x) {
  x <- gsub(".", "-", as.character(x), fixed = TRUE)
  sub("^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}).*$", "\\1", x)
}

# ------------------------------------------------------------------------------
# Smoking from the clinical export (optional)
# ------------------------------------------------------------------------------

smoke <- NULL
clin_file <- file.path(SHARED_DATA, "clinical.tsv")
if (file.exists(clin_file)) {
  clin_raw <- read.delim(clin_file, header = TRUE, sep = "\t", quote = "",
                         comment.char = "", na.strings = c("'--", "---", "NA", ""),
                         check.names = FALSE, fill = TRUE, stringsAsFactors = FALSE)
  sm_cols <- grep("tobacco|smok|pack_year", colnames(clin_raw), value = TRUE,
                  ignore.case = TRUE)
  cat("  Smoking-related columns found:", if (length(sm_cols)) paste(sm_cols, collapse = ", ") else "none", "\n")
  if (length(sm_cols)) {
    clin_raw$patient_id <- canonicalize_tcga(clin_raw$cases.submitter_id)
    first_val <- function(x) { x <- x[!is.na(x)]; if (length(x)) x[1] else NA }
    smoke <- clin_raw |>
      dplyr::group_by(patient_id) |>
      dplyr::summarise(dplyr::across(dplyr::all_of(sm_cols), first_val), .groups = "drop")
    cohort <- dplyr::left_join(cohort, smoke, by = "patient_id")
  }
}

# Choose the smoking-status and pack-year columns if present
status_col <- grep("tobacco_smoking_status", colnames(cohort), value = TRUE)[1]
pack_col   <- grep("pack_years_smoked",     colnames(cohort), value = TRUE)[1]

# Collapse the GDC smoking-status text into never / former / current
smoke_group <- function(x) {
  x <- tolower(as.character(x))
  dplyr::case_when(
    is.na(x)                                         ~ NA_character_,
    grepl("lifelong non|never", x)                   ~ "Never smoker",
    grepl("reformed", x)                             ~ "Former smoker",
    grepl("current", x)                              ~ "Current smoker",
    TRUE                                             ~ NA_character_)
}

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

h  <- cohort$histology
lv <- levels(h)
fmt_p <- function(p) if (is.na(p)) "" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
months <- function(d) d / 30.4375

rows <- list()
add <- function(variable, level = "", cells, p = "") {
  rows[[length(rows) + 1]] <<- data.frame(
    Variable = variable, Level = level,
    All = cells[["All"]], LUAD = cells[["LUAD"]], LUSC = cells[["LUSC"]],
    p_value = p, stringsAsFactors = FALSE)
}

cont_row <- function(x, variable, digits = 0) {
  f <- function(v) sprintf("%s (%s–%s)",
                           formatC(median(v, na.rm = TRUE), format = "f", digits = digits),
                           formatC(quantile(v, 0.25, na.rm = TRUE), format = "f", digits = digits),
                           formatC(quantile(v, 0.75, na.rm = TRUE), format = "f", digits = digits))
  cells <- c(All = f(x), setNames(vapply(lv, function(l) f(x[h == l]), ""), lv))
  p <- tryCatch(stats::wilcox.test(x ~ h)$p.value, error = function(e) NA_real_)
  add(variable, "median (IQR)", cells, fmt_p(p))
}

cat_rows <- function(x, variable) {
  x <- factor(x)
  tab <- table(x, h)
  p <- tryCatch({
    if (any(chisq.test(tab)$expected < 5)) fisher.test(tab)$p.value else chisq.test(tab)$p.value
  }, error = function(e) NA_real_)
  nn <- colSums(tab)
  first <- TRUE
  for (l in levels(x)) {
    cell <- function(n, d) sprintf("%d (%.1f%%)", n, 100 * n / d)
    cells <- c(All = cell(sum(tab[l, ]), sum(tab)),
               setNames(vapply(lv, function(g) cell(tab[l, g], nn[g]), ""), lv))
    add(variable, l, cells, if (first) fmt_p(p) else "")
    first <- FALSE
  }
  nmiss <- c(All = sum(is.na(x)), setNames(vapply(lv, function(g) sum(is.na(x[h == g])), numeric(1)), lv))
  if (any(nmiss > 0))
    add(variable, "missing", setNames(as.character(nmiss), names(nmiss)))
}

# ------------------------------------------------------------------------------
# Table 1
# ------------------------------------------------------------------------------

add("Patients", "n", c(All = as.character(nrow(cohort)),
                       setNames(as.character(as.vector(table(h))), lv)))
cont_row(cohort$age, "Age at diagnosis, years")
cat_rows(cohort$gender, "Sex")

if (!is.na(status_col)) {
  cat_rows(factor(smoke_group(cohort[[status_col]]),
                  levels = c("Never smoker", "Former smoker", "Current smoker")),
           "Smoking status")
}
if (!is.na(pack_col)) {
  pk <- suppressWarnings(as.numeric(cohort[[pack_col]]))
  if (sum(!is.na(pk)) > 20) cont_row(pk, "Pack-years (patients with data)")
}

stage_f <- factor(as.character(cohort$stage_group),
                  levels = c("Early", "Advanced", "Not_reported"),
                  labels = c("Stage I–II", "Stage III–IV", "Not reported"))
cat_rows(stage_f, "Pathological stage")

# survival summaries
ev <- cohort$os_event
cells_d <- c(All = sprintf("%d (%.1f%%)", sum(ev), 100 * mean(ev)),
             setNames(vapply(lv, function(g) sprintf("%d (%.1f%%)", sum(ev[h == g]), 100 * mean(ev[h == g])), ""), lv))
p_d <- tryCatch(chisq.test(table(ev, h))$p.value, error = function(e) NA_real_)
add("Deaths", "n (%)", cells_d, fmt_p(p_d))

med_ci <- function(sf) {
  s <- summary(sf)$table
  sprintf("%.1f (%.1f–%.1f)", months(s["median"]), months(s["0.95LCL"]), months(s["0.95UCL"]))
}
library(survival)
rev_fit <- function(d) survfit(Surv(os_time, 1 - os_event) ~ 1, data = d)
os_fit  <- function(d) survfit(Surv(os_time, os_event) ~ 1, data = d)
add("Median follow-up, months", "reverse Kaplan-Meier (95% CI)",
    c(All = med_ci(rev_fit(cohort)),
      setNames(vapply(lv, function(g) med_ci(rev_fit(cohort[h == g, ])), ""), lv)))
lr <- tryCatch(survdiff(Surv(os_time, os_event) ~ histology, data = cohort), error = function(e) NULL)
p_lr <- if (is.null(lr)) NA_real_ else 1 - pchisq(lr$chisq, length(lr$n) - 1)
add("Median overall survival, months", "Kaplan-Meier (95% CI)",
    c(All = med_ci(os_fit(cohort)),
      setNames(vapply(lv, function(g) med_ci(os_fit(cohort[h == g, ])), ""), lv)),
    fmt_p(p_lr))

tab1 <- do.call(rbind, rows)
names(tab1)[names(tab1) %in% c("LUAD", "LUSC")] <- paste0(names(tab1)[names(tab1) %in% c("LUAD", "LUSC")],
                                                          " (n=", as.vector(table(h)), ")")
readr::write_csv(tab1, file.path(TABLES, "table1_cohort_characteristics.csv"))

cat("\n===============================================================\n")
cat("SCRIPT 01b COMPLETE: TABLE 1\n")
cat("===============================================================\n")
print(tab1, row.names = FALSE, right = FALSE)
cat("\nWritten: ", file.path(TABLES, "table1_cohort_characteristics.csv"), "\n", sep = "")
cat("Send me this file and I will insert it into the manuscript.\n")
cat("===============================================================\n\n")
