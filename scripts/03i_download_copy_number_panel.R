# ==============================================================================
# Script 03i: Download Gene-Level Copy Number for the Expanded Panel (7,382 genes)
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  Same procedure as script 03e (GDC open-access "Gene Level Copy
#           Number" files, primary tumours of the cohort patients, one caller
#           per patient: ASCAT3 > ASCAT2 > ABSOLUTE LiftOver > AscatNGS), but
#           extracts ALL genes of the Tier 2 panel (script 02b) instead of the
#           23 original genes. Each file is downloaded, the panel genes are
#           extracted, and the file is deleted. Progress is checkpointed; if the
#           run is interrupted, run the script again and it resumes.
#
# Output:   data_processed/cnv_panel_matrix.rds        patients x genes (total copy number)
#           outputs/tables/cnv_workflow_by_patient_panel.csv  caller used per patient
#           outputs/tables/cnv_panel_summary.csv       per-gene coverage and gain/loss frequency
#           data_processed/cnv_checkpoint_panel.rds    (resume file; safe to delete afterwards)
#
# Depends:  00_setup.R, data_processed/cohort.rds, data_processed/panel_genes.rds (02b)
# Needs:    internet access to api.gdc.cancer.gov
# Runtime:  roughly 10-30 minutes for about 770 patients (network dependent)
# ==============================================================================

source("00_setup.R")

for (pkg in c("httr", "jsonlite", "data.table")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package '", pkg, "' is required (installed with TCGAbiolinks).")
}

GDC_FILES <- "https://api.gdc.cancer.gov/files"
GDC_DATA  <- "https://api.gdc.cancer.gov/data/"
CKPT      <- file.path(DATA_PROC, "cnv_checkpoint_panel.rds")
OUT_RDS   <- file.path(DATA_PROC, "cnv_panel_matrix.rds")

canonicalize_tcga <- function(x) {
  x <- gsub(".", "-", as.character(x), fixed = TRUE)
  sub("^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}).*$", "\\1", x)
}

# ==============================================================================
# MODULE 1: COHORT AND GENES
# ==============================================================================

cohort <- readRDS(file.path(DATA_PROC, "cohort.rds"))$cohort
genes  <- readRDS(file.path(DATA_PROC, "panel_genes.rds"))
ids    <- cohort$patient_id
cat("  Patients:", length(ids), "| genes:", length(genes), "\n")

# ==============================================================================
# MODULE 2: LIST THE COPY-NUMBER FILES AT THE GDC
# ==============================================================================

cat("\n--- Querying the GDC for gene-level copy-number files ---\n")

body <- list(
  filters = list(op = "and", content = list(
    list(op = "in", content = list(field = "cases.project.project_id",
                                   value = I(c("TCGA-LUAD", "TCGA-LUSC")))),
    list(op = "in", content = list(field = "data_type",
                                   value = I("Gene Level Copy Number"))),
    list(op = "in", content = list(field = "access", value = I("open"))))),
  fields = paste("file_id", "file_name", "analysis.workflow_type",
                 "cases.submitter_id", "cases.samples.sample_type", sep = ","),
  format = "JSON",
  size   = "5000")

res <- httr::POST(GDC_FILES, body = body, encode = "json")
if (httr::status_code(res) != 200)
  stop("GDC query failed with HTTP status ", httr::status_code(res),
       ". Check the internet connection and try again.")
hits <- jsonlite::fromJSON(httr::content(res, "text", encoding = "UTF-8"),
                           simplifyVector = FALSE)$data$hits
cat("  Files returned by the GDC:", length(hits), "\n")
if (length(hits) == 0) stop("The GDC returned no copy-number files.")

file_tab <- do.call(rbind, lapply(hits, function(h) {
  cs <- h$cases[[1]]
  st <- if (length(cs$samples)) cs$samples[[1]]$sample_type else NA_character_
  data.frame(file_id    = h$file_id,
             patient_id = canonicalize_tcga(cs$submitter_id),
             sample_type = st,
             workflow   = if (is.null(h$analysis$workflow_type)) NA_character_ else h$analysis$workflow_type,
             stringsAsFactors = FALSE)
}))

cat("  Sample types:\n"); print(table(file_tab$sample_type, useNA = "ifany"))
cat("  Workflows:\n");    print(table(file_tab$workflow,    useNA = "ifany"))

file_tab <- file_tab[file_tab$sample_type %in% "Primary Tumor" &
                       file_tab$patient_id %in% ids, ]
# The GDC holds calls from several callers for the same tumour. Use ONE caller
# wherever possible: prefer ASCAT3, then ASCAT2, ABSOLUTE LiftOver, AscatNGS.
WORKFLOW_PREF <- c("ASCAT3", "ASCAT2", "ABSOLUTE LiftOver", "AscatNGS")
file_tab <- file_tab[order(match(file_tab$workflow, WORKFLOW_PREF), file_tab$file_id), ]
file_tab <- file_tab[!duplicated(file_tab$patient_id), ]
cat("  Primary-tumour files for cohort patients:", nrow(file_tab),
    "of", length(ids), "patients\n")
cat("  Caller used per patient:\n"); print(table(file_tab$workflow, useNA = "ifany"))
readr::write_csv(file_tab[, c("patient_id", "workflow", "file_id")],
                 file.path(TABLES, "cnv_workflow_by_patient_panel.csv"))
check_point(nrow(file_tab) > 100, "enough copy-number files matched the cohort",
            fatal = TRUE)

# ==============================================================================
# MODULE 3: DOWNLOAD, EXTRACT THE PANEL GENES, DELETE (WITH RESUME)
# ==============================================================================

results <- if (file.exists(CKPT)) readRDS(CKPT) else list()
todo    <- setdiff(file_tab$patient_id, names(results))
cat("\n--- Downloading:", length(todo), "files to do,",
    length(results), "already done ---\n")

read_one <- function(file_id) {
  tmp <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp), add = TRUE)
  ok <- FALSE
  for (attempt in 1:3) {
    ok <- tryCatch({
      utils::download.file(paste0(GDC_DATA, file_id), tmp, mode = "wb", quiet = TRUE)
      file.exists(tmp) && file.size(tmp) > 0
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) break
    Sys.sleep(2 * attempt)
  }
  if (!ok) return(NULL)
  dat <- tryCatch(data.table::fread(tmp, data.table = FALSE), error = function(e) NULL)
  if (is.null(dat)) return(NULL)
  if (!all(c("gene_name", "copy_number") %in% colnames(dat)))
    stop("Unexpected columns in a copy-number file: ",
         paste(colnames(dat), collapse = ", "))
  dat <- dat[dat$gene_name %in% genes, c("gene_name", "copy_number")]
  # a symbol can occur on more than one Ensembl ID: average over them
  agg <- tapply(as.numeric(dat$copy_number), dat$gene_name, mean, na.rm = TRUE)
  out <- setNames(rep(NA_real_, length(genes)), genes)
  out[names(agg)] <- as.numeric(agg)
  out[is.nan(out)] <- NA_real_
  out
}

for (i in seq_along(todo)) {
  p  <- todo[i]
  fid <- file_tab$file_id[file_tab$patient_id == p]
  v  <- read_one(fid)
  results[[p]] <- if (is.null(v)) setNames(rep(NA_real_, length(genes)), genes) else v
  if (is.null(v)) cat("  download failed for", p, "(left as NA)\n")
  if (i %% 50 == 0) {
    saveRDS(results, CKPT)
    cat("  ", i, "of", length(todo), "done\n")
  }
  Sys.sleep(0.05)
}
saveRDS(results, CKPT)

# ==============================================================================
# MODULE 4: SAVE THE MATRIX AND A SUMMARY
# ==============================================================================

mat <- do.call(rbind, results)                       # patients x genes
saveRDS(mat, OUT_RDS)

summ <- data.frame(
  gene      = colnames(mat),
  coverage  = colMeans(!is.na(mat)),
  loss_lt2  = colMeans(mat < 2,  na.rm = TRUE),
  diploid_2 = colMeans(mat == 2, na.rm = TRUE),
  gain_gt2  = colMeans(mat > 2,  na.rm = TRUE),
  sd_cn     = apply(mat, 2, stats::sd, na.rm = TRUE),
  row.names = NULL)
readr::write_csv(summ, file.path(TABLES, "cnv_panel_summary.csv"))

cat("\n===============================================================\n")
cat("SCRIPT 03i COMPLETE - COPY NUMBER FOR THE EXPANDED PANEL\n")
cat("===============================================================\n")
cat("  Patients with a copy-number file:", nrow(mat), "of", length(ids), "\n")
cat("  Genes in matrix                 :", ncol(mat), "\n")
cat("  Non-missing values              :", sum(!is.na(mat)), "of", length(mat), "\n")
cat("  Median per-gene coverage        :", round(median(summ$coverage), 3), "\n")
cat("  Genes with no copy-number data  :", sum(summ$coverage == 0), "\n")
cat("  Caller used per patient:\n"); print(table(file_tab$workflow, useNA = "ifany"))
cat("\nNext: run 03j_coupling_M3_panel.R\n")
cat("===============================================================\n\n")