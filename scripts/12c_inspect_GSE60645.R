# ==============================================================================
# Script 12c: Inspect GSE60645 (LUAD + squamous; 450K methylation + HumanHT-12
#             expression) for the second validation cohort (protocol v1.3).
#             Downloads and PRINTS structure only; no correlation is computed.
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Output:   shared_data/geo/GSE60645_eset.rds
#           outputs/tables/geo_GSE60645_sample_labels.csv
# Needs:    internet; GEOquery
# ==============================================================================

source("00_setup.R")
if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery", update = FALSE, ask = FALSE)
library(GEOquery); library(Biobase)
options(timeout = 3600)

geo_dir <- file.path(SHARED_DATA, "geo"); dir.create(geo_dir, showWarnings = FALSE)
g <- getGEO("GSE60645", GSEMatrix = TRUE, getGPL = FALSE, destdir = geo_dir)
saveRDS(g, file.path(geo_dir, "GSE60645_eset.rds"))
cat("\nPlatform objects:", length(g), "\n")

labs <- list()
for (i in seq_along(g)) {
  e <- g[[i]]; p <- pData(e)
  cat("\n[", i, "] ", annotation(e), " | features x samples: ", paste(dim(e), collapse = " x "), "\n", sep = "")
  cat("  feature columns:", paste(colnames(fData(e)), collapse = ", "), "\n")
  keep <- intersect(colnames(p), c("title", "geo_accession", "source_name_ch1",
                                   grep("characteristics", colnames(p), value = TRUE)))
  labs[[i]] <- data.frame(object = i, platform = annotation(e), p[, keep, drop = FALSE], check.names = FALSE)
  cat("  first 6 sample labels:\n"); print(head(p[, keep, drop = FALSE], 6), row.names = FALSE)
  for (cc in grep("characteristics|source_name", colnames(p), value = TRUE)) {
    t <- table(p[[cc]]); if (length(t) <= 12) { cat("  ", cc, ":\n", sep = ""); print(t) }
  }
  cat("  value range:", signif(range(exprs(e), na.rm = TRUE), 3), "\n")
}
allc <- Reduce(union, lapply(labs, colnames))
labs <- do.call(rbind, lapply(labs, function(d) { for (c in setdiff(allc, colnames(d))) d[[c]] <- NA; d[, allc] }))
readr::write_csv(labs, file.path(TABLES, "geo_GSE60645_sample_labels.csv"))
cat("\n=== SCRIPT 12c COMPLETE ===\nSend me the printed output and outputs/tables/geo_GSE60645_sample_labels.csv\n")