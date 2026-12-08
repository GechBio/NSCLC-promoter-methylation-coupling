# ==============================================================================
# Script 12a: Inspect the GSE32867 validation cohort (LUAD; 27K methylation +
#             WG-6 expression). Downloads and PRINTS structure only; no
#             correlation is computed here.
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  GSE32867 is described as holding DNA methylation (Illumina 27K) and
#           mRNA expression (Illumina WG-6) for the same lung adenocarcinomas
#           and matched non-tumour lung (Selamat et al., Genome Res 2012).
#           The methylation and expression data are separate GEO series
#           (GSE32861 and GSE32863). Before matching samples, this script saves
#           both and prints how the samples are labelled.
#
# Output:   shared_data/geo/GSE32861_eset.rds, GSE32863_eset.rds
#           outputs/tables/geo_GSE32867_sample_labels.csv
#
# Needs:    internet; Bioconductor package GEOquery (installed below if missing)
# ==============================================================================

source("00_setup.R")
if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery", update = FALSE, ask = FALSE)
library(GEOquery)

geo_dir <- file.path(SHARED_DATA, "geo"); dir.create(geo_dir, showWarnings = FALSE)
get_one <- function(acc) {
  g <- getGEO(acc, GSEMatrix = TRUE, getGPL = TRUE, destdir = geo_dir)
  cat("\n---", acc, ": ", length(g), " platform object(s)\n", sep = "")
  for (i in seq_along(g)) {
    e <- g[[i]]
    cat("  [", i, "] platform ", annotation(e), " | features x samples: ", paste(dim(e), collapse = " x "), "\n", sep = "")
    cat("  feature annotation columns:", paste(colnames(fData(e)), collapse = ", "), "\n")
    cat("  sample annotation columns :", paste(colnames(pData(e)), collapse = ", "), "\n")
  }
  saveRDS(g, file.path(geo_dir, paste0(acc, "_eset.rds")))
  g
}
m <- get_one("GSE32861")   # methylation
x <- get_one("GSE32863")   # expression

lab <- function(g, acc, layer) {
  p <- pData(g[[1]])
  keep <- intersect(colnames(p), c("title", "geo_accession", "source_name_ch1",
                                   grep("characteristics", colnames(p), value = TRUE)))
  data.frame(series = acc, layer = layer, p[, keep, drop = FALSE], check.names = FALSE)
}
lm_ <- lab(m, "GSE32861", "methylation"); lx_ <- lab(x, "GSE32863", "expression")
allcols <- union(colnames(lm_), colnames(lx_))
fill <- function(d) { for (c in setdiff(allcols, colnames(d))) d[[c]] <- NA; d[, allcols] }
labels <- rbind(fill(lm_), fill(lx_))
readr::write_csv(labels, file.path(TABLES, "geo_GSE32867_sample_labels.csv"))

cat("\n=== SCRIPT 12a COMPLETE ===\n")
cat("\nFirst 8 methylation sample labels:\n");  print(head(lm_[, setdiff(colnames(lm_), c("series", "layer"))], 8), row.names = FALSE)
cat("\nFirst 8 expression sample labels:\n");   print(head(lx_[, setdiff(colnames(lx_), c("series", "layer"))], 8), row.names = FALSE)
cat("\nTitle suffix counts (methylation):\n");  print(table(sub("^.*_", "", lm_$title)))
cat("Title suffix counts (expression):\n");    print(table(sub("^.*_", "", lx_$title)))
cat("\nSend me the printed output and outputs/tables/geo_GSE32867_sample_labels.csv\n")