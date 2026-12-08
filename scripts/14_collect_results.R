# ==============================================================================
# Script 14: Collect every number needed for the manuscript into one text file
# Author: Getachew Derbew Belay 
# Date: December 2026 
# Platform: R 4.5.2
# Purpose: Reads the result tables written by scripts 02b-13 and prints all
#          summary tables in one place. No new analysis is run.
# Output:  outputs/tables/manuscript_numbers.txt  
# Depends: 00_setup.R and the tables from scripts 02b, 03g, 03h, 03j, 12b, 12d, 12e, 13
# ==============================================================================

source("00_setup.R")
out <- file.path(TABLES, "manuscript_numbers.txt")
sink(out, split = TRUE)
options(width = 200, digits = 4)

show <- function(f, n = Inf) {
  p <- file.path(TABLES, f)
  cat("\n\n##### ", f, "\n")
  if (!file.exists(p)) { cat("(file not found)\n"); return(invisible()) }
  d <- readr::read_csv(p, show_col_types = FALSE)
  print(as.data.frame(utils::head(d, n)), row.names = FALSE)
}

# panel definition
show("panel_filter_counts.csv")
# discovery, adjusted models
show("table_panel_coupling_summary.csv")
show("table_panel_null_calibration.csv")
show("table_panel_adjusted_summary.csv")
show("table_panel_M3_summary.csv")
# external validation
show("table_validation_summary.csv")
for (f in list.files(TABLES, pattern = "^table_validation_GSE60645.*summary.*\\.csv$")) show(f)
show("table_validation_histology_difference_summary.csv")
# enrichment: group sizes and best set per group
show("table_enrichment_hallmark.csv", 12)
gl <- readr::read_csv(file.path(TABLES, "table_enrichment_groups.csv"), show_col_types = FALSE)
cat("\n\n##### enrichment group sizes\n"); print(table(gl$group))

# counts that the summaries may not give
cp <- readr::read_csv(file.path(TABLES, "table_panel_coupling.csv"), show_col_types = FALSE)
m3 <- readr::read_csv(file.path(TABLES, "table_panel_coupling_M3.csv"), show_col_types = FALSE)
cat("\n\n##### extra counts\n")
cat("Panel genes:", nrow(cp), "\n")
cat("Coupled LUAD/LUSC (unadjusted):", sum(cp$call_LUAD %in% c("neg","pos")), "/", sum(cp$call_LUSC %in% c("neg","pos")), "\n")
cat("Neg / pos LUAD:", sum(cp$call_LUAD == "neg"), "/", sum(cp$call_LUAD == "pos"),
    " | LUSC:", sum(cp$call_LUSC == "neg"), "/", sum(cp$call_LUSC == "pos"), "\n")
cat("Coupled in both histologies:", sum(cp$call_LUAD %in% c("neg","pos") & cp$call_LUSC %in% c("neg","pos")), "\n")
cat("Same-direction among both-coupled:",
    sum(cp$call_LUAD %in% c("neg","pos") & cp$call_LUAD == cp$call_LUSC), "\n")
cat("Het FDR < 0.05 (unadjusted / M3):", sum(cp$het_fdr < 0.05, na.rm = TRUE), "/", sum(m3$het_fdr_M3 < 0.05, na.rm = TRUE), "\n")
cat("Median rho among coupled, LUAD:", median(cp$rho_LUAD[cp$call_LUAD %in% c("neg","pos")]),
    " LUSC:", median(cp$rho_LUSC[cp$call_LUSC %in% c("neg","pos")]), "\n")
cat("\nOriginal 23 genes in panel (unadjusted calls):\n")
print(as.data.frame(cp[cp$tier1_original, c("gene","rho_LUAD","call_LUAD","rho_LUSC","call_LUSC")]), row.names = FALSE)
cat("\nOriginal genes under M3:\n")
print(as.data.frame(m3[m3$tier1_original, c("gene","rho_M3_CPE_LUMP_CN_LUAD","call_M3_CPE_LUMP_CN_LUAD",
                                            "rho_M3_CPE_LUMP_CN_LUSC","call_M3_CPE_LUMP_CN_LUSC")]), row.names = FALSE)

# cohort sizes and protocol file checksums
co <- readRDS(file.path(DATA_PROC, "cohort.rds"))$cohort
cat("\n\n##### cohort\n"); print(table(co$histology))
cat("\n##### md5 of protocol files\n"); print(tools::md5sum(list.files("protocol", full.names = TRUE)))
cat("\n##### package versions\n")
for (p in c("GEOquery","Biobase","msigdbr","ggplot2","readr","data.table","TCGAbiolinks"))
  cat(p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", "\n")
cat("R:", R.version.string, "\n")
sink()
cat("\nSaved:", out, "\nSend me the contents of that file.\n")