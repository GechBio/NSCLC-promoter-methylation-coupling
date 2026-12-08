# ==============================================================================
# Script 13: Hallmark gene-set characterization of the coupled genes
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:   protocol amendment v1.6 has been Implemented  before this anlaysis.
#           Three gene groups from the fully adjusted model M3 (script 03j):
#             G1 negative in both histologies
#             G2 LUAD-predominant (coupled in LUAD only, het FDR < 0.05)
#             G3 LUSC-predominant (coupled in LUSC only, het FDR < 0.05)
#           tested for over-representation of the 50 MSigDB Hallmark sets
#           against the 7,382-gene panel background (one-sided Fisher test),
#           BH across all group x set tests.
#
# Output:   outputs/tables/table_enrichment_hallmark.csv
#           outputs/tables/table_enrichment_groups.csv   (gene lists per group)
#
# Depends:  00_setup.R, 03j (table_panel_coupling_M3.csv)
# Needs:    CRAN package msigdbr (installed below if missing; internet)
# ==============================================================================

source("00_setup.R")
if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")

m3 <- readr::read_csv(file.path(TABLES, "table_panel_coupling_M3.csv"), show_col_types = FALSE)
panel <- m3$gene
cl <- function(x) x %in% c("neg", "pos")

groups <- list(
  `G1 negative in both` = m3$gene[m3$call_M3_CPE_LUMP_CN_LUAD %in% "neg" & m3$call_M3_CPE_LUMP_CN_LUSC %in% "neg"],
  `G2 LUAD-predominant` = m3$gene[cl(m3$call_M3_CPE_LUMP_CN_LUAD) & !cl(m3$call_M3_CPE_LUMP_CN_LUSC) & m3$het_fdr_M3 < 0.05],
  `G3 LUSC-predominant` = m3$gene[!cl(m3$call_M3_CPE_LUMP_CN_LUAD) & cl(m3$call_M3_CPE_LUMP_CN_LUSC) & m3$het_fdr_M3 < 0.05])
cat("  Group sizes:\n"); print(vapply(groups, length, integer(1)))

# Hallmark sets (the msigdbr interface changed between versions; try both)
hm <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
               error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
sets <- split(hm$gene_symbol, hm$gs_name)
sets <- lapply(sets, function(g) intersect(unique(g), panel))
sets <- sets[vapply(sets, length, integer(1)) >= 10]
cat("  Hallmark sets with >= 10 panel genes:", length(sets), "of 50\n")

res <- do.call(rbind, lapply(names(groups), function(gn) {
  grp <- groups[[gn]]
  do.call(rbind, lapply(names(sets), function(sn) {
    s <- sets[[sn]]
    a <- length(intersect(grp, s)); b <- length(grp) - a
    c_ <- length(s) - a;            d <- length(panel) - length(grp) - c_
    ft <- fisher.test(matrix(c(a, b, c_, d), 2), alternative = "greater")
    data.frame(group = gn, set = sub("^HALLMARK_", "", sn), group_n = length(grp), set_n = length(s),
               overlap = a, expected = round(length(grp) * length(s) / length(panel), 1),
               odds_ratio = unname(ft$estimate), p = ft$p.value)
  }))
}))
res$fdr <- p.adjust(res$p, "BH")
res <- res[order(res$group, res$p), ]
readr::write_csv(res, file.path(TABLES, "table_enrichment_hallmark.csv"))

gl <- do.call(rbind, lapply(names(groups), function(gn) data.frame(group = gn, gene = groups[[gn]])))
readr::write_csv(gl, file.path(TABLES, "table_enrichment_groups.csv"))

cat("\n=== SCRIPT 13 COMPLETE: HALLMARK ENRICHMENT ===\n")
cat("\nTests:", nrow(res), "| with FDR < 0.05:", sum(res$fdr < 0.05), "\n")
for (gn in names(groups)) {
  cat("\n", gn, " (n = ", length(groups[[gn]]), "): top 5 by p\n", sep = "")
  print(head(res[res$group == gn, c("set", "set_n", "overlap", "expected", "odds_ratio", "p", "fdr")], 5),
        digits = 3, row.names = FALSE)
}
cat("\nSend me the printed output and outputs/tables/table_enrichment_hallmark.csv\n")