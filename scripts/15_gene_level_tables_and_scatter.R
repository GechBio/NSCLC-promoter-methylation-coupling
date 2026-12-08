# ==============================================================================
# Script 15: Gene-level master table, original-gene validation, validation scatter
#
# Author:   Getachew Derbew Belay
# Date:     December 2026
# Platform: R 4.5.2
#
# Purpose:  No new analysis. Merges the result tables of scripts 03g, 03h, 03j,
#           12b, 12d and 12e into ONE gene-level table (7,382 genes), prints the
#           validation results of the original candidate genes, and draws the
#           TCGA-versus-validation correlation scatter (new Figure 5).
#
# Output:   outputs/tables/Supplementary_gene_level_table.csv   (all genes)
#           outputs/tables/Supplementary_gene_level_table.xlsx  
#           outputs/tables/table_original_genes_validation.csv
#           outputs/tables/manuscript_numbers_15.txt
#           outputs/figures/Figure5_validation_scatter.png (300 dpi) and .pdf
#
# Depends:  00_setup.R, 03g, 03h, 03j, 12b, 12d, 12e
# ==============================================================================

source("00_setup.R")
sink(file.path(TABLES, "manuscript_numbers_15.txt"), split = TRUE)
options(width = 200, digits = 4)

rd <- function(f) readr::read_csv(file.path(TABLES, f), show_col_types = FALSE)
disc <- rd("table_panel_coupling.csv")
adj  <- rd("table_panel_coupling_adjusted.csv")
m3   <- rd("table_panel_coupling_M3.csv")
v1   <- rd("table_validation_GSE32867.csv")
v2   <- rd("table_validation_GSE60645.csv")
hd   <- rd("table_validation_histology_difference.csv")

# ---------------- master gene-level table ----------------
keep_disc <- c("gene", grep("_(LUAD|LUSC)$", names(disc), value = TRUE),
               intersect(c("het_z", "het_p", "het_fdr", "pattern", "tier1_original"), names(disc)))
master <- as.data.frame(disc[, unique(keep_disc)])
names(master)[-1] <- ifelse(names(master)[-1] %in% c("het_z", "het_p", "het_fdr", "pattern", "tier1_original"),
                            names(master)[-1], paste0("unadj_", names(master)[-1]))

add <- function(master, df, cols, prefix = "") {
  cols <- setdiff(cols, "gene")
  d <- as.data.frame(df[, c("gene", cols)]); names(d)[-1] <- paste0(prefix, cols)
  merge(master, d, by = "gene", all.x = TRUE, sort = FALSE)
}
adj_cols <- grep("^(rho|fdr|call)_M[12]_|^het_fdr_M2", names(adj), value = TRUE)
master <- add(master, adj, adj_cols)
m3_cols <- grep("^(n|rho|fdr|call)_M[34]_|^het_p_M3|^het_fdr_M3", names(m3), value = TRUE)
master <- add(master, m3, m3_cols)

# external validation columns
master <- add(master, v1, c("n_val", "rho_val", "p_val", "same_sign", "replicated"), "GSE32867_LUAD_")
for (h in c("LUAD", "LUSC")) {
  vh <- v2[v2$histology == h, ]
  master <- add(master, vh, c("n_val", "rho_val", "p_val", "same_sign", "replicated"), paste0("GSE60645_", h, "_"))
}
master <- add(master, hd, c("d_tcga", "d_val", "het_fdr_tcga"), "difference_GSE60645_")
if (!"tier1_original" %in% names(master)) master$tier1_original <- master$gene %in% disc$gene[disc$tier1_original]
master <- master[order(master$unadj_fdr_LUAD + master$unadj_fdr_LUSC), ]
cat("Master table:", nrow(master), "genes x", ncol(master), "columns\n")
readr::write_csv(master, file.path(TABLES, "Supplementary_gene_level_table.csv"))
for (pk in c("writexl", "openxlsx")) if (requireNamespace(pk, quietly = TRUE)) {
  if (pk == "writexl") writexl::write_xlsx(master, file.path(TABLES, "Supplementary_gene_level_table.xlsx"))
  else openxlsx::write.xlsx(master, file.path(TABLES, "Supplementary_gene_level_table.xlsx"))
  cat("Wrote .xlsx with", pk, "\n"); break }

# ---------------- original candidate genes: validation ----------------
og <- master[master$tier1_original %in% TRUE,
             c("gene", "unadj_rho_LUAD", "unadj_rho_LUSC", "GSE32867_LUAD_rho_val", "GSE32867_LUAD_p_val",
               "GSE60645_LUAD_rho_val", "GSE60645_LUAD_p_val", "GSE60645_LUSC_rho_val", "GSE60645_LUSC_p_val")]
readr::write_csv(og, file.path(TABLES, "table_original_genes_validation.csv"))
cat("\n##### Original genes: TCGA rho and validation rho (p)\n")
print(as.data.frame(og), row.names = FALSE, digits = 3)

# ---------------- scatter: TCGA rho vs validation rho ----------------
panel_df <- rbind(
  data.frame(panel = "GSE32867 LUAD (n = 58)", rho_tcga = master$unadj_rho_LUAD,
             rho_val = master$GSE32867_LUAD_rho_val, call = master$unadj_call_LUAD),
  data.frame(panel = "GSE60645 LUAD (n = 77)", rho_tcga = master$unadj_rho_LUAD,
             rho_val = master$GSE60645_LUAD_rho_val, call = master$unadj_call_LUAD),
  data.frame(panel = "GSE60645 LUSC (n = 22)", rho_tcga = master$unadj_rho_LUSC,
             rho_val = master$GSE60645_LUSC_rho_val, call = master$unadj_call_LUSC))
panel_df <- panel_df[!is.na(panel_df$rho_val) & !is.na(panel_df$rho_tcga), ]
panel_df$status <- ifelse(panel_df$call %in% c("neg", "pos"), "Coupled in TCGA", "Not coupled in TCGA")
panel_df$status <- factor(panel_df$status, levels = c("Not coupled in TCGA", "Coupled in TCGA"))
panel_df <- panel_df[order(panel_df$status), ]     # coupled genes drawn on top
ann <- do.call(rbind, lapply(split(panel_df, panel_df$panel), function(d) {
  ct <- suppressWarnings(cor.test(d$rho_tcga, d$rho_val, method = "spearman", exact = FALSE))
  data.frame(panel = d$panel[1], n = nrow(d), r = unname(ct$estimate),
             label = sprintf("Spearman r = %.2f\n%s genes", unname(ct$estimate), format(nrow(d), big.mark = ",")))
}))
cat("\n##### Spearman correlation of rho (TCGA vs validation), all genes in common\n"); print(ann[, c("panel", "n", "r")], row.names = FALSE)

fig5 <- ggplot2::ggplot(panel_df, ggplot2::aes(rho_tcga, rho_val, colour = status)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  ggplot2::geom_point(size = 0.5, alpha = 0.35, stroke = 0) +
  ggplot2::geom_text(data = ann, ggplot2::aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                     hjust = -0.1, vjust = 1.2, size = 2.8, lineheight = 0.95) +
  ggplot2::facet_wrap(~ panel, nrow = 1) +
  ggplot2::scale_colour_manual(values = c("Not coupled in TCGA" = "grey60", "Coupled in TCGA" = "#2E6F9E"), name = NULL) +
  ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1))) +
  ggplot2::labs(x = "Spearman \u03c1 in TCGA (same histology)", y = "Spearman \u03c1 in validation cohort") +
  ggplot2::theme_classic(base_size = 9) +
  ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank(),
                 strip.text = ggplot2::element_text(face = "bold"))
ggplot2::ggsave(file.path(FIGURES, "Figure5_validation_scatter.png"), fig5, width = 7.2, height = 3.0, dpi = 300)
ggplot2::ggsave(file.path(FIGURES, "Figure5_validation_scatter.pdf"), fig5, width = 7.2, height = 3.0)
sink()
cat("\nDone. Send me outputs/tables/manuscript_numbers_15.txt and the figure outputs/figures/Figure5_validation_scatter.png\n")