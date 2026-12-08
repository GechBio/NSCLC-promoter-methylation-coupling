# Promoter methylation-expression coupling in lung adenocarcinoma and squamous cell carcinoma: a confounder-adjusted landscape with external replication

**Authors:** Getachew Derbew Belay, Shu-Hui Juan, Shih-Hsin Hsiao, Yang C. Fann, Yuan-Chii Gladys Lee*  
**Correspondence:** ycgl@tmu.edu.tw  
**Platform:** R 4.5.2 (Random Seed: `123`)

## Overview
Reproducibility archive containing the pre-specified protocols (`v1`, `v1.1`, and amendments `v1.2`–`v1.6`), MD5 verification checksums, core R analysis scripts, gene-level summary tables (7,382 panel genes), and manuscript figures.

## Quick Start
1. Open R or a terminal in this repository root directory.
2. Run `Rscript run_all.R` (toggle `RUN_GDC_DOWNLOADS <- TRUE` and `RUN_GEO_DOWNLOADS <- TRUE` inside `run_all.R` if rebuilding processed data from raw TCGA/GEO sources).
3. Verify file integrity against `checksums.md5`:
   - macOS: `md5 -r $(awk '{print $2}' checksums.md5)`
   - Linux: `md5sum -c checksums.md5`

## Repository Contents
- `protocol/`: Versioned protocols and amendments frozen prior to each analysis (MD5 hashes match Supplementary Note 1).
- `scripts/`: Core R analysis scripts (`00_setup.R` through `15_gene_level_tables_and_scatter.R`).
- `outputs/tables/`: Master 7,382-gene reference table (`Supplementary_gene_level_table.csv`) and machine-readable CSV tables backing Supplementary Tables S1–S8.
- `outputs/figures/`: Publication vector PDF figures.

