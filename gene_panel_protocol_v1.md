# Gene-panel protocol v1 (frozen BEFORE any coupling analysis on the expanded panel)

Author: Getachew Derbew Belay    Date written: 2026-12-03
Status: FROZEN once committed/timestamped. Any later change = new version (v2) with a stated reason.

## Aim
Test whether promoter methylation is coupled to expression, within histology (LUAD, LUSC),
across a wide, rule-defined gene panel; replicate in independent NSCLC cohorts.

## Panel definition (three tiers, nested)
- Tier 1 (already analysed, n=23): the original literature-curated genes. Kept, reported as "original panel".
- Tier 2 (primary expanded panel): ALL protein-coding genes that pass the UNSUPERVISED filters below.
  Rule is the same for every gene; no gene is hand-picked or removed.
- Tier 3 (annotation only, no extra testing): membership flags for curated lists
  (tumour-suppressor genes: TSGene 2.0 / COSMIC Cancer Gene Census; lung methylation biomarkers from
  named reviews). Used to ask whether coupled genes are enriched for these lists, not to choose genes.

## Unsupervised filters (use only the data layers, never outcome, never the coupling result)
F1. Gene symbol is protein-coding and unique in the expression matrix (HGNC symbol).
F2. >= 3 promoter probes on 450K (TSS200 + TSS1500 + 5'UTR + 1st exon) after probe QC
    (remove probes with detection p > 0.01 in >5% samples, SNP-overlapping, cross-reactive, chrX/Y).
F3. Expression: median TPM/FPKM-UQ > 0.5 in at least one histology (gene is expressed).
F4. Methylation: gene-level beta SD >= 0.03 across the cohort (some variation to correlate).
F5. Complete data in >= 50 patients per histology (MIN_N as in script 03b).
(F3, F4 use variance/abundance only; they do not look at methylation-expression association.)

## Analysis (fixed, same as script 03b)
- Within-histology Spearman rho, Fisher-z CI (variance factor 1.06), BH-FDR across ALL Tier-2 genes
  within each histology. Coupled = FDR < 0.05 AND |rho| >= 0.20. Primary probe set = all promoter probes.
- Adjusted models M1-M3 as before, run for genes that are coupled in the primary analysis (sensitivity, not selection).
- No gene is added, dropped or re-filtered after seeing results.

## Validation (fixed now)
- Discovery: TCGA-LUAD/LUSC. Validation: independent GEO NSCLC cohorts with matched methylation + expression
  (cohort list recorded in validation_cohorts_v1.csv before it is analysed).
- A gene is "replicated" if same sign, validation FDR < 0.05 (across discovery-coupled genes), and |rho| >= 0.20
  in the same histology.

## What is reported regardless of outcome
Number of genes entering/leaving at each filter, all rho/FDR for all genes (supplement),
replication rate, and the original 23-gene results.
