# Gene-panel protocol v1.1 (frozen BEFORE any coupling analysis on the expanded panel)

Author: Getachew Derbew Belay    Date written: 2026-12-03
Supersedes v1 (kept for the record). Reason for v1.1: v1 filter F2 required detection p-values and
probe-level QC, which are not available (the saved data are processed beta values from the GDC);
F3/F4 thresholds were put on the actual scales of the saved matrices. No coupling result had been
computed on the expanded panel when v1.1 was written.
Status: FROZEN once script 02b has printed its protocol checksum. Any later change = v2 with a stated reason.

## Aim
Test whether promoter methylation is coupled to expression, within histology (LUAD, LUSC),
across a wide, rule-defined gene panel; replicate in independent NSCLC cohorts.

## Panel (tiers)
- Tier 1: the original literature-curated genes (kept; reported as the "original panel").
- Tier 2 (primary expanded panel): every protein-coding gene (STAR gene_type) passing F1-F5.
- Tier 3 (annotation only): flags for curated lists (tumour suppressors, lung methylation biomarkers),
  used for enrichment, never to add or drop genes.

## Filters (data layers only; no outcome, no coupling result)
F1. Protein-coding, HGNC symbol; duplicated symbols keep the Ensembl row with the highest median expression.
F2. >= 1 promoter probe (TSS1500, TSS200, 5'UTR, 1stExon) mapped by exact symbol token, as in script 02;
    <= 5% missing gene-level methylation (mean imputation below that), as in script 02.
F3. Expressed: median log2(TPM+1) > log2(0.5+1) = 0.585 in LUAD or in LUSC.
F4. Variable methylation: SD of gene-level mean beta >= 0.03 across the 769 matched patients.
F5. Zero-variance expression excluded; >= 50 patients per histology (as MIN_N in script 03b).

## Analysis (as script 03b, applied to all Tier-2 genes)
- Within-histology Spearman rho, Fisher-z CI (variance factor 1.06), BH-FDR across ALL Tier-2 genes,
  separately in LUAD and LUSC. Coupled = FDR < 0.05 and |rho| >= 0.20.
- Adjusted models (M1-M3) are sensitivity analyses on genes coupled in the primary analysis.
- No gene is added, dropped or re-filtered after seeing results. If a different panel is wanted, that is v2.

## Replication (fixed now)
Independent GEO NSCLC cohorts with matched methylation + expression (list recorded in
protocol/validation_cohorts_v1.csv before analysis). Replicated = same sign, FDR < 0.05 across
discovery-coupled genes, |rho| >= 0.20, same histology.

## Always reported
Genes entering/leaving at each filter; rho and FDR for every gene (supplement); replication rate;
the original 23-gene results.
