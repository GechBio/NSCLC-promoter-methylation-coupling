# Protocol amendment v1.6 (gene-set characterisation) - written 2026-12-03, BEFORE this analysis was run

Purpose: describe what kinds of genes show coupling, not to select genes. Panel, filters, models and calling rules are unchanged.
Gene groups (all from the fully adjusted model M3, script 03j; background = all 7,382 panel genes):
  G1 "Negative in both": negative coupling (FDR<0.05, rho<=-0.20) in LUAD and in LUSC.
  G2 "LUAD-predominant": coupled (neg or pos) in LUAD, not coupled in LUSC, and LUAD-vs-LUSC het FDR<0.05 (M3).
  G3 "LUSC-predominant": coupled in LUSC, not coupled in LUAD, and het FDR<0.05 (M3).
Gene sets: the 50 MSigDB Hallmark sets (msigdbr, Homo sapiens), restricted to panel genes; sets with fewer than 10 panel genes are skipped.
Test: one-sided Fisher exact test (over-representation vs the panel background); BH across all (group x set) tests; reported if FDR<0.05.
Also reported: the 5 sets with the smallest p in each group, whatever their FDR.
Deviation from v1.1: the Tier-3 curated lists (tumour suppressors, lung methylation biomarkers) are not used because no licensed list
(e.g. COSMIC Cancer Gene Census) was available in the project; only Hallmark is used. This is reported as a deviation.
No set, group or threshold is changed after the results are seen.
