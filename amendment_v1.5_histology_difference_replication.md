# Protocol amendment v1.5 (replication of the LUAD-vs-LUSC difference) - written 2026-12-03, BEFORE this analysis was run

Context: coupling within histology was validated in GSE32867 (LUAD) and GSE60645 (LUAD, LUSC) (v1.2, v1.3) and is robust to
CPE, LUMP and copy number in TCGA (v1.4; M3: 1,683 genes still differ between LUAD and LUSC at FDR<0.05). The LUAD-vs-LUSC
difference itself has not been tested outside TCGA. GSE60645 has 77 LUAD and 22 LUSC tumours with matched methylation and expression.

Difference per gene: d = atanh(rho_LUAD) - atanh(rho_LUSC), computed in TCGA (unadjusted rho, matching the unadjusted validation data)
and in GSE60645 (same gene-level definitions as script 12d).
Primary metrics:
 1. Among genes with TCGA het FDR<0.05 (unadjusted, script 03g), the percentage with the same sign of d in GSE60645.
 2. Spearman correlation of d between TCGA and GSE60645 across all genes in common.
Significance: permutation of the LUAD/LUSC labels across the 99 GSE60645 tumours (group sizes kept at 77/22; 500 permutations;
seed 123), recomputing both metrics each time; p = (1 + number of permutations >= observed) / (1 + 500). The binomial test is not used
because genes are correlated. Comparison set for metric 1: genes with TCGA het FDR >= 0.5.
Sensitivity: genes with het FDR<0.05 under the fully adjusted model M3 (script 03j), tested against the same unadjusted TCGA d.
Interpretation rule fixed in advance: if both permutation p-values are >= 0.05, the LUAD-vs-LUSC difference is reported as
not replicated (n for LUSC = 22 is small and this is stated); no gene lists are tuned after the result.
