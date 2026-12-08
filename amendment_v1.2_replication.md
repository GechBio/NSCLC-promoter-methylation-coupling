# Protocol amendment v1.2 (replication design) - written 2026-12-03, BEFORE any validation data were analysed

Reason: the only independent cohort identified so far with matched methylation and expression in the same
lung tumours is GSE32867 (LUAD, n=58 tumours with both layers, Illumina 27K methylation, Illumina WG-6
expression). Per-gene replication at FDR<0.05 is underpowered at n=58, so the replication criteria are changed.
Panel, filters, discovery analysis and calling rule are unchanged from v1.1.

Primary replication metrics (LUAD only, genes present on the 27K array and in the expression data):
 1. Sign concordance of rho (validation vs TCGA-LUAD) among discovery-coupled genes, with a binomial test
    against 50%.
 2. Spearman correlation between TCGA-LUAD rho and validation rho across all genes in common.
Secondary: per-gene replication (same sign, nominal p<0.05, |rho|>=0.20 in validation).
LUSC: reported as not externally validated unless a suitable cohort is identified and added here as v1.3
before analysis.
