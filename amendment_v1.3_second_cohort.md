# Protocol amendment v1.3 (second validation cohort) - written 2026-12-03, BEFORE GSE60645 was analysed

Context: v1.2 validation in GSE32867 (LUAD, n=58, 27K) was run and reported. A literature check then identified
GSE60645 (Karlsson et al. 2014; Illumina 450K methylation + HumanHT-12 v4 expression; 77 LUAD and 22 squamous
tumours with both data types, per Zhang et al. 2020, Front Bioeng Biotechnol). It has not been inspected or analysed.
Panel, filters, discovery analysis and calling rule are unchanged (v1.1). Replication metrics are those of v1.2:
 1. sign concordance of rho among discovery-coupled genes, binomial test vs 50%, with comparison sets
    (discovery not-coupled genes; |rho|<0.05) as in the GSE32867 analysis;
 2. Spearman correlation of discovery rho with validation rho across genes in common;
 secondary: per-gene replication (same sign, nominal p<0.05, |rho|>=0.20).
Histology-specific: LUAD (n~77) validated against TCGA-LUAD calls, LUSC (n~22) against TCGA-LUSC calls.
Fixed choices: the same probe rule as TCGA (promoter groups from the 450K annotation; gene methylation = mean beta);
for genes with several expression probes, the probe with highest mean expression. With n~22 for LUSC only the
sign-concordance and rho-correlation metrics are interpreted; per-gene replication is not.
If the study labels differ from this description (sample counts, histology labels, shared patients), the deviation
is reported and this amendment is not changed retrospectively.
