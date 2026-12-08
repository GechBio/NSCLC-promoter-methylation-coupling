# Protocol amendment v1.4 (copy-number adjustment) - written 2026-12-03, BEFORE the panel copy-number data were downloaded

Context: v1.1 listed adjusted models M1-M3 as sensitivity analyses. Purity (M1: CPE) and CPE+LUMP (M2) were run on the
whole panel (script 03h) and the discovery results were validated in GSE32867 and GSE60645 (v1.2, v1.3).
This amendment fixes how copy number is handled in the whole-panel adjusted model; the panel, filters and the calling
rule (FDR<0.05 and |rho|>=0.20, BH across all panel genes within histology and model) are unchanged.

M3 (all 7,382 panel genes, within histology): partial Spearman correlation adjusted for CPE, LUMP, gene-level total
copy number (GDC "Gene Level Copy Number", primary tumour, one caller per patient with preference
ASCAT3 > ASCAT2 > ABSOLUTE LiftOver > AscatNGS), copy number converted to percentile ranks within caller, and caller as a
factor covariate. Patients with a missing covariate for a gene are dropped for that gene (n reported per gene).
M4 (sensitivity): as M3 using ASCAT3 patients only.
Reported: number of coupled genes under M3 and M4, share of M2-coupled genes that remain coupled under M3, and the
LUAD-vs-LUSC difference test under M3. Genes with fewer than 30 complete patients or constant copy number in a
histology are not tested under that model (counted and reported).
No validation cohort has copy-number data; validation results are unchanged by this amendment.
