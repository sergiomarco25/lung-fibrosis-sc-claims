# natri2024: Natri et al. 2024, Nat Genet 56:595-604

PMID 38548990, DOI 10.1038/s41588-024-01702-0, PMC11018522 (open access; full text read from Europe PMC fullTextXML).
Data: GEO GSE227136. Read: abstract, all Results sections, Fig. 1-6 legends, Discussion, Methods. Supplementary information was not downloaded.

## Cohort
114 donors with scRNA-seq (66 ILD: 39 IPF, 27 other fibrosis; 48 unaffected), 475,047 cells after QC, 43 cell types (38 with enough donors for eQTL, 33 for interaction eQTL). The project brief says 116 donors; the paper says 114 throughout. For the 55 ILD samples, two libraries came from more and less fibrotic areas of one lung (12 donors had multiple biopsies per Methods; the Results say 55 ILD samples). Controls are lungs declined for donation. Samples are mapped to `lung` in every claim, because the paper never analyses the more/less fibrotic libraries separately.

## What the paper is
An eQTL paper. It has no cell-type composition result and no case-control DE section; DE (Wilcoxon, presto) is used only to characterise interaction-eQTL genes. Hence 25 claims rather than 20-35 of the usual mix: 4 are DE claims (testable, `de_pseudobulk`, direction NA because they concern overlaps and null sets), 21 are genetic or descriptive and `not_testable`.

## Left out and why
- Cohort description, UMAP, 43 annotated cell types (a technical result; markers are in Supplementary Table 2, useful for the signature step).
- Method validation (permutation null for eQTL calibration, LIMIX/mashr set-up, Supplementary Notes 1-2).
- Promoter / intergenic / enhancer overlap of eQTLs (Supplementary Fig. 13) and overlap with Yazar et al. PBMC eQTLs (Supplementary Note 2).
- Discussion speculation (int-eQTLs act in progression, not initiation; included only as the numerical not-enriched claim).

## Supplementary material (not downloaded)
Supplementary Tables 1-9, Supplementary Figs. 1-24, Notes 1-2. As cited in the text: Table 1 donor and sample metadata (diagnosis, ethnicity, smoking, region of the libraries); Table 2 cell-type markers; Table 5 pruned multi-cell-type eQTLs (n = 3,725); Table 6 TF motif enrichment of int-eQTLs; Table 7 IPF GWAS SNPs (P < 1e-6) that are eQTLs; Table 8 colocalisation results; Table 9 low-pass WGS metadata. Tables 3 and 4 (not named in the text) presumably hold the eQTL results. Per-cell-type DE results behind Fig. 5c are not named in the text; Fig. 5c source data or the authors' code would be needed for the three int-eGene DE claims (C09, C10, C13, C14).

## Ambiguities
- Region choice (`lung` vs graded regions), see above.
- Cell types for DSP int-eQTL (C11) and JAML (C24) are inferred from text ("four epithelial cell types", "myeloid lineage cell types"), not from figure panels.
- Genetic claims set to `not_testable` per the brief; if the project later defines a genetic_enrichment test, C17-C19 are candidates (IPF GWAS enrichment in cell types).
