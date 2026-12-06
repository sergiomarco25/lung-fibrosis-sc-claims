# vannan2025: Vannan et al. 2025, Nat Genet 57:647-658

PMID 39901013, DOI 10.1038/s41588-025-02080-x, PMC11906353 (open access; full text read from Europe PMC fullTextXML).
Data: GEO GSE250346 (SuperSeries GSE276945), per the brief; the XML body names only GSE250346 in the back matter. Read: abstract, all Results, Fig. 1-6 legends, Discussion, Methods ("Percent pathology assignment", "Differential expression, cell-type composition and niche proportions by percent pathology", pseudotime sections). Supplementary information and extended data figures were not downloaded; Extended Data Figs. 6-10 and Supplementary Figs. are cited only through the text.

## Cohort
Xenium, 343-gene panel (246 base lung panel + 97 custom), 45 tissue cores from 35 donors (9 unaffected, 26 PF; 12 IPF), 1,630,319 nuclei-overlapping cells, 47 cell types, 12 cell niches (C1-C12) and 12 transcript niches (T1-T12). Samples labelled unaffected (n = 10 cores), less affected (n = 15) or more affected (n = 20; percent pathology >= 75%). Visium HD on 4 of the Xenium samples for validation. Statistics are mostly at sample level (propeller/limma), except proximity odds ratios (cells) and the pseudotime GAMs (1,747 alveolar airspaces pooled across donors).

## Region mapping
Unaffected and generic PF comparisons use `lung`; claims between less and more affected PF use `lung_less_affected` / `lung_more_affected` (the paper's 'less/more affected' is percent pathology <75% or >=75%, relative within a lung; this differs slightly from natri2024's paired MF/LF samples).

## Left out and why
- AT2/AT1 ratio of 2.5 in spatial vs 13.2 in scRNA-seq (Fig. 2b): a technology comparison, not a disease claim.
- Cell-type annotation, segmentation and contamination remarks; gene panel design.
- Visium HD validation (folded into the macrophage claim notes).
- The 27 histologic features and their per-feature DE (Supplementary Note, Supplementary Tables 4-8) beyond the two that the Results discuss (epithelial detachment, granulomas/TLS).
- Discussion speculation (detachment as sloughing, FABP4 to SPP1 recruitment, therapeutic implications).
- A statement on pseudotime marker genes of other cell types (no named genes).

## Supplementary material (not downloaded)
Supplementary Tables 1-19, Supplementary Figs. 1-22, Supplementary Note, Supplementary Data. As cited: Table 1 sample metadata; Table 2 cell-type annotation; Table 3 neighbour analysis; Tables 4-8 cell type, niche and gene changes with percent pathology and categories (Table 7 cell types and niches, Table 8 genes; Supplementary Data holds per-cell-type coefficients vs percent pathology); Table 9 niche gene signatures; Table 10 Visium HD marker lists; Tables 11-12 proximity ORs and GO groupings of KRT5-/KRT17+ genes; Table 13 airspaces; Tables 14-17 pseudotime associations (genes, cell types, niches); Tables 18-19 gene clusters by stage and per-cell-type expression.

## Ambiguities
- Niche claims use `spatial_neighbourhood` with testable_with spatial, but the niche definitions (GraphSAGE transcript niches, Seurat cell niches) cannot be reproduced on other panels; the contexts step should decide whether a cell-type proxy is acceptable. Same for the pseudotime claims (`trajectory` claim_type with `pathology_correlation` template; the dataset needs a remodeling or fibrosis grade).
- Direction for C13 (less-affected PF resembles more-affected PF) and the two last claims is NA by construction.
- C02-C05 are qualitative localisation statements with no statistic; C01 is marked testable with rna (composition) as a proxy for the location statement.
- The brief mentions a "lumen-structure score"; the paper uses percent pathology (sample level) and the airspace pseudotime based on the T4 niche share (airspace level). Both appear in the claims.
