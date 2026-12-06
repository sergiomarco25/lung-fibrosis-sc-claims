# reyfman2019 extraction notes

Reyfman PA et al. 2019, Am J Respir Crit Care Med. PMID 30554520, DOI 10.1164/rccm.201712-2410OC, PMCID PMC6580683.
Identifiers confirmed through Europe PMC search. 28 claims in `claims/reyfman2019.yaml`.

## What was read
Full text from Europe PMC fullTextXML (abstract, At a Glance, all Results sections, all figure legends 1-10, Methods summary paragraph,
Discussion, Table 1/2 captions). The online supplement (Methods, Figures E1-E11, Tables E1-E9) was not available and not read; the
claims depend on it only for gene lists and cluster markers.

## Design
Single-cell RNA-seq (10x) of lung biopsy tissue from 8 transplant donors and 8 explants of patients with fibrosis (4 IPF, 2 SSc-ILD,
1 polymyositis, 1 chronic HP), 76,070 cells (integrated Seurat CCA); 1 cryobiopsy (1,516 cells); 2 mouse lungs (13,822 cells);
bulk RNA-seq of whole lung, flow-sorted AT2 cells and alveolar macrophages (8 fibrosis vs 14 donors); RNAscope and IHC validation.
Region coded `lung` for all human tissue (donor biopsies are the controls). Authors compare "fibrotic vs normal/donor lung"; the
fibrotic group is mixed aetiology, so claims use "fibrotic lung vs donor lung" not "IPF vs control".

## Left out and why
- Mouse results (cell-type annotation, Wnt and Axin2 patterns in mouse): species outside this project's human scope, mentioned in notes only.
- Cell-type atlas statements (14 integrated, 22 per-subject cell types), rare resolved populations in single subjects (Tregs, resident CD8 T cells in IPF 2; pDC/DC1 in HP): single-donor observations, no group contrast.
- Donor 6 (infected, abnormal histology): CCL3/CCL4+ macrophage subset; folded into a note on the macrophage heterogeneity claim.
- Cryobiopsy (single patient): feasibility result; no group comparison.
- Bulk DE gene counts (3,817 / 4,891 / 1,238 genes): no direction or gene named; kept only the enrichment claim and the sc-bulk correlation (not_testable).
- Discussion statements on clinical use, limitations (ambient RNA contaminates DE: surfactant and immunoglobulin genes appear as DE in all three cell types).
- LGR4/LGR6 and R-spondin expression statements: descriptive localisation without a contrast.
- IL1RN, MMP9, MARCKS, PLA2G7 are grouped into one DE claim; direction taken from the staining/heatmaps.

## Ambiguities
- Fibroblasts are called fibroblasts; no myofibroblast claim.
- The "novel population exclusively in fibrosis" (headline) conflicts with morse2019, who find SPP1hi macrophages in normal lungs; both are kept.
- Senescence score: legend n = 8 per group but plotted over cells.
- Club cells mapped to Secretory.

## Supplementary tables (not downloaded)
Online supplement at atsjournals.org (article page). Table E1 cell-type markers (human), E2 mouse, E3 DE genes in macrophages/AT2/fibroblasts
(fibrotic vs normal, Fig. 2; the source for DE claims), E4 bulk DE genes (whole lung, AT2, AM), E5 per-subject cell-type markers,
E6 macrophage cluster markers, E7 GO per macrophage cluster, E8 epithelial cluster markers, E9 mouse AT2 clustering.
Data: GEO GSE122960 (processed matrices); interactive browser nupulmonary.org/resources. The CTD Pulmonary Fibrosis gene set
(ctdbase.org) and the replicative-senescence gene list (reference 46) are external, not in the paper.
