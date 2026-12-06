# strunz2020 extraction note

Strunz M et al. 2020, Nat Commun 11:3559. PMID 32678092, DOI 10.1038/s41467-020-17358-3, PMCID PMC7366678. Extracted 2026-12-03.

## What was read
Full text from NCBI efetch (db=pmc, JATS XML; the Europe PMC fullTextXML endpoint returned an HTML page, not XML): abstract, introduction, every Results section, all main figure legends (Figs 1-9), Discussion, Methods and data availability. Supplementary Figures and Supplementary Data were not downloaded; claims that rest on supplementary panels cite them from the main text only.

## Claims
36 claims. Mouse claims (whole-lung Drop-seq time course, epithelial-sorted high-resolution time course) and human claims (re-analysis of GSE135893, immunostaining) are kept separate; human ones start `notes` with "human". Mouse ones start with "mouse; bleomycin ..." and name the data set (whole lung or epithelial-sorted).
- Krt8+ alveolar differentiation intermediate (ADI) is mapped to `Transitional epithelial` with the name in `cell_state`.
- 8 claims are `not_testable` (immunostaining, flow, morphometry, lineage tracing, in vitro, other injury models, human KRT8 staining).
- Trajectory claims (C12, C22, C24-C26) have no direction beyond the authors' ordering; the contexts step decides which datasets carry a matching time or pseudotime axis.

## Left out and why
- Technical validation of the whole-lung data (linear discriminant analysis, correlation with bulk RNA-seq and proteomics, PCA of three modalities, Fig. 2a-e).
- Bulk deconvolution (Fig. 2f,g): enrichment of myofibroblast and M2 macrophage markers at d14 in bulk RNA-seq restates the cell-type frequency claims C03 and C04.
- Pre-existing rare Krt8+ alveolar cells in uninjured lungs, proliferation analysis (Supplementary Fig. 9, 10), the 80% SPC-CreERT2 labelling: supplementary, imaging or small-n.
- Discussion interpretations (EMT without fibroblast conversion, developmental AT1/AT2 progenitor not matching ADI, IL1-receptor link, "persistence of Krt8+ ADI may directly mediate fibrosis").
- Macrophage subclustering (Supplementary Fig. 4) beyond the cell types named in the Results text.

## Ambiguities
- Whole-lung claims C01-C05 give no per-time-point statistics in the text; per-mouse plots only (bleomycin n=4 per time point, PBS n=7).
- ARDS n=2 in Results text, n=1 in the Fig. 9h legend.
- Text refers to "Fig. 4f" for the communication network, the legend places it in Fig. 4g; ligands and receptors are 4h,i in the legend, 4g,h in the text.
- "Krt8+ ADI" signature genes are only listed in the supplementary data; test templates for state claims rely on that table (gene_source).

## Data and supplementary tables
- GEO GSE141259 (bulk and scRNA-seq). Webtool and code: github.com/theislab/LungInjuryRegeneration (theislab.github.io/LungInjuryRegeneration). Not downloaded.
- Supplementary Data 1: cell type markers (26 cell types, whole-lung data). Data 2: differential expression after injury per cell type (6660 genes, FDR < 0.1). Data 3: marker genes of the high-resolution data clusters (incl. Krt8+ ADI signature), as referred to in Methods. Data 4: 3036 genes along the AT2 and MHC-II+ club to Krt8+ ADI trajectories. Data 5: 1150 genes along the Krt8+ ADI to AT1 trajectory. Data 6: receptor-ligand pairs for Krt8+ ADI. The exact contents of Data 3 were taken from Methods, not verified; the signature step should check them.
- Human basaloid signature: re-analysis of GSE135893 (Habermann et al.); the gene list is not in the main text.
- Human cohort: CPC-M bioArchive Munich; ILD n=6 explants (IPF, IPAF, EAA, sarcoidosis), controls n=7 tumour-resection tissue, ARDS n=2. Immunostaining only.
