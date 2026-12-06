# tsukui2020: Tsukui et al. 2020, Nat Commun 11:1920, doi:10.1038/s41467-020-15647-5, PMID 32317643, PMCID PMC7174390

**Source used**
- PMID, DOI and PMCID checked by title search in Europe PMC. Full text from Europe PMC `fullTextXML` (open access). I read the abstract, all Results sections, all main figure legends, the Discussion and the Methods.
- Supplementary Information (Supplementary Figs. 1-8, Movies 1-3, reporting summary, peer review file) and the Source Data file were not downloaded or read. Statements that rest only on supplementary figures (e.g. Supplementary Fig. 4c, 6, 7c, 8a) are marked in `location`; Supplementary Fig. 8a legend not read, so the method behind the time-course claim is assumed (C28).
- Data: GEO GSE132771 (the authors' mouse and human scRNA-seq); GSE147066 holds the mesenchymal subset of the large human IPF Cell Atlas dataset (Adams et al.); re-analysed public data: Peyser et al. GSE129605 (mouse bleomycin), Morse et al. GSE128033 (human). Interactive tool: www.IPFCellAtlas.com. No per-cluster marker table is in the paper itself; the cluster marker gene lists come from the figures (violin and UMAP plots) or the GEO/Source Data.

**Design (matters for every composition claim)**
- Mouse: Col1a1-EGFP reporter, female mice, 2 untreated and 2 bleomycin (day 14, oropharyngeal aspiration) mice. GFP+ and GFP- cells sorted and sequenced separately (10x v2). 25,953 cells overall; the collagen-producing analysis re-clusters 12,855 Col1a1+ cells into 12 clusters (CCA-aligned, Seurat 2.3.4).
- Human: explants from 3 IPF and 2 scleroderma lungs, 3 normal (rejected donor lungs). Lineage-negative (CD31, CD45, CD235a, EPCAM-) sorted cells plus an all-cell (CD235a-) fraction; 83,316 cells, of which 48,587 COL1A1+ lineage-negative cells form 7 clusters (MNN-corrected).
- Composition claims are therefore within sorted collagen-producing / mesenchymal cells, not within whole lung. No donor-level statistics are given; clusters are described by their distribution across conditions only.
- Human and mouse results are separate claims. Mouse claims begin their `notes` with "mouse; bleomycin ..."

**Claims left out and why**
- Technical FACS gating and qPCR validation of purified subsets (Fig. 7c,d, Supp. Fig. 7a, 8b): validation without a new biological conclusion; only the surface-marker finding is kept (C25).
- Proliferating cluster 11 (Mki67, Cdc20): mentioned in passing.
- Comparison to Zepp, Xie, Lee et al. marker sets (Supp. Fig. 3): context; only the lipofibroblast-marker finding (C07) is a challenge to prior work and is kept.
- Alpha-SMA staining in IPF sections (Fig. 6b) and 3D imaging detail (Fig. 3a-d): merged into the localisation claims.
- Scleroderma CTHRC1+ fibroblast reported in another study: background.
- Discussion speculation: adventitial fibroblasts as progenitors, peribronchial fibroblasts as smooth muscle progenitors, plasticity of resting fibroblasts, the "pulmonary fibrosis-associated fibroblast" model.

**Not testable with RNA data (6 claims)**: C08 (PLISH/imaging localisation), C24 (IPF sections ISH/IHC), C26 (adoptive transfer upregulation by qPCR), C27 (in vitro TGF-beta), C29 and C30 (migration, engraftment).

**Notes for the signature step**
- Cthrc1+ pathologic fibroblast signature: Cthrc1, Postn, Spp1, Fn1, Tnc, Col1a1, Col3a1, Col5a1, Fst; human CTHRC1, TNC, POSTN, COL3A1.
- Alveolar fibroblast markers: Npnt, Ces1d, Slc7a10, Pdgfra, Tcf21; human NPNT, CES1. Adventitial: Pi16, Dcn, Il33, Ccl11, Adh7. Peribronchial: Hhip, Aspn, Fgf18, Lgr5, Cd9 (human FGF18, WIF1).
- Human Cthrc1+ cluster is cluster 3; mouse cluster 8; mouse alveolar clusters 0, 1, 2, 10; adventitial 4, 6; peribronchial 3; smooth muscle 5, 7; pericytes 9.
