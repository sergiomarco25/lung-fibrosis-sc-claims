# adams2020 (Adams et al. 2020, Sci Adv 6:eaba1983; PMID 32832599, PMCID PMC7439502)

Read: abstract, Introduction, all Results sections, Discussion, figure legends Fig. 1-6 and the Methods, from NCBI efetch (db=pmc) JATS XML (Europe PMC fullTextXML returned HTML). Supplementary data files (data S1-S13) were not opened.

Design: scRNA-seq (10x v2) of 312,928 cells from distal lung parenchyma of 32 IPF, 18 COPD and 28 control donor lungs (explants and unused donor lungs; smokers and nonsmokers); 11 control lungs were in an earlier dataset by the same group. Data GEO GSE136831; portal www.ipfcellatlas.com. Statistics: composition by Wilcoxon rank sum on nonzero per-subject proportions (data S12); DE by Wilcoxon rank sum on per-subject average expression within cell type (data S8 IPF vs control, S9 COPD vs control, S10 IPF vs COPD). Authors call this DE method crude. Zero proportions are excluded from composition tests.

28 claims.

Left out and why
- Deconvolution of an independent bulk IPF RNA-seq dataset (fig. S4): used only as support for the alveolar loss; no scRNA-seq readout.
- Technical checks (scVI, cell cycle regression, SingleR annotation concordance, depth comparison).
- Marker lists per cell type (data S2-S6): general atlas annotation, not claims, except where the authors single out a population.
- Cell-type definitions of smooth muscle, pericytes and the other 38 cell types.
- Discussion: speculation on origin of aberrant basaloid cells, EMT versus lineage tracing, bronchial vascular network history, CSF1 autocrine loop, COPD/IPF common senescent niche.
- Immune composition other than the two borderline trends (Langerhans DC, regulatory T cells), which the paper gives without significance.
- Gene regulatory network claims limited to topology (not testable) and the pathway enrichment of top PageRank genes.
- Basal-versus-aberrant-basaloid claim of lost MIR205HG (Discussion only).

Mappings and decisions to review
- Aberrant basaloid cells -> Transitional epithelial (field rule), cell_state "aberrant basaloid cells".
- Goblet -> Secretory with cell_state "Goblet". Club cells not claimed.
- Fibroblast/myofibroblast follow the authors' own definition (PDGFRB+, MYLK/ITGA8 myofibroblasts); IPF "invasive fibroblasts" are labelled in cell_state.
- pVE is a state of Endothelial (COL15A1+), not a separate class.
- C16 (pVE restricted to airway) is tagged region "airway; lung" and test composition_donor; it needs an airway plus parenchyma dataset.
- C10 (aberrant basaloid cells IPF vs COPD) uses a chi-squared test on pooled cells; the authors' donor-level evidence is absent.
- C23 and C24 report the authors' non-significant trends; the direction is up as stated but the authors do not claim significance.
- C27 and C28 (GRN) may be circular as re-tests because the gene sets come from the same contrast.
- Gene lists beyond those named in the text are in figures (Fig. 2C, 4D,E, 5D,E) or data S2-S8, not read.

Supplementary files (not downloaded)
- table S1: subject metadata (disease, age, sex, smoking, libraries).
- data S2-S5: Wilcoxon marker lists per cell type within epithelial, stromal, myeloid and lymphoid groups (subject-averaged); data S6: diagnostic odds ratio marker lists.
- data S7: epithelial composition comparisons; data S12: Wilcoxon tests of nonzero per-subject proportions, IPF vs control, for all cell types.
- data S8, S9, S10: subject-level DE IPF vs control, COPD vs control, IPF vs COPD per cell type.
- data S11: UMAP parameters. data S13: referenced for the GRN (contents not read).
- Main signature sources: data S2-S6 (cell-type markers), S8-S10 (DE).
