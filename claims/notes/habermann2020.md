# habermann2020 (Habermann et al. 2020, Sci Adv 6:eaba1972; PMID 32832598, PMCID PMC7439444)

Read: abstract, Introduction, all Results sections, Discussion, figure legends Fig. 1-6 and the Methods, from NCBI efetch (db=pmc) JATS XML. Europe PMC fullTextXML returned an HTML page for this article, so efetch was used. Supplementary files were not opened.

Design: scRNA-seq (10x) of 114,396 cells from 20 PF lungs (12 IPF, 3 cHP, 2 NSIP, 2 sarcoidosis, 1 unclassifiable ILD) and 10 declined-donor controls (8 of 10 tobacco users); two sites (VUMC and NTI/TGen); peripheral lung only; CD45- and CD45+ cells mixed 2:1 at VUMC. Case group is PF, not IPF alone, so claims are written "PF vs control" (IPF only where the authors say IPF). Data GEO GSE135893; code https://github.com/tgen/banovichlab/.

31 claims. Statistics: composition by Mann-Whitney U on per-lung proportions (Fig. 2C); DE by negative binomial test at cell level (Seurat FindMarkers, logFC 0.25, adjusted P < 0.01, cell types with at least 50 cells in both groups); trajectories by Slingshot.

Left out and why
- Cell-type counts per figure that are only in tables S4 (the authors give significance for epithelial cell types only in the text; fibroblast, myofibroblast, PLIN2+ and HAS1hi shares are claims with the test unstated).
- IPF vs non-IPF DE (table S5): mentioned without any specific finding.
- KRT5-/KRT17+ presence across histopathological patterns (fig. S10): infrequent in NSIP; noted in C03.
- Technical robustness (batch effects, latent variables, trajectory concordance, TooManyCells): no biological conclusion.
- SOX4/SOX9 regulation as a driver of aberrant differentiation, and lineage origin of KRT5-/KRT17+ cells: speculation, only the associated expression patterns are claims (C20, C22).
- Statements about mouse lineage-tracing discordance and discussion of mouse BASC homology.
- Companion study (ref. 49) consistency (that is Adams 2020).
- Ligand-receptor top-five pairs by cell type pair (Fig. 6M,N): kept as one claim (C27).

Mappings and decisions to review
- KRT5-/KRT17+ cells -> Transitional epithelial (field rule), cell_state "KRT5-/KRT17+ epithelial cells". Transitional AT2 is also Transitional epithelial; they are separated through cell_state.
- SCGB3A2+ secretory cells -> Secretory.
- ACTA2+ myofibroblasts -> Myofibroblasts (authors' term); PLIN2+ and HAS1hi -> Fibroblasts.
- ISH/IF claims (C29-C31) are testable_with not_testable: they rest on RNA-ISH cell counts or depth from the pleura.
- C23 (SOX4/SOX9 vs CDKN1A correlation across individuals) has no matching template, so not_testable; sign is from Fig. 5G, not text.
- C25 (MMP7 up) direction assumed from "biomarker" context; the text gives no per-cell-type sign.

Supplementary material (Sci Adv, listed in the text; not downloaded)
- table S1: patient characteristics; table S2: sample/library metadata and QC (site, histopathology pattern).
- table S3: marker genes used for cell-type annotation.
- table S4: cell-type counts and proportions per sample/group, used for the composition claims.
- table S5: DE between cell types and between PF and control per cell type (also IPF vs non-IPF); table S6: DE with site/flow cell as latent variables.
- table S7: genes discriminating KRT5-/KRT17+ cells from other epithelial cells; table S8: genes along the Slingshot trajectories; table S9: TFBS enrichment.
- table S10: ligand-receptor pairs (iTALK); table S11: cell-type proportions in Reyfman 2019 and Morse 2019 after label transfer.
- Main signature sources: tables S3, S5 (cell-type signatures; PF vs control DE), S7 (KRT5-/KRT17+ markers), S8 (trajectory genes).
