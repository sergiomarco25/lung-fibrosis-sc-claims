# morse2019 extraction notes

Morse C et al. 2019, Eur Respir J. PMID 31221805, DOI 10.1183/13993003.02441-2018, PMCID PMC8025672.
Identifiers confirmed through Europe PMC search. 37 claims in `claims/morse2019.yaml` (above the typical 20-35: the abstract and
Results contain many separate cell-composition changes).

## What was read
Full text from NCBI efetch db=pmc (Europe PMC fullTextXML returned a server error for this PMCID): abstract, Introduction, Methods,
Results, Discussion, Take Home Message, figure legends 1-6 and Table 1 caption. The online supplement (Figures S1-S29, Tables S1-S10,
Supplemental Results) was not read.

## Design
scRNA-seq (10x v2) of freshly digested lung explants. Fig. 1: 7 normal lungs (24,220 cells, includes one technical replicate) plus BAL
from normal subjects. Main comparison: 3 IPF patients (right upper and lower lobe each) vs 3 controls (least changed pathology), 47,771
cells (17,231 control, 30,540 IPF). Controls are donor lungs rejected for transplant.

## Upper vs lower lobe
Authors treat upper lobes as early disease and lower lobes as late fibrotic disease (fibrosis starts at bases and progresses apically);
two of three upper lobes were markedly less fibrotic, one (SC154) more extensively fibrotic. This is a sampling site with an expected
severity gradient, not a pathologist grade per sample, so all claims use region `lung`. The lobe is written into `comparison`
("IPF lower lobe vs control lung", "IPF upper lobe vs control lung", "IPF lower lobe vs IPF upper lobe"), and the wording is in `notes`.
Graded claims (control < upper < lower) are marked pathology_correlation / graded comparison and may map to MF/LF datasets only indirectly.
Normal BAL claims use region `BAL`.

## Left out and why
- Cell-type atlas statements (16 clusters in normal, 23 in IPF + control) and marker lists in Tables S2-S3: annotation, not a claim.
- Epithelial re-clustering details and the digestion-bias analysis (Table S5): technical; only noted as caveat in composition claims.
- Rare bipolar AT1/AT2-marker cells (Fig. S18): authors unsure whether they are transitions or doublets.
- IL4/IL13 findings (IL4 up in T cells, IL13 down in mast cells): very low expression, authors call results uncertain.
- Discussion on MERTK inhibition, efferocytosis, SPP1 biology from other organs: speculation.
- Flow-cytometry marker failure to separate macrophage subsets (Fig. S3).

## Ambiguities
- Fig. 3 asterisks (p<0.05) are not individually reported in text; test details for composition claims are missing (so `method` is "not stated").
- The abstract says decreased alveolar epithelial cells, the Results say AT1/AT2 decline did not reach significance.
- Goblet and club cells both map to Secretory (distinguished in `cell_state`).
- FCN1hi cells are labelled "Macrophages; Monocytes" because the authors call them monocyte/macrophages.
- The Discussion claim that SPP1hi macrophages are present in normal lungs conflicts with reyfman2019 (marked in notes of both).
- Proliferation claims use geneset_shift with proliferation markers as the nearest template; they were not in the vocabulary of claim types.
- n is 3 vs 3 patients; text numbers (the 24,220 and 47,771 cells) are cells, not donors.

## Supplementary tables (not downloaded)
Supplement at ERJ (erj.ersjournals.com) and the authors' database (https://dom.pitt.edu/rheum/centers-institutes/scleroderma/systemicsclerosiscenter/database/).
Table S1 sample demographics; S2 normal cluster markers; S3 IPF+control cluster markers; S4 proliferating cell counts by cluster and group
(source for the proliferation claims); S5 digestion bias; S6A/B average gene expression per cluster in IPF upper/lower lobes and controls
(fold changes for fibroblast and macrophage claims); S7 SPP1hi macrophage genes upregulated in lower lobe IPF; S8 graded genes;
S9 graphical model; S10 GO terms for macrophage subsets and IPF vs control. Data: GEO GSE128033.
