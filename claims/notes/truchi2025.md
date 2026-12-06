# truchi2025 extraction note

Truchi M, Gautier-Isola M, ..., Mari B, 2025, Nat Commun, "Aging affects reprogramming of pulmonary capillary endothelial cells after lung injury in male mice". PMID 40769983, PMCID PMC12328796, DOI 10.1038/s41467-025-62431-4, published 6 Aug 2025. GEO GSE234197 (cited PMID 40769983 in the GEO record). Published paper, not a preprint.

## What was read
Full text (NCBI efetch db=pmc, open access CC BY): abstract, all Results sections, figure legends for Figs. 1-6, Tables 1 and 2, Discussion and the statistics/Methods paragraphs (pseudobulk DESeq2, edgeR abundance, AddModuleScore). Supplementary Figures and Tables were not downloaded.

## Design
Male C57BL/6 mice, young 7 weeks vs old 18 months, bleomycin (1 U/kg aerosolised) or PBS, lungs at day 14, 28 and 60; scRNA-seq with cell hashing, n=3 per age x treatment x day (36 samples, 45,311 cells); Visium on 6 usable sections (young day 14, old day 14 x2, young day 28, old day 28 x2). Human comparison re-analyses the Habermann IPF Cell Atlas (IPF vs normal).

## Claims (38)
Unit is mice (pseudobulk DESeq2 for DE, edgeR on per-mouse cell proportions for abundance), so the authors' tests are donor-level, apart from the AddModuleScore Wilcoxon test (cells). Comparison wording: "aged vs young bleomycin at day N", "bleomycin vs PBS at day N", "aged vs young PBS". Human re-analysis claims use "IPF vs control" and say in notes that the data are the Habermann atlas, not this study's.

## Left out and why
- Hydroxyproline, histology and in vitro LRG1 assays: kept as not_testable claims (C01 hydroxyproline/histology, C38 in vitro LRG1) only where they carry a headline result; Sirius red and individual FISH quantifications are folded into the related RNA claim.
- Visium topic proportions (C02, C04): study-specific deconvolution on 1 young and 2 old sections; not_testable, plus plasma cells (C03) testable via composition.
- IPA pathway lists, upstream regulators (FoxM1, HIF1A, NFkB, STAT6), transcriptional regulator predictions and RNA-velocity per-gene dynamics beyond the trajectory claim: predicted, not conclusions; the velocity genes are in the notes of C37.
- Baseline Lrg1 expression restricted to macrovascular EC, neutrophils, LCM (Supp. Fig. S3B): background-like description, not a group difference.
- Mouse macrophage-focused DE and cell types for which the authors note depletion (fibroblasts, epithelium, owing to dissociation and hashing): no claim made.
- Independent validation of Lrg1 on a public BLM dataset (ref 37): mentioned in notes only.

## Supplementary tables (named in the text, not downloaded)
- S1: Visium topic DEGs (14 topics).
- S2: cluster markers / annotation of the 41 populations.
- S3: DEGs bleomycin vs PBS per population (DESeq2 pseudobulk). Source for most gene lists.
- S4: DEGs old vs young gCap, fibrotic condition.
- S5: DEGs old vs young gCap, PBS condition.
- S6: mouse-human comparison of fibrosis signatures in sCap, SV EC, PV EC, gCap, aCap (505 shared sCap genes).
Table 1 (markers of Lrg1pos aCap/gCap, sCap, SV EC) and Table 2 (commonly regulated genes in sCap, human and mouse, with direction) are in the text.

## Ambiguities
- Which day the AM3 influx and AM1 drop refer to (not stated): comparison given as "along the time course".
- C25 and C27: age differences at day 14 are inferred from the text (young peak at D14, old at D28); only day 28 was stated with a direction up for the old group.
- C31-C32 gCap comparisons pool day 14 and 28 (BLM); C33-C36 use all PBS days.
- C23 and C24 mix mouse BLM and human IPF directions in one comparison string by design (conserved signature).
- Mouse region is `lung` throughout; human re-analysis claims also `lung`.
