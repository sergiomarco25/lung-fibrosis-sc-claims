# kobayashi2020 extraction note

Kobayashi Y et al. 2020, Nat Cell Biol 22:934-946. PMID 32661339, PMC7461628, DOI 10.1038/s41556-020-0542-8.

Read: abstract, all Results sections, Discussion, Online Methods, Data availability and the Extended Data legends, from NCBI efetch JATS (Europe PMC fullTextXML returned HTTP 500 for this PMCID). The PMC text holds the Extended Data legends only; legends of main Figures 1-7 are not in it, so panel letters in `location` come from the Results text citations and statistics from main-figure legends are missing from `reported_stat`.

Claims: 27 (C01-C27). 10 are not_testable (lineage tracing, histology, drug and knockout perturbation, ChIP-seq).

Data context
- Mouse: organoid scRNA-seq (own, GSE141634) and a re-analysis of public LPS lung scRNA-seq (GSE130148). No bleomycin scRNA-seq; the in vivo bleomycin claims are immunofluorescence and therefore marked as tested through the marker-defined state share in other datasets.
- Human: re-analysis of Habermann et al. 2020 (GSE135893) plus own immunofluorescence on IPF and donor tissue. The human "PATS-like" cluster is the KRT5-/KRT17+ cluster of that paper (-> Transitional epithelial). The reuse is recorded as reuses_data_of = habermann2020.

Left out
- Organoid, lineage-tracing and ChIP details beyond one claim each (Extended Data 1-4, 6, 7 panels).
- Discussion model statements (senescence as a transient normal state, mechanics) as speculation.
- AGER absence in PATS-like regions folded into the IF claim C26.
- Human RNA-velocity remark in the Discussion (no data shown in the text).

Supplementary and source data: not downloaded. Extended Data 8a (human cluster marker heatmap), Extended Data 9 (KEGG/GO and pathway violin plots by control/IPF), Fig. 4 and Extended Data 5 (PATS conserved genes and pathway target genes). No supplementary gene tables are cited in the text; marker lists for the signature step must come from these figures, Source Data or GEO.

Ambiguities
- Human IPF/control sample numbers are not stated in the text (they are Habermann's).
- Gene names are written in mouse style in the human sections of the paper; claims use uppercase symbols for human.
