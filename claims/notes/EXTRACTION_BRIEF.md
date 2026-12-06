# Extraction brief for this field (lung fibrosis), 2026-12-03

Follow the generic brief: .claude/skills/claim-replication/references/extraction.md (this repository)
Format and vocabularies: claims/SCHEMA.md, config/schema.toml (region and cell_type lists are this field's), claims/REGIONS.md.
Worked example of a finished paper file (another field): claims/mathys2019.yaml of https://github.com/sergiomarco25/ad-sc-claims

Field-specific rules
- Human comparisons: write them in the authors' terms ("IPF vs control", "fibrotic ILD vs control", "SSc-ILD vs control",
  "IPF vs COPD", "more vs less fibrotic region", "within IPF"). Direction is relative to the first group.
- Mouse comparisons: "bleomycin vs PBS at day N", "along the bleomycin time course", "aged vs young bleomycin".
  Put the time point in `comparison` and the species/model in `notes` (start notes with "mouse; bleomycin i.t." etc.).
- cell_type: the broad class from the vocabulary. Aberrant basaloid / KRT5-/KRT17+ / KRT8+ ADI / DATP / PATS /
  KRT17+ transitional cells -> "Transitional epithelial", with the authors' name in cell_state.
  Profibrotic / monocyte-derived / SPP1+ / SPP1hi macrophages -> "Macrophages" with cell_state.
  CTHRC1+ / HAS1hi / PLIN2+ / myofibroblasts: "Myofibroblasts" only when the authors call them myofibroblasts, else "Fibroblasts".
- region: "lung" for dissociated lung tissue; "lung_more_affected"/"lung_less_affected" when the paper compares graded
  regions; "BAL", "blood", "airway" as applicable.
- Claims from proteomics, histology, in vitro, organoid or lineage-tracing experiments without RNA: testable_with not_testable
  unless an RNA readout in a dataset could test them; say why in notes.
- Quotes at most 15 words, verbatim, with location.
