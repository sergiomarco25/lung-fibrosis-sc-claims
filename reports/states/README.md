# Round 4: claims about subpopulations (2026-12-04)

Engine: oktopy 0.4.0, released 2026-12-04 (tag v0.4.0, https://github.com/sergiomarco25/oktopy/releases/tag/v0.4.0),
pinned in requirements.txt. The feature is opt-in with `[tests] states = true`, and the design is in oktopy's
docs/states.md. With the switch off, the worked example's outputs are identical to 0.3.3.

## What the engine does now
- **Groups and states.** `config/states.toml` lists groups of cell classes and their states:
  - epithelium (11 states), macrophages (6), mesenchyme (6), endothelium (5), T cells (3) and DCs (5);
  - each state has a species, canonical markers, and patterns that match a claim's cell_state.
- **Author labels.** Eight datasets have author labels mapped to the states: natri2024, habermann2020, adams2020,
  derooij2023, ediga2025, vannan2025, strunz2020 and mayr2024.
- **Labels in every dataset** (`oktopy states DATASET`):
  - The authors' labels are used where a map exists.
  - Elsewhere, labels are transferred from the references of the same species:
    - the method is nearest centroid (Spearman correlation over marker genes learned per state);
    - features are restricted to genes every reference measures;
    - canonical markers are never features, so they stay an independent check.
  - vannan2025 (a targeted panel) and blumhagen2026 are never references.
- **Agreement check.** Per dataset and state, the AUROC of the canonical-marker score separates the state's cells from
  the rest of its group. A transferred state is not used if:
  - its AUROC is below 0.7; or
  - fewer than 2 of its markers are measured.
- **Three tests on donor units:**
  - `state_share`: the share of the group;
  - `state_expression`: the claim's genes in the state's pseudobulk;
  - `state_versus`: state A against state B, or against the rest of its group, in the same units (paired Wilcoxon).
    On transferred labels the transfer's own feature genes are left out.
- **Certainty.** Rating rules 2.2.0 count a test on transferred labels as indirect ("transferred state labels").
  25 ratings carry this flag in round 4.

## Claims mapped (scripts/dev/states/state_claims.py)
- **Untested claims with a state.** 187 untested claims name a state (`untested_state_claims.tsv`). 54 are now
  mapped:
  - 35 share claims and 16 versus claims (`claims/state_claims.tsv`);
  - 3 claims that are about the whole class, whose contrast was fixed (morse2019-C06, strunz2020-C04,
    tsukui2020-C19).
- **Gene directions.** Morse 2019 C01 and C02 (FABP4hi vs SPP1hi) got the gene directions the claims state
  (`claims/signatures/morse2019.tsv`).
- **Still untested.** 133 claims stay untested. Reasons:
  - The claim is about a trajectory or lineage order, spatial position, graded pathology regions,
    communication, or existence alone.
  - The state has no reference of that species, e.g. mouse endothelial substates (no mouse reference) and human sCap.
  - The claim names no genes (hallmark or GO sets named only: strunz2020-C16, vannan2025-C19). These are mapped but
    stay untested.
  - kobayashi2020-C23 has no human PATS gene list and is still untested.

## Verdicts: round 3 → round 4 (reports/rounds/diff_round4.txt, moves_previous_to_round4.tsv)

| Verdict | Round 3 | Round 4 |
|---|---|---|
| Supported | 89 | 127 |
| Partly supported | 21 | 21 |
| Inconclusive | 28 | 40 |
| Contradicted | 3 | 4 |
| Untested | 275 | 224 |

- **Which claims moved.** 51 claims moved, all from Untested:
  - 48 because of the state tests: 37 → Supported, 10 → Inconclusive, 1 → Contradicted;
  - 3 because of the class fixes: 1 → Supported, 2 → Inconclusive.
- **Everything else unchanged.** No other claim changed verdict or certainty; the new tests did not shift any other
  test's random nulls enough to change a rating.
- **High-certainty Supported:**
  - more goblet cells in IPF (adams2020-C03, morse2019-C08);
  - more club cells (morse2019-C09);
  - more systemic venous / COL15A1+ EC (adams2020-C14, truchi2025-C21);
  - more Tregs among T cells (adams2020-C24; the paper's own difference was not significant after adjustment);
  - more CTHRC1+ fibroblasts in human ILD (tsukui2020-C15);
  - more SCGB3A2+ secretory cells (vannan2025-C01).
- **SPP1+ macrophage expansion in IPF/ILD** (morse2019-C14/C15, reyfman2019-C01/C24, adams2020-C25): Supported,
  Moderate, in 6 datasets (3 author-labelled, 3 transferred).
- **Mouse Krt8+ ADI / DATP / PATS** expand after bleomycin (choi2020-C01, kobayashi2020-C06, strunz2020-C08):
  Supported, Moderate. Their marker genes are higher than in the other epithelial cells: 8 of 9 versus claims are
  Supported, at Low certainty (transferred labels, 4 datasets).
- **New Contradicted: reyfman2019-C25.** The claim is that the SPP1+ share does not differ between IPF and other
  fibrotic ILD. The share is higher in IPF in 4 datasets (CI 0.16 to 0.95 on the log-odds scale, I² 0%).
- **Inconclusive:**
  - transferred states with weak markers: myofibroblasts, PLIN2+, HAS1hi, interstitial and monocyte-derived
    macrophages;
  - alveolar fibroblasts in human ILD (tsukui2020-C20).

Per-claim table: `state_claims_round4.tsv`.

## Agreement of the labels with the markers (`agreement.tsv`)

| Source | States × datasets | Usable | Median AUROC |
|---|---|---|---|
| Author | 99 | 87 | 0.88 |
| Transferred | 397 | 197 | 0.76 |

- **Transferred labels that agree well** (median AUROC ≥ 0.85):
  - the main lineages: AT1, AT2, ciliated, basal, goblet;
  - alveolar macrophages, capillary EC, cDC1 and migratory DCs;
  - CTHRC1+ fibroblasts (usable in 8 of 17 datasets).
- **Transferred labels that rarely pass** (median 0.47–0.65, usable in 0–3 datasets):
  - myofibroblasts;
  - macrophage substates: interstitial, monocyte-derived, mouse Arg1+ and Mfge8+;
  - Transitional AT2, cDC2;
  - PLIN2+ and HAS1hi fibroblasts.
  Their claims are tested on author labels only, or stay Inconclusive.
- **SPP1+ macrophages.** Transfer is usable in pittsburgh (0.84), reyfman2019 (0.89) and adams2020 (0.71). Natri's
  author labels reach 0.92.

### Leave-one-reference-out (`validation.tsv`)
Each reference is predicted from the others.

| Group | Recall | Precision |
|---|---|---|
| Epithelium: AT1 | 0.83–0.95 | |
| Epithelium: ciliated | 0.96–0.99 | |
| Epithelium: basaloid | 0.72–0.98 | |
| Epithelium: goblet | 0.69–0.76 | |
| Epithelium: basal | 0.71–0.81 | |
| Epithelium: club | 0.12–0.36 (poor) | |
| Epithelium: Transitional AT2 | | 0.21–0.24 (over-called) |
| Endothelium: systemic venous EC | 0.81–0.97 | |
| T cells: Tregs | 0.83–0.92 | |

- vannan2025 (a targeted panel) is a poor target.
- Endothelial capillaries are not recovered: adams' capillaries are not mapped.
- **Macrophages, rerun after the Natri remap (2026-12-04).** The only human macrophage references are natri2024 and
  derooij2023, so each is predicted from the other alone:
  - natri2024 SPP1+ from derooij2023: recall 0.90, precision 0.12;
  - derooij2023 SPP1+ from natri2024: recall 0.49, precision 0.14;
  - alveolar macrophages: recall 0.95 and 0.52;
  - derooij's "Interstitial" has no Natri counterpart (recall 0).

  The transferred SPP1+ label therefore over-calls, so the marker check is what gates it. It passes in pittsburgh
  (AUROC 0.84), reyfman2019 (0.89) and adams2020 (0.71) and fails in the rest.
- **Round-4 verdicts are unchanged.** The labels and models used in round 4 were built after the remap, and the
  validation feeds no test.
- The table before the remap is kept as `results/states/validation_before_natri_remap.tsv`. Outside the macrophages
  the rerun is identical.

## Finding: Natri 2024 macrophage labels
- Natri's "Interstitial macrophage" cells are the SPP1-high population: SPP1, MERTK, LGMN, CHI3L1.
- Natri's "Monocyte-derived macrophage" cells are a broad mix.
- The map was changed so that "Interstitial macrophage" → SPP1+ macrophages and MDMs are not mapped
  (`config/states.toml`, with the marker means in `scripts/dev/states/marker_means.py`).
- After the remap, the human models were retrained and the human datasets relabelled.

## Files
- **config:** `config/states.toml`, `claims/state_claims.tsv`, `claims/contrast_overrides.tsv`,
  `claims/signatures/morse2019.tsv`.
- **scripts/dev/states/:**
  - `state_claims.py`: the mapping;
  - `run_states.sh`: labelling;
  - `survey.py`, `author_labels.py`: author labels per dataset;
  - `marker_means.py`;
  - `summary.py`: the tables here.
- **Outputs:** `data/lung_fibrosis_claims/harmonised/states/` (labels, sources, features, models) and the state
  pseudobulk `harmonised/pseudobulk/<ds>_states.h5ad`.
