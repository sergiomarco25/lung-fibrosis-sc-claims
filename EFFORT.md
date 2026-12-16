# Effort log: lung fibrosis claims

## Decisions (user)
- 2026-12-03: field started (task from the PD session): human IPF and other fibrotic ILD, mouse bleomycin and other
  models; separate project pinning oktopy 0.3.2; no public repository yet.
- 2026-12-03: first-pass selection approved ("go"): 8 datasets (natri2024, adams2020, reyfman2019, ediga2025,
  strunz2020, truchi2025, peyser2019, aran2019), the papers of inventory/SELECTION_PROPOSAL.md. The user asked to
  expand the selection and search the survey gaps; the expanded list waits for approval before any download.

## Analysis choices to review (defaults set 2026-12-03)
- Species kept apart by disease values: human contrasts find no mouse units and the reverse (config/contrasts.toml).
  Cross-species tests through orthologs are not done.
- Human disease groups: IPF; ILD_other = NSIP, IPAF, CTD-ILD (incl. SSc-ILD, myositis-ILD), HP; sarcoidosis and
  coal workers' pneumoconiosis (natri2024) -> other, outside the fibrotic-ILD contrasts.
- Mouse phases: bleo_early d1-9, bleo_fibrotic d10-28 (main contrast), bleo_late > d28; PBS/saline/water controls are
  day 0 whatever their sacrifice day.
- natri2024: more- and less-fibrotic samples of a donor summed into one `lung` unit; claims on graded regions
  (more vs less affected) are not_available in the first pass.
- natri2024 includes the Habermann 2020 donors: Habermann claims tested there are internal (dependent) tests.
- reyfman2019: the cryobiopsy sample left out. ediga2025: authors' Singlet nuclei only.
- truchi2025: hashtag demultiplexing rule (top count >= 10 and >= 3x the second).
- Proliferating-cell labels are not mapped to a class (mixed lineages).
- Sorted or enriched releases (e.g. Tsukui Col1a1+) are not harmonised in the first pass.
- Expansion (2026-12-03, defaults for review):
  - valenzi2023 + zhou2024 tested as one cohort `pittsburgh`; Morse 2019 claims there count as dependent.
  - habermann2020 harmonised but not in the pipeline (its donors are in natri2024).
  - vannan2025: CPFE and CTD-ILD -> ILD_other; cores summed per donor (grade in obs `grade`).
  - Cell calls on raw droplet matrices (valenzi, zhou) and a QC floor in blood/BAL: >= 500 UMIs, >= 200 genes,
    < 20% mitochondrial; hasegawa2024 >= 200 UMIs (sci-RNA-seq).
  - zhao2024: pool F11 (2 IPF) excluded (donors not separable); non-fibrotic HP -> other; HPC20 sex unknown.
  - Sarcoidosis, IPAH, non-fibrotic HP -> other. jaeger2022 (airway, UIP vs non-UIP) only feeds IPF_vs_ILDother.
  - derooij2023: autopsy controls vs explant cases (tissue source confounded); COVID-19 lungs excluded.
  - enomoto2024: 3 mg/kg bleomycin and LPS mice excluded; moos2024: ApoE crosses excluded; wu2025 EphB4-inhibitor
    groups -> other.
  - Silica and Sftpc I73T days kept out of `stage` (days after bleomycin); contrasts silica_vs_control, I73T_vs_control.
  - Sorted sets (serezani2026, mayr2024, tsukui2024, liang2022) enter the pseudobulk for their sorted classes only and
    are flagged for composition (`enriched_sort`).
- Round 4 states (2026-12-04, defaults for review): marker AUROC >= 0.7 for transferred states; Natri "Interstitial macrophage" = SPP1+ macrophages, Natri MDM unmapped; human "profibrotic" macrophage claims tested as SPP1+ macrophages (proxy); DATP / PATS = Krt8+ ADI; pVE = systemic venous EC; subpopulation shares are of the state's group (e.g. goblet of epithelial cells, not of all cells as in Morse); graded regions pooled.
- Cell-class review (2026-12-11, after the atlas dot plots showed classes without their own markers): the marker
  clustering (oktopy.harmonise.label_clusters) z-scores marker scores across cells, so in a dataset dominated by one
  class (sorted epithelium, AT2-, immune- or macrophage-rich) that class's clusters lose to a rarer class with a shared
  or ambient marker (Napsa, Pdpn, Hopx/Emp2, Tppp3, Mmrn1 in platelets, Scgb1a1 ambient, Xbp1). 38 clusters of 9
  marker-clustered datasets were reclassed by hand from raw marker means, detection and top genes
  (config/cluster_classes.tsv, applied by scripts/apply_cluster_classes.py; evidence per row), and 3 derooij2023 author
  labels re-mapped (loader PATCH). Choices to review: (a) erythrocyte, platelet, mitochondrial/ribosomal-debris and
  two-lineage doublet clusters whose current class was not one of their components -> Unknown; doublet clusters whose
  current class is one of their components were left; (b) Myofibroblasts kept only where CTHRC1/POSTN are detected
  (tsukui2024 leiden_7/8/9, wu2025 leiden_19, derooij2023 "myofibroblast" -> Fibroblasts; derooij2023
  "fibroblast_matrix", CTHRC1 32% / POSTN 57%, stays Fibroblasts as the authors named it); (c) BAL clusters between
  monocytes and macrophages (C1QA/MARCO in most cells, FCN1/VCAN in 28-48%) -> Macrophages by the raw panel score
  (markov2025 leiden_2, moore2026 leiden_1; moore2026 then has no Monocytes); (d) pDCs -> Dendritic cells (enomoto2024),
  neuroendocrine cells -> Epithelial (other) (liang2022); (e) derooij2023 "mesothelial" (no MSLN/UPK3B/WT1) -> Unknown.
  moos2024 has no AT2 cluster after the review (Sftpc <= 1.3 in every cluster; Sftpc I73T knock-in). Every later
  `oktopy harmonise` or `oktopy relabel` of a listed dataset must be followed by scripts/apply_cluster_classes.py.

## Steps
| Date | Step | Wall time | Code | What changed |
|---|---|---|---|---|
| 2026-12-03 | 1 Scope: `oktopy new` (0.3.2), .venv (system site packages of the rapids env + pytest), tests pass | 20 min | 0 | config/schema.toml (lung regions, 25 cell types), claims/REGIONS.md |
| 2026-12-03 | 2 Survey: 3 agents (human sc, mouse sc, spatial) + 1 gap search (Zenodo, GSA, EGA, Synapse, HCA, SCP, Figshare, Mendeley); metadata only | ~1 h wall | 0 (agents' scratch scripts) | inventory/survey/*.tsv (206 + 37 rows), SELECTION_PROPOSAL.md |
| 2026-12-03 | 2 Downloads: 8 datasets, 9.4 GB, to the group data area (`data_root`, outside the home folder) (home quota was full: first attempt failed with "Disk quota exceeded") | 40 min | 20 lines (scripts/download_first_pass.sh) | data, raw symlinks |
| 2026-12-03 | 3 Claims: 7 agents (Sonnet), two papers each, full text from PMC (Peyser abstract only) | ~12 min wall | 0 | claims/*.yaml (14 papers, 416 claims), claims/notes/ |
| 2026-12-03 | 4 Contexts: rules from the 14 papers' comparison phrases; 0 claims without a rule | 20 min | 0 | config/contexts.toml, config/contrasts.toml |
| 2026-12-03 | 5 Loaders: 8 loaders + shared helpers (label rules, 10x readers) | 1 h | ~450 lines | src/lfclaims/build/ |

| 2026-12-03 | 5 Harmonise: 8 datasets (natri 472k cells / 119 donors, adams 313k / 78, ediga 100k / 29, reyfman 79k / 16, truchi 53k / 36 mice, aran 42k / 9, strunz 29k / 28, peyser 19k / 11); fixes: Truchi HTO barcodes without "-1", Natri ILD/HP, label rules (CAP1/2, arteriole/venule, moDC), mouse markers (Lyz2 out, require_detect for Secretory, Transitional, Monocytes, Neutrophils, Mast) | ~1 h wall, 30 min compute | +20 lines | config/harmonise.toml |
| 2026-12-03 | 6 Signatures: named genes only (999 rows, 287 claims); no curated supplementary tables yet | 1 min | 0 | claims/signatures_all.tsv.gz |
| 2026-12-03 | 7-8 Round 1: `oktopy run --from pseudobulk` (pseudobulk, edgeR, internal + cross tests, meta, store, rating, atlas) | 40 min compute (250 GB node) | 0 | results/, claims/store/, reports/atlas.html |
| 2026-12-03 | 7-8 Round 2: 54 contrast overrides (subpopulation-share claims tested as whole classes, Morse macrophage structure), rerun from contexts | 21 min compute | ~30 lines (scripts/dev/overrides.py) | claims/contrast_overrides.tsv |
| 2026-12-03 | 2 Expansion downloads (approved "go with download and so on"): 22 datasets, ~21 GB (core set; not adams2025, zhang2026, Vannan 164 GB raw; Valenzi RNA files only) | ~1 h | 60 lines (scripts/download_expansion.sh) | raw/<dataset>/ |
| 2026-12-03 | 6 Supplements: `oktopy supplements --only ".*\.(xlsx|csv|txt|zip)"` for 10 papers; aran2019 (2 of 3) and kobayashi2020 (1) refused (author manuscripts: 404/403), not fetched elsewhere; aran2019 supplement-4 came as an empty file | ~2 h wall | 0 | raw/supplements/, inventory/supplements_manifest.tsv |
| 2026-12-03 | Engine: oktopy 0.3.3 (branch species-restriction, commit 4380703, unreleased): `[tests] match_species`, claims/claim_species.tsv; supplements no-match crash fixed; tests 78 passed; example outputs identical to 0.3.2 with the option off. Installed in .venv only | 1 agent, ~15 min | engine +~150 lines with tests | config/project.toml (pin 0.3.3, match_species = true) |
| 2026-12-03 | Claim species: paper species, words for two-species papers, manual for 45 claims (incl. human re-analyses inside mouse papers found during curation) | 20 min | 60 lines (scripts/dev/claim_species.py) | claims/claim_species.tsv, papers.tsv / datasets.tsv species |
| 2026-12-03 | 5 Loaders for the expansion (4 agents): 21 loaders + _geo helpers; valenzi2023 + zhou2024 merged as `pittsburgh` (8 shared control libraries once); Vannan cores summed per donor; silica / Sftpc I73T days in `model_day`; blood/BAL region rules for marker labels; label-rule fixes (`^mdm`, cDC type) changing no first-pass label | ~2 h wall, ~4 h compute | ~2,500 lines | src/lfclaims/build/, config/harmonise.toml (region_only, sorted_classes), contrasts (silica, I73T) |
| 2026-12-03 | 6 Curated signatures (4 agents): adams2020, habermann2020, reyfman2019, strunz2020, mayr2021, truchi2025, vannan2025 (natri2024, aran2019 nothing linkable); every in-scope claim in a signature or _unresolved with a reason | ~1 h wall | ~1,800 lines (src/lfclaims/signatures/) | claims/signatures/, signatures_all.tsv.gz (12,822 rows, 368 signatures, 302 claims; 12,001 curated) |
| 2026-12-04 | 7-8 Round 3: 26 datasets, `oktopy run --from pseudobulk` (0.3.3) + derooij2023 added before meta | 75 min + 7 min compute (450 GB node) | 0 | results/, claims/store/, reports/rounds/ |
| 2026-12-04 | Engine: oktopy 0.4.0 (branch subpopulation-states; released 2026-12-04, tag v0.4.0): opt-in `[tests] states`, labels (author or transferred, marker AUROC check), state_share / state_expression / state_versus, rating rules 2.2.0 (transferred labels = indirect); worked example identical to 0.3.3 with the switch off | ~3 h | engine +~900 lines with 7 tests | oktopy docs/states.md |
| 2026-12-04 | States: config/states.toml (6 groups, 36 states, author maps for 8 datasets), 54 claims mapped (claims/state_claims.tsv, 3 class fixes), labels for 26 datasets (`oktopy states`, 13-210 s each), Natri macrophage labels remapped after a marker check | ~3 h wall, ~45 min compute | ~200 lines (scripts/dev/states/) + config/states.toml (293 lines) | config/states.toml, claims/state_claims.tsv, contrast_overrides.tsv, signatures/morse2019.tsv |
| 2026-12-04 | 7-8 Round 4: `oktopy run --from pseudobulk` (0.4.0, states on) | 107 min compute (450 GB node) | 0 | results/, claims/store/, reports/states/, reports/rounds/ |
| 2026-12-11 | Cell-class review (1 agent): marker means, detection and top genes per cluster for every class of config/harmonise.toml in the 10 flagged datasets; 38 clusters of 9 marker-clustered datasets reclassed, 3 derooij2023 author labels re-mapped; per changed dataset apply/harmonise, states, pseudobulk, de-cache, tests; then meta, store, rating, store, dot plots and UMAPs (backup of store, tests, meta and donors tables in the group area, oktopy_cmp/relabel_backup/) | ~4 h wall; compute ~10 min per marker dataset, derooij2023 re-harmonise 1 h 50 min, meta-rating ~5 min (cpu_p nodes) | 95 lines (scripts/apply_cluster_classes.py) + 76 lines (scripts/dev/cluster_review/) | config/cluster_classes.tsv, src/lfclaims/build/derooij2023.py (PATCH), harmonised/, results/, claims/store/ |

## Results (first pass, round 2, 2026-12-03)
416 claims from 14 papers; 2,908 claim x dataset rows. Verdicts: Supported 81 (High 31, Moderate 24, Low 14,
Very low 12), Partly supported 21, Inconclusive 28, Contradicted 0, Untested 286.
Round 1 -> round 2: the 8 Contradicted of round 1 (Habermann C02, Vannan C01, Truchi C07, Morse C01/C02/C04/C31/C35)
were all class-level proxies of subpopulation claims or mixed-marker structure claims -> not_available (Untested);
17 Supported and 11 Inconclusive moved to Untested by the same rule; 1 Supported -> Partly supported.
Why claims stay untested (claim x dataset notes): no unit/class/contrast with enough units or genes 867; no signature
genes 360; not_testable template 304; too few cells or markers 202; trajectory 168, spatial 128, pathology 56 and
communication 32 not run by the engine's templates.

## Results (round 3, 2026-12-04: 26 datasets, curated signatures, species restriction)
Verdicts: Supported 89 (High 55, Moderate 18, Low 9, Very low 7), Partly supported 21, Inconclusive 28,
Contradicted 3 (all Low), Untested 275. Rating tests 864 (round 2: 467) in 25 datasets (serezani2026, sorted T cells,
gave none). Cross-species rating tests: 0 (round 2: 63 in 23 claims).
Round 2 -> round 3: 37 verdicts moved (reports/rounds/moves_round2_to_round3.tsv, scripts/dev/diff_rounds.py):
by cause, species restriction 10, curated signatures 17, new datasets 10. 11 claims left Untested (6 -> Supported
from curated tables: adams2020-C06, habermann2020-C14/C24, reyfman2019-C07, strunz2020-C07, truchi2025-C33).
Contradicted: aran2019-C15 (CX3CR1 up in human fibrotic lung macrophages: lower in 4 of 4 datasets);
natri2024-C14 (7 TFs not DE, cell class All: up in pittsburgh, vannan2025, derooij2023; likely whole-tissue
composition, e.g. WT1 is mesothelial); reyfman2019-C16 (AXIN2 modestly up in epithelium: down in vannan2025).

## Results (round 4, 2026-12-04: subpopulation states, oktopy 0.4.0)
Verdicts: Supported 127 (High 63, Moderate 32, Low 20, Very low 12), Partly supported 21, Inconclusive 40, Contradicted 4 (all Low), Untested 224. Rating tests 1,088 (round 3: 864).
Round 3 -> round 4: 51 verdicts moved, all from Untested (state tests 48: 37 Supported, 10 Inconclusive, 1 Contradicted; class fixes 3); no other claim changed verdict or certainty. 25 ratings flagged "transferred state labels" (indirectness). New Contradicted: reyfman2019-C25 (no SPP1+ share difference IPF vs other ILD: higher in IPF in 4 datasets). Label agreement: author median AUROC 0.88 (87 of 99 usable), transferred 0.76 (197 of 397). Details: reports/states/README.md.

## Known problems to fix next
- Done in round 3: cross-species tests (oktopy 0.3.3 `match_species`; released 2026-12-04 as tag v0.3.3, https://github.com/sergiomarco25/oktopy/releases/tag/v0.3.3; project pinned to it, tests pass).
- Lung-tissue claims are cross-tested in blood and BAL datasets (the engine retargets regions; 30 rating tests,
  flagged "other region", below the indirectness threshold). Decide whether blood/BAL should test only blood/BAL
  claims (needs an engine option or a region rule).
- Graded regions (more vs less affected): natri2024 and vannan2025 are summed per donor; Kurche GeoMx needs probe
  annotation and a region-level template; Franzen Visium only as section pseudobulk.
- Marker-only datasets: blumhagen2026 (0.44 agreement), hasegawa2024 (0.62), wu2025, tsukui2024, liang2022 need label
  transfer; wu2025 bleomycin libraries are a separate batch; markov2025 FACS confounded with disease.
- Marker-called classes of the unlabelled mouse sets (truchi2025, peyser2019, aran2019) are uncertain (aran2019 0.29
  label agreement; truchi2025 calls more AT1 than AT2). Label transfer from strunz2020 is the obvious fix.
- Done in round 4: subpopulation claims (oktopy 0.4.0 states; released 2026-12-04 as tag v0.4.0, https://github.com/sergiomarco25/oktopy/releases/tag/v0.4.0; project pinned to it, tests pass; PD and AD outputs unchanged with the switch off).
  Still open: transferred macrophage substates, myofibroblasts, Transitional AT2 and cDC2 rarely pass the marker check;
  mouse endothelial states have no reference; macrophage validation rerun after the Natri remap: transferred SPP1+ over-calls (precision 0.12-0.14), gated by the marker check; no verdict changes.
- Curated signatures: done for 7 papers; aran2019 and kobayashi2020 tables not downloadable by script (ask the user
  whether to fetch by hand); several claims look mis-templated (agents' reports: adams2020-C16/C25, mayr2021-C26/C30/
  C32/C33/C34, natri2024-C09/C10/C13, strunz2020-C06, truchi2025-C18/C23/C24/C36) - review before round 4.
- oktopy supplements writes an empty file and reports it as ok when a download returns nothing (aran2019): engine fix.

## Environment notes
- The cluster's submit node: Lustre reads and writes fail intermittently ("Cannot send after transport endpoint shutdown"),
  Python and git do not work there: everything runs through srun. srun on the interactive partition needs
  `-q interactive_cpu`, cpu_p `-q cpu_normal`; pass `-n 1` (one run once launched two tasks).
- Scratch scripts must live on Lustre (scripts/dev/): the session scratchpad is node-local.
