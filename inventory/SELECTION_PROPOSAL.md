# Lung fibrosis field: catalogue and proposed selection (for approval, 2026-12-03)

The catalogue covers 206 public single-cell and spatial datasets. The tables are in `inventory/survey/`:
- `human_sc.tsv`: 61 rows
- `mouse_sc.tsv`: 99 rows, 2 of them rat
- `spatial.tsv`: 46 rows

Each table has a notes file beside it with the search method, cohort overlaps and gaps.

All of it is metadata only. Nothing has been downloaded. Values marked "?" were not verified.

## Datasets to harmonise, first pass (raw counts, donor or animal metadata, author labels)
| id | study | species | groups (units) | accession | files and size |
|---|---|---|---|---|---|
| natri2024 | Natri 2024 Nat Genet (Vanderbilt; includes Habermann 2020 donors) | human | 67 PF (IPF and other ILD) / 49 ctrl donors; more- vs less-fibrotic region | CELLxGENE 07e12576 | 1 h5ad, 4.5 GB |
| adams2020 | Adams 2020 Sci Adv (Yale) | human | 32 IPF / 28 ctrl / 18 COPD donors | GSE136831 | RawCounts_Sparse.mtx.gz 2.0 GB + barcodes, genes, metadata (6 MB); not the 16 GB RAW.tar |
| reyfman2019 | Reyfman 2019 AJRCCM (Northwestern) | human | 9 PF / 8 ctrl donors | GSE122960 | per-sample filtered h5 (~1 GB?) |
| ediga2025 | Ediga 2025 (snRNA) | human | 16 IPF / 10 ctrl donors | GSE279404 | RAW.tar 1.0 GB + All_metadata.csv.gz 2.7 MB (not the 3.6 GB RDS) |
| strunz2020 | Strunz 2020 Nat Commun (bleomycin time course) | mouse | PBS 7; d3 3, d7 5, d10 3, d14 4, d21 4, d28 2 animals | GSE141259 | WholeLung + HighResolution mtx and cellinfo, 115 MB |
| truchi2025 | Truchi 2025 (young vs 18-month mice, bleomycin vs PBS, d14/d28/d60) | mouse | 3 vs 3 per arm (hashed) | GSE234197 | per-sample files with HTO assignment (size ?) |
| peyser2019 | Peyser 2019 (saline / bleomycin / bleomycin + nintedanib) | mouse | 4 / 4 / 3 | GSE129605 | RAW.tar 113 MB |
| aran2019 | Aran 2019 Nat Immunol (monocyte-derived macrophages) | mouse 129S1 | water 6 / bleomycin 3 | GSE111664 | RAW.tar 21 MB |

About 9 GB in total. I will confirm exact per-sample sizes with `oktopy supplements --list` and the GEO listing before downloading.

## Second wave (needs new work or a decision)
- **Pittsburgh SSc-ILD compendium** (GSE244781 and related series). It is the only sizeable SSc-ILD source. The same donors recur across 6 series, so donor IDs must be deduplicated first.
- **Spatial:**
  - Kurche 2024 GeoMx: GSE267521, 75 donors, 310 regions in 5 morphology classes, about 25 MB.
  - Vannan 2025 Xenium: GSE250346, 35 lungs, paired more- and less-affected cores, 343 genes; Seurat object (size ?), raw data 164 GB.
  - Both can be run as region-class or cell-class pseudobulk with the current templates. True spatial claims (neighbourhoods, niches) need a new oktopy test template, which would be an engine change.
- **Enomoto 2024** (GSE264278, 5 mice per time point, d3 to d63): sample tags must be demultiplexed first.
- **Hasegawa 2024** (silica, GSE274372) and **Zhang 2026** (bleomycin vs silica, GSE314943): second mouse model.
- **Moos 2024** (Sftpc I73T, GSE247520): genetic AT2-driven model.

## Papers whose conclusions become claims, first pass (inclusion rule: primary single-cell paper of the field, open full text, data in the catalogue)
| paper | species | own data in project | notes |
|---|---|---|---|
| habermann2020 | human | via natri2024 (dependent: same cohort) | KRT5-/KRT17+ aberrant basaloid cells; PLIN2+ / HAS1-high fibroblasts |
| adams2020 | human | adams2020 | aberrant basaloid cells; VE-peribronchial endothelium; IPF vs COPD |
| reyfman2019 | human | reyfman2019 | profibrotic macrophages (SPP1, MERTK); AT2 changes |
| morse2019 | human | none (Pittsburgh, second wave) | SPP1-high macrophages; cross-tested only |
| natri2024 | human | natri2024 | cell-type-specific DE across ILD subtypes (eQTL claims not testable) |
| tsukui2020 | human + mouse | none (sorted mesenchyme) | CTHRC1+ fibroblasts; cross-tested on composition and genes |
| mayr2021 | human + mouse | partly (strunz2020) | proteomics claims not testable; sc claims cross-tested |
| strunz2020 | mouse | strunz2020 | Krt8+ alveolar differentiation intermediate (ADI) |
| aran2019 | mouse | aran2019 | monocyte-derived macrophages drive fibrosis (gene and composition parts) |
| kobayashi2020 / choi2020 | mouse | none (in-vivo data not public / pooled animals) | PATS / DATP transitional states; cross-tested in the mouse datasets |
| vannan2025 | human | second wave (Xenium) | spatial claims Untested until the spatial template exists |

Expected: about 11 papers and 150-250 claims.

## Decisions for you
1. Approve the dataset list and the downloads, about 9 GB to `raw/` on Lustre.
2. Approve the paper list, or add or remove papers.
3. **Case / control:**
   - Human: case = IPF (main contrast); a second contrast "any fibrotic ILD vs control"; COPD and other ILDs as extra groups.
   - Mouse: bleomycin vs vehicle at the fibrotic peak (d14-d21) as the main contrast, with time as the stage.
4. **Species:** for now, mouse claims are tested in mouse data and human claims in human data. Cross-species tests through orthologs would be an indirect, lower-certainty layer, done later; this may need an engine option.
5. **Public release:** none yet. The repository name, licence and Zenodo record are decided later; the proposal is a new public repository like pd-sc-claims / ad-sc-claims.

---

# Expansion proposal (2026-12-03, waiting for approval; nothing below is downloaded)

## Gap search
Sources: Zenodo, CNCB GSA / GSA-Human, EGA, Synapse, HCA portal, Broad SCP, Figshare, Mendeley, LungMAP.
Results are in `inventory/survey/gaps.tsv` and `gaps_notes.md`. The search found 17 new verified entries, 6 that
probably reuse catalogued data, and 9 unverified CNCB mouse leads.
- No new dataset has both open counts and at least 5 donors or animals per group.
- The new human sets are controlled access: GSA-Human HRA studies, and EGA EGAD00001011334 (CTD-ILD BAL and blood,
  no controls).
- Sharma 2023 GeoMx deposited normalised ROI tables only, and has 3 controls.
- CNCB project pages ask for a browser check. The search stopped there, without trying to get around it.

## Human lung tissue: candidates to add (exact files listed; sizes from the GEO listings)
| id | study | donors (case / ctrl) | files to download | size | caveat |
|---|---|---|---|---|---|
| valenzi2023 | Valenzi 2023, GSE214085 | 10 IPF / 8 | RAW.tar, RNA samples only | <= 16 GB (tar also holds ATAC) | Pittsburgh cohort: dedupe donors vs Morse and the SSc series |
| zhou2024 | Zhou 2024, GSE244781 (SSc compendium) | ~16 SSc / ~15 | RAW.tar | 1.0 GB | same Pittsburgh donor codes; SSc-ILD -> ILD_other |
| jaeger2022 | Jaeger 2022, GSE141939 | 9 UIP / 6 non-UIP | processed mtx | 0.2 GB | patients vs patients (no healthy controls): an IPF_vs_ILDother contrast only |
| derooij2023 | de Rooij 2023, GSE159585 | 6 IPF / 12 | snRNA raw counts csv + metadata | 0.5 GB | autopsy controls; COVID arms left out |
| angeleslopez2025 | Angeles-Lopez 2025, GSE283885 | 6 / 9 | RAW.tar | 0.2 GB | FFPE fixed-RNA profiling |
| serezani2026 | Serezani 2026, GSE326573 | 7 IPF + 5 other ILD / 8 | RAW.tar | 0.3 GB | CITE-seq RNA part |
| adams2025 | Adams 2025, GSE286182 | 9 IPF / 10 | SeuratObject.AllNucleiInVivo.rds.gz | 16 GB | Seurat only; donors may overlap Adams 2020 |
| habermann2020 | Habermann 2020, GSE135893 | 20 PF / 10 | matrix.mtx.gz + barcodes, genes, metadata | 1.0 GB | inside Natri already: only for checking the authors' own labels |

## Blood and lavage (claims about these tissues only)
| id | study | n | files | size |
|---|---|---|---|---|
| unterman2024 | Unterman 2024 PBMC, GSE233844 | 25 IPF / 13 | RAW.tar | 1.0 GB |
| zhao2024 | Zhao 2024 fHP BAL + PBMC, GSE271789 | ~43 fHP, ~33 IPF / 15 (pools) | RAW.tar + demuxlet outputs | 3.4 GB |
| moore2026 | Moore 2026 sarcoid BAL, GSE288459 | 12 / 4 | RAW.tar | 0.8 GB |
| markov2025 | Markov 2025 SSc-ILD BAL, GSE303859 | 10 / 13 | RAW.tar | 1.7 GB |

## Mouse: candidates to add (tier A: one sample per animal, >= 3 per group, controls)
| id | study | design | files | size |
|---|---|---|---|---|
| enomoto2024 | Enomoto 2024, GSE264278 | bleomycin d3-d63, 5 mice per point (sample tags to demultiplex) | RAW.tar | 1.1 GB |
| hasegawa2024 | Hasegawa 2024, GSE274372 | silica d0/7/28/56, 3 per point (sci-RNA-seq) | RAW.tar + cds rds | 0.2 GB |
| zhang2026 | Zhang 2026, GSE314943 | saline / bleomycin / silica, 3 each (RNA part) | RAW.tar | 10 GB (includes ATAC) |
| moos2024 | Moos 2024, GSE247520 | Sftpc I73T: oil 3, d14 3, d42 2 | processed.tar.gz | 1.1 GB |
| wu2025 | Wu 2025, GSE273467 | snRNA, 3 per group x 4 | RAW.tar | 0.3 GB |
| mayr2024 | Mayr 2024, GSE207687 | Tcf21 lineage, PBS 4 / bleomycin 3 (sorted mesenchyme) | Tcf21Labeled mtx + metadata | 0.3 GB |
| tsukui2024 | Tsukui 2024, GSE210341 | sorted mesenchyme d0/7/14/21, 3 each (CellPlex) | RAW.tar | 2.0 GB |
| liang2022 | Liang 2022, GSE157995 | epithelium, young / old x d0/4/14, 3 each | RAW.tar | 0.3 GB |

The sorted sets (mayr2024, tsukui2024, liang2022) test gene claims only, not composition claims.
New contrasts these need: silica_vs_control, Sftpc-I73T vs oil, and blood/BAL regions.

## Spatial (needs a new test template in oktopy for neighbourhood claims; composition and DE work as pseudobulk)
| id | study | n | files | size |
|---|---|---|---|---|
| kurche2024 | Kurche 2024 GeoMx, GSE267521 | 75 donors, 310 ROIs in 5 morphology classes | Matrix.txt.gz | 25 MB |
| vannan2025 | Vannan 2025 Xenium, GSE250346 | 35 lungs, 45 cores | Seurat rds | 1.0 GB (not the 164 GB raw) |
| blumhagen2026 | Blumhagen 2026 CosMx, GSE282639 | 15 IPF / 10-13 | RAW.tar | 0.4 GB |
| franzen2024 | Franzen 2024 Visium (human S-BSST1410; mouse GSE267904) | 4 / 4 human; 6 bleo / 3 vehicle mice x 2 days | processed (BioStudies), RAW.tar 1.4 GB | ~3 GB |

Full expansion: about 50 GB. Without Adams 2025 and Zhang 2026, about 25 GB.
