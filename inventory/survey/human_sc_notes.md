# Human single-cell lung fibrosis datasets: notes

Catalogue: `human_sc.tsv` (61 rows). About 45 rows hold new human single-cell data. The rest are atlases, re-analyses or papers whose data are not available, kept so they can be excluded deliberately.
The survey collected metadata only. No count matrices were downloaded. Donor counts come from the GEO sample characteristics (SOFT, parsed per sample) or from paper text. Values marked "?" were not verified.

## Sources searched
- GEO eutils (gds): two queries, ILD terms × single-cell/nucleus terms, human. About 260 series were screened by title and about 75 parsed per sample.
- CELLxGENE curation API: two collections have fibrotic ILD: Natri 2024 (07e12576…, 119 donors, 472k cells) and the HLCA (6f6d381a…, full: 484 donors, 2.28M cells).
- Europe PMC full text for data-availability statements: Mayr, Joshi, Eyres, McKenna/Rosas, a 2025 J Cell Mol Med paper.
- PubMed sweep, 2021–2026 (297 hits screened by title).
- ArrayExpress/BioStudies: no human ILD scRNA was found there. The Zenodo API query failed (malformed response), so Zenodo is not covered.

## Overlapping donors and reused data (do not count these as independent)
1. **Vanderbilt/Banovich cohort.** Habermann 2020 (GSE135893, 20 PF / 10 ctrl) is part of Natri 2024 (GSE227136, 116 donors: 67 PF / 49 ctrl). GEO says 60 of these individuals are new. The VUILD/VUHD/TILD/THD donor IDs recur. Use Natri only, or keep Habermann's donor IDs out of the Natri set.
2. **Pittsburgh/Lafyatis series.** The same "SCxx" or core-code donors recur across GSE128033 (Morse), GSE128169 (Valenzi 2019, whose controls are explicitly the GSE128033 samples), GSE156310 (Valenzi 2021), GSE214085 (Valenzi 2023), GSE212109 (Papazoglou), and GSE244781 (Zhou 2024; contains SC14…SC156 plus 2019-0xx cores). Treat these as one cohort and deduplicate by SC number or core code. GSE244781 is the largest superset (about 33 samples).
3. **Yale/Kaminski cohort.** GSE147066 is a mesenchyme re-cut of the Adams 2020 donors in GSE136831. Tsukui 2020 re-analyses it. Adams 2025 (GSE286182) and McKenna/Rosas 2025 come from the same group and the same tissue sources, so donor overlap with Adams 2020 is possible but not verified.
4. **Cedars-Sinai series.** GSE146981, GSE143706, GSE132914 and GSE293234 share sample codes (dd09, ipf01, cc04…).
5. **Re-analyses with no new human data.** Joshi 2020 (uses Reyfman GSE122960), Eyres 2022 (spatial; sc reference is Habermann), Mayr 2021 multi-cohort (Reyfman + Habermann + 14 Munich donors), Nathwani 2026 atlas (Morse, Adams, Reyfman, Habermann), Huang 2026 SSc-ILD (17 v 17 integrated from public sets).
6. **HLCA full** pools Adams, Habermann, Reyfman, Lafyatis, Mayr/Schiller, Sheppard/Tsukui, Melms, Bharat and others. It is useful for harmonised labels and metadata, never as an extra cohort. Confirm the exact list of source studies from the HLCA `study` field.
7. **IPF Cell Atlas portal** is a viewer over Adams, Habermann, Reyfman and Morse. It is not a separate dataset.

## Best datasets for donor-level (pseudobulk) re-tests
| rank | dataset | donors (case/ctrl) | why |
|---|---|---|---|
| 1 | Natri 2024, GSE227136 / CELLxGENE | 67 PF / 49 | raw counts, author labels, age/sex/smoking/ethnicity, MF vs LF region; several ILD subtypes |
| 2 | Adams 2020, GSE136831 | 32 IPF / 28 ctrl / 18 COPD | raw sparse counts, per-cell type labels, age/sex; independent of Natri; adds COPD v IPF |
| 3 | Pittsburgh compendium, GSE244781 (+ GSE214085, GSE212109, GSE128169) | ~16 SSc / ~15 ctrl; IPF ~10 / ~8 | the only sizeable SSc-ILD source; mixed chemistries; must deduplicate |
| 4 | Ediga 2025, GSE279404 (snRNA) | 16 IPF / 10 | labelled RDS + metadata; nuclei, independent cohort |
| 5 | Adams 2025, GSE286182 (snRNA + multiome) | 9 IPF / 10 | microCT-staged cores, several per donor; Seurat object only |
| 6 | Reyfman 2019, GSE122960 | 9 PF / 8 | mixed ILD subtypes, a separate centre (Chicago) |
| 7 | Zhao 2024, GSE271789 (BAL + PBMC) | about 43 FHP, about 33 IPF, 15 ctrl (sample-level) | the only large HP dataset; mostly blood; pools need demuxlet |
| 8 | Gao/DePianto (Genentech), GSE159354 | 4 IPF / 3 SSc / 3 ctrl | sorted fractions, so recombine per donor |
| also | de Rooij GSE159585 (6 IPF snRNA, autopsy controls); Moore 2026 GSE288459 (sarcoid BAL 12/4); Unterman GSE233844 (PBMC 25/13) | | |

The strongest pair of independent replication cohorts is **Natri (Vanderbilt) and Adams 2020 (Yale)**, with the Pittsburgh series as a third, smaller cohort. Anything sorted is unsuitable for composition claims: Tsukui Lin-neg, Cedars epithelial sorts, Liu mesenchymal, Liang Lin-EpCAM+, Bharat, Genentech fractions, Serezani CD3+, RA-ILD sorts.

## Restricted, refused or missing downloads
- Raw FASTQs are controlled-access for Natri (dbGaP phs003521), Reyfman (dbGaP phs001750) and Melms (DUOS). Raw reads were withheld for privacy for Adams (submitter note), Valenzi 2019, Heinzelmann, Liao 2021, Markov 2025 and GSE317902. Processed counts are public for all of these.
- **McKenna/Rosas 2025** (74 IPF, split by antifibrotic treatment, v 64 controls; the largest IPF cohort stated) released only DEG networks on NDEx. No counts.
- Mayr 2021 Munich counts are linked from github.com/theislab/2020_Mayr, outside GEO. The download was not tested.
- No public accession was found for Justet 2026 (early IPF snRNA), Sakashita 2025 (CTD-ILD BAL/PBMC, n=43), Jin 2024 or Wei 2024. A 2025 J Cell Mol Med IPF scRNA paper says its data are available on request only.
- Chinese GSA-Human (HRA) was not searched. Any China-based IPF cohorts there would be controlled access.

## Skipped (spatial: another agent covers these)
GSE303048 (Xenium SSc-ILD), GSE349189 (Xenium ELD), GSE285246 (Visium IPF), GSE276945/GSE276934 (Vannan, Xenium), GSE248082, GSE292956, GSE164013 (GeoMx COVID), Eyres 2022 (GeoMx), Weeratunga 2025 (IMC).
Also excluded: skin sarcoid/SSc (GSE192461, GSE226896), cultured cells and organoids, mouse-only series, and the bulk-only BAL macrophage series GSE353575.
