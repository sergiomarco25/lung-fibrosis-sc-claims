# Mouse and rat lung fibrosis single-cell datasets: survey notes (2026-12-03)

Table: `mouse_sc.tsv` (99 records; 2 rat). Metadata only; no count matrices downloaded.
Raw GEO sample sheets used for every row: `geo/gsm/<GSE>.txt` (GSM brief SOFT) and `geo/gsm/<GSE>.self.txt` (series).

## How the list was built
- GEO eutils `esearch db=gds` with about 40 queries: bleomycin / pulmonary or lung fibrosis x single-cell / scRNA / snRNA, silica / silicosis / asbestos,
  radiation, Sftpc I73T/L188Q, TGF-beta, FITC, Tsc2, Nkx2-1, Cdc42, TRF1/telomere, Hermansky-Pudlak, repetitive bleomycin, aged mice,
  transitional/Krt8, lineage tracing, rat. About 900 GSE summaries were filtered by keyword (fibrosis model + single-cell + lung) and then read by hand.
- PubMed esearch, then elink pubmed->gds, for the named papers (Kobayashi, Mayr, Misharin, Habiel, Konkimalla, Tsukui, Hurskainen, Liang, Buechler, ...)
  and for silica, asbestos, radiation and aging queries.
- CELLxGENE curation API: 410 collections. The only mouse lung collections are normal or development or flu (LungMAP, Tabula Muris Senis, post-flu time series). **There is no mouse fibrosis collection.**
- Zenodo search: no primary mouse fibrosis sc deposits, apart from processed objects for HPS (12806420, the same data as GSE272904), "ageing bone marrow / Treg lung fibrosis" (14532104, not checked) and "mesothelial differentiation gateway drives fibrosis" (17013540, not checked).
- BioStudies/ArrayExpress search found nothing relevant.
- Tier column: **A** = one sample (or one hashtag/CMO/sample tag) per animal, at least 3 animals per group, with a control or baseline group.
  **B** = per-animal but n=2, or no uninjured control, or n unclear because of hashing. **C** = pooled animals, n=1 per group, sorted-only singletons, or not a fibrosis model.
  Counts: A 17, B 21 (3 marked B?), C 61.

## Top candidates for animal-level (pseudobulk per animal) re-tests
1. **GSE141259** Strunz 2020: whole-lung Drop-seq bleomycin time course. PBS 7, d3 3, d7 5, d10 3, d14 4, d21 4, d28 2. There is also a separate epithelial HiRes set with 1-2 per day. Raw counts and cellinfo labels are on GEO. This is the reference dataset.
2. **GSE264278** Enomoto 2024: TAS-Seq/BD Rhapsody with 5 mice per time point via sample tags. BLM 1.25 mg/kg d3-d63, BLM 3 mg/kg, LPS, untreated. Sample tags must be demultiplexed ourselves.
3. **GSE234197** Truchi 2025: young vs 18-month mice, bleomycin vs PBS, d14/d28/d60, 3 vs 3 per cell, HTO-hashed. Includes HTO assignment and an author Seurat object.
4. **GSE210341** Tsukui 2024: mesenchyme, d0/7/14/21, 3 mice per time point by CellPlex (tags 301-312). Lineage-traced alveolar fibroblasts.
5. **GSE274372** Hasegawa 2024: silica sci-RNA-seq, d0/7/28/56, 3 per time point. This is the best silica time course.
6. **GSE314943** Zhang L 2026: saline vs bleomycin vs silica, 3 per group, scRNA plus scATAC. This is the only per-animal dataset with two agents side by side.
7. **GSE129605** Peyser 2019 (saline 4, bleo 4, bleo+nintedanib 3) and **GSE111664** Aran 2019 (water 6, bleo 3, 129S1): small, clean d14-d21 contrasts.
8. **GSE247520** Moos 2024 (SP-C I73T: oil 3, d14 3, d42 2, plus ApoE arms). This is the genetic AT2-driven model. Also **GSE273467** Wu 2025 (snRNA, 3 per group x 4).

Other per-animal datasets worth noting:
- GSE280003 (King 2024): myeloid sorts, 3 per group, LPS vs bleo.
- GSE157995 (Liang 2022): Lin-EpCAM+ only, young/old x d0/d4/d14, 3 each.
- GSE207687 (Mayr 2024): Tcf21 lineage, PBS 4 vs bleo 3.
- GSE298566 (FLASH radiation, acute only): 3 per group.
- GSE270870 (MAIT): hashed, 3 per group, d0-d7 only.
- GSE346604: snMultiome, 4 bleo vs 4 saline plus aged. No paper yet; check that a "replicate" is one animal.
- GSE229561 (rat): 3 saline vs 3 BLM, processed matrix only.

## Caveats
- **Pooled animals (not animal-level units):** GSE151374 (Watson 2023; every replicate = 3 pooled mice), GSE131800 (Parimon; 3 pooled), GSE145031 (Choi DATP; 2 pooled),
  GSE132910 (Yao; 4 pooled), GSE186246, GSE240134, GSE267863, GSE259367, GSE243124 (2-3 pooled), GSE344929 (>=3 pooled), GSE355738, GSE304988, GSE279528 (BAL pooled).
  GSE290920 and GSE295463 (rat, 4 agents) are probably pooled (?).
- **Hashing or sample tags:** the per-animal design exists only after demultiplexing. This applies to GSE264278, GSE234197, GSE210341, GSE270870, GSE263041/2, GSE296916-20,
  GSE282025, GSE347919/GSE349289 (OCM) and GSE184854/GSE201698 (BD sample tags; n per time point unknown).
- **Sorted compartments only:** Xie 2018 (SMA/Tm sorts, n=1), Tsukui 2020 (Col1a1-GFP+/-, 2 vs 2), Tsukui 2024 (mesenchyme), Liang 2022 (epithelium), King 2024 (myeloid),
  and the lineage-traced fibroblast series (Acta2, Fgf10, Lepr, Gli1, Tcf21, Scube2). These datasets cannot test whole-lung composition claims.
- **Single replicate per time point:** Mayr 2024 daily course (2 per day, 1 PBS), Curras-Alonso radiation atlas (17 Gy: 2 per month, 10 Gy: 1), GSE201698, GSE250396 (Guo 2025), GSE279529, GSE221402/GSE253453/GSE295566.
- Strunz HiRes and Mayr 2024 come from the same lab and are partly the same design. Mayr 2021 (EMBO Mol Med) reuses Strunz mouse data (?). No independent mouse GEO record was found for it.
- Strain and route vary: 129S1 (Aran) vs C57BL/6, i.t. vs o.p. vs i.n., and doses from 0.75 to 3 U or mg/kg. Sex is often missing from GEO.

## Gaps / not found (marked "?" where relevant)
- Kobayashi 2020 PATS: only the organoid scRNA (GSE141634) and ChIP-seq (GSE141635) are on GEO. The in-vivo sc data were not found (?).
- No mouse sc datasets were found for: Sftpc L188Q, Nkx2-1 or Tsc AT2 loss (Tsc2 datasets are vascular/mesenchymal: GSE242065, GSE249634, not fibrosis),
  Trf1/telomerase AT2 deletion (Naikawadi 2026 AJRCCM has no GEO link (?)), FITC, osmotic-pump systemic bleomycin, Habiel 2021, or a distinct "Liu 2023 aged mice" study
  (closest are Liang 2023 eLife (no accession found), Raslan 2024 and Truchi 2025).
- Silica: most 2024-2026 silica sc papers (Sun, Hu, Yin, Begka 2026 Mucosal Immunol, Mu 2026) have no GEO link. They are probably in CNCB GSA (not searched).
- Asbestos: only Joshi 2020 (GSE127803, 1 vs 1).
- Buechler 2021 (Nature) reanalysed public perturbation data and generated no new lung fibrosis mouse data (?).
- Misharin 2017 (GSE82158) and Watanabe 2021 ISRIB (GSE145590, 39 sorted samples) are bulk RNA-seq of sorted macrophages, not single-cell.
  GSE301216 (single vs repetitive bleo, 53 animals) is bulk. These are useful for bulk cross-checks only.
- Spatial datasets found in passing (excluded): GSE250395 (Guo 2025, Visium), GSE347790 (MafB, Xenium), Zenodo 19244873 (Xenium, lactate transporter in lung fibrosis).

## Size
Most series are under 1 GB. The large ones are GSE346604 (74 GB, mostly ATAC fragments), GSE295566 (12.5 GB h5ad), GSE309471 (11 GB RDS), GSE314943 (10 GB), GSE270870 (6.4 GB) and GSE272904 (4.6 GB).
