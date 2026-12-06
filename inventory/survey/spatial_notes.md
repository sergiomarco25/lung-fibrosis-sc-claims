# Lung fibrosis spatial transcriptomics: survey notes (2026-12-03)

The companion table is `spatial.tsv` in this directory. It has 46 rows: 32 human (H01-H32) and 14 mouse or rat (M01-M14). The `scope` column separates core fibrotic ILD and fibrosis-model datasets from adjacent ones (post-viral fibrosis, CLAD/BOS, sarcoidosis, cancer-in-IPF, paediatric ILD, LCM-seq). The `donor_level_tier` column grades each dataset for donor-level claim testing:
- **A:** at least about 10 donors per group, sections or ROIs mapped to donors, and counts downloadable.
- **B:** usable but small, or controlled access.
- **C:** n of 1-3 per group, or no control group.
- **watch:** data not yet released or not located.

A "?" in the table means the value was not verified. Only metadata was read; no data files were downloaded.

## Sources searched
- GEO E-utilities, db=gds, restricted to GSE. About 30 queries combined fibrosis, IPF, ILD, bleomycin, silica, SSc or HP with Visium, Xenium, CosMx, GeoMx, MERFISH, Stereo-seq, Slide-seq or "spatial". That gave 165 candidate series, triaged by title. Full SOFT metadata was then read for about 50 series.
- PubMed. The main query (spatial-platform terms AND fibrosis terms in title/abstract) returned 133 records, plus 5 targeted follow-up queries. Data-availability sections were read from PMC full text for 48 papers.
- CELLxGENE Census curation API: all 2,302 datasets were checked. **No fibrotic-lung spatial dataset exists there.** The only spatial lung entries are healthy fetal or adult Visium sets and RCC lung-metastasis Slide-seq.
- Zenodo API: 8 queries. Three records were relevant: Mayr 10782711, Nathwani 15220246 and Ziehr 19244873. One restricted anonymous Visium fILD record (21682476) was also found.
- BioStudies: S-BSST1410 and S-BSST1409 (Franzén). Downloading the metadata TSV from the EBI FTP failed from this node, so the per-section donor map there is unverified.
- 10x Genomics public datasets: the only Xenium human lung preview is healthy plus cancer (2 donors). There is no fibrosis set.
- NanoString/Bruker CosMx public datasets: lung sets are NSCLC only. There is no fibrosis set.
- CNGB STOmics: Vannan is mirrored as STDS0000331, and Li 2023 Stereo-seq bleomycin is STT0000032.

## Leads the request mentioned
| Lead | Outcome |
|---|---|
| Vannan 2025 Nat Genet, Xenium | Confirmed as GSE250346, in SuperSeries GSE276945 together with a Visium HD subseries (GSE276934). It covers 35 lungs and 45 cores with a 343-gene panel, and ships a Seurat RDS with cell types. |
| "Eyres / Franzén 2024" | These are two different papers. **Franzén 2024 Nat Genet** is Visium on 4 IPF + 4 HC humans (S-BSST1410 / E-MTAB-14121) plus bleomycin mice (GSE267904). **Eyres 2022 Cell Rep** is GeoMx on 3 IPF + 3 controls, with no repository deposit. |
| Blumhagen | **2023 Respir Res** is GeoMx on 32 IPF + 12 controls, available on request only. **2026 AJRCMB** is CosMx, GSE282639. The same Colorado group deposited the large GeoMx MUC5B set GSE267521 (Kurche 2024 AJRCCM letter). |
| Mayr 2024 | Sci Adv, Visium FFPE on 3 IPF + 4 controls plus Xenium. Data is on Zenodo as an h5ad. (Mayr 2024 ERJ, the Sfrp1 paper, is scRNA only.) |
| Zhou / Liu IPF Visium | No primary dataset found. Zhou 2025 (Front Immunol, SCPEP1) reuses S-BSST1410. Liu Y 2026 (ACKR1) has no deposit located. |
| GeoMx on fibroblastic foci | Eyres 2022 (no deposit); Brereton 2022 eLife (LCM-seq, GSE169500); Kim 2024 (GSE255174); Kurche 2024 (GSE267521). No "Ptasinski 2023" spatial dataset was found. |
| CosMx IPF | GSE282639 (Blumhagen 2026) and Justet 2026 (2 + 2, accession not found). NanoString's public CosMx sets contain no IPF. |
| "Wang 2024 Xenium" | Not identified. The closest matches are Vannan (Xenium) and Wang T 2025 (silica, Visium reuse). |
| HCA / LungMAP spatial | No fibrosis spatial atlas in CELLxGENE or HCA. LungMAP spatial data is developmental or healthy. |
| Lafyatis SSc-ILD spatial | Not found as public data. The SSc-ILD spatial sets are Markov 2025 Xenium (GSE303048: 4 SSc + 3 donors) and Yang MM 2026 Xenium (17 individuals, not yet released). |
| Mouse bleomycin Visium (Strunz/Lehmann, Konkimalla) | No Strunz-lab or Konkimalla spatial deposit found. Bleomycin Visium sets are Franzén GSE267904 (best), Truchi GSE234198, Guo GSE250395, Nabhan GSE307128 (Visium HD) and GSE253378. Xenium sets are GSE325253 (5K panel) and GSE347790. |
| MERFISH mouse lung injury | **None found** for fibrosis. Slide-seq and Curio: none found for lung fibrosis. |
| Stereo-seq silicosis | **None found.** The only Stereo-seq lung fibrosis set is Li 2023 Heliyon (bleomycin, CNGB STT0000032). Public silicosis spatial counts exist only as GSE183683 (Visium, n=1 per group). |
| Imaging mass cytometry paired with RNA | None found. Weeratunga 2025 Nat Commun is IMC protein only (Zenodo 10930946), so it is excluded. |

## Best datasets for donor-level re-testing
1. **GSE267521** (Kurche 2024, GeoMx WTA). 75 donors (54 IPF, 21 controls), 310 ROIs in 5 morphology classes, with donor ID on every ROI. Metadata: age, sex, race, smoking, MUC5B genotype. The count matrix is public (about 25 MB). It is the only human spatial set with more than 20 donors per group. It is region-level, not cell-level.
2. **GSE250346** (Vannan 2025, Xenium 343-plex). 35 lungs (about 9 controls, 26 PF; about 12 IPF). Cores map to donors, with paired more- and less-affected cores per donor. A Seurat object with cell types and pathology annotations is included. It is the best cell-resolved dataset. Limits: the gene panel, mixed ILD diagnoses, and 164 GB of raw data.
3. **GSE282639** (Blumhagen 2026, CosMx 1,024-plex). 15 IPF and 10-13 controls, 43 FOVs mapped to subjects, MUC5B genotype. Limit: FOVs were deliberately placed on bronchioles and respiratory bronchioles, so composition is region-biased.
4. **SCP2879** (Jaiswal 2026, Visium). 13 ILD blocks plus 3 controls, with matched scRNA from the same cohort. Processed data is public on the Single Cell Portal; raw data is on dbGaP (phs004408).
5. **GSE255174** (Kim 2024, GeoMx WTA, n=3 per group) or **S-BSST1410** (Franzén, Visium, 4 + 4 with severity grades). Both are small but clean, and both map to donors.
- Mouse: **GSE267904** (Franzén; bleomycin 6 vs vehicle 3 at each of d7 and d21, 24 Visium sections mapped to mice). This is the only adequately replicated mouse set. Next best are GSE347790 (Xenium, 2-5 per arm) and GSE325253 (Xenium 5K, 2 per arm).
- Larger, potentially useful sets with restricted access: Song 2026 Visium HD (5/5/6/5 donors, GSA-Human HRA011271, controlled), Blumhagen 2023 (on request), and Zenodo 21682476 (restricted, 28 samples).

## Caveats
- **Overlap or reuse:** Blumhagen 2023, Kurche 2024 (GSE267521) and Blumhagen 2026 (GSE282639) all come from Colorado/LTRC tissue, so donor overlap is likely (unverified). Do not treat them as independent replication without checking IDs. Franzén S-BSST1410 has been reanalysed by at least three later papers. GSE183683 (silica) is reused by three papers. These count as one dataset each.
- **Heterogeneous "disease":** Vannan, Jaiswal and Kim mix IPF, cHP, NSIP, CTD-ILD and others. IPF-only subsets are small: about 12 in Vannan, 6 in Jaiswal (scRNA), 3 in Kim.
- **Controls differ:** postmortem (Franzén), tumour-adjacent (Eyres, GSE349189, Yamamoto), donor lungs (Vannan, Markov), and LTRC unaffected tissue (Kurche). This affects RNA quality and baseline.
- **Sampling is region-selected.** GeoMx ROIs and CosMx FOVs are chosen by pathologists, so cell-composition claims cannot be tested as whole-tissue proportions. Compare within ROI class at donor level.
- **Panel limits:** Xenium sets carry 343-480 genes, except the Xenium 5K mouse set. A claim's genes must be checked against each panel before testing.
- **Metadata gaps:** GEO characteristics for Watanabe, Yang Z, Chandran, Niitsu, GSE292956 and most mouse sets carry no age or sex. Truchi GSE234198 does not say which samples are PBS and which bleomycin.
- **Platform confound:** Yang Z GSE248082 mixes fresh-frozen Visium and CytAssist FFPE across samples. In Markov GSE303048, run 1 had an instrument fault and run 2 is a re-run of the same sections, so use run 2 only.
- **Preprints:** about 8 human entries are bioRxiv-only (Justet, Yang MM, Vanegas, Garakani, Waich, Kontodimas, Chandran, Markov). Their data locations and n are mostly "?".
- **Excluded after checking:** Ferrini 2025 GSE288947 (bulk RNA-seq of whole FFPE slides, not spatially resolved); Redente 2026 GSE307983 (bulk RNA-seq of sorted fibroblasts; its spatial part reuses GSE282639); GSE286182 (snRNA, despite the spatial paper); GSE292589 (BAL scRNA; its Xenium is on Zenodo); GSE295566 (scRNA); GSE255705 (in vitro fibroblasts); GSE331432 (precision-cut lung slices, scRNA); Weeratunga 2025 (IMC protein only); Mu 2026 silicosis (industry-confidential); Han 2026 MWCNT (no data deposited); COVID autopsy spatial sets (GSE271370, GSE186213, GSE162911), which are acute and not fibrosis-focused.
- Rat: the only rat lung spatial set is a single-animal drug-injury Visium section (GSE312168). There is no rat fibrosis-model spatial dataset.
