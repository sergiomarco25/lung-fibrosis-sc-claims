# Gap search: repositories outside GEO, CELLxGENE, PubMed and Europe PMC

Date: 2026-12-03. Metadata only; no count matrices were downloaded.
Output: `gaps.tsv` (37 rows). Each hit was checked by accession, DOI, PMID and title against `human_sc.tsv`, `mouse_sc.tsv` and `spatial.tsv`.

## Summary

| Category | Rows |
|---|---|
| New and verified (paper or repository record read) | 17 |
| Possibly new, but may re-use catalogued data (`duplicates_of` ends in "?") | 6 |
| Unverified GSA (CRA) leads, mouse | 9 |
| Mirrors of catalogued datasets (`duplicates_of` filled) | 5 |

**No new dataset has at least 5 donors or animals per group and open, downloadable counts.** The closest are:
- **Hewitt 2026** (ERJ Open Res): airway brushings, 9 IPF vs 7 healthy. The data location is unknown, because the PMC full text has no accession.
- **Sharma/Margaroli 2023** (JCI): GeoMx, 5 stable + 4 rapid + 3 transplant-stage IPF vs 3 controls. Only Q3-normalised ROI tables are on Mendeley, and there are only 3 controls.
- **EGA EGAD00001011334**: BALF + blood scRNA, 30 CTD-ILD + 12 IIP. Access is controlled and there are no healthy controls. It may be the missing accession for Sakashita 2025.
- **GSA-Human HRA021234**: lung scRNA, 5 IPF + 3 CTD-ILD vs 4 controls. Access is controlled. It is probably the scRNA companion of Song 2026 (HRA011271).

## Sources

### 1. Zenodo (REST API): searched
- The earlier "malformed response" was a 400 error. Anonymous requests are capped at `size=25`, so `size=50` fails. Queries were re-run with `size=25` and 2 pages each.
- 20 free-text queries (all those suggested plus Visium, Xenium, CosMx, h5ad, rds and SSc variants). There were also 7 queries restricted to `type=dataset`, with 4 pages each.
- Some calls hit HTTP 429 rate limits; these were retried at a slower pace and all eventually succeeded.
- About 500 unique records were triaged by title. About 25 were opened.
- **New:** Farhat 2025 (14532104), Warren 2023 Hippo (7963610; also Dryad), Justet 2025 ex vivo (14229566), Kadri 2025 mesothelial atlas (17013540), Hennion 2025 explant (13285841), ISG+ neutrophil objects (18044743).
- **Mirrors:** 18626573 (= GSE296682), 14597745 (= SCP2879, restricted), 24451144 (= S-BSST1410), 24533135 (reprocessed GSE128033/GSE122960/E-MTAB-14121) and 6878945 (= GSE136831).
- **Already in the catalogue or excluded:** 19244873 and 19256433 (Ziehr, = GSE325253); 10782711 (Mayr); 15220246 (Nathwani); 21682476 (restricted fILD Visium); 24368744 (saezlab cross-organ, processed public data); 10692129 and 23500037 (bulk compendia); 23676680 (Hewitt airway macrophages, bulk and FCS); 14577696 (SSc skin); 14041419 (TIGIT, LCMV, not fibrosis).

### 2. CNCB GSA and GSA-Human: partially searched; GSA project pages refused
- **GSA-Human:** the JSON API behind the advanced-search page worked (`/gsa-human/advanced-search/api/search/advanced`).
  - 14 keyword queries were run: pulmonary fibrosis, IPF, ILD, silicosis, pneumoconiosis, SSc, HP, fibrotic, UIP, CTD and others.
  - Studies were aggregated by HRA accession and filtered to lung single-cell or spatial data.
  - **New, all controlled access:** HRA021234, HRA012781, HRA016663, HRA020158, HRA004595 and HRA014746.
  - **Out of scope** (pneumonitis): HRA002094 and HRA005888.
  - **Silicosis:** the only hit was bulk RNA-seq (HRA000560).
  - Note: GSA-Human often labels scRNA studies as "bulkRNA-Seq", so the strategy field is unreliable.
- **GSA (CRA):**
  - The search page served results. POST requests were filtered to source = TRANSCRIPTOMIC SINGLE CELL and centre = NGDC, which gave 139 CRA projects.
  - **Every `/gsa/browse/CRAxxxxxx` project page returned a "Verifying your browser" bot check.** Following instructions, scraping of the site stopped there and the check was not worked around.
  - CRA accessions were then resolved through Europe PMC full-text search:
    - CRA011039 = Front Immunol 2023 bleomycin atlas (3 mice pooled per time point).
    - CRA014318 = Epigenetics Chromatin 2025 (bleomycin, n=1 per arm).
    - CRA016051 = rat herbal treatment, not fibrosis. Excluded.
  - Many other hits were liver, kidney, intestine or pulmonary-hypertension studies. Excluded.
  - Nine plausible lung fibrosis or silica leads remain unverified (rows "GSA lead CRAxxxxxx"). Their access type and n need a manual browser visit.

### 3. EGA: searched
- `metadata.ega-archive.org/studies` and `/datasets` ignore the `search` parameter and return the full listing (10,895 studies, 22,018 datasets). These listings were filtered locally.
- **New:** EGAS00001007539 / EGAD00001011334 (CTD-ILD BALF + blood scRNA, controlled) and EGAS00001005794 (IPF airway ALI scRNA, unreleased).
- **Not single-cell:** EGAS00001004758 (IPF microCT-staged cores) and the IPF Core Biopsy Study (EGAD00001007566-8). Both are bulk RNA-seq and were not added.
- **Other:** EGAS50000001854 is IPAH spatial data, not fibrosis.

### 4. Synapse and HCA Data Portal: searched
- **Synapse:** the `repo/v1/search` API was queried with 5 terms.
  - The fibrosis hits are old GEO microarray mirrors.
  - syn29267010 (mouse lung, Control / Model / QFPDD) is a viral-pneumonia herbal-medicine study. Excluded.
  - Nothing new for fibrosis.
- **HCA Azul** (`service.azul.data.humancellatlas.org`, catalog dcp60, organ = lung, all pages): 17 projects carry fibrosis, ILD or pneumonia disease terms.
  - Every fibrosis project mirrors a catalogued GEO series: GSE227136, GSE132771, GSE129605, GSE128033, GSE157376, GSE121611/GSE122960, GSE135893, GSE136831 and GSE128169. Mayr 2021 is also already catalogued.
  - The COPD CD8 project (Villaseñor-Altamirano 2023) lists a few ILD donors but is a COPD study. Not added.

### 5. Broad Single Cell Portal: searched
- `api/v1/search?type=study` was queried with fibrosis, IPF, pulmonary fibrosis, lung, interstitial lung, bleomycin, silica and scleroderma, across all pages.
- **New or possibly new:** SCP2155 (Fabre 2023 human lung fibrosis atlas, 716k cells; source of the cells unverified) and SCP892 (Xavier fibrotic lung, unpublished subset).
- **Already catalogued:** SCP2879.
- **Mirrors:** SCP881, SCP886 and SCP897 (Reyfman, Morse, Habermann).
- **Empty placeholders** (0 cells, no files): SCP3594 ("IPF-MOUSE") and SCP3908 ("human lung IPF").
- **Not lung:** SCP2927 and SCP3384 (GLIS3 study, intestinal).
- No bleomycin or silica studies.

### 6. Figshare and Mendeley Data: searched
- **Figshare** (`api.figshare.com/v2/articles/search`): 8 queries returned 275 articles.
  - **New:** 32163330 (GZMK+ CD8 IPF Seurat object) and 33964483 (Wendisch 2021 COVID postmortem lung).
  - Hewitt 2026 was found here as an article PDF.
  - Most other hits are Frontiers supplementary tables.
  - 31915812 is a heterotopic tracheal transplant model (bronchiolitis obliterans), not lung parenchyma. Excluded.
- **Mendeley Data** (`data.mendeley.com/api/research-data/search?query=`; the `search=` parameter is silently ignored): 6 queries, 3 pages each, 123 records.
  - **New:** 9mckhpcdjw (Sharma/Margaroli 2023 GeoMx) and xjnwzf59zv (lung cancer with ILD; content not inspected).
  - **Also hit:** hf233jr6tr (Wendisch 2021).

### 7. LungMAP: not machine-searchable (not a refusal)
- The homepage returns 200.
- The data-search URLs linked from it (`/research/data-search/`, `/dataset-finder/`) return 404. The data browser is a JavaScript app, so there is no simple API to query.
- Nothing new was found. This is consistent with the existing note in `human_sc.tsv`: LungMAP/HTC has no fibrotic-disease donors, and its spatial data are developmental or healthy.

## Refused or limited
- **CNCB GSA project pages** (`ngdc.cncb.ac.cn/gsa/browse/CRA*`): bot check ("Verifying your browser"). Scraping stopped here. Nine CRA leads are left unverified.
- **Zenodo:** HTTP 429 rate limits (handled by slowing down) and `size` capped at 25. These are not refusals.
- **LungMAP:** no scriptable search endpoint.

## Follow-ups worth doing by hand
1. Find the data location in the Hewitt 2026 paper (9 vs 7, airway brushings).
2. Confirm whether EGAD00001011334 is Sakashita 2025.
3. Check whether HRA021234 belongs to Song 2026. If so, add it to the Song row as the scRNA companion.
4. Open the SCP2155 metadata to see whether the Fabre atlas contains donors not already catalogued.
5. Visit the 9 CRA leads in a browser, most promisingly CRA035069 (fibrosis + resolution with Stereo-seq), CRA009260 and CRA051853 (silica).
