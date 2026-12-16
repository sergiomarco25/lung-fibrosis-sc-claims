"""Marker dot plot data and an account of the cell-class annotation, per harmonised dataset, for the atlas's dataset pages.

Usage: python scripts/celltype_summaries.py <dataset> [<dataset> ...]   (or "all": the cohorts of inventory/datasets.tsv)

For each dataset, read data/lung_fibrosis_claims/harmonised/<dataset>.h5ad (raw counts, obs `cell_class` and
`author_cell_type`; read as scripts/umap_embeddings.py does) and write data/lung_fibrosis_claims/results/celltypes/
<dataset>.json with
  classes     cell classes with >= 20 cells, in lineage order (epithelial, endothelial, stromal, immune; within a
              lineage the order of cell_classes in config/harmonise.toml). "Unknown" has no markers and is not shown.
  n_cells     cells per class (all cells, not the subsample)
  genes       1-3 canonical markers per class in class order (3 when the plot stays <= 45 genes, else 2), taken
              from the [markers] table of config/harmonise.toml (the lists the harmonise step scored classes with),
              most specific first (PREFER below), human symbols for human data, mouse symbols for mouse data, only
              genes in var_names
  gene_class  the class each gene marks
  mean, frac  classes x genes: mean log1p(counts per 10k, library size = all genes of the cell) and fraction of cells
              with count > 0, over at most 50,000 cells subsampled stratified by class (every class keeps
              min(n, 200) cells, the rest proportional; seed 0), for speed. Per-class statistics are not biased by the
              stratification; n_cells are counts of all cells.
  annotation  how the classes were made: the label column, the author label (or Leiden cluster) -> class table with
              cell counts, the harmonise step's marker agreement (oktopy.harmonise.label_check, recorded in
              harmonised/<dataset>_label_check.tsv; the cell-weighted value is the "label agreement (cell-weighted)"
              line harmonise prints), the method and loader-specific notes (from the docstrings of
              src/lfclaims/build/<dataset>.py).
A dot-plot sanity check is printed ("CHECK"): a class whose own markers are not highest in that class.
Datasets already done are skipped (delete the json to redo).
"""
import json
import os
import sys
import time
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
HARM = ROOT / "data" / "lung_fibrosis_claims" / "harmonised"
OUT = ROOT / "data" / "lung_fibrosis_claims" / "results" / "celltypes"
SPEC = tomllib.loads((ROOT / "config" / "harmonise.toml").read_text())
MARKERS = {k: list(v) for k, v in SPEC["markers"].items()}  # canonical markers: config/harmonise.toml [markers]
CELL_CLASSES = list(SPEC["cell_classes"])

CLASS_COL, LABEL_COL = "cell_class", "author_cell_type"
MIN_CELLS = 20
N_SUB, MIN_SUB = 50_000, 200
MAX_GENES = 45
MAX_MAP = 80
SEED = 0
LINEAGES = {
    "epithelial": ["AT1", "AT2", "Transitional epithelial", "Basal", "Secretory", "Ciliated", "Epithelial (other)"],
    "endothelial": ["Endothelial", "Lymphatic endothelial"],
    "stromal": ["Fibroblasts", "Myofibroblasts", "Smooth muscle", "Pericytes", "Mesothelial"],
    "immune": ["Macrophages", "Monocytes", "Dendritic cells", "Mast cells", "Neutrophils", "T cells", "NK cells",
               "B cells", "Plasma cells", "Immune (other)"],
}
ORDER = [c for lin in LINEAGES.values() for c in lin]
# Order in which the config/harmonise.toml markers of a class are taken (upper-case, so it serves human and mouse):
# the most class-specific first (e.g. FCN1 / Ly6c2 before CD14 / S100a8 for monocytes, which neutrophils share;
# KLRD1 / Ncr1 before NKG7, which cytotoxic T cells share). Genes not listed follow in the toml's order.
PREFER = {
    "AT1": ["AGER", "RTKN2", "CLIC5", "EMP2", "HOPX"],
    "AT2": ["SFTPC", "LAMP3", "ABCA3", "NAPSA", "SFTPA1", "SLC34A2", "LPCAT1"],
    "Transitional epithelial": ["KRT17", "KRT8", "CLDN4", "SPRR1A", "LGALS3"],
    "Basal": ["KRT5", "TP63", "KRT15"],
    "Secretory": ["SCGB1A1", "SCGB3A2", "MUC5B", "SCGB3A1", "BPIFB1"],
    "Ciliated": ["FOXJ1", "CAPS", "TPPP3", "DNAH5"],
    "Fibroblasts": ["DCN", "LUM", "PDGFRA", "COL1A2"],
    "Myofibroblasts": ["CTHRC1", "POSTN", "ACTA2", "COL3A1"],
    "Smooth muscle": ["MYH11", "DES", "CNN1", "ACTG2"],
    "Pericytes": ["HIGD1B", "KCNJ8", "RGS5", "PDGFRB"],
    "Mesothelial": ["MSLN", "UPK3B", "WT1"],
    "Endothelial": ["CLDN5", "PECAM1", "CDH5", "VWF"],
    "Lymphatic endothelial": ["CCL21", "MMRN1", "PROX1", "PDPN"],
    "Macrophages": ["C1QA", "MARCO", "CD68", "C1QB", "MRC1"],
    "Monocytes": ["FCN1", "LY6C2", "PLAC8", "VCAN", "CD14", "CCR2", "S100A8", "LYZ"],
    "Dendritic cells": ["CLEC9A", "CD1C", "CLEC10A", "CCR7", "FCER1A"],
    "Mast cells": ["CPA3", "TPSAB1", "MCPT4", "KIT", "MS4A2"],
    "Neutrophils": ["FCGR3B", "RETNLG", "CSF3R", "CXCR2"],
    "T cells": ["CD3E", "CD3D", "TRAC", "CD2"],
    "NK cells": ["KLRD1", "NCR1", "GNLY", "NKG7"],
    "B cells": ["MS4A1", "CD79A", "CD19", "CD79B"],
    "Plasma cells": ["JCHAIN", "MZB1", "XBP1"],
}
assert set(ORDER) == set(CELL_CLASSES) - {"Unknown"}, "lineage table out of step with config/harmonise.toml"

# Where the authors' labels come from (loader docstrings). Datasets not listed here have no released labels.
LABEL_SOURCE = {
    "adams2020": "Manuscript_Identity in the GEO metadata table AllCells.Samples.CellType.MetadataTable (GSE136831)",
    "derooij2023": "subcluster in GSE159585_snRNAseq_metadata.csv.gz (GEO)",
    "ediga2025": "Cell_Type in GSE279404_All_metadata.csv.gz (GEO)",
    "habermann2020": "celltype in GSE135893_IPF_metadata.csv.gz (GEO)",
    "mayr2024": "cell_type in the GSE207687 per-cell metadata files (GEO)",
    "natri2024": "manual_annotation_1 in the CELLxGENE h5ad (collection 07e12576)",
    "strunz2020": "cell.type in GSE141259_WholeLung_cellinfo (GEO)",
    "vannan2025": "final_CT in the corrected Seurat object of GSE250346 (GEO, 08/2024 release)",
}
# Loader-specific facts for the page (from the docstrings of src/lfclaims/build/<dataset>.py).
NOTES = {
    "adams2020": "All 78 subjects (32 IPF, 28 control, 18 COPD); cells the authors labelled Multiplet are Unknown. "
                 "No age or sex in the release.",
    "angeleslopez2025": "10x Flex (fixed RNA) on FFPE lung; 15 donors (6 IPF lower lobe, 9 healthy). The authors' "
                        "released, already filtered cells; no author labels released.",
    "aran2019": "Mouse (129S1), whole-lung Drop-seq, bleomycin day 14 vs water, 9 mice; no author labels in GEO. "
                "Marker-called classes of this set are flagged as uncertain in EFFORT.md.",
    "blumhagen2026": "CosMx targeted panel (about 960 genes + 24 custom, not the transcriptome); class calls rest on the "
                     "markers in the panel. Cells with too few counts dropped by the loader (the authors' QC is not "
                     "released). The authors' InSituType labels (Habermann 2020 reference) are not in GEO. The 1-3 "
                     "FOVs of a subject share one donor.",
    "derooij2023": "Single-nucleus RNA; 6 IPF explants vs 12 non-COVID autopsy controls (tissue-source confounder); "
                   "the 7 COVID-19 lungs excluded. Author subclusters mapped by the shared rules with loader patches.",
    "ediga2025": "Single-nucleus RNA; 18 IPF, 11 controls; only nuclei the authors' metadata calls Singlet.",
    "enomoto2024": "Mouse bleomycin time course (TAS-Seq / BD Rhapsody), demultiplexed by sample tags (top tag >= 10 "
                   "counts and >= 3x the second); 3 mg/kg bleomycin and LPS mice excluded. No author cell types in GEO.",
    "habermann2020": "Dependent cohort: these donors are inside natri2024. Only the authors' QC-passed cells.",
    "hasegawa2024": "Mouse silica time course, sci-RNA-seq whole-lung nuclei; nuclei with < 200 UMIs dropped. Author "
                    "labels exist only in an R object that was not read (unsafe readRDS).",
    "jaeger2022": "Bronchial brushings (airway, not parenchyma); 9 UIP vs 6 non-UIP, no healthy controls. The authors' "
                  "processed cells; no labels released.",
    "liang2022": "SORTED: FACS-sorted Lin- EpCAM+ epithelium from young and old mice (bleomycin day 4 / 14 and "
                 "uninjured), so non-epithelial classes are contaminants or label noise. No labels in GEO.",
    "markov2025": "Bronchoalveolar lavage; cell rule UMI >= 500, genes >= 200, mitochondrial < 20%. 10 of 15 "
                  "libraries went through an unstated FACS step, unbalanced between patients and controls.",
    "mayr2024": "SORTED: Tcf21-lineage-traced stromal cells (lin+ and lin- libraries summed per mouse), PBS vs "
                "bleomycin day 14. Patch: 'Transition' (Sfrp1+ transitional fibroblasts) -> Fibroblasts.",
    "moore2026": "Bronchoalveolar lavage, sarcoidosis vs controls; cell rule UMI >= 500, genes >= 200, mitochondrial "
                 "< 20%. The authors' Seurat object was not downloaded.",
    "moos2024": "Mouse Sftpc I73T (oil vs tamoxifen day 14 / 42); the ApoE-cross mice excluded. Cell Ranger filtered "
                "barcodes as released.",
    "natri2024": "All 119 donors, including the Habermann 2020 donors; more- and less-fibrotic samples of a donor are "
                 "summed into one unit.",
    "peyser2019": "Mouse bleomycin with or without nintedanib, day 11; one library per mouse; no labels released.",
    "pittsburgh": "valenzi2023 + zhou2024 (Pittsburgh lung bank) as one cohort, 8 shared control libraries taken "
                  "once; genes in both releases. Cells called from raw droplet matrices (>= 500 UMIs, >= 200 genes, "
                  "< 20% mitochondrial); some libraries CD45 / EPCAM / CD163 depleted.",
    "reyfman2019": "8 donor lungs, 4 IPF, 4 other fibrotic ILD; the single cryobiopsy left out. No labels released.",
    "serezani2026": "SORTED: CD3+ T cells; the sort gate is the label, so every cell is T cells. Marker clustering "
                    "alone split these cells into T 48%, NK 46% (cytotoxic NKG7 / GNLY T cells), dendritic 4% "
                    "(CCR7+ naive T) and monocytes 1%.",
    "strunz2020": "Mouse bleomycin time course (day 3-28) and PBS, whole-lung Drop-seq, 28 mice; most animals capped "
                  "at 1,199 cells by the authors (uniform subsample).",
    "truchi2025": "Mouse, young vs 18-month-old, bleomycin vs PBS (day 14 / 28 / 60); hashtag demultiplexing (top tag "
                  ">= 10 counts and >= 3x the second). No author labels in the matrices.",
    "tsukui2024": "SORTED: lineage-negative (CD31-, CD45-, EpCAM-, Ter119-) mesenchyme; animals from the authors' "
                  "CellPlex assignment. Author cell types only in the Seurat object (not read).",
    "unterman2024": "PBMC (blood); cell rule UMI >= 500, genes >= 200, mitochondrial < 20%; may share patients with "
                    "zhao2024 (New Haven).",
    "valenzi2023": "Component of pittsburgh. Cells called from raw droplet matrices.",
    "vannan2025": "Xenium 343-gene panel (not the transcriptome); Proliferating labels excluded; patches: '... FBs' -> "
                  "Fibroblasts, RASC -> Secretory, Monocytes/MDMs -> Monocytes. Smooth muscle and Neutrophils have no "
                  "marker in the panel, so the marker check cannot confirm them.",
    "wu2025": "Mouse single-nucleus RNA, bleomycin day 14 vs PBS; the bleomycin-vehicle libraries were sequenced in "
              "another batch; NVP-BHG712-treated mice are 'other'. No labels released.",
    "zhao2024": "PBMC and BAL; Chicago pools demultiplexed with demuxlet (pool F11 left out); cell rule UMI >= 500, "
                "genes >= 200, mitochondrial < 20%. The authors' Seurat objects were not downloaded.",
    "zhou2024": "Component of pittsburgh. Cells called from raw droplet matrices; some libraries depleted.",
}


def stratified(labels, n_target, min_per, rng):
    """Indices of a class-stratified subsample: each class keeps min(n_c, min_per), the rest proportional."""
    labels = np.asarray(labels)
    n = len(labels)
    if n <= n_target:
        return np.arange(n)
    classes, inv, counts = np.unique(labels, return_inverse=True, return_counts=True)
    base = np.minimum(counts, min_per)
    if base.sum() >= n_target:
        base = np.minimum(counts, max(1, n_target // len(classes)))
    left = n_target - base.sum()
    spare = counts - base
    extra = np.floor(spare / spare.sum() * left).astype(int) if spare.sum() > 0 else np.zeros_like(base)
    quota = base + np.minimum(extra, spare)
    out = []
    for k in range(len(classes)):
        idx = np.flatnonzero(inv == k)
        out.append(rng.choice(idx, size=int(quota[k]), replace=False) if quota[k] < len(idx) else idx)
    return np.sort(np.concatenate(out))


def labels_of(series, missing="unknown"):
    s = series.astype("object").where(series.notna(), missing).astype(str)
    return s.replace({"nan": missing, "": missing}).to_numpy()


def pick_genes(classes, var_names):
    """1-3 markers per class from config/harmonise.toml, species form, measured genes only, most specific first."""
    vn = set(var_names)
    human = sum(g in vn for v in MARKERS.values() for g in v if g == g.upper())
    mouse = sum(g in vn for v in MARKERS.values() for g in v if g != g.upper())
    is_mouse = mouse > human
    cand = {}
    for c in classes:
        lst = [g for g in MARKERS.get(c, []) if (g != g.upper()) == is_mouse and g in vn]
        pref = [p for p in PREFER.get(c, [])]
        cand[c] = sorted(lst, key=lambda g: pref.index(g.upper()) if g.upper() in pref else len(pref))
    n_with = sum(1 for c in classes if cand[c])
    per = 3 if n_with * 3 <= MAX_GENES else 2
    genes, gene_class = [], {}
    for c in classes:
        for g in cand[c][:per]:
            if g not in gene_class:
                genes.append(g)
                gene_class[g] = c
    return genes, gene_class, ("mouse" if is_mouse else "human")


def marker_check(name, leiden, labels):
    """The harmonise step's per-cell marker agreement (harmonised/<dataset>_label_check.tsv), cell-weighted."""
    path = HARM / f"{name}_label_check.tsv"
    if not path.is_file():
        return None
    chk = pd.read_csv(path, sep="\t")
    if chk.empty or "agree" not in chk:
        return None
    w = chk.n_cells_checked / chk.n_cells_checked.sum()
    value = round(float((chk.agree * w).sum()), 3)
    known = chk[chk.cell_class != "Unknown"]
    wk = known.n_cells_checked / known.n_cells_checked.sum() if len(known) else None
    value_known = round(float((known.agree * wk).sum()), 3) if len(known) else None
    n_checked = int(chk.n_cells_checked.sum())
    if leiden:
        what = ("share of cells whose own marker call equals the class given to their Leiden cluster (a per-cell vs "
                "per-cluster consistency check of the same marker lists, not an independent confirmation)")
    elif labels == "sort":
        what = ("share of sorted cells whose own marker call is T cells (the class given by the sort gate); low "
                "values reflect cytotoxic T cells scoring as NK cells on NKG7 / GNLY / KLRD1")
    else:
        what = "share of cells whose own marker call equals the class mapped from their author label"
    low = chk[(chk.n_cells_checked >= 100) & (chk.agree < 0.5) & (chk.cell_class != "Unknown")]
    low = low.sort_values("n_cells_checked", ascending=False).head(4)
    low_txt = "; ".join(f"{r.author_cell_type} -> {r.cell_class} ({int(r.n_cells_checked)} cells, agreement "
                        f"{r.agree:.2f}, markers say {r.marker_majority})" for r in low.itertuples())
    text = (f"{value:.0%} of {n_checked:,} checked cells agree: {what}. Per-cell marker call = the class with the "
            f"highest scanpy score_genes score on the config/harmonise.toml marker lists (oktopy.harmonise."
            f"label_check, up to 200,000 cells, cell-weighted over labels).")
    if value_known is not None and abs(value_known - value) >= 0.005:
        text += f" Excluding cells set to Unknown: {value_known:.0%}."
    if low_txt:
        text += f" Weakest large labels: {low_txt}."
    return {"metric": "label agreement (cell-weighted): per-cell marker class = assigned class",
            "value": value, "text": text}


def run(name):
    import anndata as ad
    import scipy.sparse as sp

    out = OUT / f"{name}.json"
    if out.exists():
        print(f"[{name}] done already, skipped", flush=True)
        return
    t0 = time.time()
    adata = ad.read_h5ad(HARM / f"{name}.h5ad")
    if adata.n_obs == 0:
        print(f"[{name}] no cells, skipped", flush=True)
        return
    cls_all = labels_of(adata.obs[CLASS_COL], "Unknown")
    auth_all = labels_of(adata.obs[LABEL_COL]) if LABEL_COL in adata.obs else np.full(adata.n_obs, "unknown")
    counts = pd.Series(cls_all).value_counts()
    classes = [c for c in ORDER if counts.get(c, 0) >= MIN_CELLS]
    genes, gene_class, species = pick_genes(classes, adata.var_names)

    # stratified subsample of the shown classes, then normalise with each cell's full library size
    rng = np.random.default_rng(SEED)
    shown = np.flatnonzero(np.isin(cls_all, classes))
    idx = shown[stratified(cls_all[shown], N_SUB, MIN_SUB, rng)]
    X = adata.X[idx]
    X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
    tot = np.asarray(X.sum(axis=1)).ravel()
    gi = [adata.var_names.get_loc(g) for g in genes]
    G = X[:, gi].toarray().astype(np.float64) if gi else np.zeros((len(idx), 0))
    sub_cls = cls_all[idx]
    n_sub = len(idx)
    n_total = adata.n_obs
    n_vars = adata.n_vars
    del adata, X
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.log1p(np.where(tot[:, None] > 0, G / tot[:, None] * 1e4, 0.0))
    mean = np.zeros((len(classes), len(genes)))
    frac = np.zeros((len(classes), len(genes)))
    for i, c in enumerate(classes):
        m = sub_cls == c
        if m.any() and genes:
            mean[i] = L[m].mean(axis=0)
            frac[i] = (G[m] > 0).mean(axis=0)

    # annotation account
    leiden = bool(len(auth_all)) and pd.Series(auth_all).str.startswith("leiden_").all()
    sort_label = name == "serezani2026"
    tab = pd.DataFrame({"a": auth_all, "c": cls_all}).value_counts().rename("n").reset_index()
    rank = {c: i for i, c in enumerate(ORDER + ["Unknown"])}
    if len(tab) > MAX_MAP:
        tab = tab.sort_values("n", ascending=False).head(MAX_MAP)
    tab["r"] = tab.c.map(rank).fillna(len(rank))
    tab = tab.sort_values(["r", "n", "a"], ascending=[True, False, True])
    mapping = [[str(a), str(c), int(n)] for a, c, n in zip(tab.a, tab.c, tab.n)]
    n_labels = int(pd.Series(auth_all).nunique())
    if leiden:
        method = ("No author cell labels were used (none released, or not readable). Cells were clustered (Leiden, "
                  "resolution 1, on 3,000 highly variable genes and 30 principal components; the table lists the "
                  "clusters) and each cluster took the class whose canonical markers (config/harmonise.toml) scored "
                  "highest, with detection and region rules; the per-cell marker calls were then compared with the "
                  "cluster calls.")
    elif sort_label:
        method = ("No author cell labels are released; the sort gate is the label: every cell of these FACS-sorted "
                  "CD3+ libraries is T cells, then checked per cell against the canonical markers of "
                  "config/harmonise.toml.")
    else:
        src = LABEL_SOURCE.get(name, "the authors' released metadata")
        method = (f"The authors' cell labels ({src}) were mapped to the project's cell classes by a fixed table "
                  f"(regular-expression rules in lfclaims.build._common plus the loader's patches), then checked per "
                  f"cell against the canonical markers of config/harmonise.toml.")
    notes = NOTES.get(name, "")
    n_unknown = int(counts.get("Unknown", 0))
    small = [c for c in ORDER if 0 < counts.get(c, 0) < MIN_CELLS]
    extra = []
    if n_unknown:
        extra.append(f"{n_unknown:,} cells are Unknown (no class), not shown")
    if small:
        extra.append("classes with fewer than 20 cells not shown: " + ", ".join(f"{c} ({counts[c]})" for c in small))
    extra.append(f"{n_vars:,} genes measured; {species} marker symbols; dot plot over {n_sub:,} of {n_total:,} cells"
                 + (" (stratified subsample)" if n_sub < len(shown) else ""))
    notes = (notes + " " if notes else "") + "; ".join(extra) + "."
    doc = {
        "dataset": name,
        "classes": classes,
        "n_cells": {c: int(counts[c]) for c in classes},
        "genes": genes,
        "gene_class": gene_class,
        "mean": [[round(float(v), 3) for v in row] for row in mean],
        "frac": [[round(float(v), 3) for v in row] for row in frac],
        "annotation": {
            "label_column": LABEL_COL,
            "n_author_labels": n_labels,
            "mapping": mapping,
            "marker_check": marker_check(name, leiden, "sort" if sort_label else "author"),
            "method": method,
            "notes": notes,
        },
    }
    OUT.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(doc, separators=(",", ":")))
    os.replace(tmp, out)

    # dot-plot sanity check: each class's own markers (each scaled to its max over classes) should peak in that class
    flags = []
    if genes:
        scaled = mean / np.where(mean.max(axis=0) > 0, mean.max(axis=0), 1)
        for i, c in enumerate(classes):
            own = [j for j, g in enumerate(genes) if gene_class[g] == c]
            if not own:
                continue
            score = scaled[:, own].mean(axis=1)
            top = classes[int(np.argmax(score))]
            if top != c:
                per_gene = ", ".join(f"{genes[j]} top in {classes[int(np.argmax(mean[:, j]))]}" for j in own)
                flags.append(f"{c} (own markers highest in {top}; {per_gene})")
    print(f"[{name}] {len(classes)} classes, {len(genes)} genes, {n_sub} cells, {len(mapping)} map rows, "
          f"agreement {doc['annotation']['marker_check']['value'] if doc['annotation']['marker_check'] else None}, "
          f"{out.stat().st_size / 1024:.1f} KB, {time.time() - t0:.0f} s", flush=True)
    for f in flags:
        print(f"[{name}] CHECK {f}", flush=True)


def cohorts():
    t = pd.read_csv(ROOT / "inventory" / "datasets.tsv", sep="\t")
    return [c for c in t.cohort.astype(str) if (HARM / f"{c}.h5ad").is_file()]


def main(args):
    if args == ["all"] or not args:
        args = cohorts()
    failed = []
    for name in args:
        try:
            run(name)
        except Exception as e:  # report and go on with the next dataset
            import traceback
            traceback.print_exc()
            print(f"[{name}] FAILED: {type(e).__name__}: {e}", flush=True)
            failed.append(name)
    if failed:
        print("failed:", " ".join(failed), flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main(sys.argv[1:])
