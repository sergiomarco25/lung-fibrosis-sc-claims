"""2-D embeddings (UMAP) per harmonised dataset, for the interactive scatter plots of the atlas.

Usage: python scripts/umap_embeddings.py <dataset> [<dataset> ...]   (or "all")

For each dataset: use an authors' embedding from obsm (X_umap or similar) when there is one; otherwise subsample up to
50,000 cells stratified by cell class (rare classes keep >= 200 cells when available) and compute normalize_total(1e4),
log1p, 2,000 highly variable genes (seurat flavour), PCA 30, 15 neighbours, UMAP (random_state 0). The points are then
downsampled to at most 6,000 for display, stratified by cell class (every class kept, >= 30 points when available), and
written as compact JSON to data/lung_fibrosis_claims/results/umaps/<dataset>.json. Datasets already done are skipped.
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
HARM = ROOT / "data" / "lung_fibrosis_claims" / "harmonised"
OUT = ROOT / "data" / "lung_fibrosis_claims" / "results" / "umaps"

CLASS_COL = "cell_class"
N_FIT, MIN_FIT = 50_000, 200
N_SHOW, MIN_SHOW = 6_000, 30
N_AUTHOR = 40
SEED = 0
OBSM_KEYS = ["X_umap", "X_UMAP", "umap", "UMAP", "X_umap_2d", "X_tsne", "X_TSNE"]


def stratified(labels, n_target, min_per, rng):
    """Indices of a class-stratified subsample: each class keeps min(n_c, min_per), the rest proportional."""
    labels = np.asarray(labels)
    n = len(labels)
    if n <= n_target:
        return np.arange(n)
    classes, inv, counts = np.unique(labels, return_inverse=True, return_counts=True)
    base = np.minimum(counts, min_per)
    if base.sum() >= n_target:  # too many classes for the floor: share n_target evenly-ish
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


def to_grid(xy):
    """Scale coordinates to integers 0..1000, keeping the aspect ratio (robust to a few far outliers)."""
    lo = np.percentile(xy, 0.1, axis=0)
    hi = np.percentile(xy, 99.9, axis=0)
    span = float(max(hi - lo)) or 1.0
    centre = (lo + hi) / 2
    g = (xy - centre) / span * 1000 + 500
    return np.clip(np.rint(g), 0, 1000).astype(int)


def labels_of(series, missing="unknown"):
    s = series.astype("object").where(series.notna(), missing).astype(str)
    return s.replace({"nan": missing, "": missing}).to_numpy()


def run(name):
    import anndata as ad
    import scanpy as sc

    out = OUT / f"{name}.json"
    if out.exists():
        print(f"[{name}] done already, skipped", flush=True)
        return
    t0 = time.time()
    adata = ad.read_h5ad(HARM / f"{name}.h5ad")
    n_total = adata.n_obs
    if n_total == 0:
        print(f"[{name}] no cells, skipped", flush=True)
        return
    rng = np.random.default_rng(SEED)
    cls_all = labels_of(adata.obs[CLASS_COL], "Unknown")
    key = next((k for k in OBSM_KEYS if k in adata.obsm and np.asarray(adata.obsm[k]).shape[1] >= 2), None)
    if key is not None:
        emb = np.asarray(adata.obsm[key])[:, :2].astype(float)
        keep = np.flatnonzero(np.isfinite(emb).all(axis=1))
        obs = adata.obs.iloc[keep]
        emb = emb[keep]
        source = f"authors ({key})"
    else:
        idx = stratified(cls_all, N_FIT, MIN_FIT, rng)
        sub = adata[idx].copy()
        del adata
        tot = np.asarray(sub.X.sum(axis=1)).ravel()
        sub = sub[tot > 0].copy()
        sc.pp.filter_genes(sub, min_cells=1)
        sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
        n_hvg = min(2000, sub.n_vars)
        if sub.n_vars > 2000:
            sc.pp.highly_variable_genes(sub, n_top_genes=n_hvg, flavor="seurat")
            sub = sub[:, sub.var["highly_variable"]].copy()
        n_pc = min(30, sub.n_vars - 1, sub.n_obs - 1)
        sc.pp.pca(sub, n_comps=n_pc, random_state=SEED)
        sc.pp.neighbors(sub, n_neighbors=15, n_pcs=n_pc, random_state=SEED)
        sc.tl.umap(sub, random_state=SEED)
        obs = sub.obs
        emb = sub.obsm["X_umap"]
        hvg_txt = f"{n_hvg} HVG (seurat)" if n_hvg == 2000 else f"all {n_hvg} panel genes"
        fit_txt = (f"{sub.n_obs} cells subsampled, stratified by {CLASS_COL}" if len(idx) < n_total
                   else f"all {sub.n_obs} cells")
        source = (f"computed ({fit_txt}; normalize_total 1e4, log1p, "
                  f"{hvg_txt}, PCA {n_pc}, 15 neighbours, UMAP random_state {SEED})")
    cls = labels_of(obs[CLASS_COL], "Unknown")
    show = stratified(cls, N_SHOW, MIN_SHOW, rng)
    show = rng.permutation(show)  # random drawing order, no class painted last
    cls = cls[show]
    auth = labels_of(obs["author_cell_type"])[show] if "author_cell_type" in obs else np.full(len(show), "unknown")
    dis = labels_of(obs["disease"])[show] if "disease" in obs else np.full(len(show), "unknown")
    xy = to_grid(emb[show])

    classes = sorted(set(cls), key=lambda c: (c == "Unknown", c))
    top = pd.Series(auth).value_counts()
    authors = list(top.index[:N_AUTHOR]) if len(top) <= N_AUTHOR else list(top.index[:N_AUTHOR - 1]) + ["other"]
    auth = np.where(np.isin(auth, authors), auth, "other")
    diseases = sorted(set(dis))
    ci = {c: i for i, c in enumerate(classes)}
    ai = {a: i for i, a in enumerate(authors)}
    di = {d: i for i, d in enumerate(diseases)}
    doc = {
        "dataset": name,
        "source": source,
        "n_cells_total": int(n_total),
        "classes": classes,
        "authors": authors,
        "disease": diseases,
        "x": xy[:, 0].tolist(),
        "y": xy[:, 1].tolist(),
        "c": [ci[v] for v in cls],
        "a": [ai[v] for v in auth],
        "d": [di[v] for v in dis],
    }
    OUT.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(doc, separators=(",", ":")))
    os.replace(tmp, out)
    print(f"[{name}] {source}; {len(show)} points, {len(classes)} classes, {out.stat().st_size / 1024:.0f} KB, "
          f"{time.time() - t0:.0f} s", flush=True)


def main(args):
    if args == ["all"] or not args:
        args = sorted(p.stem for p in HARM.glob("*.h5ad"))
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
