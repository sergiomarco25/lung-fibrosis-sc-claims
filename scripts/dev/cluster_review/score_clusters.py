"""Cluster / author-label review (2026-12-11), the evidence for config/cluster_classes.tsv and the derooij2023 map fix.

Usage: python scripts/dev/cluster_review/score_clusters.py DATASET [...]
For each author label (or Leiden cluster) of harmonised/<dataset>.h5ad: the raw mean log1p CP10k and the mean
detection of every class's markers (config/harmonise.toml [markers]), the best three classes, the current class and the
15 top genes (highest mean minus the mean of the other labels, among genes detected in >= 30% of the label's cells).
Writes results/cluster_review/<ds>_top.tsv, _scores.tsv, _genes.tsv (marker genes) and _mean_all / _frac_all.tsv.gz
(label x every gene). show_genes.py prints a label x gene table from them. The 2026-12-11 tables (before the fix)
are in results/cluster_review/before_2026-12-11/.
"""
import sys, tomllib
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

ROOT = Path(__file__).resolve().parents[3]
H = ROOT / "data/lung_fibrosis_claims/harmonised"
OUT = ROOT / "data/lung_fibrosis_claims/results/cluster_review"; OUT.mkdir(parents=True, exist_ok=True)
SPEC = tomllib.loads((ROOT / "config/harmonise.toml").read_text())
MK = SPEC["markers"]

for ds in sys.argv[1:]:
    a = ad.read_h5ad(H / f"{ds}.h5ad")
    X = sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
    N = sp.diags(1e4 / lib) @ X; N.data = np.log1p(N.data)
    lab = a.obs.author_cell_type.astype(str).values
    codes, uniq = pd.factorize(lab)
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    n = np.asarray(G.sum(1)).ravel()
    mean = pd.DataFrame(np.asarray((G @ N).todense()) / n[:, None], index=uniq, columns=a.var_names)
    B = X.copy(); B.data = (B.data > 0).astype(np.float32)
    frac = pd.DataFrame(np.asarray((G @ B).todense()) / n[:, None], index=uniq, columns=a.var_names)
    mean.T.round(3).to_csv(OUT / f"{ds}_mean_all.tsv.gz", sep="\t"); frac.T.round(3).to_csv(OUT / f"{ds}_frac_all.tsv.gz", sep="\t")
    cur = a.obs.groupby(lab, observed=True).cell_class.agg(lambda x: x.astype(str).value_counts().index[0])
    reg = a.obs.groupby(lab, observed=True).region.agg(lambda x: x.astype(str).value_counts().index[0])
    rows, genes = [], []
    for c, gl in MK.items():
        g = [x for x in gl if x in a.var_names]
        if not g: continue
        for x in g:
            genes.append(pd.DataFrame({"label": uniq, "class": c, "gene": x, "mean": mean[x].values, "frac": frac[x].values}))
        rows.append(pd.DataFrame({"label": uniq, "class": c, "score": mean[g].mean(1).values,
                                  "det": frac[g].mean(1).values, "n_genes": len(g)}))
    S = pd.concat(rows)
    sc = S.pivot(index="label", columns="class", values="score")
    dt = S.pivot(index="label", columns="class", values="det")
    t = pd.DataFrame({"n_cells": pd.Series(n, index=uniq), "region": reg, "current": cur})
    order = sc.apply(lambda r: list(r.sort_values(ascending=False).index[:3]), axis=1)
    t["best"] = order.str[0]; t["second"] = order.str[1]; t["third"] = order.str[2]
    t["best_score"] = [sc.loc[i, order[i][0]] for i in t.index]
    t["cur_score"] = [sc.loc[i, t.current[i]] if t.current[i] in sc.columns else np.nan for i in t.index]
    t["best_det"] = [dt.loc[i, order[i][0]] for i in t.index]
    # top genes: highest mean minus the mean of the other labels' means, among genes detected in >= 30%
    others = (mean.sum(0).values[None, :] - mean.values) / max(len(uniq) - 1, 1)
    diff = pd.DataFrame(mean.values - others, index=uniq, columns=a.var_names).where(frac >= 0.3, -np.inf)
    t["top_genes"] = [", ".join(f"{g}:{mean.loc[i, g]:.1f}" for g in diff.loc[i].sort_values(ascending=False).index[:15]) for i in t.index]
    t = t.sort_values("n_cells", ascending=False)
    t.to_csv(OUT / f"{ds}_top.tsv", sep="\t")
    sc.round(3).join(dt.round(3), lsuffix="", rsuffix="__det").to_csv(OUT / f"{ds}_scores.tsv", sep="\t")
    pd.concat(genes).round(3).to_csv(OUT / f"{ds}_genes.tsv", sep="\t", index=False)
    print(ds, a.shape, len(uniq), "labels", flush=True)
