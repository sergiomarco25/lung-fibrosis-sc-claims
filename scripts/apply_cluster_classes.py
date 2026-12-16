"""Apply the reviewed cell classes of marker-clustered datasets (config/cluster_classes.tsv) to the harmonised data.

Usage: python scripts/apply_cluster_classes.py [DATASET ...] [--check]
       (no dataset: every dataset of the table; --check: report what would change, write nothing)

Datasets without author labels are labelled by `oktopy harmonise` (Leiden clusters, author_cell_type = leiden_*, each
cluster classed by oktopy.harmonise.label_clusters on cluster-mean z-scored marker scores). In a dataset dominated by
one class (sorted epithelium, AT2-rich or immune-rich lungs) z-scoring makes that class's clusters lose to a rarer class
with a shared or ambient marker. config/cluster_classes.tsv (reviewed 2026-12-11) lists the clusters whose markers
clearly show another class; this script, for each listed dataset:
  1. reads harmonised/<dataset>.h5ad and checks that every listed cluster exists with the recorded number of cells and
     marker class (stops otherwise: the clusters were re-made by a new `oktopy harmonise` and need a new review; a
     cluster already at its reviewed class passes, so the script can be rerun);
  2. sets cell_class of those clusters to the reviewed class (author_cell_type, the cluster id, is untouched) and
     rewrites the h5ad;
  3. calls oktopy.harmonise.write_derived, as `oktopy relabel` does, so the label check, the donor table and the
     pseudobulk (harmonised/pseudobulk/<dataset>.h5ad) are rewritten from the new classes.
Then run, for the changed datasets: oktopy states, pseudobulk, de-cache, tests internal / cross / species; and meta,
store, rating, store (EFFORT.md). Rerun this script after any `oktopy harmonise DATASET` or `oktopy relabel DATASET` of a
listed dataset: both re-derive the cluster classes from the markers and undo the review.
The engine is not changed: the reviewed classes live in this project's config.
"""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("OKTOPY_PROJECT", str(ROOT))

import anndata as ad  # noqa: E402
import pandas as pd  # noqa: E402

from oktopy import harmonise as H  # noqa: E402

TABLE = ROOT / "config" / "cluster_classes.tsv"


def load_table(path=TABLE):
    t = pd.read_csv(path, sep="\t", comment="#", dtype={"n_cells": int})
    need = {"dataset", "cluster", "class", "evidence", "n_cells", "marker_class"}
    assert need <= set(t.columns), f"{path}: columns {sorted(need - set(t.columns))} missing"
    bad = set(t["class"]) - set(H.CELL_CLASSES)
    assert not bad, f"{path}: classes not in config/harmonise.toml cell_classes: {bad}"
    dup = t[t.duplicated(["dataset", "cluster"], keep=False)]
    assert dup.empty, f"{path}: clusters listed twice:\n{dup}"
    return t


def apply(ds, rows, check=False):
    f = H.OUT / f"{ds}.h5ad"
    a = ad.read_h5ad(f)
    lab = a.obs["author_cell_type"].astype(str)
    if not lab.str.startswith("leiden_").all():
        raise SystemExit(f"{ds}: not a marker-clustered dataset (author_cell_type is not leiden_*); fix its "
                         "loader's AUTHOR_TO_CLASS instead")
    old = a.obs["cell_class"].astype(str).copy()
    new = old.copy()
    for r in rows.to_dict("records"):
        m = (lab == r["cluster"]).values
        n = int(m.sum())
        cur = sorted(set(old[m]))
        if n != r["n_cells"] or cur not in ([r["marker_class"]], [r["class"]]):
            raise SystemExit(f"{ds} {r['cluster']}: {n} cells of class {cur} in the h5ad, table records "
                             f"{r['n_cells']} cells of class {r['marker_class']}: the clusters changed, review again")
        new[m] = r["class"]
    changed = int((new != old).sum())
    print(f"{ds}: {len(rows)} clusters reviewed, {changed} cells change class")
    if changed:
        print(pd.crosstab(old.rename("old"), new.rename("new")).loc[lambda x: x.index.isin(old[new != old])]
              .loc[:, lambda x: (x > 0).any()].to_string())
    if check:
        return changed
    if changed:
        a.obs["cell_class"] = pd.Categorical(new.values)
        a.write_h5ad(f, compression="gzip")
        print(f"{ds}: wrote {f}", flush=True)
    H.write_derived(a, ds)  # label check, donor table, pseudobulk (as oktopy.harmonise.relabel)
    return changed


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    check = "--check" in argv
    names = [x for x in argv if not x.startswith("-")]
    t = load_table()
    unknown = set(names) - set(t.dataset)
    if unknown:
        raise SystemExit(f"not in {TABLE.name}: {sorted(unknown)}")
    for ds in names or list(dict.fromkeys(t.dataset)):
        apply(ds, t[t.dataset == ds], check=check)
    return 0


if __name__ == "__main__":
    sys.exit(main())
