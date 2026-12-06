"""List author_cell_type x cell_class per harmonised dataset (cells), to build the state vocabulary."""
import glob, os
import anndata as ad, pandas as pd
os.chdir(os.path.expanduser("~/notebooks/lung_fibrosis_claims"))
rows = []
for f in sorted(glob.glob("data/lung_fibrosis_claims/harmonised/*.h5ad")):
    o = ad.read_h5ad(f, backed="r").obs
    t = o.groupby(["author_cell_type", "cell_class"], observed=True).size().reset_index(name="n")
    t.insert(0, "dataset", os.path.basename(f)[:-5]); rows.append(t)
t = pd.concat(rows); t.to_csv("scripts/dev/states/author_labels.tsv", sep="\t", index=False)
for d, g in t.groupby("dataset"):
    print("##", d, "|", "; ".join(f"{a} [{c}] {n}" for a, c, n in g.sort_values(["cell_class","n"]).itertuples(index=False, name=None) if n >= 20))
