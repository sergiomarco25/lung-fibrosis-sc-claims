import anndata as ad, numpy as np, pandas as pd
a = ad.read_h5ad("data/lung_fibrosis_claims/harmonised/unterman2024.h5ad")
genes = ["PPBP","PF4","MMRN1","PROX1","CCL21","PDPN","GP9","CD14","FCGR3A","C1QA","C1QB","CD68","MARCO","MRC1","LYZ","HBB","CD3E","MS4A1"]
g = [x for x in genes if x in a.var_names]
out = {}
for cl in ["leiden_12","leiden_18","leiden_1","leiden_16","leiden_7"]:
    s = a[a.obs.author_cell_type == cl, g].X
    out[cl] = np.asarray((s > 0).mean(axis=0)).ravel()
print(pd.DataFrame(out, index=g).round(2).to_string())
