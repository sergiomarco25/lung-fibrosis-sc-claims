import sys, anndata as ad, pandas as pd, numpy as np
H="data/lung_fibrosis_claims/harmonised/"  # run in the project folder
d=sys.argv[1]
a=ad.read_h5ad(H+d+".h5ad", backed="r")
o=a.obs
print(o.groupby("donor",observed=True).total_counts.describe(percentiles=[.1,.25,.5,.75,.9]).round(0).to_string())
print(o.groupby("donor",observed=True).n_genes_by_counts.median().to_string())
print(pd.crosstab(pd.cut(o.total_counts,[-1,100,200,500,1000,1e9]), o.cell_class).to_string())
