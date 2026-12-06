import sys, anndata as ad, pandas as pd
a = ad.read_h5ad(sys.argv[1], backed="r")
print(a)
o = a.obs
for c in o.columns:
    v = o[c]
    n = v.nunique()
    print(c, n, list(v.value_counts().head(8).items()) if n < 200 else "")
print("raw", a.raw is not None)
print(a.var.head(3))
d = o.groupby("donor_id", observed=True).first()
print(pd.crosstab(d["disease"], d.get("sex")))
