"""Mean log expression of canonical markers per author label within a group (checks the author -> state mapping)."""
import sys
import numpy as np, pandas as pd
from oktopy import states
ds, group = sys.argv[1], sys.argv[2]
genes = sys.argv[3].split(",")
rows = states.group_rows(ds, group)
o = states.obs(ds).iloc[rows]
X = states.group_matrix(ds, rows)
g = pd.Index(states.genes(ds)).str.upper()
cols = {x: np.where(g == x.upper())[0] for x in genes}
df = pd.DataFrame({x: np.asarray(X[:, c[0]].todense()).ravel() if len(c) else np.nan for x, c in cols.items()})
df["label"] = o.author_cell_type.astype(str).values
pd.set_option("display.width", 250)
t = df.groupby("label").mean().round(2)
t["n"] = df.groupby("label").size()
print(ds, group); print(t[t.n >= 50].to_string())
