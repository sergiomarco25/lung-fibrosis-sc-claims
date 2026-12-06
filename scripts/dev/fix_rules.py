"""Fix two CLASS_RULES bugs found with the expanded set and check that no first-pass label changes class:
"cDC type 1/2" matched the AT1/AT2 'type 1/2' patterns; "Monocytes/MDMs" matched the macrophage 'mdm' pattern."""
import importlib.util, sys
from pathlib import Path
import pandas as pd
p = Path("src/lfclaims/build/_common.py"); s = p.read_text()
for old, new in [('|type 1|ai cells', '|(?<!dc )(?<!dc_)type 1|ai cells'), ('|type 2|aii cells', '|(?<!dc )(?<!dc_)type 2|aii cells'),
                 ('|mdm|^mono-?mac', '|^mdm|^mono-?mac')]:
    assert s.count(old) == 1, old; s = s.replace(old, new)
p.write_text(s)
def mod(path):
    sp = importlib.util.spec_from_file_location("m" + str(abs(hash(path))), path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
old, new = mod("scripts/dev/_common_before.py"), mod(str(p))
from oktopy import h5io
H = Path("data/lung_fibrosis_claims/harmonised")
for f in sorted(H.glob("*.h5ad")):
    try:
        labs = pd.unique(h5io.read_df(f, "obs")["author_cell_type"].astype(str))
    except Exception as e:
        print(f.name, "skip", e); continue
    ch = [(l, old.label_to_class(l), new.label_to_class(l)) for l in labs if old.label_to_class(l) != new.label_to_class(l)]
    print(f.name, len(labs), "labels; changed:", ch)
