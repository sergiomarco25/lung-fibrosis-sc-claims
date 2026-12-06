"""Print GEO series-matrix sample characteristics as one row per sample (run with python -I)."""
import gzip
import sys
from pathlib import Path

import pandas as pd

R = Path.home() / "notebooks/lung_fibrosis_claims/raw"
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 300, "display.max_colwidth", 40)

for d in sys.argv[1:]:
    for f in sorted((R / d).glob("*series_matrix.txt.gz")):
        rows = {}
        with gzip.open(f, "rt", errors="replace") as h:
            for line in h:
                if not line.startswith("!Sample_"):
                    continue
                k, *v = line.rstrip("\n").split("\t")
                v = [x.strip('"') for x in v]
                if k == "!Sample_characteristics_ch1":
                    for i, x in enumerate(v):
                        if ":" in x:
                            kk, vv = x.split(":", 1)
                            rows.setdefault("c_" + kk.strip(), [""] * len(v))[i] = vv.strip()
                elif k in ("!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1", "!Sample_description", "!Sample_library_strategy"):
                    rows[k[8:]] = v
        print("=====", d, f.name)
        print(pd.DataFrame(rows).to_string())
