"""Peek into the expansion datasets' files (run with python -I)."""
import gzip
import io
import tarfile
from pathlib import Path

import h5py
import pandas as pd

R = Path.home() / "notebooks/lung_fibrosis_claims/raw"
pd.set_option("display.width", 250, "display.max_columns", 40)


def head(p, n=4, w=400):
    with gzip.open(p, "rt") as h:
        for i, line in enumerate(h):
            if i >= n:
                break
            print("   ", line.rstrip()[:w])


def h5info(f):
    with h5py.File(f, "r") as h:
        g = h["matrix"]
        ft = pd.Series(g["features/feature_type"][:].astype(str)).value_counts().to_dict()
        print("   shape", g["shape"][:], "types", ft, "nbc", len(g["barcodes"]))
        if "Antibody Capture" in ft:
            nm = g["features/name"][:].astype(str)
            print("   ab:", list(nm[g["features/feature_type"][:].astype(str) == "Antibody Capture"])[:30])


print("== habermann metadata")
m = pd.read_csv(R / "habermann2020/GSE135893_IPF_metadata.csv.gz", index_col=0)
print(m.head(3).to_string())
print(m.columns.tolist())
for c in m.columns:
    if m[c].nunique() < 60:
        print(c, m[c].value_counts().to_dict())
print(pd.crosstab(m["orig.ident"] if "orig.ident" in m else m.iloc[:, 0], m["Diagnosis"]).to_string() if "Diagnosis" in m else "")
head(R / "habermann2020/GSE135893_barcodes.tsv.gz")
head(R / "habermann2020/GSE135893_genes.tsv.gz")

print("== derooij metadata")
m = pd.read_csv(R / "derooij2023/GSE159585_snRNAseq_metadata.csv.gz", index_col=0)
print(m.head(3).to_string())
for c in m.columns:
    if m[c].nunique() < 60:
        print(c, m[c].value_counts().to_dict())
with gzip.open(R / "derooij2023/GSE159585_snRNAseq_raw_counts.csv.gz", "rt") as h:
    l1 = h.readline(); l2 = h.readline()
print("   counts header n fields", len(l1.split(",")), l1[:300]); print("   row2", l2[:300])

print("== jaeger")
head(R / "jaeger2022/GSE141939_Brushes.processed.barcodes.tsv.gz", 5)
head(R / "jaeger2022/GSE141939_Brushes.processed.genes.tsv.gz", 3)
head(R / "jaeger2022/GSE141939_Brushes.processed.mtx.gz", 4)
with gzip.open(R / "jaeger2022/GSE141939_Brushes.processed.barcodes.tsv.gz", "rt") as h:
    b = pd.Series([x.strip() for x in h])
print("   n barcodes", len(b), b.str.replace(r"[ACGT]{10,}", "", regex=True).str[:20].value_counts().head(30).to_dict())

print("== angeleslopez")
with tarfile.open(R / "angeleslopez2025/GSE283885_RAW.tar") as t:
    n = [x for x in t.getnames() if "raw_counts_10160_" in x][0]
    raw = gzip.decompress(t.extractfile(n).read()).decode()
    lines = raw.split("\n")
    print("   nlines", len(lines), "first fields", lines[0][:300]); print("   ", lines[1][:300]); print("   ", lines[2][:300])
    print("   ncols", len(lines[1].split("\t")), len(lines[1].split(",")))

print("== serezani")
with tarfile.open(R / "serezani2026/GSE326573_RAW.tar") as t:
    for n in t.getnames()[:2]:
        h5info(io.BytesIO(t.extractfile(n).read()))
print("== valenzi")
for f in sorted((R / "valenzi2023").glob("*.h5"))[:1] + sorted((R / "valenzi2023").glob("*SC313*.h5")):
    print(f.name); h5info(f)
print("== zhou")
with tarfile.open(R / "zhou2024/GSE244781_RAW.tar") as t:
    for n in [x for x in t.getnames() if "SC401" in x or "SC31" in x or "SC14r" in x]:
        print(n); h5info(io.BytesIO(t.extractfile(n).read()))
