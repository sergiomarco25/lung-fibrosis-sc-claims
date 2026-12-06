import tarfile, gzip, zipfile, io
import pandas as pd
from pathlib import Path
R = Path.home()/"notebooks/lung_fibrosis_claims/raw"
for d, tn in [("unterman2024","GSE233844_RAW.tar"),("zhao2024","GSE271789_RAW.tar"),("moore2026","GSE288459_RAW.tar")]:
    with tarfile.open(R/d/tn) as t:
        names = t.getnames()
        print("=====", d, len(names), [n for n in names if not n.endswith(("matrix.mtx.gz",))][:6])
        for n in names:
            if "barcodes" in n:
                b = gzip.decompress(t.extractfile(n).read()).decode().split()
                print(n, len(b), b[:2])
        f = [n for n in names if "features" in n or "genes" in n][0]
        ft = pd.read_csv(io.BytesIO(gzip.decompress(t.extractfile(f).read())), sep="\t", header=None)
        print(f, ft.shape, ft.iloc[:,2].value_counts().to_dict() if ft.shape[1]>2 else "", ft.head(2).values.tolist())
        if ft.shape[1] > 2: print(ft[ft[2] != "Gene Expression"].head(5).values.tolist())
z = zipfile.ZipFile(R/"zhao2024"/"GSE271789_demuxlet-outputs.zip")
for n in z.namelist():
    if n.endswith(".best") and not n.startswith("__MACOSX"):
        df = pd.read_csv(z.open(n), sep="\t")
        print("---", n, df.shape); print(list(df.columns))
        print(df.head(3).to_string()[:1500])
        print(df["BEST"].str.split("-").str[0].value_counts().to_dict())
        print(df.loc[df.BEST.str.startswith("SNG"), "SNG.1ST"].value_counts().to_dict())
