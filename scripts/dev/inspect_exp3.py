import tarfile, gzip, io, os, sys, re
import numpy as np, pandas as pd
R=os.path.expanduser("~/notebooks/lung_fibrosis_claims/raw/")
which=sys.argv[1]
if which=="mayr":
    for s in ["PBS","BLEO"]:
        m=pd.read_csv(R+f"mayr2024/GSE207687_Tcf21Labeled_{s}_metadata.txt.gz",sep="\t")
        m["lib"]=m.Cell_Barcode.str.split("_").str[0]
        print(pd.crosstab([m.lib,m.sample_id],m.lineage_label))
        print(m.doublet_scores.describe())
    import scipy.io
    x=scipy.io.mmread(R+"mayr2024/GSE207687_Tcf21Labeled_PBS_raw_counts.mtx.gz").tocsr()
    print(x.shape, np.abs(x.data-np.rint(x.data)).max(), x.data[:10])
if which=="moos":
    with tarfile.open(R+"moos2024/GSE247520_processed.tar.gz") as t:
        for m in t: print(m.name, m.size, flush=True)
if which=="enomoto":
    with tarfile.open(R+"enomoto2024/GSE264278_RAW.tar") as t:
        n="GSM8215373_matrix_inflection_demulti_day00UT.txt.gz"
        hdr=gzip.GzipFile(fileobj=t.extractfile(n)).readline().decode().rstrip("\n").split("\t")[1:]
        h=pd.read_csv(io.BytesIO(t.extractfile("GSM8215374_Hashtag_top1M_UTTag.txt.gz").read()),compression="gzip",sep="\t",index_col=0)
        print(len(hdr), pd.Series([re.sub(r"_\d+$","",c) for c in hdr]).value_counts().to_dict())
        print(h.shape, h.sum().to_dict())
        idx=[int(c.rsplit("_",1)[1]) for c in hdr]; lab=[re.sub(r"_\d+$","",c) for c in hdr]
        sub=h.reindex(idx)
        print(sub.isna().any(axis=1).sum())
        print(pd.crosstab(np.array(lab), sub.values.argmax(1)).to_string() if True else "")
        print(sub.columns.tolist())
        for n2 in t.getnames():
            if "matrix" in n2 and n2!=n:
                hd=gzip.GzipFile(fileobj=t.extractfile(n2)).readline().decode().rstrip("\n").split("\t")[1:]
                print(n2, len(hd), pd.Series([re.sub(r"_\d+$","",c) for c in hd]).value_counts().to_dict(), flush=True)
            if "Hashtag" in n2:
                print(n2, gzip.GzipFile(fileobj=t.extractfile(n2)).readline().decode().strip())
if which=="liang":
    with tarfile.open(R+"liang2022/GSE157995_RAW.tar") as t:
        for n in t.getnames():
            if n.endswith(".csv.gz"):
                df=pd.read_csv(io.BytesIO(t.extractfile(n).read()),compression="gzip",index_col=0)
                v=df.iloc[:,1:].values
                print(n, df.shape, v.max(), (v%1!=0).sum(), df.symbol.duplicated().sum())
            else:
                import h5py
                h=h5py.File(io.BytesIO(t.extractfile(n).read()),"r")
                print(n, h["matrix/shape"][:], h["matrix/data"][:20], set(h["matrix/features/feature_type"][:]), h["matrix/features/genome"][:2])
