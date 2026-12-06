import tarfile, gzip, io, os, sys
import pandas as pd
R=os.path.expanduser("~/notebooks/lung_fibrosis_claims/raw/")
def head(b, n=5, w=400):
    if b[:2]==b"\x1f\x8b": b=gzip.GzipFile(fileobj=io.BytesIO(b)).read(200000)
    for l in b.decode(errors="replace").splitlines()[:n]: print("    |", l[:w])
which=sys.argv[1]
if which=="enomoto":
    with tarfile.open(R+"enomoto2024/GSE264278_RAW.tar") as t:
        for n in ["GSM8215374_Hashtag_top1M_UTTag.txt.gz","GSM8215376_Hashtag_top1M_BLMday3Tag.txt.gz"]:
            print(n); head(t.extractfile(n).read(), 8)
        n="GSM8215373_matrix_inflection_demulti_day00UT.txt.gz"
        f=t.extractfile(n); g=gzip.GzipFile(fileobj=f)
        print(n)
        for i in range(4): print("    |", g.readline()[:600])
if which=="hasegawa":
    with tarfile.open(R+"hasegawa2024/GSE274372_RAW.tar") as t:
        for n in ["GSM8448059_1.silicosis.day00.1.cell_annotations.txt.gz","GSM8448059_1.silicosis.day00.1.gene_annotations.txt.gz","GSM8448059_1.silicosis.day00.1.umi_counts.mtx.gz"]:
            print(n); head(t.extractfile(n).read(), 6)
        b=gzip.decompress(t.extractfile("GSM8448059_1.silicosis.day00.1.cell_annotations.txt.gz").read()).decode()
        print("ncells", len(b.splitlines()))
if which=="wu":
    with tarfile.open(R+"wu2025/GSE273467_RAW.tar") as t:
        for n in ["GSM8428898_Mouselungs_PBS_Vehicle_1_barcodes.tsv.gz","GSM8428898_Mouselungs_PBS_Vehicle_1_features.tsv.gz"]:
            print(n); head(t.extractfile(n).read(), 4)
        for n in t.getnames():
            if "barcodes" in n: print(n, len(gzip.decompress(t.extractfile(n).read()).splitlines()))
if which=="mayr":
    for n in ["GSE207687_Tcf21Labeled_BLEO_metadata.txt.gz","GSE207687_Tcf21Labeled_BLEO_barcodes.txt.gz","GSE207687_Tcf21Labeled_genes.txt.gz"]:
        print(n); head(open(R+"mayr2024/"+n,"rb").read(),4)
    for s in ["PBS","BLEO"]:
        m=pd.read_csv(R+f"mayr2024/GSE207687_Tcf21Labeled_{s}_metadata.txt.gz",sep="\t")
        print(s, m.shape, list(m.columns))
        for c in m.columns:
            if m[c].nunique()<60: print("  ",c, m[c].value_counts().to_dict())
    with gzip.open(R+"mayr2024/GSE207687_Tcf21Labeled_PBS_raw_counts.mtx.gz","rt") as f:
        for i in range(4): print(f.readline().rstrip())
if which=="tsukui":
    with tarfile.open(R+"tsukui2024/GSE210341_RAW.tar") as t:
        for n in ["GSM6428697_barcodes.tsv.gz","GSM6428697_genes.tsv.gz","GSM6428697_metadata.csv.gz"]:
            print(n); head(t.extractfile(n).read(), 4, 1000)
        m=pd.read_csv(io.BytesIO(t.extractfile("GSM6428697_metadata.csv.gz").read()),compression="gzip",index_col=0)
        print(m.shape, list(m.columns))
        for c in m.columns:
            if m[c].nunique()<80: print("  ",c, m[c].value_counts().to_dict())
        g=pd.read_csv(io.BytesIO(t.extractfile("GSM6428697_genes.tsv.gz").read()),compression="gzip",sep="\t",header=None)
        print(g.shape, g.tail(15).to_string()); print(g[2].value_counts() if g.shape[1]>2 else "")
        f=gzip.GzipFile(fileobj=t.extractfile("GSM6428697_matrix.mtx.gz"))
        for i in range(3): print(f.readline())
if which=="liang":
    with tarfile.open(R+"liang2022/GSE157995_RAW.tar") as t:
        n="GSM4783858_OD0-1.csv.gz"; print(n); head(t.extractfile(n).read(), 3, 300)
        import h5py
        b=t.extractfile("GSM4783865_OD14-1.h5").read()
        h=h5py.File(io.BytesIO(b),"r"); h.visit(print)
        df=pd.read_csv(io.BytesIO(t.extractfile(n).read()),compression="gzip",index_col=0)
        print(df.shape, df.iloc[:3,:3], df.values.max(), (df.values%1!=0).sum())
if which=="moos":
    with tarfile.open(R+"moos2024/GSE247520_processed.tar.gz") as t:
        for m in t: print(m.name, m.size)
