import tarfile, gzip, sys, os
R=os.path.expanduser("~/notebooks/lung_fibrosis_claims/raw/")
for d in sys.argv[1:]:
    print("=====", d)
    for f in sorted(os.listdir(R+d)):
        p=R+d+"/"+f
        if f.endswith("series_matrix.txt.gz"):
            for l in gzip.open(p,"rt"):
                if l.startswith(("!Sample_title","!Sample_characteristics","!Sample_source","!Sample_geo_acc","!Sample_description","!Series_title","!Series_overall")):
                    print(l.rstrip()[:1500])
        elif ".tar" in f:
            with tarfile.open(p) as t:
                for m in t.getmembers()[:400]:
                    print("  ", m.name, m.size)
