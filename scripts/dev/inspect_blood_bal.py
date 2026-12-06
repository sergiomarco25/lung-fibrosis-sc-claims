import sys, tarfile, gzip, zipfile
from pathlib import Path
R = Path.home()/"notebooks/lung_fibrosis_claims/raw"
for d, tars in [("unterman2024","GSE233844_RAW.tar"),("zhao2024","GSE271789_RAW.tar"),("moore2026","GSE288459_RAW.tar"),("markov2025","GSE303859_RAW.tar")]:
    print("=====", d)
    with tarfile.open(R/d/tars) as t:
        for m in t.getmembers():
            print(m.name, m.size)
    for f in sorted((R/d).glob("*series_matrix*")):
        print("---", f.name)
        for l in gzip.open(f, "rt"):
            if l.startswith(("!Sample_title","!Sample_geo","!Sample_characteristics","!Sample_source","!Sample_description")):
                print(l.rstrip()[:3000])
z = zipfile.ZipFile(R/"zhao2024"/"GSE271789_demuxlet-outputs.zip")
for i in z.infolist(): print(i.filename, i.file_size)
