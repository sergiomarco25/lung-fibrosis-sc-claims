"""Inspect raw files of the human expansion datasets (listing only; run with python -I)."""
import gzip
import sys
import tarfile
from pathlib import Path

R = Path.home() / "notebooks/lung_fibrosis_claims/raw"


def series(d):
    for f in sorted((R / d).glob("*series_matrix.txt.gz")):
        print("##", f.name)
        with gzip.open(f, "rt", errors="replace") as h:
            for line in h:
                if line.startswith(("!Sample_title", "!Sample_geo_accession", "!Sample_characteristics", "!Sample_source_name", "!Sample_description", "!Sample_supplementary_file_1")):
                    print(line.rstrip()[:3000])


def tarlist(p):
    with tarfile.open(p) as t:
        for m in t.getmembers():
            print(m.name, m.size)


for d in sys.argv[1:]:
    print("=====", d)
    series(d)
    for p in sorted((R / d).glob("*.tar")):
        tarlist(p)
