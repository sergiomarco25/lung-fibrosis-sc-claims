"""peyser2019: Peyser et al. 2019 (AJRCMB), mouse oropharyngeal bleomycin with or without nintedanib, day 11, NCBI GEO
GSE129605 (raw/peyser2019/GSE129605_RAW.tar: one 10x matrix per mouse, <GSM>_<group>.<id>_{barcodes,genes,matrix}).

Animals: saline 4 (control), bleomycin 4, bleomycin + nintedanib 3 (bleomycin_nintedanib); one library per mouse.
Stage: day 11 for both bleomycin groups. No author labels released: classes from marker clustering. The paper profiled
lung fibroblasts (the cell numbers per library are printed; a fibroblast-enriched release is a sorted dataset, see
EFFORT.md).
"""
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "peyser2019" / "GSE129605_RAW.tar"
AUTHOR_TO_CLASS = {}
GROUP = {"saline": "control", "bleomycin": "bleomycin", "nintedanib": "bleomycin_nintedanib"}


def load():
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t:
        names = t.getnames()
        samples = sorted({re.match(r"^(GSM\d+_(\w+)\.(\d+))_matrix\.mtx\.gz$", n).groups()
                          for n in names if n.endswith("_matrix.mtx.gz")})
        for pre, grp, mid in samples:
            kind = {"matrix": "matrix.mtx.gz", "barcodes": "barcodes.tsv.gz", "features": "genes.tsv.gz"}
            m, b, g = C.read_mtx_triplet(lambda k: t.extractfile(f"{pre}_{kind[k]}").read())
            dis = GROUP[grp]
            parts.append(m)
            genes.append(g)
            obs.append(pd.DataFrame({"donor": f"peyser_{mid}", "sample": pre, "region": "lung", "disease": dis,
                                     "disease_raw": grp, "stage": np.nan if dis == "control" else 11.0,
                                     "species": "mouse", "age_group": "young"}, index=mid + ":" + b))
            print(grp, mid, m.shape[0], "cells", flush=True)
    a = C.finish(parts, obs, genes, "peyser2019")
    C.summary(a)
    return a
