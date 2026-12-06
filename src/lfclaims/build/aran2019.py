"""aran2019: Aran et al. 2019 (Nat Immunol), mouse (129S1) bleomycin day 14 vs water, whole-lung Drop-seq, NCBI GEO
GSE111664 (raw/aran2019/GSE111664_RAW.tar: one dense digital gene expression table per run, genes x cells).

Animals: Control_1 .. Control_6 (Control_1_1 and Control_1_2 are two runs of mouse 1, pooled as one animal),
Bleo_1 .. Bleo_3. Controls (water) -> control; bleomycin stage 14. No author labels in GEO: marker clustering.
"""
import io
import re
import tarfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "aran2019" / "GSE111664_RAW.tar"
AUTHOR_TO_CLASS = {}


def load():
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_(Control|Bleo)_(\d+)(?:_(\d+))?_Mouse", n)
            if not mm:
                continue
            gsm, grp, k, run = mm.groups()
            df = pd.read_csv(io.BytesIO(C._gunzip(t.extractfile(n).read())), sep="\t", index_col=0)
            m = sp.csr_matrix(df.values.T.astype(np.float32))
            dis = "bleomycin" if grp == "Bleo" else "control"
            animal = f"aran_{grp}_{k}"
            parts.append(m)
            genes.append(df.index.astype(str).values)
            obs.append(pd.DataFrame({"donor": animal, "sample": gsm, "region": "lung", "disease": dis,
                                     "disease_raw": "water" if dis == "control" else "bleomycin",
                                     "stage": 14.0 if dis == "bleomycin" else np.nan, "species": "mouse",
                                     "age_group": "young"}, index=gsm + ":" + df.columns.astype(str)))
            print(animal, gsm, m.shape[0], "cells", flush=True)
    a = C.finish(parts, obs, genes, "aran2019", union=True)
    C.summary(a)
    return a
