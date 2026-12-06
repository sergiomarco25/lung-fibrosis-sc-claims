"""liang2022: Liang et al. 2022 (young vs old mice, bleomycin, lung epithelium), 10x, NCBI GEO GSE157995
(raw/liang2022/GSE157995_RAW.tar: per sample <GSM>_<O|Y>D<day>-<n> as a dense genes x cells csv.gz (id, symbol,
barcodes...; day 0 and day 4) or a 10x .h5 (day 14)).

Animals: one library per mouse (title "Old/Young mice day X sample n"): old d0 3, d4 4, d14 3; young d0 3, d4 4,
d14 3 (20). Day 0 mice were not injured: day 0 -> control (stage NaN); day 4 and
day 14 -> bleomycin (stage 4 / 14). age_group: Old -> aged, Young -> young. No author labels in GEO: marker
clustering. Matrices are used as released (filtered barcodes).

SORTED: every library is FACS-sorted Lin- EpCAM+ epithelium, obs `enrichment` = "sorted": the dataset tests gene
claims only, not composition claims.
"""
import io
import re
import tarfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "liang2022" / "GSE157995_RAW.tar"
AUTHOR_TO_CLASS = {}


def _read_h5(b):
    import h5py
    h = h5py.File(io.BytesIO(b), "r")["matrix"]
    shape = tuple(h["shape"][:])
    m = sp.csc_matrix((h["data"][:], h["indices"][:], h["indptr"][:]), shape=shape).T.tocsr()
    bc = np.array([x.decode() for x in h["barcodes"][:]])
    g = np.array([x.decode() for x in h["features/name"][:]])
    return m, bc, g


def load():
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_([OY])D(\d+)-(\d)\.(csv\.gz|h5)$", n)
            if not mm:
                continue
            gsm, age, day, k, ext = mm.groups()
            raw = t.extractfile(n).read()
            if ext == "h5":
                m, b, g = _read_h5(raw)
            else:
                df = pd.read_csv(io.BytesIO(raw), compression="gzip", index_col=0)
                g = df["symbol"].astype(str).values
                b = df.columns[1:].astype(str).values
                m = sp.csr_matrix(df.iloc[:, 1:].values.T.astype(np.float32))
            day = int(day)
            dis = "control" if day == 0 else "bleomycin"
            lib = f"{age}D{day}-{k}"
            parts.append(m)
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": f"liang_{lib}", "sample": gsm, "region": "lung", "disease": dis,
                "disease_raw": f"{'old' if age == 'O' else 'young'}_bleomycin_day{day}",
                "stage": np.nan if day == 0 else float(day), "species": "mouse",
                "age_group": "aged" if age == "O" else "young", "enrichment": "sorted"}, index=lib + ":" + b))
            print(lib, gsm, m.shape[0], "cells", flush=True)
    a = C.finish(parts, obs, genes, "liang2022", union=True)
    C.summary(a)
    print(pd.crosstab(a.obs.groupby("donor").first()["age_group"], a.obs.groupby("donor").first()["stage"].fillna(0)),
          flush=True)
    return a
