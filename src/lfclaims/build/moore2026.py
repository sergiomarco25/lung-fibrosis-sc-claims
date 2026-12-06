"""moore2026: Moore et al. 2026 (Front Immunol), bronchoalveolar lavage cells of progressive and non-progressive
pulmonary sarcoidosis and healthy controls, NCBI GEO GSE288459 (raw/moore2026/GSE288459_RAW.tar: one Cell Ranger
filtered matrix triplet per sample, <GSM>_S<1..16>_{barcodes,features,matrix}; GSE288459_series_matrix.txt.gz:
diagnosis SarcP / SarcNP / Control, age, sex per GSM).

Donors (rule 2026-12-03): one BAL sample per person, 16 donors: 12 sarcoidosis (6 progressive, 6 non-progressive) and
4 controls. Sarcoidosis -> disease "other" (a granulomatous ILD, outside the fibrotic-ILD contrasts, as natri2024's
sarcoidosis); disease_raw keeps the progression group. region BAL. Age and sex from GEO.
Cells: the released filtered matrices, then the field's cell rule for blood and BAL loaders (UMI >= 500, genes >= 200,
mitochondrial reads < 20%). The authors' Seurat object (Rdata on GEO) was not downloaded: no author labels
(author_cell_type "unknown"), classes come from the engine's marker clustering.
"""
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C
from lfclaims.build.unterman2024 import qc, series_matrix

D = RAW / "moore2026"
AUTHOR_TO_CLASS = {}
GROUP = {"SarcP": ("other", "Progressive sarcoidosis"), "SarcNP": ("other", "Non-progressive sarcoidosis"),
         "Control": ("control", "Control")}


def load():
    meta = series_matrix(D / "GSE288459_series_matrix.txt.gz")
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE288459_RAW.tar") as t:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_(S\d+)_matrix\.mtx\.gz$", n)
            if not mm:
                continue
            gsm, sid = mm.groups()
            m, b, g = C.read_mtx_triplet(lambda k: t.extractfile(
                f"{gsm}_{sid}_{k}.{'mtx' if k == 'matrix' else 'tsv'}.gz").read())
            r = meta.loc[gsm]
            dis, raw = GROUP[r["diagnosis"]]
            keep = qc(m, g)
            parts.append(m[np.where(keep)[0]])
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": "moore_" + sid, "sample": gsm, "region": "BAL", "disease": dis, "disease_raw": raw,
                "sex": r["Sex"].lower(), "age": float(r["age"]), "species": "human"}, index=sid + ":" + b[keep]))
            print(sid, raw, f"{keep.sum()} of {len(b)} cells pass", flush=True)
    a = C.finish(parts, obs, genes, "moore2026")
    C.summary(a)
    print(a.obs.groupby("donor", observed=True).first().disease_raw.value_counts(), flush=True)
    return a
