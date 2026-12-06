"""valenzi2023: Valenzi et al. 2023, Pittsburgh IPF and control lungs, NCBI GEO GSE214085
(raw/valenzi2023/GSM*_SC<nn>raw_feature_bc_matrix.h5: one raw (unfiltered) 10x matrix per scRNA library, 18 libraries;
GSE214085-GPL18573 / -GPL24676 series matrices: disease state, age, sex, corecode, lungsection per library).
The 5 scATAC libraries of the series were not downloaded.

Donors (rule 2026-12-03): donor = the tissue-bank corecode, so the two lobes (upper / lower) of one explant are one
donor: IPF 5/6 (2017-067-LT), IPF 7/8 (2017-100-LT) and IPF 9/10 (2017-126-LT). 18 libraries -> 15 donors:
7 IPF, 8 controls (the series names 10 IPF "samples", which are lobes). Donor ids: "valenzi_<corecode>".
Disease: "IPF" -> IPF, "Normal" -> control (donor lungs not used for transplant, "-CORE"). Region `lung`.
Age and sex from the series matrix.
Cells: only raw droplet matrices are released; cells called by lfclaims.build._geo.call_cells (>= 500 UMIs,
>= 200 genes, < 20% mitochondrial UMIs). Some control libraries were 50% CD45 / EPCAM depleted (series "depletions");
kept, recorded in obs `depletion`. No author labels released: classes from the engine's marker clustering.
Shared bank: the Pittsburgh lung bank (SC library codes, corecodes) recurs in zhou2024 (libraries SC45, SC56, SC156,
SC313, SC315, SC323, SC333, SC334 are the same libraries there) and in Morse 2019 (SCxx codes). Noted as a shared
bank; not merged.
"""
import re

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C
from lfclaims.build import _geo as G

D = RAW / "valenzi2023"
AUTHOR_TO_CLASS = {}
DISEASE = {"IPF": "IPF", "Normal": "control"}


def load():
    s = G.series_tables(sorted(D.glob("GSE214085-GPL*_series_matrix.txt.gz")))
    s = s.set_index("title")
    parts, obs, genes = [], [], []
    for f in sorted(D.glob("GSM*_SC*raw_feature_bc_matrix.h5")):
        sid = re.match(r"^GSM\d+_(SC\d+)raw_feature_bc_matrix\.h5$", f.name).group(1)
        r = s.loc[sid]
        m, b, g, _, _ = G.read_10x_h5(f)
        keep = G.call_cells(m, g)
        dx = r["disease state"]
        parts.append(m[np.where(keep)[0]])
        genes.append(g)
        obs.append(pd.DataFrame({
            "donor": "valenzi_" + r["corecode"], "sample": sid, "region": "lung",
            "disease": DISEASE[dx], "disease_raw": dx, "sex": r["sex"].lower(), "age": float(r["age"]),
            "species": "human", "lobe": r.get("lungsection", "") or "unknown",
            "depletion": r.get("depletions", "") or "unknown", "protocol": r.get("protocol", "")},
            index=sid + ":" + b[keep]))
        print(sid, r["corecode"], dx, f"{keep.sum()} cells of {len(b)} barcodes", flush=True)
    a = C.finish(parts, obs, genes, "valenzi2023")
    C.summary(a)  # no author labels: AUTHOR_TO_CLASS stays empty and the engine labels classes by markers
    return a
