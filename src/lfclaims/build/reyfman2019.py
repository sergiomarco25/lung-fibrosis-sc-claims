"""reyfman2019: Reyfman et al. 2019 (AJRCCM), Northwestern explant and donor lungs, NCBI GEO GSE122960
(raw/reyfman2019/GSE122960_RAW.tar: one 10x filtered h5 per sample, named <GSM>_<Group>_<nn>_filtered_...h5).

Donors (rule 2026-12-03): 8 donor lungs (control), 4 IPF, 4 other fibrotic ILD (2 SSc-ILD, 1 HP, 1 myositis-ILD:
ILD_other); the single cryobiopsy sample is left out (a biopsy among explants, one patient).
No author cell labels are released: classes come from the engine's marker clustering. No age / sex in GEO.
"""
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "reyfman2019" / "GSE122960_RAW.tar"
AUTHOR_TO_CLASS = {}
GROUP = {"Donor": "control", "IPF": "IPF", "SSc-ILD": "ILD_other", "HP": "ILD_other", "Myositis-ILD": "ILD_other"}


def load():
    import scanpy as sc
    import tempfile
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t, tempfile.TemporaryDirectory() as tmp:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_(.+)_(\d+)_filtered_gene_bc_matrices_h5\.h5$", n)
            if not mm or mm.group(2) not in GROUP:
                continue
            gsm, grp, k = mm.groups()
            t.extract(n, tmp)
            a = sc.read_10x_h5(f"{tmp}/{n}")
            sid = f"{grp}_{k}"
            parts.append(a.X.tocsr())
            genes.append(a.var_names.astype(str).values)
            obs.append(pd.DataFrame({"donor": "reyfman_" + sid, "sample": gsm, "region": "lung",
                                     "disease": GROUP[grp], "disease_raw": grp, "species": "human"},
                                    index=sid + ":" + a.obs_names.astype(str)))
            print(sid, a.n_obs, flush=True)
    a = C.finish(parts, obs, genes, "reyfman2019")
    C.summary(a)
    return a
