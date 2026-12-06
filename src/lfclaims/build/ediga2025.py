"""ediga2025: Ediga et al. 2025, single-nucleus RNA of IPF and control lungs, NCBI GEO GSE279404
(raw/ediga2025/GSE279404_RAW.tar: one <GSM>_<sample>_filtered_feature_bc_matrix.tar.gz per sample;
GSE279404_All_metadata.csv.gz: per-nucleus condition, sample, Classification (Singlet / Doublet), Cell_Type).

Donors (rule 2026-12-03): every sample with author metadata (18 IPF, 11 controls in GEO); nuclei kept only when the
authors' metadata lists them as Singlet. No age / sex released. Author labels: Cell_Type.
"""
import io
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "ediga2025"
AUTHOR_TO_CLASS = {}


def load():
    meta = pd.read_csv(D / "GSE279404_All_metadata.csv.gz", index_col=0)
    meta["bc"] = meta.index.astype(str).str.extract(r"([ACGT]{16}-\d)$")[0].values
    meta = meta[meta["Classification"].astype(str).eq("Singlet")]
    print("metadata samples:", sorted(meta["sample"].astype(str).unique()), flush=True)
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE279404_RAW.tar") as t:
        for n in sorted(t.getnames()):
            sid = re.match(r"^GSM\d+_(.+)_filtered_feature_bc_matrix\.tar\.gz$", n).group(1)
            inner = tarfile.open(fileobj=io.BytesIO(t.extractfile(n).read()))
            files = {re.sub(r"\.gz$", "", f.split("/")[-1]).split(".")[0]: f for f in inner.getnames() if f.endswith("gz")}
            m, b, g = C.read_mtx_triplet(lambda k: inner.extractfile(files[k if k in files else "genes"]).read())
            mm = meta[meta["sample"].astype(str).eq(sid)].drop_duplicates("bc").set_index("bc")
            keep = np.isin(b, mm.index)
            if not keep.any():
                print(f"{sid}: no nuclei matched the metadata; skipped", flush=True)
                continue
            mm = mm.loc[b[keep]]
            parts.append(m[np.where(keep)[0]])
            genes.append(g)
            cond = mm["condition"].astype(str)
            obs.append(pd.DataFrame({
                "donor": "ediga_" + sid, "sample": sid, "region": "lung",
                "disease": cond.map(lambda x: "IPF" if x.upper() == "IPF" else "control").values,
                "disease_raw": cond.values, "author_cell_type": mm["Cell_Type"].astype(str).values,
                "species": "human"}, index=sid + ":" + b[keep]))
            print(sid, int(keep.sum()), "of", len(b), cond.iloc[0], flush=True)
    a = C.finish(parts, obs, genes, "ediga2025")
    C.author_map(a.obs["author_cell_type"], AUTHOR_TO_CLASS)
    C.summary(a)
    return a
