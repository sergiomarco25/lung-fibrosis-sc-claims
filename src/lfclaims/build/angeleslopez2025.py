"""angeleslopez2025: Angeles-Lopez et al. 2025, fixed-RNA profiling (10x Flex) of FFPE lung, IPF lower lobe vs healthy,
NCBI GEO GSE283885 (raw/angeleslopez2025/GSE283885_RAW.tar: per sample GSM*_raw_counts_<title>.txt.gz, a dense
genes x cells table of the authors' cells, and a normalized_counts_ twin that is not used;
GSE283885_series_matrix.txt.gz: titles only, no age / sex).

Donors: one sample per donor, donor = the leading tissue code of the title (20095_Healthy_replicate_1 -> 20095,
2020_10_IPF_LL_replicate_6 -> 2020_10); ids "angeleslopez_<code>". 15 donors: 9 Healthy (control), 6 IPF.
Caveat for review: IPF codes 10160 (replicate 1) and 101601 (replicate 2) look alike; nothing in the release says they
are the same patient, so they are kept as two donors.
Disease: "Healthy" -> control, "IPF_LL" (IPF, lower lobe) -> IPF. Region `lung`. Cells: the authors' released cells
(already filtered), no further filter. No author labels released: classes from the engine's marker clustering.
"""
import io
import re
import tarfile

import pandas as pd
import scipy.sparse as sp

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "angeleslopez2025"
AUTHOR_TO_CLASS = {}


def load():
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE283885_RAW.tar") as t:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_raw_counts_((.+?)_(Healthy|IPF_LL)_replicate_\d+)\.txt\.gz$", n)
            if not mm:
                continue
            gsm, title, code, grp = mm.groups()
            df = pd.read_csv(io.BytesIO(t.extractfile(n).read()), sep="\t", index_col=0, compression="gzip")
            df = df[~df.index.duplicated()]
            parts.append(sp.csr_matrix(df.values.T))
            genes.append(df.index.astype(str).values)
            obs.append(pd.DataFrame({
                "donor": "angeleslopez_" + code, "sample": gsm, "region": "lung",
                "disease": "control" if grp == "Healthy" else "IPF", "disease_raw": grp, "species": "human"},
                index=code + ":" + df.columns.astype(str)))
            print(title, df.shape[1], "cells", flush=True)
    a = C.finish(parts, obs, genes, "angeleslopez2025", union=True)
    C.summary(a)  # no author labels: AUTHOR_TO_CLASS stays empty and the engine labels classes by markers
    return a
