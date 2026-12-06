"""strunz2020: Strunz et al. 2020 (Nat Commun), mouse bleomycin time course, whole-lung Drop-seq, NCBI GEO GSE141259
(raw/strunz2020/GSE141259_WholeLung_{rawcounts.mtx,barcodes,genes,cellinfo}).

Animals: the 28 whole-lung samples, one mouse each (orig.ident muc*): PBS 7 (sacrificed d3-d28: all control, stage
0), bleomycin d3 3, d7 5, d10 3, d14 4, d21 4, d28 2 (stage = day). The release caps most animals at 1,199 cells
(uniform subsample by the authors), which leaves per-animal shares unbiased. The epithelial HighResolution set
(sorted) is not used in the first pass. Author labels: cell.type (40 labels). Region `lung` (whole lung).
"""
import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "strunz2020"
AUTHOR_TO_CLASS = {}


def load():
    import scipy.io
    import scipy.sparse as sp
    m = scipy.io.mmread(str(D / "GSE141259_WholeLung_rawcounts.mtx.gz"))
    bc = pd.read_csv(D / "GSE141259_WholeLung_barcodes.txt.gz", header=None)[0].astype(str).values
    g = pd.read_csv(D / "GSE141259_WholeLung_genes.txt.gz", header=None)[0].astype(str).values
    m = sp.csr_matrix(m.T) if m.shape == (len(g), len(bc)) else sp.csr_matrix(m)
    assert m.shape == (len(bc), len(g)), (m.shape, len(bc), len(g))
    info = pd.read_csv(D / "GSE141259_WholeLung_cellinfo.csv.gz", index_col=0).reindex(bc)
    assert info["orig.ident"].notna().all(), "cells without cellinfo"
    ident = info["identifier"].astype(str)
    treat = ident.str.extract(r"_(PBS|Bleo)_d(\d+)$")
    bleo = treat[0].eq("Bleo")
    obs = pd.DataFrame({
        "donor": "strunz_" + info["orig.ident"].astype(str).values, "sample": ident.values, "region": "lung",
        "disease": np.where(bleo, "bleomycin", "control"), "disease_raw": ident.str.replace(r"^muc\d+_", "", regex=True).values,
        "stage": np.where(bleo, treat[1].astype(float), np.nan),
        "author_cell_type": info["cell.type"].astype(str).values, "species": "mouse", "age_group": "young",
    }, index=bc)
    a = C.finish([m], [obs], [g], "strunz2020")
    C.author_map(obs["author_cell_type"], AUTHOR_TO_CLASS)
    C.summary(a)
    return a
