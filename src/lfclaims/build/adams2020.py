"""adams2020: Adams et al. 2020 (Sci Adv), Yale / Pittsburgh explant and donor lungs, NCBI GEO GSE136831
(raw/adams2020: RawCounts_Sparse.mtx.gz genes x cells, AllCells.GeneIDs, AllCells.cellBarcodes,
AllCells.Samples.CellType.MetadataTable with Disease_Identity, Subject_Identity, Manuscript_Identity).

Donors: all 78 subjects (32 IPF, 28 control, 18 COPD). The release has no age or sex per subject (NaN / unknown).
Disease: IPF -> IPF, Control -> control, COPD -> COPD. Region `lung` (distal parenchyma).
Author labels: Manuscript_Identity (39 labels; Multiplet excluded).
"""
import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "adams2020"
AUTHOR_TO_CLASS = {}


def load():
    import scipy.io
    import scipy.sparse as sp

    genes = pd.read_csv(D / "GSE136831_AllCells.GeneIDs.txt.gz", sep="\t")
    bc = pd.read_csv(D / "GSE136831_AllCells.cellBarcodes.txt.gz", sep="\t", header=None)[0].astype(str)
    meta = pd.read_csv(D / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t")
    print("gene table columns:", list(genes.columns), flush=True)
    m = scipy.io.mmread(str(D / "GSE136831_RawCounts_Sparse.mtx.gz"))
    m = sp.csr_matrix(m.T)
    assert m.shape == (len(bc), len(genes)), (m.shape, len(bc), len(genes))
    meta = meta.set_index("CellBarcode_Identity").reindex(bc.values)
    assert meta["Subject_Identity"].notna().all(), "cells without metadata"
    dx = meta["Disease_Identity"].astype(str)
    obs = pd.DataFrame({
        "donor": "adams_" + meta["Subject_Identity"].astype(str).values,
        "sample": meta["Library_Identity"].astype(str).values, "region": "lung",
        "disease": dx.map({"IPF": "IPF", "Control": "control", "COPD": "COPD"}).values, "disease_raw": dx.values,
        "author_cell_type": meta["Manuscript_Identity"].astype(str).values, "species": "human",
    }, index=bc.values)
    sym_col = [c for c in genes.columns if "HGNC" in c or "symbol" in c.lower()]
    sym = genes[sym_col[0] if sym_col else genes.columns[-1]].astype(str).values
    a = C.finish([m], [obs], [sym], "adams2020")
    C.author_map(obs["author_cell_type"], AUTHOR_TO_CLASS)
    C.summary(a)
    return a
