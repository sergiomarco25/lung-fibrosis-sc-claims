"""tsukui2024: Tsukui et al. 2024 (lung mesenchyme after bleomycin), sorted mesenchymal cells of Scube2-CreER;
Rosa26-tdTomato mice at day 0 / 7 / 14 / 21, 10x 3' v3.1 with CellPlex multiplexing, NCBI GEO GSE210341
(raw/tsukui2024/GSE210341_RAW.tar: GSM6428697_{matrix.mtx,barcodes.tsv,genes.tsv,metadata.csv}.gz, one pooled
matrix of all 12 mice; GSE210341_README_demultiplexing.txt: CMO 301-303 day 0, 304-306 day 7, 307-309 day 14,
310-312 day 21).

Animals: 12 mice, 3 per time point, multiplexed by CellPlex (CMO tags) over 4 lanes. The CMO count matrix is not
released (README: demultiplex from fastq with Cell Ranger multi), so our own hashtag rule cannot be applied; the
authors' per-cell assignment (metadata orig.ident / sample d<day>_<n>, Cell Ranger multi) is used as the animal. The
released matrix contains only assigned cells (50,785 = metadata rows): multiplets and unassigned barcodes are
already out. disease: Day0 (untreated) -> control (stage NaN); bleomycin day 7 / 14 / 21 -> bleomycin, stage = day.
The tdTomato reporter row is dropped. Author cell types live only in the Seurat object (1.5 GB .rds, not read):
author_cell_type "unknown", classes from marker clustering.

SORTED: every cell is a magnetically depleted (CD31-, CD45-, EpCAM-, Ter119-) and FACS-sorted lineage-negative
mesenchymal cell, obs `enrichment` = "sorted": the dataset tests gene claims only, not composition claims.
"""
import io
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "tsukui2024" / "GSE210341_RAW.tar"
AUTHOR_TO_CLASS = {}


def load():
    with tarfile.open(TAR) as t:
        fn = {"matrix": "matrix.mtx", "barcodes": "barcodes.tsv", "features": "genes.tsv"}
        rd = lambda k: t.extractfile(f"GSM6428697_{fn[k]}.gz").read()  # noqa: E731
        m, b, g = C.read_mtx_triplet(rd)
        meta = pd.read_csv(io.BytesIO(t.extractfile("GSM6428697_metadata.csv.gz").read()), compression="gzip",
                           index_col=0)
    assert m.shape == (len(b), len(g)), (m.shape, len(b), len(g))
    meta = meta.reindex(b)
    assert meta["sample"].notna().all(), "cells without the authors' CellPlex assignment"
    keepg = np.where(g != "tdTomato")[0]
    m, g = m[:, keepg], g[keepg]
    day = meta["Day"].astype(str).str.replace("Day", "").astype(float).values
    bleo = meta["treatment"].astype(str).eq("Bleomycin").values
    assert ((day > 0) == bleo).all()
    obs = pd.DataFrame({
        "donor": ("tsukui_" + meta["sample"].astype(str)).values, "sample": meta["sample"].astype(str).values,
        "region": "lung", "disease": np.where(bleo, "bleomycin", "control"),
        "disease_raw": (meta["treatment"].astype(str) + "_" + meta["Day"].astype(str)).values,
        "stage": np.where(bleo, day, np.nan), "species": "mouse", "age_group": "unknown",
        "enrichment": "sorted"}, index=b)
    print(meta["sample"].value_counts().to_dict(), flush=True)
    a = C.finish([m], [obs], [g], "tsukui2024")
    C.summary(a)
    return a
