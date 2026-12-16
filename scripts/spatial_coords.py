"""Cell coordinates of the spatial datasets for the curated design tests (oktopy.designs, claims/design_tests.tsv).

Writes results/spatial/<dataset>.parquet: one row per cell of the harmonised dataset (index = its obs name), columns
x, y (micrometres, the section's own frame) and, where the authors released them, extra per-cell columns. The large
harmonised h5ad is not rewritten (decision 2026-12-11): the coordinates sit beside it and the engine joins them by obs
name.

vannan2025: data/lung_fibrosis_claims/tmp/vannan2025_export/metadata.csv (the R export of the GEO Seurat object, see
src/lfclaims/build/vannan2025.py), keyed by `cell_id` (= the harmonised obs names). x, y = x_centroid, y_centroid (each
core in its own frame; neighbour searches never cross cores). Extra: lumen_id and lumen_rank, the authors' airspace
segmentation and their airspace-remodelling pseudotime (Vannan 2025, Fig. 6 and Methods: 1,747 alveolar airspaces
ranked by the share of transcripts in the healthy alveolar transcript niche T4; checked 2026-12-11: 1,747 lumens carry
a rank, and rank vs the share of T4 cells per lumen gives Spearman -0.98).

blumhagen2026 (CosMx): not written. Its author labels are not released (classes come from marker-labelled clusters and
its transferred states are not usable), so no neighbourhood claim can be tested in it.

Usage (compute node): python scripts/spatial_coords.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy.config import HARMONISED, RESULTS, WORK  # noqa: E402
from oktopy.h5io import read_df  # noqa: E402


def vannan2025():
    md = pd.read_csv(WORK / "tmp" / "vannan2025_export" / "metadata.csv",
                     usecols=["cell_id", "x_centroid", "y_centroid", "lumen_id", "lumen_rank"], low_memory=False)
    md = md.set_index("cell_id")
    names = read_df(HARMONISED / "vannan2025.h5ad").index.astype(str)
    assert md.index.is_unique and set(names) <= set(md.index), "obs names not all in the export"
    out = pd.DataFrame({"x": md.x_centroid.astype(float), "y": md.y_centroid.astype(float),
                        "lumen_id": md.lumen_id.astype(str).where(md.lumen_rank.notna(), ""),
                        "lumen_rank": md.lumen_rank.astype(float)}).reindex(names)
    assert out.x.notna().all() and out.y.notna().all()
    n_lumens = out.loc[out.lumen_rank.notna(), "lumen_id"].nunique()
    print("vannan2025:", len(out), "cells;", int(out.lumen_rank.notna().sum()), "in", n_lumens, "ranked lumens")
    return out


def main():
    d = RESULTS / "spatial"
    d.mkdir(parents=True, exist_ok=True)
    out = vannan2025()
    out.index.name = "obs_name"
    out.to_parquet(d / "vannan2025.parquet")
    print("wrote", d / "vannan2025.parquet")


if __name__ == "__main__":
    main()
