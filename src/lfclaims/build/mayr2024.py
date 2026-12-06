"""mayr2024: Mayr et al. 2024 (Eur Respir J, Sfrp1 / transitional fibroblasts), Tcf21-lineage-traced lung mesenchyme,
PBS vs bleomycin day 14, 10x, NCBI GEO GSE207687 (raw/mayr2024/GSE207687_Tcf21Labeled_{PBS,BLEO}_{raw_counts.mtx,
barcodes,metadata}.txt.gz and GSE207687_Tcf21Labeled_genes.txt.gz: cells x genes counts of the authors' QC-passed
cells, one metadata row per cell).

Animals: metadata sample_id Mouse_1..Mouse_4 within each condition (the numbers restart per condition, so animal =
condition x sample_id): PBS 4, bleomycin 4. Each mouse gave two libraries, Tcf21-lineage-positive and -negative sorted
stromal cells (barcode prefix muc178nn); both are summed into the one animal. GEO lists only 3 bleomycin lin+ samples
(Mouse 3 libraries muc17855/56 are in the processed matrix but not in the GEO sample list) and has PBS/Bleo
characteristics swapped for two samples; the processed metadata (condition) is used. disease: PBS -> control (stage
NaN), Bleo -> bleomycin stage 14 (paper: day 14 after 3.5 U/kg). Author labels: cell_type (Lipofibroblasts,
Adventitial / Adh7+ / Lgr5-Lgr6 fibroblasts, Transition, Spp1+ / Cthrc1+ Myofibroblasts, Pericytes, SMCs).

SORTED: every cell is FACS-sorted stromal (Tcf21 lin+ and lin-) mesenchyme in arbitrary lin+/lin- proportions, obs
`enrichment` = "sorted": the dataset tests gene claims only, not composition claims.
Class patch: "Transition" (Sfrp1+ transitional fibroblasts) is unmapped by CLASS_RULES -> Fibroblasts.
"""
import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "mayr2024"
AUTHOR_TO_CLASS = {}


def load():
    import scipy.io
    import scipy.sparse as sp
    genes = pd.read_csv(D / "GSE207687_Tcf21Labeled_genes.txt.gz", header=None)[0].astype(str).values
    parts, obs, gl = [], [], []
    for cond in ["PBS", "BLEO"]:
        m = sp.csr_matrix(scipy.io.mmread(str(D / f"GSE207687_Tcf21Labeled_{cond}_raw_counts.mtx.gz")))
        bc = pd.read_csv(D / f"GSE207687_Tcf21Labeled_{cond}_barcodes.txt.gz", header=None)[0].astype(str).values
        meta = pd.read_csv(D / f"GSE207687_Tcf21Labeled_{cond}_metadata.txt.gz", sep="\t").set_index("Cell_Barcode")
        assert m.shape == (len(bc), len(genes)), (m.shape, len(bc), len(genes))
        meta = meta.reindex(bc)
        assert meta["sample_id"].notna().all(), "cells without metadata"
        bleo = meta["condition"].astype(str).eq("Bleo").values
        animal = meta["condition"].astype(str) + "_" + meta["sample_id"].astype(str)
        parts.append(m)
        gl.append(genes)
        obs.append(pd.DataFrame({
            "donor": ("mayr_" + animal).values, "sample": pd.Index(bc).str.split("_").str[0],
            "region": "lung", "disease": np.where(bleo, "bleomycin", "control"),
            "disease_raw": (meta["condition"].astype(str) + "_lin-" + meta["lineage_label"].astype(str)).values,
            "stage": np.where(bleo, 14.0, np.nan), "author_cell_type": meta["cell_type"].astype(str).values,
            "species": "mouse", "age_group": "unknown", "enrichment": "sorted"}, index=bc))
        print(cond, m.shape[0], "cells;", animal.value_counts().to_dict(), flush=True)
    a = C.finish(parts, obs, gl, "mayr2024")
    C.author_map(a.obs["author_cell_type"], AUTHOR_TO_CLASS)
    AUTHOR_TO_CLASS["Transition"] = "Fibroblasts"   # Sfrp1+ transitional fibroblasts (not transitional epithelium)
    print("patched AUTHOR_TO_CLASS:", AUTHOR_TO_CLASS, flush=True)
    C.summary(a)
    return a
