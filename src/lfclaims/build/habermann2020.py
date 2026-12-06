"""habermann2020: Habermann et al. 2020 (Sci Adv), Vanderbilt / TGen (NTI) explant, biopsy and donor lungs, NCBI GEO
GSE135893 (raw/habermann2020/GSE135893_matrix.mtx.gz genes x cells, GSE135893_genes.tsv.gz, GSE135893_barcodes.tsv.gz;
GSE135893_IPF_metadata.csv.gz: per cell orig.ident, Diagnosis, Sample_Name, Sample_Source, population, celltype).

DEPENDENT COHORT: these donors are inside natri2024 (Natri 2024 holds them as study Habermann_2020). This loader is for
checking the authors' own labels (celltype) and Habermann claims in the authors' own release; it is not an independent
replication cohort and must not be counted as one next to natri2024.
Cells: only the cells in the authors' metadata (their QC-passed cells). Donors: donor = Sample_Name, so the two
libraries of one patient (VUILD59-1 / -2, VUILD60, 61, 62) are one donor; ids "habermann_<Sample_Name>".
Disease (as natri2024): IPF -> IPF; Control -> control; NSIP, cHP, ILD (unclassified) -> ILD_other; Sarcoidosis ->
other (outside the fibrotic-ILD contrasts). Region `lung`. No age / sex in the release.
Author labels: celltype (31 labels), mapped by lfclaims.build._common rules with patches (PATCH below).
"""

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "habermann2020"
AUTHOR_TO_CLASS = {}
DISEASE = {"IPF": "IPF", "Control": "control", "NSIP": "ILD_other", "cHP": "ILD_other", "ILD": "ILD_other",
           "Sarcoidosis": "other"}
PATCH = {"MUC5AC+ High": "Secretory"}  # MUC5AC-high secretory cells: CLASS_RULES has muc5b but not muc5ac


def load():
    meta = pd.read_csv(D / "GSE135893_IPF_metadata.csv.gz", index_col=0)
    unknown = sorted(set(meta["Diagnosis"].astype(str)) - set(DISEASE))
    assert not unknown, f"Diagnosis values without a rule: {unknown}"
    m, b, g = C.read_mtx_triplet(lambda k: (D / {"matrix": "GSE135893_matrix.mtx.gz",
                                                 "barcodes": "GSE135893_barcodes.tsv.gz",
                                                 "features": "GSE135893_genes.tsv.gz"}[k]).read_bytes())
    keep = np.isin(b, meta.index.astype(str))
    print(f"{len(b)} barcodes in the matrix, {keep.sum()} in the metadata ({len(meta)} metadata rows)", flush=True)
    mm = meta.loc[b[keep]]
    dx = mm["Diagnosis"].astype(str)
    obs = pd.DataFrame({
        "donor": "habermann_" + mm["Sample_Name"].astype(str).values, "sample": mm["orig.ident"].astype(str).values,
        "region": "lung", "disease": dx.map(DISEASE).values, "disease_raw": dx.values,
        "author_cell_type": mm["celltype"].astype(str).values, "species": "human",
        "source": mm["Sample_Source"].astype(str).values}, index=b[keep])
    a = C.finish([m[np.where(keep)[0]]], [obs], [g], "habermann2020")
    C.author_map(a.obs["author_cell_type"], AUTHOR_TO_CLASS)
    AUTHOR_TO_CLASS.update({k: v for k, v in PATCH.items() if k in set(a.obs["author_cell_type"])})
    print("patched:", PATCH, flush=True)
    C.summary(a)
    return a
