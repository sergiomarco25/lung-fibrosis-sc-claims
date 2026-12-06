"""derooij2023: de Rooij et al. 2023, single-nucleus RNA of IPF explants, autopsy controls and COVID-19 autopsy lungs,
NCBI GEO GSE159585 (raw/derooij2023/GSE159585_snRNAseq_raw_counts.csv.gz: dense genes x nuclei counts;
GSE159585_snRNAseq_metadata.csv.gz, ";"-separated: nucleus, sample_ID, patient_ID, condition, cellType, subcluster;
GSE159585-GPL24676 series matrix: condition and sample type (autopsy / explant), no age or sex).

Donors: one sample per patient, donor = patient_ID (ids "derooij_IPF1", "derooij_Non-COV1"). Kept: 6 IPF
(explants) and 12 non-COVID controls (autopsy lungs). Excluded: the 7 COVID-19 autopsy lungs (not a fibrosis contrast;
proposal 2026-12-03). Disease: IPF -> IPF, control -> control. Region `lung`. No age / sex released.
Caveat: controls are autopsy lungs, cases explants (a tissue-source confounder). Nuclei: the authors' released nuclei.
Author labels: subcluster (63 labels), mapped by lfclaims.build._common rules with patches (see PATCH below).
"""
import gzip

import numpy as np
import pandas as pd
import scipy.sparse as sp

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "derooij2023"
AUTHOR_TO_CLASS = {}
DISEASE = {"IPF": "IPF", "control": "control"}
# Labels CLASS_RULES misses or misplaces (cDC_type_1 / _2 match the AT1 / AT2 "type 1 / 2" rule)
PATCH = {"cap_1": "Endothelial", "cap_2": "Endothelial", "cap_CX3CL1": "Endothelial", "cap_PB": "Endothelial",
         "large_vessel": "Endothelial", "macro_alveolar": "Macrophages", "macro_alveolar_SPP1": "Macrophages",
         "macro_HS3ST2": "Macrophages", "cDC_type_1": "Dendritic cells", "cDC_type_2": "Dendritic cells",
         "migDC": "Dendritic cells"}


def load():
    meta = pd.read_csv(D / "GSE159585_snRNAseq_metadata.csv.gz", sep=";", index_col=0)
    meta.index = meta.index.astype(str)
    keepmeta = meta[meta["condition"].isin(list(DISEASE))]
    print("conditions:", meta["condition"].value_counts().to_dict(), flush=True)
    with gzip.open(D / "GSE159585_snRNAseq_raw_counts.csv.gz", "rt") as h:
        header = h.readline().rstrip("\n").split(",")
    cells = pd.Index([x.strip('"') for x in header[1:]])
    cols = np.where(cells.isin(keepmeta.index))[0]
    print(f"{len(cells)} nuclei in the matrix, {len(cols)} kept", flush=True)
    blocks, genes = [], []
    reader = pd.read_csv(D / "GSE159585_snRNAseq_raw_counts.csv.gz", index_col=0, chunksize=1000,
                         usecols=[0] + list(cols + 1), dtype={c: np.int32 for c in cells[cols]})
    for ch in reader:
        blocks.append(sp.csr_matrix(ch.values.T.astype(np.float32)))
        genes.extend(ch.index.astype(str))
        print("genes read:", len(genes), flush=True)
    X = sp.hstack(blocks, format="csr")
    bc = cells[cols]
    mm = keepmeta.loc[bc]
    obs = pd.DataFrame({
        "donor": "derooij_" + mm["patient_ID"].astype(str).values, "sample": mm["sample_ID"].astype(str).values,
        "region": "lung", "disease": mm["condition"].map(DISEASE).values, "disease_raw": mm["condition"].values,
        "author_cell_type": mm["subcluster"].astype(str).values, "species": "human",
        "compartment": mm["cellType"].astype(str).values}, index=bc)
    a = C.finish([X], [obs], [genes], "derooij2023")
    C.author_map(a.obs["author_cell_type"], AUTHOR_TO_CLASS)
    AUTHOR_TO_CLASS.update(PATCH)
    print("patched:", PATCH, flush=True)
    C.summary(a)
    return a
