"""serezani2026: Serezani et al. 2026, CITE-seq of lung T cells in IPF, other ILD and non-diseased lungs, NCBI GEO
GSE326573 (raw/serezani2026/GSE326573_RAW.tar: one 10x filtered h5 per RNA library, GSM*_<run>_AS<n>_filtered_feature_bc_
matrix.h5, holding Gene Expression and 15 TotalSeq-C antibodies; GSE326573_series_matrix.txt.gz: titles, batch).

SORTED: every library is of CD3+ T cells sorted from lung (series "cell type: CD3+ T cell"). obs `enrichment` =
"sorted" for every cell, so the engine treats the dataset as sorted cells (composition here is not tissue composition).
Only the RNA (Gene Expression) features are used; the antibody counts are left out.
Donors (rule 2026-12-03): donor = the series title without "_RNA" and without a trailing a/b, so IPF_1a / IPF_1b,
CTD-ILD_2a / 2b and CTD-ILD_3a / 3b (two libraries of one patient) are one donor each; ids "serezani_<title>".
The h5 of GSM9634837 is titled "non-diseased control_9_RNA" but typed ADT in the series (swapped with GSM9634838);
its h5 holds gene expression and is used.
Disease: non-diseased control -> control; IPF -> IPF; CTD-ILD, IPAF, NSIP -> ILD_other. Region `lung`.
No age / sex released. Cells: the 10x filtered (cell-called) matrices, no further filter.
Labels (rule 2026-12-03, for review): no author cell labels are released; the sort gate is the label: every cell is
author_cell_type "CD3+ sorted" -> T cells. (Marker clustering alone split these cells into T 48%, NK 46% (cytotoxic
NKG7 / GNLY T cells), Dendritic 4% (CCR7+ naive T) and Monocytes 1%: label agreement 0.62.)
"""
import io
import re
import tarfile

import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C
from lfclaims.build import _geo as G

D = RAW / "serezani2026"
AUTHOR_TO_CLASS = {}
DISEASE = {"non-diseased control": "control", "IPF": "IPF", "CTD-ILD": "ILD_other", "IPAF": "ILD_other",
           "NSIP": "ILD_other"}


def load():
    s = G.series_table(D / "GSE326573_series_matrix.txt.gz").set_index("geo_accession")
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE326573_RAW.tar") as t:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_(.+)_filtered_feature_bc_matrix\.h5$", n)
            if not mm:
                continue
            gsm, lib = mm.groups()
            title = s.loc[gsm, "title"]
            unit = re.sub(r"_(RNA|ADT)$", "", title)
            donor = re.sub(r"(_\d+)[ab]$", r"\1", unit)
            grp = re.sub(r"_\d+[ab]?$", "", unit)
            m, b, g, _, _ = G.read_10x_h5(io.BytesIO(t.extractfile(n).read()))
            parts.append(m)
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": "serezani_" + donor.replace(" ", "_"), "sample": f"{gsm}_{lib}", "region": "lung",
                "disease": DISEASE[grp], "disease_raw": grp, "species": "human", "enrichment": "sorted", "author_cell_type": "CD3+ sorted",
                "batch": s.loc[gsm].get("batch", "")}, index=f"{lib}:" + b))
            print(gsm, lib, title, "->", donor, m.shape[0], "cells", flush=True)
    a = C.finish(parts, obs, genes, "serezani2026", union=True)
    AUTHOR_TO_CLASS.clear()
    AUTHOR_TO_CLASS["CD3+ sorted"] = "T cells"  # the sort gate as label (CLASS_RULES has no rule for it)
    print("AUTHOR_TO_CLASS:", AUTHOR_TO_CLASS, flush=True)
    C.summary(a)
    return a
