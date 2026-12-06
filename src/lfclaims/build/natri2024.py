"""natri2024: Natri et al. 2024 (Nat Genet), Vanderbilt / TGen ILD cohort, CELLxGENE collection 07e12576
(raw/natri2024/c3d9262e-0dc5-4eca-bf20-56e6d96d0306.h5ad; raw counts in raw/X, Ensembl ids, symbols in feature_name).

Donors: all 119 donor_id of the release, including the Habermann 2020 donors (study == Habermann_2020; this release
holds them as part of the cohort), so Habermann claims tested here are tested in their own source cohort.
Disease (decision 2026-12-03, for review): Diagnosis IPF -> IPF; Control -> control; ILD, NSIP, IPAF, CTD-ILD, ILD/HP, cHP /
HP -> ILD_other; Sarcoidosis and CWP (coal workers' pneumoconiosis) -> other (not in the fibrotic-ILD contrasts).
Region: every sample is `lung`. More- and less-fibrotic samples of one donor are summed into one donor unit, so cases
and controls share a region; the grade is kept in obs `sample_type`.
Author labels: manual_annotation_1 (43 labels), mapped to classes by lfclaims.build._common rules.
"""
import re

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

H5 = RAW / "natri2024" / "c3d9262e-0dc5-4eca-bf20-56e6d96d0306.h5ad"
AUTHOR_TO_CLASS = {}
DISEASE = {"IPF": "IPF", "Control": "control", "ILD": "ILD_other", "NSIP": "ILD_other", "IPAF": "ILD_other",
           "CTD-ILD": "ILD_other", "cHP": "ILD_other", "HP": "ILD_other", "ILD/HP": "ILD_other", "Sarcoidosis": "other", "CWP": "other"}


def load():
    import anndata as ad
    from oktopy import h5io

    o = h5io.read_df(H5, "obs")
    var = h5io.read_df(H5, "raw/var")
    X = h5io.read_csr(H5, key="raw/X")
    dx = o["Diagnosis"].astype(str)
    unknown = sorted(set(dx) - set(DISEASE))
    assert not unknown, f"Diagnosis values without a rule: {unknown}"
    age = o["development_stage"].astype(str).str.extract(r"(\d+)-year")[0].astype(float)
    obs = pd.DataFrame({
        "donor": o["donor_id"].astype(str).values, "sample": o["sample_name"].astype(str).values, "region": "lung",
        "disease": dx.map(DISEASE).values, "disease_raw": dx.values,
        "sex": o["sex"].astype(str).values, "age": age.values, "pmi": np.nan, "stage": np.nan,
        "author_cell_type": o["manual_annotation_1"].astype(str).values,
        "species": "human", "age_group": "unknown", "smoking": o["Tobacco"].astype(str).values,
        "sample_type": o["Sample_Type"].astype(str).values, "study": o["study"].astype(str).values,
    }, index=o.index.astype(str))
    sym = var["feature_name"].astype(str).values if "feature_name" in var else var.index.astype(str).values
    X.data = np.rint(X.data).astype(np.float32)
    obs["dataset"] = "natri2024"
    a = ad.AnnData(X, obs=obs, var=pd.DataFrame(index=pd.Index(sym)))
    a.var_names_make_unique()
    C.author_map(obs["author_cell_type"], AUTHOR_TO_CLASS)
    C.summary(a)
    return a
