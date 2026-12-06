"""pittsburgh: the Pittsburgh lung bank releases valenzi2023 (GSE214085, IPF and controls) and zhou2024 (GSE244781,
SSc explants, IPAH and controls) as one cohort (decision 2026-12-03). The two releases contain the same 8 control
libraries (SC45, SC56, SC156, SC313, SC315, SC323, SC333, SC334, same core codes); tested as two datasets they would
count those donors twice. Here the shared libraries are taken once (from zhou2024) and the rest of each release added.
Donor = bank core code (lobes of one explant are one donor), as in both component loaders; cells, disease rules and
cell calls are those of lfclaims.build.valenzi2023 and lfclaims.build.zhou2024. Genes: those in both releases.
Expected: IPF 7, ILD_other (SSc) 12, control 14, other (IPAH) 3 donors. Morse 2019 used the same bank (SCxx codes).
No author labels: classes from the engine's marker clustering.
"""
import anndata as ad
import pandas as pd

from lfclaims.build import _common as C
from lfclaims.build import valenzi2023 as V
from lfclaims.build import zhou2024 as Z

AUTHOR_TO_CLASS = {}
SHARED = {"SC45", "SC56", "SC156", "SC313", "SC315", "SC323", "SC333", "SC334"}


def _lib(s):
    return pd.Series(s, dtype=str).str.extract(r"(SC\d+)", expand=False).values


def load():
    v, z = V.load(), Z.load()
    lv, lz = _lib(v.obs["sample"]), _lib(z.obs["sample"])
    assert SHARED <= set(lv) and SHARED <= set(lz), (sorted(SHARED - set(lv)), sorted(SHARED - set(lz)))
    v = v[~pd.Series(lv).isin(SHARED).values].copy()
    for a, src in ((v, "valenzi2023"), (z, "zhou2024")):
        a.obs["release"] = src
        a.obs["donor"] = "pitt_" + a.obs["donor"].astype(str).str.split("_", n=1).str[1]
    a = ad.concat([v, z], join="inner", merge="same")
    a.obs["dataset"] = "pittsburgh"
    a.obs_names_make_unique()
    d = a.obs.groupby("donor", observed=True)["disease"].nunique()
    assert (d == 1).all(), d[d > 1]
    C.author_map(a.obs["author_cell_type"], AUTHOR_TO_CLASS)
    C.summary(a)
    return a
