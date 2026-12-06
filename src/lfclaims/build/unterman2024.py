"""unterman2024: Unterman et al. 2024 (AJRCCM), peripheral blood mononuclear cells of progressive and stable IPF and
controls (New Haven), NCBI GEO GSE233844 (raw/unterman2024/GSE233844_RAW.tar: one Cell Ranger filtered matrix
triplet per sample, <GSM>_<P01..P12 | S14..S26 | C27..C40>_{barcodes,features,matrix}; GSE233844_series_matrix.txt.gz:
group assignment, age, sex, smoking per GSM).

Donors (rule 2026-12-03): one sample per person, 38 donors: 25 IPF (12 progressive, 13 stable: disease IPF,
disease_raw keeps the progression group) and 13 controls. region blood. Age, sex and smoking (Ever / Never) from GEO.
Cells: the released filtered matrices, then the field's cell rule for blood and BAL loaders (UMI >= 500, genes >= 200,
mitochondrial reads < 20%). No author cell labels are released (author_cell_type "unknown"): classes come from the
engine's marker clustering.
Caveat: the same Yale group's Zhao 2024 New Haven PBMC (zhao2024) may include some of these patients; GEO gives no
link between the two series, so the datasets are treated as independent.
"""
import gzip
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "unterman2024"
AUTHOR_TO_CLASS = {}
GROUP = {"Progressive IPF": "IPF", "Stable IPF": "IPF", "Control": "control"}


def series_matrix(path):
    """GEO series matrix -> DataFrame indexed by GSM, one column per characteristic key (plus title)."""
    rows = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(("!Sample_geo_accession", "!Sample_title", "!Sample_characteristics_ch1")):
                k, *v = line.rstrip("\n").split("\t")
                v = [x.strip('"') for x in v]
                if k == "!Sample_characteristics_ch1":
                    key = v[0].split(": ", 1)[0]
                    rows[key] = [x.split(": ", 1)[1] if ": " in x else x for x in v]
                else:
                    rows[k[8:]] = v
    return pd.DataFrame(rows).set_index("geo_accession")


def qc(m, genes):
    """The field's cell rule for blood / BAL: UMI >= 500, genes >= 200, mitochondrial reads < 20%."""
    umi = np.asarray(m.sum(axis=1)).ravel()
    ng = np.diff(m.indptr)
    mt = np.asarray(m[:, np.where(pd.Index(genes).str.startswith("MT-"))[0]].sum(axis=1)).ravel()
    return (umi >= 500) & (ng >= 200) & (mt < 0.2 * np.maximum(umi, 1))


def load():
    meta = series_matrix(D / "GSE233844_series_matrix.txt.gz")
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE233844_RAW.tar") as t:
        names = t.getnames()
        for n in sorted(names):
            mm = re.match(r"^(GSM\d+)_([PSC]\d+)_matrix\.mtx\.gz$", n)
            if not mm:
                continue
            gsm, sid = mm.groups()
            m, b, g = C.read_mtx_triplet(lambda k: t.extractfile(
                f"{gsm}_{sid}_{k}.{'mtx' if k == 'matrix' else 'tsv'}.gz").read())
            r = meta.loc[gsm]
            grp = r["group assignment"]
            keep = qc(m, g)
            parts.append(m[np.where(keep)[0]])
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": "unterman_" + sid, "sample": gsm, "region": "blood", "disease": GROUP[grp],
                "disease_raw": grp, "sex": r["Sex"].lower(), "age": float(r["age (years)"]),
                "smoking": r["smoking"].lower(), "species": "human"}, index=sid + ":" + b[keep]))
            print(sid, grp, f"{keep.sum()} of {len(b)} cells pass", flush=True)
    a = C.finish(parts, obs, genes, "unterman2024")
    C.summary(a)
    print(a.obs.groupby("donor", observed=True).first().disease_raw.value_counts(), flush=True)
    return a
