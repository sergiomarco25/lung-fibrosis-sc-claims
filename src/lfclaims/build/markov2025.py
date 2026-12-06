"""markov2025: Markov et al. 2025 (bioRxiv, SSc-ILD monocyte-derived alveolar macrophages), bronchoalveolar lavage
cells of systemic sclerosis patients and healthy volunteers (Northwestern), NCBI GEO GSE303859
(raw/markov2025/GSE303859_RAW.tar: per library <GSM>_<HV_nn | SSc_nn[-k]>_{filtered,raw}_feature_bc_matrix.h5;
GSE303859_series_matrix.txt.gz: condition, sex, 5-year age band, protocol FACS / no FACS per GSM).

Donors (rule 2026-12-03): library name without its "-k" suffix is the person: SSc_02-1 and SSc_02-2 are two libraries
of one patient (one donor, both libraries summed by the engine). 14 donors: 9 SSc, 5 healthy volunteers (the paper's
other 8 controls, from Duke, are in another series and are not included). SSc -> ILD_other: GEO says only "SSc"; the
study is of SSc-ILD (patients bronchoscoped for ILD), stated here, to review against the paper's table.
age = middle of the GEO 5-year band (e.g. 45-49 -> 47). Extra obs column `protocol` (FACS / no FACS): 10 libraries
went through a FACS step (gate not stated in GEO), 5 did not, and the two groups are unbalanced (4 of 5 controls
unsorted, 8 of 9 SSc patients have a sorted library; SSc_02 has one of each): composition contrasts in this set are
confounded by protocol.
Genes: HV_13 was counted with a combined GRCh38 2020-A + SARS-CoV-2 reference (SARS2 features dropped, "GRCh38_" prefix
stripped), the rest with GRCh38 3.0.0: the matrix is the union of both gene lists (zeros where a reference lacks a
gene; mostly renamed lncRNAs).
Cells: the Cell Ranger filtered h5 (gene expression features only), then the field's cell rule for blood and BAL
loaders (UMI >= 500, genes >= 200, mitochondrial reads < 20%). No author labels in GEO: marker clustering.
"""
import re
import tarfile
import tempfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C
from lfclaims.build.unterman2024 import qc, series_matrix

D = RAW / "markov2025"
AUTHOR_TO_CLASS = {}
GROUP = {"control": "control", "SSc": "ILD_other"}


def load():
    import scanpy as sc
    meta = series_matrix(D / "GSE303859_series_matrix.txt.gz")
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE303859_RAW.tar") as t, tempfile.TemporaryDirectory() as tmp:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_((HV|SSc)_\d+(-\d+)?)_filtered_feature_bc_matrix\.h5$", n)
            if not mm:
                continue
            gsm, lib = mm.group(1), mm.group(2)
            t.extract(n, tmp)
            x = sc.read_10x_h5(f"{tmp}/{n}")  # gene expression features only
            # HV_13 was counted against a combined GRCh38 + SARS-CoV-2 reference (2020-A, names "GRCh38_<symbol>"):
            # keep the human genes and strip the prefix; the other libraries use GRCh38 3.0.0 (33,694 genes)
            hum = ~x.var_names.str.startswith("SARS2__")
            m = x.X.tocsr()[:, np.where(hum)[0]]
            g = x.var_names[hum].str.replace(r"^GRCh38_", "", regex=True).astype(str).values
            b = x.obs_names.astype(str).values
            r = meta.loc[gsm]
            lo, hi = (int(v) for v in r["age"].split("-"))
            keep = qc(m, g)
            parts.append(m[np.where(keep)[0]])
            genes.append(g)
            donor = re.sub(r"-\d+$", "", lib)
            obs.append(pd.DataFrame({
                "donor": "markov_" + donor, "sample": lib, "region": "BAL", "disease": GROUP[r["condition"]],
                "disease_raw": r["condition"], "sex": r["Sex"].lower(), "age": (lo + hi) / 2,
                "protocol": r["protocol"], "species": "human"}, index=lib + ":" + b[keep]))
            print(lib, r["condition"], r["protocol"], f"{keep.sum()} of {len(b)} cells pass; {len(g)} genes", flush=True)
    union = any(list(x) != list(genes[0]) for x in genes[1:])  # libraries differ in reference genes
    print("gene lists per library:", sorted({len(x) for x in genes}), "-> union" if union else "", flush=True)
    a = C.finish(parts, obs, genes, "markov2025", union=union)
    C.summary(a)
    print(pd.crosstab(a.obs.groupby("donor", observed=True).first().disease_raw,
                      a.obs.groupby("donor", observed=True).first().protocol), flush=True)
    return a
