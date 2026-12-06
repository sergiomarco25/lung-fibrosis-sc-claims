"""hasegawa2024: Hasegawa et al. 2024 (pulmonary osteoclast-like cells in silicosis), silica time course, whole-lung
nuclei by sci-RNA-seq, NCBI GEO GSE274372 (raw/hasegawa2024/GSE274372_RAW.tar: per sample
<GSM>_<n>.silicosis.day<DD>.<rep>.{umi_counts.mtx (genes x nuclei), gene_annotations (Ensembl id, symbol),
cell_annotations (barcode only)}).

Animals: one sample per mouse (12): day 0 3, silica (5 mg) day 7 3, day 28 3, day 56 3. disease: day 0 -> control
(stage NaN); others -> silica. Days are kept in obs `model_day`, stage stays NaN (decision 2026-12-03: the field's stage is days after bleomycin; a silica time course would enter the bleomycin injury_day fit). Gene symbols with several Ensembl ids are collapsed to the first.
Author labels: the cell types live only in GSE274372_cds_object.rds.gz (a monocle object). It was NOT read: the counts
are in RAW.tar, and readRDS of an untrusted file with the only available R (4.3.3, before the CVE-2024-27322 fix) is
unsafe. author_cell_type "unknown": classes from marker clustering.
QC (rule 2026-12-03, to review): the release lists every sci-RNA-seq barcode (~15k per mouse, median 4-15 UMIs,
90% of day-0 barcodes under 75 UMIs); nuclei with fewer than MIN_UMI = 200 UMIs are dropped (the authors' own
threshold is not in GEO). Day-0 and day-28 replicates 1-2 keep few nuclei.
"""
import io
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "hasegawa2024" / "GSE274372_RAW.tar"
AUTHOR_TO_CLASS = {}
MIN_UMI = 200


def load():
    import scipy.io
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t:
        names = t.getnames()
        pres = sorted({re.match(r"^(GSM\d+_\d+\.silicosis\.day\d+\.\d)\.umi_counts\.mtx\.gz$", n).group(1)
                       for n in names if n.endswith("umi_counts.mtx.gz")})
        for pre in pres:
            day, rep = map(int, re.search(r"day(\d+)\.(\d)$", pre).groups())
            m = scipy.io.mmread(io.BytesIO(C._gunzip(t.extractfile(pre + ".umi_counts.mtx.gz").read()))).T.tocsr()
            g = pd.read_csv(io.BytesIO(t.extractfile(pre + ".gene_annotations.txt.gz").read()), compression="gzip",
                            sep="\t", header=None)
            b = pd.read_csv(io.BytesIO(t.extractfile(pre + ".cell_annotations.txt.gz").read()), compression="gzip",
                            sep="\t", header=None)[0].astype(str).values
            assert m.shape == (len(b), len(g)), (pre, m.shape, len(b), len(g))
            ok = np.asarray(m.sum(axis=1)).ravel() >= MIN_UMI
            print(pre, f"{ok.sum()} of {m.shape[0]} nuclei with >= {MIN_UMI} UMIs", flush=True)
            m, b = m[np.where(ok)[0]], b[ok]
            dis = "control" if day == 0 else "silica"
            gsm = pre.split("_")[0]
            parts.append(m)
            genes.append(g[1].astype(str).values)
            obs.append(pd.DataFrame({
                "donor": f"hasegawa_day{day:02d}_{rep}", "sample": gsm, "region": "lung", "disease": dis,
                "disease_raw": f"silica_day{day}", "stage": np.nan, "model_day": float(day),
                "species": "mouse", "age_group": "unknown"}, index=gsm + ":" + b))
    a = C.finish(parts, obs, genes, "hasegawa2024", union=True)
    C.summary(a)
    return a
