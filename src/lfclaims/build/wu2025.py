"""wu2025: Wu et al. 2025 (JCI Insight, EphB4), single-nucleus RNA of whole mouse lungs, PBS or bleomycin with
vehicle or the EphB4 inhibitor NVP-BHG712, NCBI GEO GSE273467 (raw/wu2025/GSE273467_RAW.tar: one 10x matrix per
mouse, <GSM>_Mouselungs_<PBS|Bleo>_<Vehicle|NVP-BHG712>_<n>_{barcodes,features,matrix}; series matrices per platform
GSE273467-GPL21626 / -GPL30172).

Animals: one library per mouse, 3 per group (12). Paper: 7-week-old male C57BL/6J, intratracheal bleomycin 1.2 U/kg or
PBS, NVP-BHG712 or vehicle daily from day 5 to day 9, lungs at day 14. disease: PBS_Vehicle -> control (stage NaN);
Bleo_Vehicle -> bleomycin stage 14; the two NVP-BHG712 groups -> other (drug-treated; disease_raw keeps the group,
stage 14 for Bleo_NVP-BHG712, NaN for PBS_NVP-BHG712), outside the bleomycin vs control contrasts.
Caveat: the three Bleo_Vehicle libraries were deposited later (GSM916086x, batches 6-7) than the other nine (runs 1-4),
so bleomycin vs control is confounded with sequencing batch. No author labels released: marker clustering.
Released matrices are Cell Ranger filtered barcodes (1.2k-13.6k nuclei per mouse), used as released.
"""
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "wu2025" / "GSE273467_RAW.tar"
AUTHOR_TO_CLASS = {}


def load():
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t:
        names = t.getnames()
        libs = sorted({re.match(r"^(GSM\d+_Mouselungs_(PBS|Bleo)_(Vehicle|NVP-BHG712)_(\d))_matrix\.mtx\.gz$", n).groups()
                       for n in names if n.endswith("_matrix.mtx.gz")})
        for pre, inj, trt, k in libs:
            kind = {"matrix": "matrix.mtx.gz", "barcodes": "barcodes.tsv.gz", "features": "features.tsv.gz"}
            m, b, g = C.read_mtx_triplet(lambda x: t.extractfile(f"{pre}_{kind[x]}").read())
            grp = f"{inj}_{trt}"
            dis = {"PBS_Vehicle": "control", "Bleo_Vehicle": "bleomycin"}.get(grp, "other")
            parts.append(m)
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": f"wu_{grp}_{k}", "sample": pre.split("_")[0], "region": "lung", "disease": dis,
                "disease_raw": grp, "stage": 14.0 if inj == "Bleo" else np.nan, "sex": "male",
                "species": "mouse", "age_group": "unknown"}, index=pre.split("_")[0] + ":" + b))
            print(grp, k, m.shape[0], "nuclei", flush=True)
    a = C.finish(parts, obs, genes, "wu2025")
    C.summary(a)
    return a
