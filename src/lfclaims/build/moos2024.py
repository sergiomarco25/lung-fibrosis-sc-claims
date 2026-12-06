"""moos2024: Moos et al. 2024 (mutant surfactant protein C injury and remodeling), inducible Sftpc I73T mice, whole
lung digest, 10x, NCBI GEO GSE247520 (raw/moos2024/GSE247520_processed.tar.gz: four core-facility zips
<run>_-_MEX_files.zip, each with MEX/<library>/{barcodes,features,matrix}; library ids = GEO Sample_description).

Animals: one library per mouse. Kept: the SP-C I73T genotype alone (GEO series matrix): oil-treated (uninduced) 3
-> control (stage NaN); tamoxifen-induced day 14 3 and day 42 2 -> Sftpc_I73T; days after induction in obs `model_day`, stage NaN (decision 2026-12-03: stage is days after bleomycin).
Excluded (rule to review): the 11 SP-C I73T x ApoE het / hom mice (another genotype; their own oil / d14 / d42
series), which would mix a modifier into the Sftpc_I73T contrast. No author labels released: marker clustering.
Matrices are Cell Ranger filtered barcodes, used as released.
"""
import io
import re
import tarfile
import zipfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "moos2024" / "GSE247520_processed.tar.gz"
AUTHOR_TO_CLASS = {}
# library -> (GSM title group, day): SP-C I73T only (GEO GSE247520 series matrix, Sample_description)
LIBS = {"20416X4": ("oil", 0), "20624X3": ("oil", 0), "20624X6": ("oil", 0),
        "20354X1": ("tamoxifen", 14), "20354X2": ("tamoxifen", 14), "20624X1": ("tamoxifen", 14),
        "20416X2": ("tamoxifen", 42), "20416X3": ("tamoxifen", 42)}


def load():
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t:
        for mem in t:
            if not mem.name.endswith(".zip"):
                continue
            z = zipfile.ZipFile(io.BytesIO(t.extractfile(mem).read()))
            files = z.namelist()
            for lib in sorted({re.search(r"/MEX/([^/]+)/", f).group(1) for f in files if "/MEX/" in f}):
                if lib not in LIBS:
                    print(lib, "excluded (ApoE genotype)", flush=True)
                    continue
                find = lambda k: next(f for f in files if f"/MEX/{lib}/" in f and f.split("/")[-1].startswith(k))  # noqa: E731
                m, b, g = C.read_mtx_triplet(lambda k: z.read(find(k)))
                trt, day = LIBS[lib]
                dis = "control" if trt == "oil" else "Sftpc_I73T"
                parts.append(m)
                genes.append(g)
                obs.append(pd.DataFrame({
                    "donor": f"moos_{lib}", "sample": lib, "region": "lung", "disease": dis,
                    "disease_raw": "SP-C_I73T_oil" if trt == "oil" else f"SP-C_I73T_tamoxifen_d{day}",
                    "stage": np.nan, "model_day": np.nan if trt == "oil" else float(day), "species": "mouse",
                    "age_group": "unknown"}, index=lib + ":" + b))
                print(lib, trt, day, m.shape[0], "cells", flush=True)
            del z
    a = C.finish(parts, obs, genes, "moos2024")
    C.summary(a)
    return a
