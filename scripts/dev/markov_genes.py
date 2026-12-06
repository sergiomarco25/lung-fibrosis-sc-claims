import tarfile, tempfile, h5py
from pathlib import Path
T = Path.home()/"notebooks/lung_fibrosis_claims/raw/markov2025/GSE303859_RAW.tar"
with tarfile.open(T) as t, tempfile.TemporaryDirectory() as tmp:
    for n in ["GSM9137053_HV_13_filtered_feature_bc_matrix.h5"]:
        t.extract(n, tmp)
        f = h5py.File(f"{tmp}/{n}")
        fe = f["matrix/features"]
        print(n, list(fe.keys()))
        for k in ["id", "name", "feature_type", "genome"]:
            v = fe[k][:]
            print(k, v[:3], v[-3:], set(fe["genome"][:]) if k=="genome" else "")
        import numpy as np, collections
        print(collections.Counter(fe["feature_type"][:]), collections.Counter(fe["genome"][:]))
