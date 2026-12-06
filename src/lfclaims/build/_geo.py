"""Helpers for the expansion loaders (2026-12-03): GEO series-matrix sample tables, 10x h5 readers that work on file
objects (members of a tar, read in place), a simple cell call for raw (unfiltered) 10x matrices and hashtag
demultiplexing. Not a dataset (the leading underscore keeps it out of the pipeline's dataset list)."""
import gzip

import numpy as np
import pandas as pd

# Cell call for raw (unfiltered) 10x droplet matrices (rule 2026-12-03, for review): a barcode is a cell when it has
# >= 500 UMIs, >= 200 detected genes and < 20% of its UMIs from mitochondrial genes (MT-).
MIN_UMI, MIN_GENES, MAX_MITO = 500, 200, 0.20


def series_table(path):
    """One row per GEO sample of a series matrix: title, accession, source, description and every
    `key: value` characteristic as its own column (key lower-cased)."""
    rows = {}
    with gzip.open(path, "rt", errors="replace") as h:
        for line in h:
            if not line.startswith("!Sample_"):
                continue
            k, *v = line.rstrip("\n").split("\t")
            v = [x.strip('"') for x in v]
            if k == "!Sample_characteristics_ch1":
                for i, x in enumerate(v):
                    if ":" in x:
                        kk, vv = x.split(":", 1)
                        rows.setdefault(kk.strip().lower(), [""] * len(v))[i] = vv.strip()
            elif k in ("!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1", "!Sample_description",
                       "!Sample_supplementary_file_1"):
                rows[k[8:].replace("_ch1", "")] = v
    return pd.DataFrame(rows)


def series_tables(paths):
    return pd.concat([series_table(p) for p in paths], ignore_index=True).fillna("")


def read_10x_h5(f):
    """10x (v3) h5 from a path or file object -> (cells x genes CSR of Gene Expression features, barcodes, symbols,
    CSR of Antibody Capture features or None, antibody names)."""
    import h5py
    import scipy.sparse as sp
    with h5py.File(f, "r") as h:
        g = h["matrix"]
        shape = tuple(g["shape"][:])
        m = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=shape).T.tocsr()
        bc = g["barcodes"][:].astype(str)
        name = g["features/name"][:].astype(str)
        ftype = g["features/feature_type"][:].astype(str)
    ge = ftype == "Gene Expression"
    ab = ftype == "Antibody Capture"
    return (m[:, np.where(ge)[0]], bc, name[ge],
            m[:, np.where(ab)[0]] if ab.any() else None, list(name[ab]))


def call_cells(m, genes):
    """Boolean mask of barcodes called as cells by MIN_UMI / MIN_GENES / MAX_MITO."""
    umi = np.asarray(m.sum(axis=1)).ravel()
    ngen = np.diff(m.indptr)  # stored entries per row; 10x h5 stores no zeros
    mt = np.char.startswith(np.asarray(genes).astype(str), "MT-")
    mito = np.asarray(m[:, np.where(mt)[0]].sum(axis=1)).ravel()
    return (umi >= MIN_UMI) & (ngen >= MIN_GENES) & (mito < MAX_MITO * np.maximum(umi, 1))


def hto_assign(h, tags):
    """Hashtag demultiplexing (the truchi2025 rule): a cell goes to its top tag when that count is >= 10 and at least
    3x the second; otherwise ''."""
    h = h.toarray() if hasattr(h, "toarray") else np.asarray(h)
    o = np.sort(h, axis=1)
    top, second = o[:, -1], o[:, -2]
    ok = (top >= 10) & (top >= 3 * np.maximum(second, 1))
    return np.where(ok, np.array(tags)[h.argmax(axis=1)], "")
