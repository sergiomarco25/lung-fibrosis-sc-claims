"""enomoto2024: Enomoto et al. 2024 (time course of bleomycin lung injury and fibrosis, TAS-Seq / BD Rhapsody with
mouse sample tags), NCBI GEO GSE264278 (raw/enomoto2024/GSE264278_RAW.tar: per time point a dense genes x cells
table <GSM>_matrix_inflection_demulti_<lib>.txt.gz whose column names are the authors' call + cell index
(day03BLM1.25mg-2_57, doublet_..._115) and a sample-tag read table <GSM>_Hashtag_top1M_<lib>Tag.txt.gz (cell index x
12 mouse sample tags)).

Animals: one sample tag per mouse within a time-point library. Kept: untreated 5 (control, stage NaN) and bleomycin
1.25 mg/kg at day 3, 7, 14, 28, 42, 63, 5 mice each (stage = day): 35 mice. Excluded (rules to review): the
3 mg/kg bleomycin mice (day 3 5, day 7 5, day 14 2; another dose in the same libraries) and the LPS libraries
(another injury model).
Demultiplexing (rule 2026-12-03, as truchi2025): a cell goes to its top sample tag when that count is >= 10 and at
least 3x the second; other cells (doublets, negatives) are left out. Tag -> mouse key: the tag most often called
among the cells the authors assigned to that mouse (one tag per mouse checked); the agreement of our calls with the
authors' calls is printed. Only cells in the released matrices (the authors' inflection-point cell calling) are used.
No author cell types in GEO: classes from marker clustering.
"""
import gzip
import io
import re
import tarfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

from oktopy.config import RAW
from lfclaims.build import _common as C

TAR = RAW / "enomoto2024" / "GSE264278_RAW.tar"
AUTHOR_TO_CLASS = {}
LIBS = ["day00UT", "day03BLM", "day07BLM", "day14BLM", "day28BLM", "day42BLM", "day63BLM"]
TAGFILE = {"day00UT": "UTTag", "day03BLM": "BLMday3Tag", "day07BLM": "BLMday7Tag", "day14BLM": "BLMday14Tag",
           "day28BLM": "BLMday28Tag", "day42BLM": "BLMday42Tag", "day63BLM": "BLMday63Tag"}


def _hto_assign(h):
    o = np.sort(h, axis=1)
    top, second = o[:, -1], o[:, -2]
    ok = (top >= 10) & (top >= 3 * np.maximum(second, 1))
    return np.where(ok, h.argmax(axis=1), -1)


def _animal(author):
    """Authors' per-cell call -> kept animal id, or None (doublet, not detected, 3 mg/kg)."""
    mm = re.match(r"^day(\d+)(UT|BLM1\.25mg)-(\d+)$", author)
    return None if mm is None else f"{'UT' if mm.group(2) == 'UT' else 'BLM'}d{mm.group(1)}_{mm.group(3)}"


def _read_dense(f, cols):
    """Dense genes x cells table -> (cells x genes CSR of the selected column positions, genes)."""
    parts, genes = [], []
    for ch in pd.read_csv(f, sep="\t", compression="gzip", index_col=0, usecols=[0] + [c + 1 for c in cols], chunksize=2000):
        genes.append(ch.index.astype(str).values)
        parts.append(sp.csr_matrix(ch.values.astype(np.float32)))
    return sp.vstack(parts).T.tocsr(), np.concatenate(genes)


def load():
    parts, obs, genes = [], [], []
    with tarfile.open(TAR) as t:
        names = t.getnames()
        for lib in LIBS:
            mname = next(n for n in names if n.endswith(f"_matrix_inflection_demulti_{lib}.txt.gz"))
            tname = next(n for n in names if n.endswith(f"_Hashtag_top1M_{TAGFILE[lib]}.txt.gz"))
            raw = t.extractfile(mname).read()
            cols = gzip.GzipFile(fileobj=io.BytesIO(raw)).readline().decode().rstrip("\n").split("\t")[1:]
            author = np.array([c.rsplit("_", 1)[0] for c in cols])
            idx = np.array([int(c.rsplit("_", 1)[1]) for c in cols])
            tags = pd.read_csv(io.BytesIO(t.extractfile(tname).read()), compression="gzip", sep="\t", index_col=0)
            tagnum = [int(re.search(r"(\d+)$", c).group(1)) for c in tags.columns]
            h = tags.reindex(idx).fillna(0).values
            call = _hto_assign(h)
            call = np.where(call >= 0, np.array(tagnum)[np.maximum(call, 0)], -1)
            # tag -> animal key from the authors' calls
            ct = pd.crosstab(author, call)
            key = {}
            for a_ in ct.index:
                an = _animal(a_)
                if an is None:
                    continue
                row = ct.loc[a_].drop(-1, errors="ignore")
                key[int(row.idxmax())] = an
            assert len(set(key.values())) == len(key), (lib, key)
            animal = np.array([key.get(int(c)) for c in call], dtype=object)
            keep = np.array([a_ is not None for a_ in animal])
            agree = np.mean([_animal(a_) == b_ for a_, b_ in zip(author[keep], animal[keep])])
            m, g = _read_dense(io.BytesIO(raw), list(np.where(keep)[0]))
            del raw
            nonint = np.abs(m.data - np.rint(m.data)).max() if m.nnz else 0
            an = animal[keep]
            day = int(lib[3:5])
            bleo = lib.endswith("BLM")
            parts.append(m)
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": [f"enomoto_{x}" for x in an], "sample": lib, "region": "lung",
                "disease": "bleomycin" if bleo else "control",
                "disease_raw": f"bleomycin_1.25mgkg_day{day}" if bleo else "untreated",
                "stage": float(day) if bleo else np.nan, "species": "mouse", "age_group": "unknown"},
                index=[f"{lib}:{c}" for c in np.array(cols)[keep]]))
            print(lib, f"{keep.sum()} of {len(cols)} cells kept; tag key {key};",
                  f"agreement with authors' calls on kept cells {agree:.3f}; max non-integer {nonint};",
                  pd.Series(an).value_counts().sort_index().to_dict(), flush=True)
    a = C.finish(parts, obs, genes, "enomoto2024", union=True)  # gene lists differ between libraries
    C.summary(a)
    return a
