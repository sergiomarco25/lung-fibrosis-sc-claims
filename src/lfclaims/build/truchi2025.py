"""truchi2025: Truchi et al. 2025 (Nat Commun), young vs 18-month-old mice, bleomycin vs PBS, d14 / d28 / d60, NCBI GEO
GSE234197 (raw/truchi2025/GSE234197_RAW.tar: per library <Young|Old>D<day> a gene matrix and an HTO matrix;
GSE234197_HTOs_assignment.xlsx: hashtags A0301-A0303 PBS, A0304-A0306 Bleomycin).

Animals: one hashtag per mouse within a library, so animal = library x hashtag (6 libraries x 6 = 36 mice: 18 PBS,
18 bleomycin). Demultiplexing (rule 2026-12-03): a cell goes to its top hashtag when that count is >= 10 and at least
3x the second; other cells (doublets, negatives) are left out. PBS mice are control (stage 0) whatever their day;
bleomycin stage = day. age_group: Young -> young, Old -> aged. No author labels in the matrices (their Seurat object
was not downloaded): classes from the engine's marker clustering.
"""
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C

D = RAW / "truchi2025"
AUTHOR_TO_CLASS = {}


def _hto_assign(h, bcs, tags):
    h = h.toarray()
    o = np.sort(h, axis=1)
    top, second = o[:, -1], o[:, -2]
    ok = (top >= 10) & (top >= 3 * np.maximum(second, 1))
    lab = np.array(tags)[h.argmax(axis=1)]
    return pd.Series(np.where(ok, lab, ""), index=bcs)


def load():
    xl = pd.read_excel(D / "GSE234197_HTOs_assignment.xlsx", header=None)
    group = {str(r[0]).split("-")[0]: ("control" if str(r[1]).strip().upper() == "PBS" else "bleomycin")
             for r in xl.itertuples(index=False)}
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE234197_RAW.tar") as t:
        names = t.getnames()
        libs = sorted({re.match(r"^(GSM\d+)_((Young|Old)D\d+)_matrix\.mtx\.gz$", n).group(2)
                       for n in names if re.match(r"^GSM\d+_(Young|Old)D\d+_matrix\.mtx\.gz$", n)})
        find = lambda lib, kind: next(n for n in names if re.match(rf"^GSM\d+_{lib}_{kind}\.tsv\.gz$|^GSM\d+_{lib}_{kind}\.mtx\.gz$", n))  # noqa: E731
        for lib in libs:
            m, b, g = C.read_mtx_triplet(lambda k: t.extractfile(find(lib, k)).read())
            hm, hb, hg = C.read_mtx_triplet(lambda k: t.extractfile(find(lib + "_HTOs", k)).read())
            tags = [x.split("-")[0] for x in hg]
            # HTO barcodes are written without the 10x "-1" suffix of the gene matrix
            assign = _hto_assign(hm, hb, tags).reindex(pd.Index(b).str.replace(r"-\d+$", "", regex=True)).fillna("")
            keep = assign.isin(list(group)).values
            age, day = re.match(r"(Young|Old)D(\d+)", lib).groups()
            tag = assign.values[keep]
            dis = np.array([group[x] for x in tag])
            parts.append(m[np.where(keep)[0]])
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": [f"truchi_{lib}_{x}" for x in tag], "sample": lib, "region": "lung", "disease": dis,
                "disease_raw": [f"{d}_{lib}" for d in dis],
                "stage": np.where(dis == "bleomycin", float(day), np.nan),
                "species": "mouse", "age_group": "young" if age == "Young" else "aged"}, index=lib + ":" + b[keep]))
            print(lib, f"{keep.sum()} of {len(b)} cells assigned;", pd.Series(tag).value_counts().to_dict(), flush=True)
    a = C.finish(parts, obs, genes, "truchi2025")
    C.summary(a)
    return a
