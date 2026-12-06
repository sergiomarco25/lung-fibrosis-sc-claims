"""blumhagen2026: Blumhagen et al. (MUC5B in the respiratory bronchiole, IPF), CosMx SMI, NCBI GEO GSE282639
(raw/blumhagen2026/GSE282639_RAW.tar, read in place: per field of view (FOV) one exprMat_file.csv.gz (fov, cell_ID,
gene counts), metadata_file, fov_positions_file and tx_file; GSE282639_series_matrix.txt.gz for subject, disease and
MUC5B rs35705950 genotype).

Design: 2 FFPE tissue microarrays of 25 blocks, 43 FOVs; 15 IPF and 10 control subjects (GEO titles SUBJECT1..28 hold
28 subject ids; the series text says 25 subjects).
Donors: the GEO sample title's SUBJECT<n>, prefixed `blumhagen_`; the 1-3 FOVs of one subject share the donor id
(never one donor per FOV). `sample` is the FOV (GSM accession).
Disease: characteristics "disease: IPF" -> IPF, "disease: Control" -> control. MUC5B genotype (GG / GT) kept in obs
`muc5b_genotype`. Age, sex and smoking are not released (NaN / unknown).
Region: `lung` for every cell (FOVs are not graded by fibrosis in the release).
Cells: cell_ID 0 (transcripts outside any segmented cell) dropped. The authors' QC (104,504 cells of 115,623) is not
released, so cells with fewer than MIN_COUNTS gene counts are dropped (rule of this loader, for review).
Genes: CosMx Human Universal Cell Characterization panel (1000-plex) + 24 custom genes; negative probes (NegPrb*,
NegativeAdd) and system controls are dropped. obs `panel` = "targeted".
Panel caveat: about 960 genes, not the transcriptome; gene-level claims on genes outside the panel are untestable here,
pseudobulk library sizes are small, and class calls rest on the markers in the panel.
Author labels: the authors' InSituType labels (reference: Habermann 2020) are NOT in GEO; AUTHOR_TO_CLASS is empty and
harmonise labels Leiden clusters by marker genes.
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

D = RAW / "blumhagen2026"
TAR = D / "GSE282639_RAW.tar"
SERIES = D / "GSE282639_series_matrix.txt.gz"
AUTHOR_TO_CLASS = {}
MIN_COUNTS = 20
CONTROL_PROBE = re.compile(r"^(NegPrb|NegativeAdd|Negative|SystemControl|FalseCode)", re.I)


def _series():
    rows = {}
    with gzip.open(SERIES, "rt") as fh:
        for line in fh:
            if line.startswith(("!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1")):
                key, *vals = line.rstrip("\n").split("\t")
                vals = [v.strip('"') for v in vals]
                if key == "!Sample_characteristics_ch1":
                    key = vals[0].split(":")[0]
                    vals = [v.split(": ", 1)[1] if ": " in v else "" for v in vals]
                rows[key] = vals
    s = pd.DataFrame(rows).set_index("!Sample_geo_accession")
    s["subject"] = s["!Sample_title"].str.extract(r"^(SUBJECT\d+)")[0]
    assert s["subject"].notna().all()
    return s


def load():
    meta = _series()
    dmap = {"IPF": "IPF", "Control": "control"}
    unknown = sorted(set(meta["disease"]) - set(dmap))
    assert not unknown, f"disease values without a rule: {unknown}"
    parts, obs, genes = [], [], []
    n_raw = 0
    with tarfile.open(TAR) as t:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_(Block_\d+_FOV_\d+)_exprMat_file\.csv\.gz$", n)
            if not mm:
                continue
            gsm, fov = mm.groups()
            df = pd.read_csv(io.BytesIO(C._gunzip(t.extractfile(n).read())))
            df = df[df["cell_ID"] != 0]
            gcols = [c for c in df.columns if c not in ("fov", "cell_ID") and not CONTROL_PROBE.match(c)]
            m = sp.csr_matrix(df[gcols].values.astype(np.float32))
            n_raw += m.shape[0]
            keep = np.asarray(m.sum(axis=1)).ravel() >= MIN_COUNTS
            m = m[keep]
            r = meta.loc[gsm]
            parts.append(m)
            genes.append(np.array(gcols))
            obs.append(pd.DataFrame({
                "donor": "blumhagen_" + r["subject"], "sample": gsm, "fov": fov, "region": "lung",
                "disease": dmap[r["disease"]], "disease_raw": r["disease"], "age": np.nan, "pmi": np.nan,
                "stage": np.nan, "author_cell_type": "unknown", "species": "human", "age_group": "unknown",
                "muc5b_genotype": r.get("genotype", "unknown"), "panel": "targeted",
            }, index=gsm + ":" + df["cell_ID"].astype(str).values[keep]))
    print(f"cells: {n_raw} segmented, {sum(p.shape[0] for p in parts)} with >= {MIN_COUNTS} counts", flush=True)
    a = C.finish(parts, obs, genes, "blumhagen2026")
    print("genes in panel:", a.n_vars, flush=True)
    d = a.obs.groupby("donor", observed=True).agg(disease=("disease", "first"), fovs=("sample", "nunique"),
                                                  genotype=("muc5b_genotype", "first"))
    print(d.groupby("disease").agg(donors=("fovs", "size"), fovs=("fovs", "sum")), flush=True)
    C.summary(a)
    return a
