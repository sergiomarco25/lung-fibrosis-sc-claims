"""vannan2025: Vannan et al. 2025 (Nat Genet), Vanderbilt / TGen ILD tissue microarrays, Xenium (343-gene panel),
NCBI GEO GSE250346: the corrected Seurat object
raw/vannan2025/GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds (read RDS_README.txt: the pre-publication
object had 35 genes swapped by a decoding error; this is the corrected 08/2024 release, 1,630,319 cells, 45 cores) and
GSE250346_series_matrix.txt.gz (clinical diagnosis, age, sex, tobacco per sample).

The Seurat object is exported once with R (no SeuratObject in Python) to MatrixMarket + metadata csv:
    srun -n 1 -p cpu_p -q cpu_normal -c 4 --mem=120G -t 02:00:00 \
      ~/.local/share/mamba/envs/oktopy_sens/bin/Rscript scripts/dev/export_vannan2025.R \
      raw/vannan2025/GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds \
      data/lung_fibrosis_claims/tmp/vannan2025_export
(env oktopy_sens has SeuratObject + Matrix; mast_rev has Matrix only). This loader reads that export: matrix.mtx (RNA
assay counts, genes x cells), features.tsv, barcodes.tsv, metadata.csv.

Donors: meta.data `patient` (35 lungs), prefixed `vannan_`; the cores of one lung (more- and less-affected cores,
replicate cores such as VUILD104MA1/MA2, control replicates VUHD116A/B) share the donor id. `sample` is the core.
Disease: per patient from GEO "clinical diagnosis" (meta.data has only Control / Disease): IPF -> IPF; CTD-ILD, CPFE
(combined pulmonary fibrosis and emphysema; for review: could be IPF-pattern), cHP,
HP, NSIP, IPAF, ILD and other fibrotic ILD -> ILD_other; Sarcoidosis -> other; Control -> control. Unknown values
stop the load.
Region: every core is `lung` (decision 2026-12-03, as natri2024: more- and less-affected cores of a donor are summed
into one donor unit, so the IPF-vs-control contrasts see Vannan's cases; graded-region claims are not_available in this
pass). The grade is kept in obs `grade` (meta.data `sample_affect`: More Affected / Less Affected / Unaffected). The authors'
grade comes from percent pathology per core (sample_type MF / LF / INT; INT cores of TMA5 are assigned to more or less
affected by the authors' sample_affect). Only 5 donors have both a more- and a less-affected core.
Author labels: final_CT (47 labels; final_lineage kept in obs). Proliferating labels excluded (mixed lineages).
Class rules patched here after C.author_map (the shared rules miss them): "... FBs" -> Fibroblasts (Vannan writes
FBs, the rule wants "fb" as a word); RASC (respiratory airway secretory cells) -> Secretory; override "Monocytes/MDMs"
-> Monocytes (the shared rule `mdm` sends it to Macrophages; its markers say Monocytes). Proliferating FBs stay excluded.
Cells: all cells of the object (the authors' QC); `panel` = "targeted".
Panel caveat: 343 genes (Xenium custom panel), not the transcriptome. Gene-level claims on genes outside the panel are
untestable here; pseudobulk library sizes are small; some class markers of config/harmonise.toml are absent, so the
marker label check cannot confirm Smooth muscle and Neutrophils (no marker in the panel), Ciliated, Pericytes and Lymphatic
endothelial (one marker each): their 0 agreement is a panel limit, not a label error. Niche labels (CNiche, TNiche) are
kept in obs.
Units: 35 donors, 40 donor x region units; only 5 donors have both a more- and a less-affected core, so graded
contrasts are mostly between donors.
"""
import gzip
import re

import numpy as np
import pandas as pd

from oktopy.config import RAW, WORK
from lfclaims.build import _common as C

D = RAW / "vannan2025"
SERIES = D / "GSE250346_series_matrix.txt.gz"
EXPORT = WORK / "tmp" / "vannan2025_export"
AUTHOR_TO_CLASS = {}
DISEASE = {"IPF": "IPF", "Control": "control", "CTD-ILD": "ILD_other", "CTD_ILD": "ILD_other", "CPFE": "ILD_other", "cHP": "ILD_other", "HP": "ILD_other",
           "NSIP": "ILD_other", "IPAF": "ILD_other", "ILD": "ILD_other", "uILD": "ILD_other",
           "Unclassifiable ILD": "ILD_other", "Sarcoidosis": "other"}
REGION = {"More Affected": "lung_more_affected", "Less Affected": "lung_less_affected", "Unaffected": "lung"}
PATCH = [(r"\bfbs?\b", "Fibroblasts"), (r"^rasc$", "Secretory")]
# Overrides of the shared rules: "Monocytes/MDMs" falls to Macrophages through the rule `mdm`; its markers say Monocytes
OVERRIDE = {"Monocytes/MDMs": "Monocytes"}


def _series():
    """Per patient: clinical diagnosis, age, sex, tobacco (GEO characteristics are key: value, order varies)."""
    ch = []
    with gzip.open(SERIES, "rt") as fh:
        for line in fh:
            vals = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!Sample_title"):
                titles = vals
            elif line.startswith("!Sample_characteristics_ch1"):
                ch.append(vals)
    rows = []
    for i, t in enumerate(titles):
        d = dict(c[i].split(": ", 1) for c in ch if ": " in c[i])
        rows.append({"title": t, "patient": re.match(r"^([A-Z]+\d+)", t).group(1), **d})
    s = pd.DataFrame(rows)
    per = s.groupby("patient").agg(lambda x: "|".join(sorted(set(x.dropna().astype(str)))))
    return s, per


def load():
    import scipy.io

    s, per = _series()
    m = scipy.io.mmread(str(EXPORT / "matrix.mtx")).T.tocsr()
    genes = pd.read_csv(EXPORT / "features.tsv", header=None)[0].astype(str).values
    bc = pd.read_csv(EXPORT / "barcodes.tsv", header=None)[0].astype(str).values
    md = pd.read_csv(EXPORT / "metadata.csv", index_col=0, low_memory=False).reindex(bc)
    assert m.shape == (len(bc), len(genes)) and md["patient"].notna().all(), (m.shape, len(bc), len(genes))
    print(pd.crosstab(md["sample_type"], md["sample_affect"]), flush=True)

    pat = md["patient"].astype(str)
    missing = sorted(set(pat) - set(per.index))
    assert not missing, f"patients without GEO metadata: {missing}"
    dx = pat.map(per["clinical diagnosis"]).fillna("")
    dx = dx.where(md["disease_status"].astype(str) != "Control", "Control")
    unknown = sorted(set(dx) - set(DISEASE))
    assert not unknown, f"clinical diagnosis values without a rule: {unknown}"
    reg = md["sample_affect"].astype(str)
    assert not (set(reg) - set(REGION)), set(reg)
    assert ((reg == "Unaffected") == (md["disease_status"].astype(str) == "Control")).all(), "graded controls"
    sex = pat.map(per.get("gender", pd.Series(dtype=str))).map({"M": "male", "F": "female"}).fillna("unknown")
    age = pd.to_numeric(pat.map(per.get("age", pd.Series(dtype=str))), errors="coerce")
    obs = pd.DataFrame({
        "donor": "vannan_" + pat.values, "sample": md["sample"].astype(str).values,
        "region": "lung", "grade": reg.values, "disease": dx.map(DISEASE).values, "disease_raw": dx.values,
        "sex": sex.values, "age": age.values, "pmi": np.nan, "stage": np.nan,
        "author_cell_type": md["final_CT"].astype(str).values, "species": "human", "age_group": "unknown",
        "smoking": pat.map(per.get("tobacco", pd.Series(dtype=str))).fillna("unknown").values,
        "sample_type": md["sample_type"].astype(str).values, "percent_pathology": md["percent_pathology"].values,
        "author_lineage": md["final_lineage"].astype(str).values, "tma": md["tma"].astype(str).values,
        "run": md["run"].astype(str).values, "CNiche": md["CNiche"].astype(str).values,
        "TNiche": md["TNiche"].astype(str).values, "panel": "targeted",
    }, index=bc)
    a = C.finish([m], [obs], [genes], "vannan2025")
    print("genes in panel:", a.n_vars, flush=True)

    C.author_map(obs["author_cell_type"], AUTHOR_TO_CLASS)
    for lab in sorted(set(obs["author_cell_type"]) - set(AUTHOR_TO_CLASS)):
        if C.label_to_class(lab) is None and re.search(r"prolif", lab.lower()):
            continue  # proliferating labels stay excluded (mixed lineages), as in the shared rules
        for pat_, cls in PATCH:
            if re.search(pat_, lab.lower()):
                AUTHOR_TO_CLASS[lab] = cls
                print(f"patched: {lab} -> {cls}", flush=True)
                break
    for lab, cls in OVERRIDE.items():
        if lab in AUTHOR_TO_CLASS:
            print(f"override: {lab} {AUTHOR_TO_CLASS[lab]} -> {cls}", flush=True)
            AUTHOR_TO_CLASS[lab] = cls
    print("still unmapped:", sorted(set(obs["author_cell_type"]) - set(AUTHOR_TO_CLASS)), flush=True)
    u = a.obs.groupby(["donor", "region"], observed=True).first().reset_index()
    print(pd.crosstab(u["disease"], u["region"]), flush=True)
    print("cores per region x disease:\n", a.obs.groupby(["region", "disease"], observed=True)["sample"].nunique(),
          flush=True)
    C.summary(a)
    return a
