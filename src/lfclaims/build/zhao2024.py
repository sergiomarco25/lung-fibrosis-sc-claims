"""zhao2024: Zhao et al. 2024 (AJRCCM), fibrotic hypersensitivity pneumonitis (fHP), IPF, non-fibrotic HP and
controls, PBMC and bronchoalveolar lavage, three cohorts (Chicago, Mexico City, New Haven), 10x 5' v2, NCBI GEO
GSE271789 (raw/zhao2024/GSE271789_RAW.tar: one Cell Ranger filtered matrix triplet per library,
<GSM>_<library>_{barcodes,features,matrix}; GSE271789_demuxlet-outputs.zip: demuxlet <pool>-demuxlet.best for the 14
Chicago pools; GSE271789-GPL20301_series_matrix.txt.gz (single-person libraries) and
GSE271789-GPL34281_series_matrix.txt.gz (Chicago pools: member ids, ages and sexes in order of the member list)).
The authors' Seurat objects (2.8 and 11 GB) were not downloaded.

Donors (rule 2026-12-03):
- Single-person libraries (PBMC: CM*, CE* controls; HPE*, HPM* fHP; IPFE*, IPFM* IPF. BAL: BALHF* fHP, BALHN* non-
  fibrotic HP, BALI* IPF): donor = library. GEO gives no link between a BAL and a PBMC library (ages and sexes of the
  Mexico City BAL and PBMC patients do not match), so every library is its own person.
- Chicago pools (A10 ... H11, 2-3 persons each, ids HPC1-25 and IPFC1-8): a cell goes to the person demuxlet calls
  when DROPLET.TYPE is SNG and SNG.BEST.GUESS is one of that pool's members in GEO; doublets, ambiguous droplets and
  cells without a demuxlet call are dropped. Donor = member id (each id is in one pool only). Age and sex follow the
  order of the member list; sex is checked against XIST / chrY expression (printed). Pool F11 is left out (its two
  singlet groups share the same chrY signal: demultiplexing failed); HPC20 sex set unknown (GEO male, cells female).
- Disease: Control -> control, FHP -> ILD_other, IPF -> IPF, NFHP (non-fibrotic HP, an inflammatory ILD without
  fibrosis) -> other. region: PBMC -> blood, BAL -> BAL.
Cells: the released filtered matrices, then the field's cell rule for blood and BAL loaders (UMI >= 500, genes >= 200,
mitochondrial reads < 20%). No author labels (author_cell_type "unknown"): marker clustering.
Caveat: the New Haven PBMC (CE*, HPE*, IPFE*) come from the same group as unterman2024 and may share patients with it.
"""
import io
import re
import tarfile
import zipfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C
from lfclaims.build.unterman2024 import qc, series_matrix

D = RAW / "zhao2024"
AUTHOR_TO_CLASS = {}
GROUP = {"Control": "control", "FHP": "ILD_other", "IPF": "IPF", "NFHP": "other"}
# Pool F11 (IPFC5, IPFC6): 67% demuxlet doublets, and both singlet groups carry the same chrY signal (28% of cells)
# with little XIST: the two persons cannot be told apart, so the pool is left out (2 IPF donors).
EXCLUDE_POOLS = {"F11"}
# HPC20 (pool D11): GEO says male, but its cells are XIST+ with no chrY reads (like its pool partner): sex unknown.
SEX_UNKNOWN = {"HPC20"}
SMOKE = {"Current": "current", "Former": "former", "Never": "never"}


def _split(v):
    return [x.strip() for x in re.sub(r"^pooled:\s*", "", str(v)).split(",")]


def load():
    single = series_matrix(D / "GSE271789-GPL20301_series_matrix.txt.gz")
    pools = series_matrix(D / "GSE271789-GPL34281_series_matrix.txt.gz")
    dz = zipfile.ZipFile(D / "GSE271789_demuxlet-outputs.zip")
    best = {re.match(r"demuxlet-outputs/(\w+)-demuxlet\.best$", n).group(1): n for n in dz.namelist()
            if re.match(r"demuxlet-outputs/\w+-demuxlet\.best$", n)}
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE271789_RAW.tar") as t:
        for n in sorted(t.getnames()):
            mm = re.match(r"^(GSM\d+)_(\w+)_matrix\.mtx\.gz$", n)
            if not mm:
                continue
            gsm, lib = mm.groups()
            m, b, g = C.read_mtx_triplet(lambda k: t.extractfile(
                f"{gsm}_{lib}_{k}.{'mtx' if k == 'matrix' else 'tsv'}.gz").read())
            keep = qc(m, g)
            if gsm in single.index:
                r = single.loc[gsm]
                dis = r["disease (singleton or multiplexed)"]
                o = pd.DataFrame({
                    "donor": "zhao_" + lib, "sample": lib, "region": "BAL" if r["tissue"] == "BAL" else "blood",
                    "disease": GROUP[dis], "disease_raw": dis, "sex": {"F": "female", "M": "male"}[r["sex (singleton or multiplexed)"]],
                    "age": float(r["age (singleton or multiplexed)"]), "smoking": SMOKE.get(r["smoking status"], "unknown"),
                    "cohort": r["cohort"], "species": "human"}, index=lib + ":" + b)
                note = ""
            else:
                r = pools.loc[gsm]
                ids = _split(r["samples multiplexed_(chicago_only)"])
                ages, sexes, dises = (_split(r[k]) for k in ("age (singleton or multiplexed)",
                                                              "sex (singleton or multiplexed)",
                                                              "disease (singleton or multiplexed)"))
                assert len(ids) == len(ages) == len(sexes) == len(dises), (lib, ids, ages, sexes, dises)
                dm = pd.read_csv(dz.open(best[lib]), sep="\t", usecols=["BARCODE", "DROPLET.TYPE", "SNG.BEST.GUESS"])
                dm = dm.drop_duplicates("BARCODE").set_index("BARCODE").reindex(b)
                who = dm["SNG.BEST.GUESS"].astype(str).where(dm["DROPLET.TYPE"].eq("SNG"), "")
                outside = sorted(set(who[who.ne("")]) - set(ids))
                keep &= who.isin(ids).values
                if lib in EXCLUDE_POOLS:
                    keep[:] = False
                info = pd.DataFrame({"age": [float(x) for x in ages], "sex": [{"F": "female", "M": "male"}[x] for x in sexes],
                                     "disease_raw": dises}, index=ids)
                w = who.values
                o = pd.DataFrame({
                    "donor": ["zhao_" + x if x else "" for x in w], "sample": lib, "region": "blood",
                    "disease": [GROUP[info.disease_raw.get(x, "Control")] if x else "" for x in w],
                    "disease_raw": [info.disease_raw.get(x, "") for x in w],
                    "sex": ["unknown" if x in SEX_UNKNOWN else info.sex.get(x, "") for x in w], "age": [info.age.get(x, np.nan) for x in w],
                    "smoking": "unknown", "cohort": "Chicago", "species": "human"}, index=lib + ":" + b)
                tab = pd.Series(w[keep]).value_counts().to_dict()
                note = (f"demuxlet {dm['DROPLET.TYPE'].value_counts(dropna=False).to_dict()}; kept {tab}"
                        + (f"; singlet calls outside the GEO member list dropped: {outside}" if outside else ""))
                # sex check: XIST vs chrY genes per assigned person
                xist = np.where(g == "XIST")[0]  # symbols are not unique: positions by value
                ych = np.where(np.isin(g, ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY"]))[0]
                for pid in ids:
                    sel = np.where(keep & (w == pid))[0]
                    if len(sel):
                        sub = m[sel]
                        fx = float((sub[:, xist].toarray() > 0).mean())
                        fy = float((sub[:, ych].sum(axis=1) > 0).mean())
                        print(f"  {lib} {pid}: GEO sex {info.sex[pid]}, XIST+ {fx:.2f}, chrY+ {fy:.2f}", flush=True)
            idx = np.where(keep)[0]
            parts.append(m[idx])
            genes.append(g)
            obs.append(o.iloc[idx])
            print(lib, gsm, f"{keep.sum()} of {len(b)} cells kept", note, flush=True)
    union = any(list(x) != list(genes[0]) for x in genes[1:])
    a = C.finish(parts, obs, genes, "zhao2024", union=union)
    C.summary(a)
    d = a.obs.groupby("donor", observed=True).first()
    print(pd.crosstab(d.disease_raw, d.region), flush=True)
    return a
