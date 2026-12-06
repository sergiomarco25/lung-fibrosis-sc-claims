"""zhou2024: Zhou et al. 2024, Pittsburgh systemic sclerosis lung compendium, NCBI GEO GSE244781
(raw/zhou2024/GSE244781_RAW.tar: one raw (unfiltered) 10x h5 per library, GSM*_SC<nn>raw_feature_bc_matrix.h5;
GSE244781-GPL18573 / -GPL20795 / -GPL24676 series matrices: disease state, age, sex, core code, lung section).

Donors (rule 2026-12-03): donor = tissue-bank core code ("2017-012-LT"; "EV2017-001/2017-007-CORE" -> 2017-007-CORE),
so the lower and upper lobes of one explant are one donor. Library SC401 pools two control donors by hashtag
(2021-041-CORE female 81, 2021-042-CORE male 95): split by the truchi2025 rule (top tag >= 10 counts and >= 3x the
second; other cells left out). GSM7829619 (SC31) has two files in the tar; the one the series lists
(SC31Draw_feature_bc_matrix.h5) is used, the other (SC31raw_...) left out so the library is not counted twice.
Result: 33 libraries -> 29 donors: 14 controls, 12 SSc (explants, "-LT"), 3 idiopathic pulmonary arterial hypertension.
Disease: "normal control" -> control; "systemic sclerosis" (lung-transplant explants, SSc-ILD) -> ILD_other;
"idiopathic pulmonary arterial hypertension" -> other (kept, outside the fibrotic-ILD contrasts). Region `lung`.
Age and sex from the series matrix. Some libraries were CD45 / EPCAM / CD163 depleted (obs `depletion`); kept.
Cells: raw droplet matrices only; cells called by lfclaims.build._geo.call_cells (>= 500 UMIs, >= 200 genes, < 20%
mitochondrial). No author labels: classes from the engine's marker clustering.
Shared bank: Pittsburgh lung bank, as valenzi2023 (the 8 control libraries SC45, SC56, SC156, SC313, SC315, SC323,
SC333, SC334 are the same libraries in both releases) and Morse 2019 (SCxx codes). Noted, not merged.
"""
import io
import re
import tarfile

import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C
from lfclaims.build import _geo as G

D = RAW / "zhou2024"
AUTHOR_TO_CLASS = {}
DISEASE = {"normal control": "control", "systemic sclerosis": "ILD_other",
           "idiopathic pulmonary arterial hypertension": "other"}


def _core(x):
    return re.findall(r"\d{4}-\d{3}-(?:CORE|LT)", x)


def load():
    s = G.series_tables(sorted(D.glob("GSE244781-GPL*_series_matrix.txt.gz")))
    s["file"] = s["supplementary_file_1"].str.split("/").str[-1]
    s = s.set_index("file")
    parts, obs, genes = [], [], []
    with tarfile.open(D / "GSE244781_RAW.tar") as t:
        for n in sorted(t.getnames()):
            if n not in s.index:
                print(n, "not listed in the series matrix: left out", flush=True)
                continue
            r = s.loc[n]
            sid = re.match(r"^GSM\d+_(SC\d+D?)raw", n).group(1)
            m, b, g, hm, tags = G.read_10x_h5(io.BytesIO(t.extractfile(n).read()))
            keep = G.call_cells(m, g)
            cores = _core(r["core code"])
            dx = r["disease state"]
            if len(cores) == 1:
                donor = np.full(len(b), cores[0], dtype=object)
                sex = np.full(len(b), r["sex"].lower(), dtype=object)
                age = np.full(len(b), float(r["age"]))
            else:  # hashtag pool (SC401): tags are named by core code
                assert hm is not None and set(tags) == set(cores), (n, tags, cores)
                donor = G.hto_assign(hm, tags).astype(object)
                keep &= donor != ""
                meta = {"2021-041-CORE": ("female", 81.0), "2021-042-CORE": ("male", 95.0)}  # series description
                sex = np.array([meta.get(x, ("", np.nan))[0] for x in donor], dtype=object)
                age = np.array([meta.get(x, ("", np.nan))[1] for x in donor])
            k = np.where(keep)[0]
            parts.append(m[k])
            genes.append(g)
            obs.append(pd.DataFrame({
                "donor": ["zhou_" + x for x in donor[k]], "sample": sid, "region": "lung",
                "disease": DISEASE[dx], "disease_raw": dx, "sex": sex[k], "age": age[k], "species": "human",
                "lobe": r.get("lung section", "") or "unknown", "depletion": r.get("depletion", "") or "none",
                "protocol": r.get("protocol", "")}, index=sid + ":" + b[k]))
            print(sid, cores, dx, f"{len(k)} cells of {len(b)} barcodes",
                  pd.Series(donor[k]).value_counts().to_dict() if len(cores) > 1 else "", flush=True)
    a = C.finish(parts, obs, genes, "zhou2024", union=True)
    C.summary(a)  # no author labels: AUTHOR_TO_CLASS stays empty and the engine labels classes by markers
    return a
