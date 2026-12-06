"""Gene signatures for strunz2020 claims (see claims/SIGNATURES.md).

Source: Nature Communications Supplementary Data 1-6 (raw/supplements/strunz2020/41467_2020_17358_MOESM{4-9}_ESM.xlsx),
read in place; each file has a legend sheet that identifies it. All tables are mouse (bleomycin time course).
  MOESM4 = Supplementary Data 1  whole-lung cell-type markers (Seurat FindAllMarkers, Wilcoxon; 43 Louvain clusters
                                 with annotated cluster, cell type and meta cell type; only positive markers listed).
  MOESM5 = Supplementary Data 2  whole-lung time-course regression per cell type (26 sheets; likelihood-ratio test of
                                 two binomial models over time; per-mouse detection likelihoods; no fold change or
                                 direction). Many p values lost their decimal point in the file (values > 1).
  MOESM6 = Supplementary Data 3  epithelial-sorted high-resolution data: Scanpy rank_genes_groups (Wilcoxon), top 400
                                 genes per group for four groupings (resolution_2, resolution_4, cell_types,
                                 cell_types_2), each group vs all other epithelial cells.
  MOESM7 = Supplementary Data 4  tradeSeq convergence fit along the AT2 / MHC-II+ club -> Krt8+ ADI trajectories.
  MOESM8 = Supplementary Data 5  tradeSeq fit along the Krt8+ ADI -> AT1 trajectory.
  MOESM9 = Supplementary Data 6  receptor-ligand pairs (communication claims; not a signature source).
Supplementary Data 1 has gene symbols turned into dates by Excel (Sept<n> -> <n>-Sep, March<n> -> <n>-Mar, read as
datetimes with the number as the year); they are restored to the original symbols (Sept<n>, March<n>), nothing else is
renamed. The human basaloid signature (re-analysis of GSE135893) and the Cdc42 signature are not in the supplement.

Run (from the project root): python -I src/lfclaims/signatures/strunz2020.py
"""
import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

PAPER = "strunz2020"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]
D = {n: f"41467_2020_17358_MOESM{n + 3}_ESM.xlsx" for n in range(1, 7)}  # Supplementary Data n -> file

# Authors' whole-lung annotated clusters (Data 1) -> the field's cell classes (config/schema.toml), same rules as
# build/_common.CLASS_RULES; proliferating and unassigned clusters have no class (None).
D1_TO_CLASS = {
    "AT1 cells": "AT1", "AT2 cells": "AT2", "activated AT2": "AT2", "Krt8+ ADI": "Transitional epithelial",
    "Club cells": "Secretory", "Goblet cells": "Secretory", "Ciliated cells": "Ciliated",
    "Ciliated cell subset": "Ciliated", "Mesothelial cells": "Mesothelial", "activated Mesothelial cells": "Mesothelial",
    "Fibroblasts": "Fibroblasts", "Myofibroblasts": "Myofibroblasts", "SMCs": "Smooth muscle",
    "VECs": "Endothelial", "Vcam1+ VECs": "Endothelial", "CECs": "Endothelial", "LECs": "Lymphatic endothelial",
    "AM (Bleo)": "Macrophages", "AMs (Bleo)": "Macrophages", "AMs (PBS)": "Macrophages",
    "M2 macrophages": "Macrophages", "resolution macrophages": "Macrophages", "Fn1+ macrophages": "Macrophages",
    "CD163-/CD11c+ IMs": "Macrophages", "CD163+/CD11c- IMs": "Macrophages",
    "recruited monocytes": "Monocytes", "non-classical monocytes (Ly6c2-)": "Monocytes",
    "DCs": "Dendritic cells", "CD103+ DCs": "Dendritic cells", "Ccl17+ DCs": "Dendritic cells",
    "Neutrophils": "Neutrophils", "T-lymphocytes": "T cells", "Themis+ T-lymphocytes": "T cells",
    "T-cell subset": "T cells", "NK cells": "NK cells", "B-lymphocytes": "B cells", "Plasma cells": "Plasma cells",
    "Mki67+ proliferating cells": None, "Mki67+/Top2a+ proliferating cells": None, "unassigned": None,
}
# Epithelial high-resolution groups (Data 3, sheet cell_types_2) -> classes.
D3_TO_CLASS = {
    "AT1 cells": "AT1", "AT2 cells": "AT2", "activated AT2": "AT2", "Krt8 ADI": "Transitional epithelial",
    "club cells": "Secretory", "activated club cells": "Secretory", "other activated club cells": "Secretory",
    "goblet cells": "Secretory", "basal cells": "Basal", "ciliated cells": "Ciliated",
    "activated ciliated cells": "Ciliated", "neuroendocrine cells": "Epithelial (other)", "proliferation": None,
}
# Data 3, sheet resolution_2 (Louvain clusters of the epithelial data): only cluster 10 is used, the MHC-II+ club
# cells (Scgb1a1, Cst3, H2-Ab1 among its top markers; the paper's cluster 10).
D3_RES2_TO_CLASS = {10: "Secretory"}

rows, unresolved = [], []


def restore_gene(g):
    """Undo Excel's date conversion of Sept<n> / March<n> symbols; other values are returned unchanged."""
    if isinstance(g, (datetime.datetime, pd.Timestamp)):
        assert g.day == 1 and g.month in (3, 9), f"unexpected date-like gene {g}"
        return f"{'Sept' if g.month == 9 else 'March'}{g.year % 100}"
    return str(g).strip()


def add(sig, claims, kind, cls, cell_state, comparison, d, stat, padj, source, selection):
    assert cls is not None, sig
    d = d.reset_index(drop=True)
    for i, r in d.iterrows():
        rows.append(dict(signature_id=f"{PAPER}__{sig}", paper=PAPER, claim_ids=";".join(claims), kind=kind,
                         cell_type=cls, cell_state=cell_state, comparison=comparison, gene=r["gene"], rank=i + 1,
                         stat=r[stat], padj=r[padj] if padj else "", source=source, selection=selection))


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


# ---------------------------------------------------------------- tables, identified from their legend sheets
legend = {n: " ".join(pd.read_excel(SUPP / D[n], sheet_name=0, header=None).iloc[:, 0].astype(str)) for n in D}
assert "whole lung data set" in legend[1] and "FindAllMarkers" in legend[1]
assert "realtime regression results for 26 different cell types" in legend[2]
assert "high resolution data set" in legend[3] and "rank_genes" in legend[3]
assert "convergence fit" in legend[4] and "ADI to AT1 fit" in legend[5]
assert "cell-cell communication" in legend[6]

d1 = pd.read_excel(SUPP / D[1], sheet_name="Supplementary Table 1")
n_dates = int(d1.gene.map(lambda g: isinstance(g, (datetime.datetime, pd.Timestamp))).sum())
d1["gene"] = d1.gene.map(restore_gene)
assert set(d1["annotated cluster"]) == set(D1_TO_CLASS), set(d1["annotated cluster"]) ^ set(D1_TO_CLASS)
d2 = pd.read_excel(SUPP / D[2], sheet_name=None)
d2.pop("overview")
d3 = pd.read_excel(SUPP / D[3], sheet_name=None)
for s in ["resolution_2", "cell_types_2"]:
    assert d3[s].gene.map(lambda g: isinstance(g, str)).all(), f"Data 3 {s}: non-text gene symbols"
assert set(d3["cell_types_2"].cluster) == set(D3_TO_CLASS)
d4 = pd.read_excel(SUPP / D[4], sheet_name=1)
d5 = pd.read_excel(SUPP / D[5], sheet_name=1)

# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
print("  Data 1-6 identified from their legend sheets: ok")
print(f"  Data 1: {n_dates} gene symbols stored as Excel dates, restored to Sept<n>/March<n>")
print(f"  Data 2: {len(d2)} cell-type sheets vs reported 26 cell types")
assert len(d2) == 26
genes_sig, n_bad = set(), 0
for s, d in d2.items():
    p = pd.to_numeric(d.adj_pval, errors="coerce")
    n_bad += int((p > 1).sum())
    genes_sig |= set(d.gene[p < 0.1])
print(f"  Data 2: {len(genes_sig)} genes with adj_pval < 0.1 in at least one cell type vs reported 6660 (C06); "
      f"{n_bad} rows have adj_pval > 1 (decimal point lost in the file), so the count cannot match exactly")
assert abs(len(genes_sig) - 6660) / 6660 < 0.02
for n, rep in [(4, 3036), (5, 1150)]:
    d = d4 if n == 4 else d5
    p = d.pvalue.astype(float)
    bonf = int((np.minimum(p * len(p), 1) < 0.05).sum())
    print(f"  Data {n}: {len(d)} genes, {bonf} at Bonferroni p < 0.05, {int((p < 0.001).sum())} at p < 0.001 vs "
          f"reported {rep} trajectory genes (trajectory claims; not a signature source)")


def d1_cluster(name):
    d = d1[d1["annotated cluster"] == name]
    return d[(d.p_val_adj < 0.05) & (d.avg_logFC > 0)].sort_values("avg_logFC", ascending=False)


for name, g, cid in [("recruited monocytes", "Ly6c2", "C02"), ("M2 macrophages", "Arg1", "C03"),
                     ("Myofibroblasts", "Acta2", "C04"), ("resolution macrophages", "Mfge8", "C05"),
                     ("Krt8+ ADI", "Krt8", "C08"), ("activated AT2", "Lcn2", "C11")]:
    d = d1_cluster(name).reset_index(drop=True)
    r = d.index[d.gene == g]
    print(f"  Data 1 {name}: {g} rank {r[0] + 1 if len(r) else 'absent'} of {len(d)} markers "
          f"(avg_logFC {d.avg_logFC[r[0]]:.2f}) ({cid})" if len(r) else f"  Data 1 {name}: {g} absent ({cid})")
    assert len(r) and r[0] < 20, (name, g)
ct2 = d3["cell_types_2"]


def d3_group(sheet, name):
    d = d3[sheet]
    d = d[d.cluster == name]
    return d[(d.pval_adj < 0.05) & (d.logfoldchange > 0)].sort_values("logfoldchange", ascending=False)


r10 = d3["resolution_2"][d3["resolution_2"].cluster == 10].reset_index(drop=True)
top10 = list(r10.gene.head(10))
print(f"  Data 3 resolution_2 cluster 10 top 10 by score: {', '.join(top10)} (C20: MHC-II+ club, H2-Ab1, Cst3)")
assert {"Scgb1a1", "Cst3", "H2-Ab1"} <= set(top10)
aat2 = ct2[ct2.cluster == "activated AT2"].set_index("gene")
print(f"  Data 3 activated AT2: Lcn2 logFC {aat2.loc['Lcn2', 'logfoldchange']:.2f}, Il33 "
      f"{aat2.loc['Il33', 'logfoldchange']:.2f} (C11)")
assert aat2.loc["Lcn2", "pval_adj"] < 0.05 and aat2.loc["Il33", "pval_adj"] < 0.05
adi = ct2[ct2.cluster == "Krt8 ADI"].set_index("gene")
named = ["Krt8", "Areg", "Hbegf", "Itgb6", "Ctgf", "Edn1", "Lgals3"]
print("  Data 3 Krt8 ADI vs other epithelial cells: " + ", ".join(
    f"{g} {adi.loc[g, 'logfoldchange']:.2f}" if g in adi.index else f"{g} not in top 400" for g in named)
    + " (C07, C15)")
assert adi.loc["Krt8", "pval_adj"] < 0.05
at1 = ct2[ct2.cluster == "AT1 cells"].set_index("gene")
print("  Data 3 AT1 cells: " + ", ".join(
    f"{g} {at1.loc[g, 'logfoldchange']:.2f}" if g in at1.index else f"{g} not in top 400"
    for g in ["Hopx", "Gata6", "Wwc1", "Fgf1", "Npnt", "Agrn", "Vegfa", "Sema3e"]) + " (C27)")

# ---------------------------------------------------------------- state markers, whole-lung data (Data 1)
SEL1 = ("p_val_adj<0.05 & avg_logFC>0 (Seurat FindAllMarkers, Wilcoxon, cluster vs all other whole-lung cells), "
        "top 100 by avg_logFC")
WL = [  # (signature name, annotated cluster, cell_state, claims)
    ("WL_Ly6c2_recruited_monocytes_markers", "recruited monocytes", "Ly6c2+ recruited monocytes", ["strunz2020-C02"]),
    ("WL_Arg1_M2_macrophages_markers", "M2 macrophages", "Arg1+ M2 macrophages", ["strunz2020-C03"]),
    ("WL_Acta2_myofibroblasts_markers", "Myofibroblasts", "Acta2+ myofibroblasts", ["strunz2020-C04"]),
    ("WL_Mfge8_resolution_macrophages_markers", "resolution macrophages", "Mfge8+ resolution macrophages",
     ["strunz2020-C05"]),
    ("WL_Krt8_ADI_markers", "Krt8+ ADI", "Krt8+ ADI", ["strunz2020-C08"]),
]
for sig, name, state, claims in WL:
    add(sig, claims, "state_markers", D1_TO_CLASS[name], state, "", d1_cluster(name).head(100), "avg_logFC",
        "p_val_adj", f"{D[1]}|Supplementary Table 1|{name}", SEL1)

# ---------------------------------------------------------------- state markers, epithelial high-resolution (Data 3)
SEL3 = ("pval_adj<0.05 & logfoldchange>0 among the published top 400 (Scanpy rank_genes_groups, Wilcoxon, {g} vs all "
        "other epithelial cells), top 100 by logfoldchange")
HR = [  # (signature name, sheet, group, class, cell_state, claims)
    ("HR_Krt8_ADI_markers", "cell_types_2", "Krt8 ADI", D3_TO_CLASS["Krt8 ADI"], "Krt8+ ADI",
     ["strunz2020-C07", "strunz2020-C09"]),
    ("HR_activated_AT2_markers", "cell_types_2", "activated AT2", D3_TO_CLASS["activated AT2"], "activated AT2",
     ["strunz2020-C11"]),
    ("HR_activated_club_markers", "cell_types_2", "activated club cells", D3_TO_CLASS["activated club cells"],
     "activated club cells", ["strunz2020-C21"]),
    ("HR_MHCII_club_cluster10_markers", "resolution_2", 10, D3_RES2_TO_CLASS[10], "MHC-II+ club cells (cluster 10)",
     ["strunz2020-C20"]),
]
for sig, sheet, grp, cls, state, claims in HR:
    add(sig, claims, "state_markers", cls, state, "", d3_group(sheet, grp).head(100), "logfoldchange", "pval_adj",
        f"{D[3]}|{sheet}|{grp}", SEL3.format(g=f"{sheet} group {grp}"))

# ---------------------------------------------------------------- unresolved
NAMED = "claim rests on genes named in the text; the claim's genes field is used"
unres("strunz2020-C06", "6660 genes changing after injury in at least one cell type (Supplementary Data 2)",
      "Data 2 is a likelihood-ratio test of detection over the time course with no fold change or direction, so no "
      "de_up/de_down list can be formed; many p values in the file lost their decimal point; the claim is a count")
unres("strunz2020-C15", "Areg, Hbegf, Itgb6, Ctgf, Edn1, Lgals3 higher in Krt8+ ADI than other alveolar states",
      NAMED + " (six profibrotic factors); Data 3 lists Areg, Hbegf, Itgb6, Edn1, Lgals3 among the Krt8 ADI markers "
      "(Ctgf not in the top 400); the full ADI marker list is linked to C07/C09")
unres("strunz2020-C16", "MSigDB Hallmark EMT, MYC targets, oxidative phosphorylation in Krt8+ ADI",
      "pathway names only; the paper lists no member genes or leading edge")
unres("strunz2020-C17", "Hallmark p53 pathway, TNFA signalling via NFkB, senescence features in Krt8+ ADI",
      "pathway names only; the paper lists no member genes; the claim's genes field (Trp53inp1, Nupr1, Atf4) is used")
unres("strunz2020-C27", "Hopx, Gata6, Wwc1, Fgf1, Npnt, Agrn, Vegfa, Sema3e in mature AT1 cells",
      NAMED + " (marker recovery of named genes); the general AT1 marker list (Data 3) would test a different claim")
unres("strunz2020-C30", "human KRT5-/KRT17+ aberrant basaloid signature (re-analysis of GSE135893)",
      "human signature not in the supplement; every supplementary table is mouse and cannot be linked to a human claim")
unres("strunz2020-C32", "human KRT5-/KRT17+ basaloid signature scored in mouse Krt8+ ADI (matchScore similarity)",
      "the human basaloid gene list is not in the supplement; the claim is a cross-species similarity score, not a "
      "single-species gene list")
unres("strunz2020-C33", "persistent AT2-derived state signature of Cdc42-knockout mice (ref. 44, GEO)",
      "external signature, not in the supplement")

# ---------------------------------------------------------------- coverage: every claim that needs genes is placed
linked = {c for r in rows for c in r["claim_ids"].split(";")} | {u["claim_id"] for u in unresolved}
claims_all = yaml.safe_load(open(ROOT / "claims" / f"{PAPER}.yaml"))
need = [c["id"] for c in claims_all if c["test_template"] in ("state_signature", "geneset_shift", "de_pseudobulk")
        or (c["test_template"] == "composition_donor" and (c.get("cell_state") or "").strip())]
missing = [c for c in need if c not in linked]
assert not missing, f"claims without signature or unresolved entry: {missing}"
by_id = {c["id"]: c for c in claims_all}
species = pd.read_csv(ROOT / "claims" / "claim_species.tsv", sep="\t").set_index("claim_id")["species"]
for r in rows:  # signatures_per_class: each row's class must be one of the claim's classes (or the claim is All)
    for cid in r["claim_ids"].split(";"):
        cts = [x.strip() for x in str(by_id[cid]["cell_type"]).split(";")]
        assert r["cell_type"] in cts or "All" in cts, (r["signature_id"], cid, cts)
        assert species[cid] in ("mouse", "any"), (cid, species[cid])  # all linked tables are mouse
        assert by_id[cid]["notes"].startswith("mouse"), cid

# ---------------------------------------------------------------- write
OUT.mkdir(parents=True, exist_ok=True)
sig = pd.DataFrame(rows, columns=COLS)
sig.to_csv(OUT / f"{PAPER}.tsv", sep="\t", index=False)
pd.DataFrame(unresolved, columns=["claim_id", "term", "reason"]).to_csv(
    OUT / f"{PAPER}_unresolved.tsv", sep="\t", index=False)

print(f"\n{PAPER}: {sig.signature_id.nunique()} signatures, {len(sig)} rows -> {OUT / (PAPER + '.tsv')}")
summ = sig.groupby("signature_id", sort=False).agg(kind=("kind", "first"), cell_type=("cell_type", "first"),
                                                     n=("gene", "size"), claim_ids=("claim_ids", "first"))
print(summ.to_string())
print(f"unresolved: {len(unresolved)} -> {OUT / (PAPER + '_unresolved.tsv')}")
for u in unresolved:
    print(f"  {u['claim_id']}: {u['term'][:80]}")
