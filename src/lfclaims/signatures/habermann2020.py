"""Gene signatures for habermann2020 claims (see claims/SIGNATURES.md).

Source: Science Advances supplementary tables (raw/supplements/habermann2020/), read in place.
  aba1972_Table_S5.zip  the paper's table S5, folder "Table_S4_DEG_analysis": Seurat FindMarkers tables
                        (p_val, avg_logFC, pct.1, pct.2, p_val_adj; prefiltered at |avg_logFC| > 0.25):
                        Disease_vs_Control/ (PF vs control per cell type; positive = up in PF),
                        CT_vs_all_per_group/ (cell type vs the rest of its lineage: allepi, allmeso, allendo,
                        allimmune), IPF_vs_NonIPF/, IPF_only/, Control_only_CT_vs_all/, KRT5_KRT17_DEG/, Mesenchymal/.
  aba1972_Table_S7.zip  the paper's table S7, folder "Table S5 - KRT5KRT17_DE": KRT5-/KRT17+ vs all epithelial,
                        vs basal, vs AT1, vs AT2.
  aba1972_Table_S8.zip  heat-map genes (q values) along the AT2 / SCGB3A2+ -> KRT5-/KRT17+ trajectories (trajectory
                        claims only; not a signature source here).
  aba1972_Table_S9.xlsx HOMER SOX / NR1D1 motif hits (trajectory claim C22; not a signature source).
  aba1972_Table_S10.txt iTALK ligand-receptor pairs (communication claim C27; not a signature source).
  aba1972_Table_S2.csv  library metadata.
Table S3 (annotation markers) and S4 (cell-type proportions) were not downloaded; state markers come from
CT_vs_all_per_group (and table S7 for KRT5-/KRT17+ cells).

Run (from the project root): python -I src/lfclaims/signatures/habermann2020.py
"""
import io
import zipfile
from pathlib import Path

import pandas as pd
import yaml

PAPER = "habermann2020"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]
Z5, Z7 = "aba1972_Table_S5.zip", "aba1972_Table_S7.zip"
S5_DIR = "Table_S4_DEG_analysis/"
S7_DIR = "Table S5 - KRT5KRT17_DE/"

# Authors' cell-type names (as in the file names) -> the field's cell classes (config/schema.toml), same rules as
# build/_common.CLASS_RULES; proliferating cells are mixed lineages and have no class (None).
AUTHOR_TO_CLASS = {
    "AT1": "AT1", "AT2": "AT2", "Transitional_AT2": "Transitional epithelial",
    "KRT5-KRT17+": "Transitional epithelial", "Basal": "Basal",
    "SCGB3A2+": "Secretory", "SCGB3A2+_SCGB1A1+": "Secretory", "MUC5B+": "Secretory", "MUC5AC+_High": "Secretory",
    "Ciliated": "Ciliated", "Differentiating_Ciliated": "Ciliated", "Proliferating_Epithelial_Cells": None,
    "Fibroblasts": "Fibroblasts", "PLIN2+_Fibroblasts": "Fibroblasts", "HAS1_High_Fibroblasts": "Fibroblasts",
    "Myofibroblasts": "Myofibroblasts", "Smooth_Muscle_Cells": "Smooth muscle", "Mesothelial_Cells": "Mesothelial",
    "Endothelial_Cells": "Endothelial", "Lymphatic_Endothelial_Cells": "Lymphatic endothelial",
    "Macrophages": "Macrophages", "Proliferating_Macrophages": None, "Monocytes": "Monocytes",
    "cDCs": "Dendritic cells", "pDCs": "Dendritic cells", "Mast_Cells": "Mast cells",
    "T_Cells": "T cells", "Proliferating_T_Cells": None, "NK_Cells": "NK cells",
    "B_Cells": "B cells", "Plasma_Cells": "Plasma cells",
}

rows, unresolved = [], []
_zips = {}


def read(zname, member):
    """One FindMarkers csv from a zip, read in place; None if the file is empty."""
    z = _zips.setdefault(zname, zipfile.ZipFile(SUPP / zname))
    b = z.read(member)
    if len(b.strip()) < 5:
        return None
    d = pd.read_csv(io.BytesIO(b), index_col=0)
    d.index = d.index.astype(str).str.strip()
    d.index.name = "gene"
    return d[["avg_logFC", "p_val_adj"]].astype(float).reset_index()


def add(sig, claims, kind, author_ct, cell_state, comparison, d, source, selection):
    cls = AUTHOR_TO_CLASS[author_ct]
    assert cls is not None, author_ct
    d = d.reset_index(drop=True)
    for i, r in d.iterrows():
        rows.append(dict(signature_id=f"{PAPER}__{sig}", paper=PAPER, claim_ids=";".join(claims), kind=kind,
                         cell_type=cls, cell_state=cell_state, comparison=comparison, gene=r["gene"], rank=i + 1,
                         stat=r["avg_logFC"], padj=r["p_val_adj"], source=source, selection=selection))


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


def by_fc(d):
    return d.reindex(d.avg_logFC.abs().sort_values(ascending=False).index)


# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
k_all = read(Z7, S7_DIR + "KRT5:KRT17_vs_allepi.csv")
k_bas = read(Z7, S7_DIR + "krt17_vs_basal.csv")
n_all = int(((k_all.avg_logFC > 0.5) & (k_all.p_val_adj < 0.1)).sum())
n_bas = int(((k_bas.avg_logFC > 0.5) & (k_bas.p_val_adj < 0.1)).sum())
print(f"  S7 KRT5-/KRT17+ vs basal: {n_bas} genes up (logFC>0.5, FDR<0.1) vs reported 227 (C14)")
assert n_bas == 227
print(f"  S7 KRT5-/KRT17+ vs all epithelial: {n_all} genes up (logFC>0.5, FDR<0.1) vs reported 240 (C11) -> "
      f"{'match' if n_all == 240 else 'MISMATCH (+%d); the table is used as published' % (n_all - 240)}")
for g in ["KRT17", "COL1A1", "FN1", "MMP7", "SOX9", "CDKN2A", "KRT5"]:
    r = k_all[k_all.gene == g]
    print(f"    {g}: " + ("not in table" if r.empty else
          f"avg_logFC={r.avg_logFC.iloc[0]:.2f} p_adj={r.p_val_adj.iloc[0]:.2g}"))
assert k_all.set_index("gene").loc["COL1A1", "avg_logFC"] > 0.5
dvc = {}
for m in _zips.setdefault(Z5, zipfile.ZipFile(SUPP / Z5)).namelist():
    if m.startswith(S5_DIR + "Disease_vs_Control/") and m.endswith("_disease_vs_control_.csv"):
        ct = m.split("/")[-1].replace("_disease_vs_control_.csv", "")
        assert ct in AUTHOR_TO_CLASS, f"no class for {ct}"
        dvc[ct] = read(Z5, m)
for ct in ["AT2", "Transitional_AT2"]:
    r = dvc[ct].set_index("gene").loc["NR1D1"]
    print(f"  S5 PF vs control {ct} NR1D1: avg_logFC={r.avg_logFC:.2f} p_adj={r.p_val_adj:.2g} (C21: down in PF)")
    assert r.avg_logFC < 0 and r.p_val_adj < 0.01
mmp7 = [ct for ct, d in dvc.items() if d is not None and
        ((d.gene == "MMP7") & (d.avg_logFC > 0) & (d.p_val_adj < 0.01)).any()]
cdk = [ct for ct, d in dvc.items() if d is not None and ((d.gene == "CDKN2A") & (d.p_val_adj < 0.01)).any()]
print(f"  S5 PF vs control MMP7 up (p_adj<0.01) in {len(mmp7)} cell types: {', '.join(sorted(mmp7))}; CDKN2A DE in "
      f"{len(cdk)} (C25: MMP7 in many, CDKN2A in fewer)")
assert len(mmp7) > len(cdk)
print("  S5 PF vs control, genes at p_adj<0.01 per cell type (C24: 'hundreds' per cell type with >50 cells per group):")
print("    " + ", ".join(f"{ct} {'empty' if d is None else int((d.p_val_adj < 0.01).sum())}"
                         for ct, d in sorted(dvc.items())))
assert dvc["HAS1_High_Fibroblasts"] is None  # Methods: too few control HAS1hi cells for PF vs control DE

# ---------------------------------------------------------------- state markers
MK_SEL = "p_val_adj<0.05 & avg_logFC>0 (Seurat FindMarkers, {vs}), top 100 by avg_logFC"
MARKERS = [  # (signature name, author cell type, cell_state, zip, member, vs-text, claims)
    ("KRT5-KRT17+_markers", "KRT5-KRT17+", "KRT5-/KRT17+", Z7, S7_DIR + "KRT5:KRT17_vs_allepi.csv",
     "vs all other epithelial cells", ["habermann2020-C03", "habermann2020-C11", "habermann2020-C28"]),
    ("SCGB3A2+_markers", "SCGB3A2+", "SCGB3A2+", Z5, S5_DIR + "CT_vs_all_per_group/SCGB3A2_vs_allepi.csv",
     "vs all other epithelial cells", ["habermann2020-C02", "habermann2020-C28"]),
    ("Transitional_AT2_markers", "Transitional_AT2", "Transitional AT2", Z5,
     S5_DIR + "CT_vs_all_per_group/Transitional_AT2_vs_allepi.csv", "vs all other epithelial cells",
     ["habermann2020-C05", "habermann2020-C17", "habermann2020-C28"]),
    ("Myofibroblasts_markers", "Myofibroblasts", "Myofibroblasts (ACTA2+)", Z5,
     S5_DIR + "CT_vs_all_per_group/Myofibroblasts_allmeso_.csv", "vs all other mesenchymal cells",
     ["habermann2020-C07"]),
    ("PLIN2+_Fibroblasts_markers", "PLIN2+_Fibroblasts", "PLIN2+ Fibroblasts", Z5,
     S5_DIR + "CT_vs_all_per_group/PLIN2+_Fibroblasts_allmeso_.csv", "vs all other mesenchymal cells",
     ["habermann2020-C08", "habermann2020-C28"]),
    ("HAS1_High_Fibroblasts_markers", "HAS1_High_Fibroblasts", "HAS1 High Fibroblasts", Z5,
     S5_DIR + "CT_vs_all_per_group/HAS1_High_Fibroblasts_allmeso_.csv", "vs all other mesenchymal cells",
     ["habermann2020-C09", "habermann2020-C10"]),
]
for sig, ct, state, z, member, vs, claims in MARKERS:
    d = read(z, member)
    d = d[(d.p_val_adj < 0.05) & (d.avg_logFC > 0)].sort_values("avg_logFC", ascending=False).head(100)
    add(sig, claims, "state_markers", ct, state, "", d, f"{z}|{member}", MK_SEL.format(vs=vs))

# ---------------------------------------------------------------- DE: KRT5-/KRT17+ vs basal (table S7), C14
sel = "p_val_adj<0.1 & |avg_logFC|>0.5 (authors' threshold, Seurat FindMarkers), split by sign"
k = k_bas[(k_bas.p_val_adj < 0.1) & (k_bas.avg_logFC.abs() > 0.5)]
for kind, part in [("de_up", k[k.avg_logFC > 0]), ("de_down", k[k.avg_logFC < 0])]:
    add(f"KRT5-KRT17+_vs_Basal_{kind.split('_')[1]}", ["habermann2020-C14"], kind, "KRT5-KRT17+", "KRT5-/KRT17+",
        "KRT5-/KRT17+ cells vs basal cells", by_fc(part), f"{Z7}|{S7_DIR}krt17_vs_basal.csv", sel)

# ---------------------------------------------------------------- DE: PF vs control per cell type (table S5), C24
# The claim covers cell types with > 50 cells in both groups. Excluded: proliferating cells (no class),
# HAS1hi (empty table), KRT5-/KRT17+ and PLIN2+ fibroblasts (too few control cells for this DE, Methods / C03, C08).
EXCLUDE_C24 = {"KRT5-KRT17+", "PLIN2+_Fibroblasts", "HAS1_High_Fibroblasts"}
sel = "p_val_adj<0.01 (authors' threshold; Seurat FindMarkers negative binomial, |avg_logFC|>0.25), split by sign"
for ct, d in sorted(dvc.items()):
    if d is None or AUTHOR_TO_CLASS[ct] is None or ct in EXCLUDE_C24:
        continue
    d = d[d.p_val_adj < 0.01]
    member = f"{S5_DIR}Disease_vs_Control/{ct}_disease_vs_control_.csv"
    for kind, part in [("de_up", d[d.avg_logFC > 0]), ("de_down", d[d.avg_logFC < 0])]:
        if len(part):
            add(f"{ct}_PFvsCtrl_{kind.split('_')[1]}", ["habermann2020-C24"], kind, ct, ct.replace("_", " "),
                "PF vs control", by_fc(part), f"{Z5}|{member}", sel)

# ---------------------------------------------------------------- unresolved
NAMED = "claim rests on genes named in the text; the claim's genes field is used"
unres("habermann2020-C12", "SOX9, NAPSA, ITGB6 in KRT5-/KRT17+ cells; main source of MMP7, ITGB6, CDKN2A",
      NAMED + "; 'main source' is a ranking between cell types, which no table gives")
unres("habermann2020-C13", "TP63+ but KRT5-, ACTA2-, PDGFRA-, S100A4- (vs basal and mesenchymal cells)",
      NAMED + " (presence and absence of single genes); replacing them with the marker table would change the claim")
unres("habermann2020-C15", "MUC5B expressed mainly by SCGB1A1+ secretory cells rather than SPDEF-high MUC5AC+ cells",
      "attribution of one gene's expression between secretory subpopulations (a ranking); no table compares the "
      "subtypes; the claim's genes field is used")
unres("habermann2020-C16", "alveolar programmes (NKX2-1, HOPX, CAV1, surfactant genes, MHC class II) in SCGB3A2+ "
      "vs SCGB3A2+/SCGB1A1+ cells",
      "no table compares the two secretory subtypes directly (each is only tested vs all epithelial cells); "
      "surfactant and MHC class II members are not listed; the claim's genes field is used")
unres("habermann2020-C21", "NR1D1 in AT2 and transitional AT2 cells, PF vs control",
      NAMED + " (one gene); confirmed in table S5 (down in PF in both); the full PF vs control tables are linked "
      "to C24")
unres("habermann2020-C25", "MMP7 up in many cell types, CDKN2A in fewer, PF vs control",
      NAMED + " (two genes, counted across cell types); table S5 has MMP7 up in 7 epithelial cell types and CDKN2A "
      "in none at p_adj<0.01; the full tables are linked to C24")
unres("habermann2020-C26", "ECM genes previously reported as increased in IPF (Fig. 1F heat map)",
      "the gene list is only in the Fig. 1F heat map, not in the supplement")

# ---------------------------------------------------------------- coverage: every claim that needs genes is placed
linked = {c for r in rows for c in r["claim_ids"].split(";")} | {u["claim_id"] for u in unresolved}
claims_all = yaml.safe_load(open(ROOT / "claims" / f"{PAPER}.yaml"))
need = [c["id"] for c in claims_all if c["test_template"] in ("state_signature", "geneset_shift", "de_pseudobulk")
        or (c["test_template"] == "composition_donor" and (c.get("cell_state") or "").strip())]
missing = [c for c in need if c not in linked]
assert not missing, f"claims without signature or unresolved entry: {missing}"
by_id = {c["id"]: c for c in claims_all}
for r in rows:  # signatures_per_class: each row's class must be one of the claim's classes (or the claim is All)
    for cid in r["claim_ids"].split(";"):
        cts = [x.strip() for x in str(by_id[cid]["cell_type"]).split(";")]
        assert r["cell_type"] in cts or "All" in cts, (r["signature_id"], cid, cts)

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
