"""Gene signatures for adams2020 claims (see claims/SIGNATURES.md).

Source: Science Advances data S1-S13 (raw/supplements/adams2020/aba1983_Data_S*.txt), tab-separated.
  S2-S5  Wilcoxon markers per cell type on subject-averaged expression, within lineage
         (S2 epithelial, S3 endothelial/stromal, S4 myeloid, S5 lymphoid); columns log1p_FC, wilcox.fdr.
  S6     markers per cell type against all other cells (logFC, logDOR, no p value).
  S8     IPF vs control DE per cell type (subject-averaged Wilcoxon; only genes with FDR < 0.05 are listed).
  S9     COPD vs control DE; S10 IPF vs COPD DE (same format as S8).
  S12    Wilcoxon tests of nonzero per-subject proportions, IPF vs control (composition).
  S1 library QC, S7 cell counts per subject, S11 UMAP parameters, S13 antibodies: no gene lists.
The top-300 PageRank genes of the GRN analysis (claim C28) are not in the supplement.

Run (from the project root): python -I src/lfclaims/signatures/adams2020.py
"""
from pathlib import Path

import pandas as pd

PAPER = "adams2020"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]

# Authors' cell-type names -> the field's cell classes (config/schema.toml), same rules as build/_common.CLASS_RULES.
AUTHOR_TO_CLASS = {
    "AT1": "AT1", "AT2": "AT2", "Aberrant Basaloid": "Transitional epithelial", "Basal": "Basal",
    "Ciliated": "Ciliated", "Club": "Secretory", "Goblet": "Secretory", "Ionocyte": "Epithelial (other)",
    "PNEC": "Epithelial (other)", "Mesothelial": "Mesothelial",
    "Fibroblast": "Fibroblasts", "Myofibroblast": "Myofibroblasts", "SMC": "Smooth muscle",
    "Pericytes": "Pericytes", "Lymphatic": "Lymphatic endothelial",
    "VE Arterial": "Endothelial", "VE Capillary A": "Endothelial", "VE Capillary B": "Endothelial",
    "VE Peribronchial": "Endothelial", "VE Venous": "Endothelial",
    "Macrophage": "Macrophages", "Macrophage Alveolar": "Macrophages",
    "cMonocyte": "Monocytes", "ncMonocyte": "Monocytes",
    "cDC1": "Dendritic cells", "cDC2": "Dendritic cells", "DC Langerhans": "Dendritic cells",
    "DC Mature": "Dendritic cells", "pDC": "Dendritic cells", "Mast": "Mast cells",
    "B": "B cells", "B Plasma": "Plasma cells", "NK": "NK cells", "ILC A": "NK cells", "ILC B": "NK cells",
    "T": "T cells", "T Cytotoxic": "T cells", "T Regulatory": "T cells",
}

rows, unresolved = [], []


def read(s):
    d = pd.read_csv(SUPP / f"aba1983_Data_{s}.txt", sep="\t")
    unknown = set(d["cellType"]) - set(AUTHOR_TO_CLASS) if "cellType" in d else set()
    assert not unknown, f"{s}: cell types without a class: {unknown}"
    return d


def add(sig, claims, kind, author_ct, comparison, d, stat, padj, source, selection):
    d = d.reset_index(drop=True)
    for i, r in d.iterrows():
        rows.append(dict(signature_id=f"{PAPER}__{sig}", paper=PAPER, claim_ids=";".join(claims), kind=kind,
                         cell_type=AUTHOR_TO_CLASS[author_ct], cell_state=author_ct, comparison=comparison,
                         gene=str(r["gene"]).strip(), rank=i + 1, stat=r[stat], padj=r[padj] if padj else "",
                         source=source, selection=selection))


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


def slug(s):
    return s.replace(" ", "_")


# ---------------------------------------------------------------- tables
mk = {s: read(s) for s in ["S2", "S3", "S4", "S5"]}
s6 = read("S6")
de = {"S8": read("S8"), "S10": read("S10")}
s12 = pd.read_csv(SUPP / "aba1983_Data_S12.txt", sep="\t").set_index("CellType")

# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
checks = [  # (cell type, column, reported, tolerance, where reported)
    ("VE Peribronchial", "Wilcoxon_pVal_fdr", 8.06e-5, 0.01e-5, "C14: pVE IPF vs control FDR P = 8.06e-5"),
    ("DC Langerhans", "FoldChange", 2.3, 0.05, "C23: Langerhans DC 2.3-fold"),
    ("DC Langerhans", "Wilcoxon_pVal_fdr", 0.078, 0.0005, "C23: FDR P = 0.078"),
    ("T Regulatory", "FoldChange", 1.9, 0.05, "C24: Treg 1.9-fold"),
    ("T Regulatory", "Wilcoxon_pVal_fdr", 0.054, 0.0005, "C24: FDR P = 0.054"),
]
for ct, col, rep, tol, what in checks:
    v = float(s12.loc[ct, col])
    print(f"  S12 {ct} {col} = {v:.4g} vs reported {rep} ({what})")
    assert abs(v - rep) <= tol, what
for ct in ["AT1", "AT2"]:
    v = float(s12.loc[ct, "Wilcoxon_pVal_fdr"])
    print(f"  S12 {ct} FDR = {v:.3g} vs reported < 5e-6 (C04/C05)")
    assert v < 5e-6
n_ab = int(s6.loc[s6.cellType == "Aberrant Basaloid", "nCells.in"].iloc[0])
print(f"  S6 Aberrant Basaloid nCells.in = {n_ab} vs reported 483 cells, given as 448 IPF + 33 COPD = 481 (C07/C10); "
      "the table matches the per-disease split, the text total is off by 2")
assert n_ab == 448 + 33
for s, d in de.items():
    assert (d["wilcox.fdr"] < 0.05).all(), f"{s}: table holds genes with FDR >= 0.05"
print("  S8/S10 hold only genes with wilcox.fdr < 0.05 (published significant lists): ok")
ab = mk["S2"][mk["S2"].cellType == "Aberrant Basaloid"].set_index("gene")
for g in ["TP63", "KRT17", "LAMB3", "LAMC2", "KRT5", "KRT15"]:
    r = ab.loc[g] if g in ab.index else None
    print(f"  S2 Aberrant Basaloid {g}: " + ("absent from marker list" if r is None else
          f"log1p_FC={r['log1p_FC']:.2f} fdr={r['wilcox.fdr']:.2g}"))
assert all(ab.loc[g, "log1p_FC"] > 0 and ab.loc[g, "wilcox.fdr"] < 0.05 for g in ["TP63", "KRT17", "LAMB3", "LAMC2"])
pve = mk["S3"][(mk["S3"].cellType == "VE Peribronchial") & (mk["S3"].gene == "COL15A1")]
print(f"  S3 VE Peribronchial COL15A1: log1p_FC={pve['log1p_FC'].iloc[0]:.2f} fdr={pve['wilcox.fdr'].iloc[0]:.2g}")
assert (pve["log1p_FC"] > 0).all()
s8 = de["S8"]
for ct, genes in [("Myofibroblast", ["ACTA2", "COL1A1", "COL1A2", "COL3A1"]),
                  ("Fibroblast", ["HAS1", "HAS2", "FBN1", "CXCL14"])]:
    d = s8[s8.cellType == ct].set_index("gene")
    print(f"  S8 {ct} IPF vs control: " + ", ".join(
        f"{g} {'up' if d.loc[g, 'log1p_FC'] > 0 else 'down'}" if g in d.index else f"{g} n.s." for g in genes))
    cols = sorted(g for g in d.index if g.startswith("COL") and d.loc[g, "log1p_FC"] > 0)
    print(f"    collagens up in {ct}: {', '.join(cols)}")

# ---------------------------------------------------------------- state markers (S2-S5)
MK_SEL = "wilcox.fdr<0.05 & log1p_FC>0 (subject-averaged Wilcoxon, cell type vs rest of its lineage), top 100 by log1p_FC"
MARKERS = {  # author cell type -> (table, claims)
    "Aberrant Basaloid": ("S2", ["adams2020-C07", "adams2020-C10", "adams2020-C11", "adams2020-C13"]),
    "Goblet": ("S2", ["adams2020-C03"]),
    "VE Peribronchial": ("S3", ["adams2020-C14", "adams2020-C15", "adams2020-C16"]),
    "Fibroblast": ("S3", ["adams2020-C17"]),
    "Myofibroblast": ("S3", ["adams2020-C17"]),
    "DC Langerhans": ("S4", ["adams2020-C23"]),
    "T Regulatory": ("S5", ["adams2020-C24"]),
}
for ct, (s, claims) in MARKERS.items():
    d = mk[s]
    d = d[(d.cellType == ct) & (d["wilcox.fdr"] < 0.05) & (d["log1p_FC"] > 0)]
    d = d.sort_values("log1p_FC", ascending=False).head(100)
    add(f"{slug(ct)}_markers", claims, "state_markers", ct, "", d, "log1p_FC", "wilcox.fdr",
        f"aba1983_Data_{s}.txt", MK_SEL)

# ---------------------------------------------------------------- DE (S8 IPF vs control, S10 IPF vs COPD)
DE_SEL = "wilcox.fdr<0.05 (subject-averaged Wilcoxon, as published), split by sign of log1p_FC"
COMP = {"S8": ("IPF vs control", "IPFvsCtrl"), "S10": ("IPF vs COPD", "IPFvsCOPD")}
# C06: nearly every epithelial cell type changes in IPF vs control and vs COPD; the claim's classes are
# AT1, AT2, Basal, Secretory, Ciliated, Epithelial (other).
C06_TYPES = ["AT1", "AT2", "Basal", "Club", "Goblet", "Ciliated", "Ionocyte", "PNEC"]
DE_CLAIMS = {}  # (table, author cell type) -> claims
for s in ["S8", "S10"]:
    for ct in C06_TYPES:
        DE_CLAIMS.setdefault((s, ct), []).append("adams2020-C06")
DE_CLAIMS.setdefault(("S8", "Myofibroblast"), []).append("adams2020-C18")
# C19 (HAS1/HAS2/FBN1/CXCL14 in the invasive fibroblast archetype) is not linked to S8 Fibroblast: see unresolved.
for (s, ct), claims in DE_CLAIMS.items():
    d = de[s][de[s].cellType == ct]
    if d.empty:
        print(f"  note: {s} has no rows for {ct} (cell type not tested there)")
        continue
    comp, tag = COMP[s]
    for kind, part in [("de_up", d[d.log1p_FC > 0]), ("de_down", d[d.log1p_FC < 0])]:
        part = part.reindex(part.log1p_FC.abs().sort_values(ascending=False).index)
        if len(part):
            add(f"{slug(ct)}_{tag}_{kind.split('_')[1]}", claims, kind, ct, comp, part, "log1p_FC", "wilcox.fdr",
                f"aba1983_Data_{s}.txt", DE_SEL)

# ---------------------------------------------------------------- unresolved
unres("adams2020-C08", "EMT/senescence genes in aberrant basaloid cells (VIM, CDH2, FN1, COL1A1, TNC, HMGA2, "
      "CDKN1A, CDKN2A, CCND1, CCND2, MDM2, GDF15)",
      "claim rests on genes named in the text; the claim's genes field is used. The aberrant basaloid marker table "
      "(S2) would replace them with the state's general markers, which is a different claim")
unres("adams2020-C09", "highest expression of MMP7, ITGAV/ITGB6, EPHB2, SOX9 across all cell types; SOX9 regulon",
      "ranking of named genes between cell types and a pySCENIC regulon activity; no table gives the ranking or "
      "the regulon members; the claim's genes field is used")
unres("adams2020-C19", "invasive fibroblast archetype genes (HAS1, HAS2, FBN1, CXCL14)",
      "claim is about the far end of the fibroblast pseudo-time (Fig. 4E heat map), not the whole class; data S8 "
      "(all fibroblasts, IPF vs control) lists only CXCL14 of the four genes, so the table does not measure the claim; "
      "the claim's genes field is used")
unres("adams2020-C25","profibrotic IPF macrophage archetype",
      "archetype is a position on the authors' diffusion pseudo-time (Fig. 5C-E), not a cluster; no marker table "
      "in data S2-S6 (S4 has only the Macrophage / Macrophage Alveolar clusters)")
unres("adams2020-C28", "top 300 genes by differential PageRank centrality (IPF vs control GRN); GO terms cellular "
      "ageing, senescence, response to TGFB1, epithelial tube formation, smooth muscle differentiation",
      "gene list not in the supplement (data S13 is the antibody list); only GO term names are given")

# ---------------------------------------------------------------- coverage: every claim that needs genes is placed
import yaml  # noqa: E402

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
