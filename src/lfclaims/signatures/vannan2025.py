"""Gene signatures for vannan2025 claims (see claims/SIGNATURES.md).

Source: Nature Genetics supplementary files (raw/supplements/vannan2025/), read in place; every sheet carries its title
in the first row, which identifies it. Xenium data, 343-gene panel: every expression table covers only panel genes.
  MOESM4  Supplementary Data 1: per-cell-type limma slopes of gene expression on percent pathology (panel genes only).
  MOESM5  Supplementary Tables 1-19:
    1 sample / donor metadata; 2 cell counts per sample and cell type; 3 / 11 proximity enrichment (cell pairs, by
    niche); 4 / 5 propeller cell-type proportion tests by sample category; 6 percent pathology per sample; 7 cell-type
    proportions vs percent pathology; 8 genes vs percent pathology (all cells; panel genes only); 9 genes per transcript
    niche; 10 genes of the composite scores used to mark four cell types in the Visium HD data (chosen from published
    studies, per the Methods); 12 GO / PANTHER categories of the KRT5-/KRT17+ genes (term ids and names only, no
    member genes); 13-17 airspace pseudotime (airspace metadata, genes, cell types, niches); 18 / 19 pseudotime gene
    clusters and per-cell-type pseudotime genes.
No table gives cell-type markers from a differential test of this dataset (the annotation markers are not in the
supplement), so the only state lists are the Visium HD score genes of Table 10. The pathology and pseudotime gene tables
(Supplementary Data 1, Tables 8, 14, 18, 19) are restricted to the 343-gene panel; no claim that needs genes is about
them as a whole (the pathology / pseudotime claims name single genes or count associations), so none is used here.

Run (from the project root): python -I src/lfclaims/signatures/vannan2025.py
"""
from pathlib import Path

import pandas as pd
import yaml

PAPER = "vannan2025"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]
F4, F5 = "41588_2025_2080_MOESM4_ESM.xlsx", "41588_2025_2080_MOESM5_ESM.xlsx"

# Authors' cell types named in Supplementary Table 10 -> the field's cell classes (config/schema.toml), as
# build/_common.CLASS_RULES assigns them.
AUTHOR_TO_CLASS = {
    "KRT5-/KRT17+": "Transitional epithelial", "Alveolar Macrophages": "Macrophages",
    "SPP1+ Macrophages": "Macrophages", "Activated Fibrotic FBs": "Fibroblasts",
}
MACROPHAGES = ["Alveolar Macrophages", "Interstitial Macrophages", "Macrophages - IFN-activated", "SPP1+ Macrophages"]

rows, unresolved = [], []


def st(n):
    """Supplementary Table n: title row checked, header on the second row."""
    sheet = f"Supplementary Table {n}"
    t = str(pd.read_excel(SUPP / F5, sheet_name=sheet, header=None, nrows=1).iloc[0, 0])
    assert t.startswith(f"Supplementary Table {n}"), (n, t)
    return pd.read_excel(SUPP / F5, sheet_name=sheet, header=1)


def add(sig, claims, kind, author_ct, cell_state, comparison, d, source, selection):
    d = d.reset_index(drop=True)
    for i, r in d.iterrows():
        rows.append(dict(signature_id=f"{PAPER}__{sig}", paper=PAPER, claim_ids=";".join(claims), kind=kind,
                         cell_type=AUTHOR_TO_CLASS[author_ct], cell_state=cell_state, comparison=comparison,
                         gene=str(r["Gene"]).strip(), rank=i + 1, stat="", padj="", source=source,
                         selection=selection))


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


# ---------------------------------------------------------------- tables
t1, t2, t5, t6, t8, t10, t12, t18 = (st(n) for n in [1, 2, 5, 6, 8, 10, 12, 18])
sd1_title = str(pd.read_excel(SUPP / F4, header=None, nrows=1).iloc[0, 0])
assert sd1_title.startswith("Supplementary Data 1: Changes in gene expresson with percent pathology"), sd1_title
sd1 = pd.read_excel(SUPP / F4, header=1)
panel = set(t8.gene)

# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
t2 = t2[t2.Sample.notna()]  # a blank row before the total row
tot = t2[t2.Sample.astype(str).str.lower().str.startswith("total")]
samples = t2.drop(tot.index)
assert int(tot["Total Cells"].iloc[0]) == int(samples["Total Cells"].sum())
cts = [c for c in t2.columns if c not in ("Sample", "Total Cells")]
n_cells = int(samples["Total Cells"].sum())
print(f"  Table 2: {len(samples)} samples, {len(cts)} cell types, {n_cells:,} cells vs reported 45 samples, 47 cell "
      "types, 1,630,319 cells")
assert len(samples) == 45 and len(cts) == 47 and n_cells == 1630319
assert int(samples[cts].sum().sum()) == n_cells
st_counts = t1.Status.value_counts().to_dict()
print(f"  Table 1: {t1.Donor_ID.nunique()} donors, {st_counts} vs reported 35 donors (9 unaffected, 26 PF)")
assert t1.Donor_ID.nunique() == 35 and st_counts.get("Control") == 9 and st_counts.get("Disease") == 26
print(f"  Table 8: {len(panel)} genes tested vs the 343-gene panel; Supplementary Data 1: {sd1.gene.nunique()} genes, "
      f"all in the panel: {set(sd1.gene) <= panel}")
assert len(panel) == 343 and set(sd1.gene) <= panel
traj = t18.trajectory.value_counts()
print(f"  Table 18: {traj['Homeostasis']} homeostasis + {traj['Early Remodeling']} early-remodeling genes vs reported "
      "89 + 35 = 124 (C32)")
assert traj["Homeostasis"] == 89 and traj["Early Remodeling"] == 35
k = t5[(t5.celltype == "KRT5-/KRT17+") & t5.Comparison.str.startswith("Less Affected vs. More")].iloc[0]
print(f"  Table 5 KRT5-/KRT17+ share, less vs more affected: {k['PropMean.Cat1']:.4f} vs {k['PropMean.Cat2']:.4f}, "
      f"FDR {k.FDR:.2g} (C08: most abundant in less affected)")
assert k["PropMean.Cat1"] > k["PropMean.Cat2"] and k.FDR < 0.05
cat = samples.merge(t6, on="Sample", validate="1:1")
share = cat[MACROPHAGES].div(cat[MACROPHAGES].sum(axis=1), axis=0).assign(cat=cat["Sample category"])
m = share.groupby("cat")[["Alveolar Macrophages", "SPP1+ Macrophages"]].mean()
print("  Table 2, share of all macrophages (mean over samples; C23 FABP4+ = Alveolar Macrophages, C25 SPP1+):")
print("    " + m.round(3).to_string().replace("\n", "\n    "))
assert m.loc["More Affected", "SPP1+ Macrophages"] > m.loc["Unaffected", "SPP1+ Macrophages"]
for ct, g in t10.groupby("CT"):
    out = sorted(set(g.Gene) - panel)
    print(f"  Table 10 {ct}: {len(g)} genes, {len(g) - len(out)} in the Xenium panel"
          + (f" (not in panel: {', '.join(out)})" if out else ""))
assert set(t10.CT) == set(AUTHOR_TO_CLASS), set(t10.CT)
print(f"  Table 12: {len(t12)} GO / PANTHER terms, columns {list(t12.columns)} (no member genes)")

# ---------------------------------------------------------------- state lists (Table 10)
SEL = ("text list: the authors' composite-score genes for this cell type in the Visium HD data (Supplementary Table "
       "10; genes chosen from published studies, not a differential test of this dataset), in table order")
STATES = {  # author cell type -> (cell_state, claims)
    "KRT5-/KRT17+": ("KRT5-/KRT17+ (aberrant basaloid)", ["vannan2025-C08"]),
    "Alveolar Macrophages": ("FABP4+ (alveolar) macrophages", ["vannan2025-C22", "vannan2025-C23"]),
    "SPP1+ Macrophages": ("SPP1+ macrophages", ["vannan2025-C22", "vannan2025-C25"]),
}
for ct, (state, claims) in STATES.items():
    add(f"{ct.replace('/', '_').replace(' ', '_')}_markers", claims, "state_markers", ct, state, "",
        t10[t10.CT == ct], f"{F5}|Supplementary Table 10", SEL)

# ---------------------------------------------------------------- unresolved
unres("vannan2025-C01", "SCGB3A2+ epithelial cells (SCGB3A2, SFTPC co-expression)",
      "not one of the 47 annotated cell types (Supplementary Table 2 has Secretory, Goblet, Transitional AT2) and no "
      "marker list in the supplement; the claim's genes field is used")
unres("vannan2025-C18", "COL1A1, MMP7, SOX4, SOX9 higher in KRT5-/KRT17+ cells than other epithelial cells (Fig. 4j)",
      "claim rests on genes named in the text; the claim's genes field is used. The Fig. 4j gene list is not in the "
      "supplement; the Table 10 KRT5-/KRT17+ list (linked to C08) is a literature marker set, a different claim")
unres("vannan2025-C19", "GO / PANTHER categories of KRT5-/KRT17+ genes: ECM organization, cell adhesion, motility",
      "Supplementary Table 12 gives only term ids, names and groupings, no member genes; the Fig. 4j genes are not "
      "in the supplement")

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
        cts_ = [x.strip() for x in str(by_id[cid]["cell_type"]).split(";")]
        assert r["cell_type"] in cts_ or "All" in cts_, (r["signature_id"], cid, cts_)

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
