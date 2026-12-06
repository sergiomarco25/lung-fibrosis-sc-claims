"""Gene signatures for truchi2025 claims (see claims/SIGNATURES.md).

Source: Nature Communications supplementary files (raw/supplements/truchi2025/41467_2025_62431_MOESM{2-8,13}_ESM.xlsx),
read in place. All mouse unless stated. The files are identified by their title line or, where there is none, by the
`test` column and the sheet names; the extraction note numbers the tables from the text (S3-S6), which does not follow
the MOESM order:
  MOESM2  Suppl. table S1: DE between STdeconvolve topics of the Visium data (topic claims; not a signature source).
  MOESM3  Suppl. table S2: Seurat markers of the 45 annotated scRNA-seq subpopulations (p_val, avg_log2FC, pct.1,
          pct.2, p_val_adj, cluster, gene; each cluster vs all other cells, only positive markers, avg_log2FC >= 0.5).
  MOESM4  BLM vs PBS DESeq2 pseudobulk per endothelial population (test condition_Bleo_vs_PBS; sheets Lrg1+ aCap,
          Lrg1+ gCap, sCap, SVEC, PVEC, ArterialEC; no plain gCap / aCap sheets). The text's table S3. The "Lrg1+ gCap"
          sheet is the table the paper uses for gCap BLM vs PBS: it carries the receptor / BMP genes of C16-C17 and its
          overlap with the PBS ageing table gives the 21 genes of Fig. 5G (checked below).
  MOESM5  human IPF vs control DESeq2 pseudobulk per endothelial population (test condition_IPF_vs_Control; re-analysed
          Habermann atlas; sheets aCap, gCap, sCap, SVEC, PVEC, ArterialEC). The text's table S6 (mouse-human comparison).
  MOESM6  old vs young gCap / aCap in BLM lungs (test Old_BLM_vs_Young_BLM; days 14 and 28 pooled). The text's S4.
  MOESM7  old vs young gCap / aCap / PVEC in PBS lungs (test Old_PBS_vs_Young_PBS; days 14, 28, 60 pooled). The text's S5.
  MOESM8  Suppl. table S7: genes of the RNA-velocity trajectory model (trajectory claim C37; not a signature source).
  MOESM13 source data of the figures (per-mouse proportions, scores, counts; not a signature source).
Tables 1 and 2 of the paper (markers of the Lrg1pos / sCap / SV EC populations; conserved sCap genes) are in the main
text and already in the claims' genes fields.

Run (from the project root): python -I src/lfclaims/signatures/truchi2025.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

PAPER = "truchi2025"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]
F = {m: f"41467_2025_62431_MOESM{m}_ESM.xlsx" for m in [2, 3, 4, 5, 6, 7, 8, 13]}

# Authors' subpopulations (S2 clusters and DE sheet names) -> the field's cell classes (config/schema.toml), following
# build/_common.CLASS_RULES, with the labels its patterns miss or mis-assign filled by hand: AM1-AM3, LCM (large cavity
# macrophages: Saa3, Prg4, Fcna, Cd5l markers) -> Macrophages; SV EC, PV EC, sCap, SVEC, PVEC -> Endothelial;
# Plasmocytes -> Plasma cells; NKT1/NKT2 -> T cells (the rules list nkt under T cells, but "^nk" matches first).
# Proliferating clusters: CLASS_RULES excludes them because proliferating labels usually mix lineages; here each label
# names one lineage, so they keep it (Prolif. EC is one of the states of C25-C26). Platelets have no class.
AUTHOR_TO_CLASS = {
    "AT1": "AT1", "AT2": "AT2", "Multiciliated cells": "Ciliated", "Mesothelial cells": "Mesothelial",
    "Fibroblasts": "Fibroblasts", "Pericytes": "Pericytes",
    "aCap": "Endothelial", "gCap": "Endothelial", "Lrg1+ aCap": "Endothelial", "Lrg1+ gCap": "Endothelial",
    "sCap": "Endothelial", "Prolif. EC": "Endothelial", "Arterial EC": "Endothelial", "SV EC": "Endothelial",
    "PV EC": "Endothelial", "SVEC": "Endothelial", "PVEC": "Endothelial", "ArterialEC": "Endothelial",
    "Lymphatic EC": "Lymphatic endothelial",
    "AM1": "Macrophages", "AM2": "Macrophages", "AM3": "Macrophages", "Prolif. AM": "Macrophages",
    "IM": "Macrophages", "LCM": "Macrophages",
    "cMonocytes": "Monocytes", "ncMonocytes": "Monocytes", "Neutrophil-like Monocytes": "Monocytes",
    "cDC1": "Dendritic cells", "cDC2": "Dendritic cells", "Mature DC": "Dendritic cells", "pDC": "Dendritic cells",
    "Prolif. DC": "Dendritic cells", "Mast cells": "Mast cells", "Neutrophils": "Neutrophils",
    "B cells": "B cells", "Plasmocytes": "Plasma cells", "NK cells": "NK cells", "ILC2": "NK cells",
    "CD4 T cells": "T cells", "CD8 T cells": "T cells", "Reg T cells": "T cells", "T helper cells": "T cells",
    "Gamma delta T cells": "T cells", "NKT1": "T cells", "NKT2": "T cells", "Prolif. T cells": "T cells",
    "Platelets": None,
}

rows, unresolved = [], []


def xl(m, sheet=0, header=0):
    return pd.read_excel(SUPP / F[m], sheet_name=sheet, header=header)


def add(sig, claims, kind, author_ct, cell_state, comparison, d, stat, padj, source, selection):
    cls = AUTHOR_TO_CLASS[author_ct]
    assert cls is not None, author_ct
    d = d.reset_index(drop=True)
    for i, r in d.iterrows():
        rows.append(dict(signature_id=f"{PAPER}__{sig}", paper=PAPER, claim_ids=";".join(claims), kind=kind,
                         cell_type=cls, cell_state=cell_state, comparison=comparison, gene=str(r["gene"]).strip(),
                         rank=i + 1, stat=r[stat], padj=r[padj], source=source, selection=selection))


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


def slug(s):
    return s.replace(" ", "_").replace(".", "")


def gl(d, genes, padj="padj", lfc="log2FoldChange"):
    d = d.set_index("gene")
    return "; ".join(f"{g} {d.loc[g, lfc]:+.2f} (padj {d.loc[g, padj]:.2g})" if g in d.index else f"{g} absent"
                     for g in genes)


# ---------------------------------------------------------------- tables, identified from their headers
title = {m: str(xl(m, header=None).iloc[0, 0]) for m in [2, 3, 8]}
assert title[2].startswith("Suppl table S1: Differential expression analysis between topics"), title[2]
assert title[3].startswith("Supplementary table S2: Differential expression analysis (Seurat) between annotated"), title[3]
assert title[8].startswith("Suppl table S7: List of common genes selected in the RNA Velocity"), title[8]
s2 = xl(3, header=2)
de = {m: xl(m, sheet=None) for m in [4, 5, 6, 7]}
TESTS = {4: "condition_Bleo_vs_PBS", 5: "condition_IPF_vs_Control", 6: "Old_BLM_vs_Young_BLM", 7: "Old_PBS_vs_Young_PBS"}
for m, t in TESTS.items():
    for s, d in de[m].items():
        assert set(d["test"]) == {t}, (m, s, set(d["test"]))
        assert not d.gene.duplicated().any(), (m, s)
assert set(de[4]) == {"Lrg1+ aCap", "Lrg1+ gCap", "sCap", "SVEC", "PVEC", "ArterialEC"}
assert set(de[6]) == {"gCap", "aCap"} and set(de[7]) == {"gCap", "aCap", "PVEC"}
unknown = (set(s2.cluster) | {s for m in [4, 6, 7] for s in de[m]}) - set(AUTHOR_TO_CLASS)
assert not unknown, f"subpopulations without a class: {unknown}"
assert (s2.avg_log2FC > 0).all()
blm_g, blm_a = de[4]["Lrg1+ gCap"], de[4]["Lrg1+ aCap"]
age_blm, age_pbs = de[6]["gCap"], de[7]["gCap"]

# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
print(f"  S2: {s2.cluster.nunique()} annotated subpopulations (note: '41 populations' in the extraction note; the table "
      "has 45 incl. 4 proliferating clusters)" if s2.cluster.nunique() == 45 else f"  S2: {s2.cluster.nunique()} clusters")
# C36 / Fig. 5G: 21 genes significant in old vs young PBS gCap and in BLM vs PBS gCap, same direction
a = age_pbs[age_pbs.padj < 0.05].set_index("gene")
b = blm_g[blm_g.padj < 0.05].set_index("gene")
com = a.index.intersection(b.index)
conc = sorted(com[np.sign(a.loc[com, "log2FoldChange"]) == np.sign(b.loc[com, "log2FoldChange"])])
print(f"  ageing (PBS, MOESM7 gCap) x BLM (MOESM4 Lrg1+ gCap), padj<0.05 in both, same direction: {len(conc)} genes "
      f"vs reported 21 (C36, Fig. 5G): {', '.join(conc)}")
assert len(conc) == 21 and {"Lrg1", "Col15a1", "Ntrk2", "Ndrg1", "Ankrd37"} <= set(conc)
# named genes of the DE claims, in the table each one names
checks = [  # (claim, table, genes, sign)
    ("C16 up in BLM gCap", blm_g, ["Ackr3", "Il1r1", "Itgb1", "Nrp2", "Scarb1", "Sdc4", "Tgfbr2", "Mmp14"], 1),
    ("C17 down in BLM gCap", blm_g, ["Bmpr2", "Tgfbr3", "Smad6"], -1),
    ("C31 up in old BLM gCap", age_blm, ["Cd74", "Cd52", "Gbp4", "H2-Ab1"], 1),
    ("C32 down in old BLM gCap", age_blm, ["Klf2", "Klf10", "Peg3"], -1),
    ("C34 up in old PBS gCap", age_pbs, ["Vwf", "Slc6a2", "Prss23", "Plat"], 1),
    ("C35 down in old PBS gCap", age_pbs, ["Aplnr"], -1),
]
for what, d, genes, sign in checks:
    print(f"  {what}: {gl(d, genes)}")
    x = d.set_index("gene").loc[genes]
    assert (x.padj < 0.05).all() and (np.sign(x.log2FoldChange) == sign).all(), what
lrg1 = {s: d.set_index("gene").loc["Lrg1"] for s, d in de[4].items()}
print("  C13 Lrg1 BLM vs PBS: " + "; ".join(f"{s} {r.log2FoldChange:+.2f} (padj {r.padj:.2g})" for s, r in lrg1.items()))
assert sum((r.padj < 0.05) and (r.log2FoldChange > 0) for r in lrg1.values()) == 5  # all but arterial EC (padj 0.052)
# C23 / C24: conserved sCap signature, 505 genes (Fig. 3H, Table 2)
ms = de[4]["sCap"].assign(G=lambda x: x.gene.str.upper()).set_index("G")
hs = de[5]["sCap"].set_index("gene")
A, B = ms[ms.padj < 0.05], hs[hs.padj < 0.05]
com = A.index.intersection(B.index)
same = (np.sign(A.loc[com, "log2FoldChange"]) == np.sign(B.loc[com, "log2FoldChange"])).sum()
print(f"  C23/C24 sCap genes padj<0.05 in mouse BLM (MOESM4) and human IPF (MOESM5): {len(com)}, {same} same direction "
      "vs reported 505: not reproduced with the tables' padj (the authors' filter is not stated)")
for g, sign in [("COL15A1", 1), ("APLNR", 1), ("BDKRB2", 1), ("CD34", 1), ("COL4A1", 1), ("COL4A2", 1), ("GJA1", 1),
                ("HIF1A", 1), ("COL18A1", 1), ("ADAMTS7", 1), ("BACE2", 1), ("FOXF1", -1), ("SMAD6", -1),
                ("GATA2", -1), ("EPAS1", -1), ("ACKR4", -1), ("ADRB2", -1), ("CEBPB", -1)]:
    m_, h_ = ms.loc[g], hs.loc[g]
    ok = all(np.sign(r.log2FoldChange) == sign and r.padj < 0.05 for r in (m_, h_))
    print(f"    Table 2 {g} ({'up' if sign > 0 else 'down'}): mouse {m_.log2FoldChange:+.2f} (padj {m_.padj:.2g}), "
          f"human {h_.log2FoldChange:+.2f} (padj {h_.padj:.2g}){'' if ok else '  <- not padj<0.05 in both'}")
lrg1h = {s: de[5][s].set_index("gene").loc["LRG1"] for s in ["gCap", "aCap", "sCap", "SVEC"] if
         "LRG1" in set(de[5][s].gene)}
print("  C22 human LRG1 IPF vs control: " + "; ".join(f"{s} {r.log2FoldChange:+.2f} (padj {r.padj:.2g})"
                                                     for s, r in lrg1h.items()))
T1 = {"sCap": ["Aplnr", "Rgcc", "Kit", "Sox11", "Col15a1", "Hspg2", "Gja1", "Vwa1", "Lamb1"],
      "SV EC": ["Col15a1", "Ackr1", "Amigo2", "Il1r1", "Mmp16", "Selp"],
      "Lrg1+ gCap": ["Lrg1", "Ackr3", "Adam15", "Ankrd37", "Gadd45g", "Ntrk2", "Tgfbr2", "Cxcl12", "Scn3b"],
      "Lrg1+ aCap": ["Lrg1", "Ankrd37", "Gadd45g", "Ntrk2", "Tgfbr2", "Bnip3", "Meox1", "Serpine1"]}
for ct, genes in T1.items():
    have = set(s2[(s2.cluster == ct) & (s2.p_val_adj < 0.05)].gene)
    print(f"  Table 1 markers of {ct} among its S2 markers: {len(have & set(genes))}/{len(genes)} "
          f"(missing: {', '.join(g for g in genes if g not in have) or 'none'})")
assert {"Aplnr", "Rgcc", "Kit"} <= set(s2[s2.cluster == "sCap"].gene)
assert {"Lrg1", "Ackr3", "Ntrk2"} <= set(s2[s2.cluster == "Lrg1+ gCap"].gene)
print(f"  MOESM4 ArterialEC: {(de[4]['ArterialEC'].padj < 0.05).sum()} genes at padj<0.05; MOESM6 aCap: "
      f"{(de[6]['aCap'].padj < 0.05).sum()}; MOESM7 aCap: {(de[7]['aCap'].padj < 0.05).sum()}")

# ---------------------------------------------------------------- state markers (S2)
MK_SEL = ("p_val_adj<0.05 & avg_log2FC>0 (Seurat markers, subpopulation vs all other cells; table lists only "
          "avg_log2FC>=0.5), top 100 by avg_log2FC")
MARKERS = {  # author subpopulation -> claims
    "AM3": ["truchi2025-C05"],
    "AM1": ["truchi2025-C06"],
    "SV EC": ["truchi2025-C08", "truchi2025-C25", "truchi2025-C26"],
    "sCap": ["truchi2025-C09", "truchi2025-C10", "truchi2025-C25", "truchi2025-C26"],
    "Lrg1+ gCap": ["truchi2025-C11", "truchi2025-C12", "truchi2025-C25", "truchi2025-C26"],
    "Lrg1+ aCap": ["truchi2025-C11", "truchi2025-C12", "truchi2025-C25", "truchi2025-C26"],
    "Prolif. EC": ["truchi2025-C25", "truchi2025-C26"],
    "PV EC": ["truchi2025-C27"],
    "Arterial EC": ["truchi2025-C27"],
    "gCap": ["truchi2025-C28"],
    "aCap": ["truchi2025-C28"],
}
for ct, claims in MARKERS.items():
    d = s2[(s2.cluster == ct) & (s2.p_val_adj < 0.05) & (s2.avg_log2FC > 0)]
    d = d.sort_values("avg_log2FC", ascending=False).head(100)
    add(f"{slug(ct)}_markers", claims, "state_markers", ct, ct, "", d, "avg_log2FC", "p_val_adj",
        f"{F[3]}|Sheet 1", MK_SEL)


def by_fc(d):
    return d.reindex(d.log2FoldChange.abs().sort_values(ascending=False).index)


# ---------------------------------------------------------------- C29: the authors' BLM-induced fibrosis score genes
# Methods / Fig. 4B: genes up in BLM vs PBS per population, padj<0.05, log2FC>0.5, baseMean>10 (gCap) or >5 (aCap).
for sheet, bm in [("Lrg1+ gCap", 10), ("Lrg1+ aCap", 5)]:
    d = de[4][sheet]
    d = d[(d.padj < 0.05) & (d.log2FoldChange > 0.5) & (d.baseMean > bm)]
    add(f"{slug(sheet)}_BLMvsPBS_score_up", ["truchi2025-C29"], "de_up", sheet, sheet,
        "bleomycin vs PBS (days 14 and 28 pooled; gene set of the fibrosis score)", by_fc(d), "log2FoldChange",
        "padj", f"{F[4]}|{sheet}",
        f"padj<0.05 & log2FC>0.5 & baseMean>{bm} (authors' fibrosis-score rule; DESeq2 pseudobulk per mouse), "
        "ranked by |log2FC|")

# ---------------------------------------------------------------- C31: old vs young gCap in BLM lungs, up
d = age_blm[(age_blm.padj < 0.05) & (age_blm.log2FoldChange > 0)]
add("gCap_OldvsYoung_BLM_up", ["truchi2025-C31"], "de_up", "gCap", "gCap (with Lrg1+ gCap)",
    "aged vs young bleomycin (days 14 and 28 pooled)", by_fc(d), "log2FoldChange", "padj", f"{F[6]}|gCap",
    "padj<0.05 (DESeq2 pseudobulk, as published; all listed significant genes have |log2FC|>0.5), up in old")

# ---------------------------------------------------------------- C33: old vs young gCap in PBS lungs, up
d = age_pbs[(age_pbs.padj < 0.05) & (age_pbs.log2FoldChange > 0.5)]
add("gCap_OldvsYoung_PBS_up", ["truchi2025-C33"], "de_up", "gCap", "gCap", "aged vs young PBS (days 14, 28, 60 pooled)",
    by_fc(d), "log2FoldChange", "padj", f"{F[7]}|gCap",
    "padj<0.05 & log2FC>0.5 (authors' threshold, DESeq2 pseudobulk), up in old")

# ---------------------------------------------------------------- unresolved
NAMED = "claim rests on genes named in the text; the claim's genes field is used"
unres("truchi2025-C13", "Lrg1 up in most endothelial subpopulations, BLM vs PBS day 14",
      NAMED + " (one gene across populations); MOESM4 has Lrg1 up at padj<0.05 in 5 of 6 EC populations (arterial "
      "EC padj 0.052), days 14 and 28 pooled")
unres("truchi2025-C14", "Lrg1 up in alveolar macrophage subsets, BLM vs PBS day 14",
      NAMED + "; the supplement has no macrophage BLM vs PBS table")
unres("truchi2025-C15", "Lrg1 higher in old than young gCap, aCap and arterial EC at day 28 (BLM)",
      NAMED + "; no old vs young table at day 28 alone (MOESM6 pools days 14 and 28 and has no arterial EC)")
unres("truchi2025-C16", "Ackr3, Il1r1, Itgb1, Nrp2, Scarb1, Sdc4, Tgfbr2, Mmp14 up in BLM gCap",
      NAMED + "; all eight up at padj<0.05 in MOESM4 (Lrg1+ gCap sheet); the full table would test BLM-induced genes "
      "in general, a different claim")
unres("truchi2025-C17", "Bmpr2, Tgfbr3, Smad6 down in BLM gCap",
      NAMED + "; all three down at padj<0.05 in MOESM4 (Lrg1+ gCap sheet)")
unres("truchi2025-C18", "angiogenesis-associated programme of Lrg1pos PCEC (IPA: mTOR, TGF-beta, ILK, wound healing, "
      "angiogenesis)", "IPA pathway names only; their member genes are not in the supplement (the BLM vs PBS tables "
      "hold all induced genes, not the angiogenesis members); the claim's genes field is used")
unres("truchi2025-C19", "hypoxia-regulated genes (Hif1a, Epas1, Sox17, Vegfa) in Lrg1pos PCEC",
      NAMED + " (Fig. 3C dot plot); no hypoxia gene set in the supplement")
unres("truchi2025-C21", "human COL15A1pos sCap and SV EC (re-analysed Habermann atlas)",
      "no human marker table in the supplement; S2 markers define the mouse populations, a different species and "
      "dataset; the claim's genes field (Table 1 human equivalents) is used")
unres("truchi2025-C22", "LRG1 not induced in human IPF gCap / aCap",
      NAMED + " (one gene); LRG1 is absent from the MOESM5 gCap and aCap tables (filtered out as too lowly "
      "expressed), up in sCap (padj 0.046), n.s. in SV EC")
unres("truchi2025-C23", "505-gene conserved sCap signature, up-regulated part (Table 2)",
      "overlap of the mouse (MOESM4) and human (MOESM5) sCap tables; the 505 genes are not listed and are not "
      f"reproduced from the tables ({len(com)} genes at padj<0.05 in both, {same} same direction); Table 2 genes are "
      "in the claim's genes field")
unres("truchi2025-C24", "505-gene conserved sCap signature, down-regulated part (Table 2)",
      "as C23: overlap of two tables, list not given and not reproduced; the claim's genes field is used")
unres("truchi2025-C30", "Col15a1 in endothelium at day 28 / 60, old vs young BLM",
      NAMED + " (RNA FISH); no old vs young table at day 28")
unres("truchi2025-C32", "Klf2, Klf10, Peg3 lower in old than young BLM gCap",
      NAMED + "; all three down at padj<0.05 in MOESM6; the table's other down genes (heat-shock genes, Col5a2, "
      "Top1) are not the vascular-homeostasis factors the claim is about")
unres("truchi2025-C34", "Vwf, Slc6a2, Prss23, Plat up in old PBS gCap",
      NAMED + "; all four up at padj<0.05 in MOESM7 (whose up genes are linked to C33)")
unres("truchi2025-C35", "Aplnr down in old PBS gCap", NAMED + " (one gene); down at padj<0.05 in MOESM7")
unres("truchi2025-C36", "21 genes of the PBS ageing signature also induced by BLM (Fig. 5G)",
      "overlap of two tables (MOESM7 gCap x MOESM4 Lrg1+ gCap; the 21 genes are reproduced above); " + NAMED)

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
