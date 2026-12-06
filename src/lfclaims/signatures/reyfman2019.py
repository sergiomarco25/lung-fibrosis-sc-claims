"""Gene signatures for reyfman2019 claims (see claims/SIGNATURES.md).

Source: AJRCCM online supplement, tables E1-E9 (raw/supplements/reyfman2019/), read in place. The folder holds each
table twice (rccm.201712-2410OC_reyfman_supplementary_table_N.* and rccm.201712-2410OC_supplementary_table_N_<name>.*);
the copies are checked to be identical and the descriptive names are read.
  E1  human integrated cell-type markers (Seurat FindAllMarkers, 14 cell types; p_val, avg_logFC, p_val_adj, cluster).
  E2  mouse cell-type markers (24 mouse cell types). Mouse: no human claim may use it; no mouse claim exists.
  E3  human single-cell DE, fibrotic vs donor lung, per cell type (sheets Macrophages, AT2 Cells, Fibroblasts;
      columns avg_logFC, p_val_adj, adj.p, up, down; every listed gene has adj.p < 0.05).
  E4  bulk RNA-seq DE (DESeq2) of whole lung, flow-sorted AT2 cells and alveolar macrophages: bulk, not a signature.
  E5  per-subject cell-type markers (one sheet per subject; 22 cell types overall).
  E6  macrophage re-clustering markers (clusters 0-3).
  E7  GO enrichment (GOrilla) of the E6 cluster markers, with the member genes of each term.
  E8  epithelial re-clustering markers (clusters 0-5).
  E9  mouse AT2 re-clustering markers (clusters 0-2). Mouse.
External lists the claims rest on (CTD Pulmonary Fibrosis set, replicative-senescence list of ref. 46, the AXIN2+ AT2
signature of Zacharias et al. 2018) are not in the supplement and are not downloaded.
Gene symbols in E1, E5, E6 and E8 are wrapped in quotes in the files; the quotes are stripped (symbols unchanged).

Run (from the project root): python -I src/lfclaims/signatures/reyfman2019.py
"""
import re
from pathlib import Path

import pandas as pd
import yaml

PAPER = "reyfman2019"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]
P = "rccm.201712-2410OC_"
F = {  # table -> file (descriptive copy)
    "E1": P + "supplementary_table_1_human_sc_integrated_marker_genes.xlsx",
    "E3": P + "supplementary_table_3_human_sc_de.xlsx",
    "E4": P + "supplementary_table_4_bulk_cell_de_table.xlsx",
    "E5": P + "supplementary_table_5_human_sc_individual_marker_genes.xlsx",
    "E6": P + "supplementary_table_6_human_sc_macrophage_cluster_markers.xlsx",
    "E7": P + "supplementary_table_7_human_sc_macrophage_cluster_go_enrichment.xlsx",
    "E8": P + "supplementary_table_8_human_sc_epithelial_cluster_markers.xlsx",
}

# Authors' cell-type names -> the field's cell classes (config/schema.toml), same rules as build/_common.CLASS_RULES.
E1_TO_CLASS = {
    "AT1 Cells": "AT1", "AT2 Cells": "AT2", "Basal Cells": "Basal", "Ciliated Cells": "Ciliated",
    "Club Cells": "Secretory", "Fibroblasts": "Fibroblasts", "Endothelial/Lymphatic Cells": None,  # mixed classes
    "Macrophages": "Macrophages", "Monocytes": "Monocytes", "Dendritic Cells": "Dendritic cells",
    "Mast Cells": "Mast cells", "B Cells": "B cells", "Plasma Cells": "Plasma cells", "T/NKT Cells": None,  # mixed
}
# Macrophage re-clustering (E6): all clusters are alveolar macrophages.
E6_TO_CLASS = {0: "Macrophages", 1: "Macrophages", 2: "Macrophages", 3: "Macrophages"}
E6_STATE = {0: "cluster 0 (homeostatic tissue-resident alveolar macrophages)",
            1: "cluster 1 (profibrotic alveolar macrophages)", 2: "cluster 2 (profibrotic alveolar macrophages)",
            3: "cluster 3 (metallothionein-high macrophages)"}
# Epithelial re-clustering (E8), named from the top markers: 0 AT2 (SFTPC), 1 club/basal mix (SCGB1A1, KRT15, KRT17),
# 2 ciliated (CAPS, FOXJ1), 3 fibrosis-specific AT2 (DMBT1, SERPINA1, CHI3L1), 4 AT2 (SFTPD, PEG10), 5 AT1 (AGER).
E8_TO_CLASS = {0: "AT2", 1: None, 2: "Ciliated", 3: "AT2", 4: "AT2", 5: "AT1"}

rows, unresolved = [], []


def unq(s):
    return s.astype(str).str.strip().str.strip("'\"").str.strip()


def read_markers(t):
    d = pd.read_excel(SUPP / F[t])
    d["gene"] = unq(d["gene"])
    return d


def add(sig, claims, kind, cls, cell_state, comparison, d, stat, padj, source, selection):
    assert cls is not None, sig
    d = d.reset_index(drop=True)
    for i, r in d.iterrows():
        rows.append(dict(signature_id=f"{PAPER}__{sig}", paper=PAPER, claim_ids=";".join(claims), kind=kind,
                         cell_type=cls, cell_state=cell_state, comparison=comparison, gene=r["gene"], rank=i + 1,
                         stat=r[stat], padj=r[padj] if padj else "", source=source, selection=selection))


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


def top_markers(d):
    d = d[(d.p_val_adj < 0.05) & (d.avg_logFC > 0)]
    return d.sort_values("avg_logFC", ascending=False).head(100)


# ---------------------------------------------------------------- tables
for n, f in [(1, F["E1"]), (3, F["E3"]), (6, F["E6"]), (8, F["E8"])]:
    a = pd.read_excel(SUPP / f"{P}reyfman_supplementary_table_{n}.xlsx", sheet_name=None)
    b = pd.read_excel(SUPP / f, sheet_name=None)
    assert a.keys() == b.keys() and all(a[k].equals(b[k]) for k in a), f"table E{n}: the two copies differ"
e1, e6, e8 = read_markers("E1"), read_markers("E6"), read_markers("E8")
e3 = pd.read_excel(SUPP / F["E3"], sheet_name=None)
e4 = pd.read_excel(SUPP / F["E4"], sheet_name=None)
e5 = pd.read_excel(SUPP / F["E5"], sheet_name=None)
e7 = pd.read_excel(SUPP / F["E7"], sheet_name=None)
assert set(e1.cluster) == set(E1_TO_CLASS), set(e1.cluster) ^ set(E1_TO_CLASS)
assert set(e6.cluster) == set(E6_TO_CLASS) and set(e8.cluster) == set(E8_TO_CLASS)

# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
print("  duplicate copies of E1, E3, E6, E8 are identical: ok")
print(f"  E1: {e1.cluster.nunique()} integrated cell types vs reported 14")
assert e1.cluster.nunique() == 14
e5_types = set()
for d in e5.values():
    e5_types |= set(unq(d["cluster"]))
print(f"  E5: {len(e5)} subject sheets (8 donors + 8 fibrosis + cryobiopsy = 17), {len(e5_types)} per-subject cell "
      "types vs reported 22")
assert len(e5) == 17 and len(e5_types) == 22
print(f"  E6: {e6.cluster.nunique()} macrophage clusters vs reported 4 (C01); "
      f"E8: {e8.cluster.nunique()} epithelial clusters vs reported 6 (C21)")
assert e6.cluster.nunique() == 4 and e8.cluster.nunique() == 6
m = e6.set_index(["cluster", "gene"])
c1 = [g for g in ["CHI3L1", "SPP1", "MMP9", "MARCKS", "IL1RN", "PLA2G7"] if (1, g) in m.index]
print(f"  E6 cluster 1 markers among the C01 genes: {', '.join(c1)} (MMP9 not listed for any cluster)")
assert c1 == ["CHI3L1", "SPP1", "MARCKS", "IL1RN", "PLA2G7"]
for g, cl in [("PPARG", 0), ("MRC1", 0), ("MARCO", 0), ("APOE", 1), ("MAFB", 1)]:
    print(f"  E6 {g}: marker of cluster {cl}, avg_logFC={m.loc[(cl, g), 'avg_logFC']:.2f} "
          f"(C02: higher PPARG/MRC1/MARCO, lower APOE/MAFB in cluster 0)")
    assert m.loc[(cl, g), "avg_logFC"] > 0
for g in ["APOE", "MAFB"]:
    assert (0, g) not in m.index
c3 = list(top_markers(e8[e8.cluster == 3]).gene.head(6))
print(f"  E8 cluster 3 top 6 markers: {', '.join(c3)} (C22: DMBT1, SERPINA1, CHI3L1)")
assert {"DMBT1", "SERPINA1", "CHI3L1"} <= set(c3)
for s, d in e3.items():
    assert (d["adj.p"] < 0.05).all() and (d.up == (d.avg_logFC > 0)).all(), s
mac = e3["Macrophages"].set_index("gene")
top = e3["Macrophages"].sort_values("avg_logFC", ascending=False).gene.iloc[0]
print(f"  E3 macrophages fibrotic vs donor: top up gene {top} (C03: SPP1), "
      + ", ".join(f"{g} {mac.loc[g, 'avg_logFC']:+.2f}" if g in mac.index else f"{g} not listed"
                  for g in ["CHI3L1", "IL1RN", "MMP9", "MARCKS", "PLA2G7"]) + " (C04, C06)")
assert top == "SPP1" and all(mac.loc[g, "avg_logFC"] > 0 for g in ["CHI3L1", "IL1RN", "MARCKS", "PLA2G7"])
at2 = e3["AT2 Cells"].set_index("gene")
print(f"  E3 AT2 fibrotic vs donor: CHI3L1 {at2.loc['CHI3L1', 'avg_logFC']:+.2f} (C05: up); AXIN2 "
      f"{'listed' if any('AXIN2' in set(d.gene) for d in e3.values()) else 'not listed in any E3 sheet'} (C16)")
assert at2.loc["CHI3L1", "avg_logFC"] > 0
for (s, rep) in [("Whole Lung DE", 3817), ("AT2 Cell DE", 4891), ("Alveolar Macrophage DE", 1238)]:
    d = e4[s]
    print(f"  E4 bulk {s}: padj<0.05 {int((d.padj < 0.05).sum())}, padj<0.1 {int((d.padj < 0.1).sum())} "
          f"vs reported {rep} (notes; bulk tables are not used as signatures)")

# ---------------------------------------------------------------- state markers
MK_SEL = "p_val_adj<0.05 & avg_logFC>0 (Seurat FindMarkers, Wilcoxon, {vs}), top 100 by avg_logFC"
MARKERS = [  # (signature name, table, cluster, class, cell_state, vs-text, claims)
    ("macrophage_cluster1_markers", "E6", 1, E6_TO_CLASS[1], E6_STATE[1], "vs other macrophage clusters",
     ["reyfman2019-C01", "reyfman2019-C24", "reyfman2019-C25"]),
    ("macrophage_cluster2_markers", "E6", 2, E6_TO_CLASS[2], E6_STATE[2], "vs other macrophage clusters",
     ["reyfman2019-C01", "reyfman2019-C25"]),
    ("macrophage_cluster0_markers", "E6", 0, E6_TO_CLASS[0], E6_STATE[0], "vs other macrophage clusters",
     ["reyfman2019-C02"]),
    ("epithelial_cluster3_AT2_markers", "E8", 3, E8_TO_CLASS[3],
     "epithelial cluster 3 (fibrosis-specific AT2, DMBT1/SERPINA1/CHI3L1)", "vs other epithelial clusters",
     ["reyfman2019-C21", "reyfman2019-C22"]),
    ("basal_cell_markers", "E1", "Basal Cells", E1_TO_CLASS["Basal Cells"], "airway basal cells",
     "vs all other cell types of the integrated data", ["reyfman2019-C18"]),
]
tabs = {"E1": e1, "E6": e6, "E8": e8}
for sig, t, cl, cls, state, vs, claims in MARKERS:
    d = top_markers(tabs[t][tabs[t].cluster == cl])
    add(sig, claims, "state_markers", cls, state, "", d, "avg_logFC", "p_val_adj", F[t], MK_SEL.format(vs=vs))
b = e1[e1.cluster == "Basal Cells"].set_index("gene")
print("  E1 Basal Cells: " + ", ".join(f"{g} {b.loc[g, 'avg_logFC']:.2f}" if g in b.index else f"{g} not listed"
                                         for g in ["KRT5", "TP63", "SOX2", "ITGA6", "NGF", "MYC"]) + " (C18)")
assert all(b.loc[g, "avg_logFC"] > 0 for g in ["KRT5", "TP63", "SOX2"])

# ---------------------------------------------------------------- pathway members: E7 GO terms of macrophage cluster 1
# C07 names exocytosis, secretion, cell migration and extracellular matrix organisation for cluster 1; E7 lists the
# cluster-1 marker genes in each term. Members are ranked by their cluster-1 avg_logFC in E6.
GO_C07 = {"GO:0006887": "exocytosis", "GO:0046903": "secretion", "GO:0016477": "cell_migration",
          "GO:0030198": "extracellular_matrix_organization"}
go1 = e7["Cluster_1"].set_index("GO Term")
m1 = e6[e6.cluster == 1].set_index("gene")
for go, name in GO_C07.items():
    r = go1.loc[go]
    genes = re.findall(r"(?:^\[|, )([A-Za-z0-9][A-Za-z0-9.\-]*)  -  ", r["Genes"])
    assert len(genes) == int(r["b"]), (go, len(genes), r["b"])
    inm = [g for g in genes if g in m1.index]
    print(f"  E7 cluster 1 {go} {r['Description']}: {len(genes)} members (column b = {r['b']}), FDR q = "
          f"{r['FDR q-value']:.3g}; {len(inm)} found in the E6 cluster-1 markers")
    d = m1.loc[inm].reset_index().sort_values("avg_logFC", ascending=False)
    add(f"macrophage_cluster1_GO_{name}", ["reyfman2019-C07"], "pathway_genes", E6_TO_CLASS[1], E6_STATE[1],
        "macrophage cluster 1 vs other clusters", d, "avg_logFC", "p_val_adj", f"{F['E7']}|Cluster_1|{go}",
        f"members of {go} ({r['Description']}) among macrophage cluster 1 markers as listed in E7 (GOrilla, FDR q = "
        f"{r['FDR q-value']:.3g}), ranked by cluster-1 avg_logFC in E6")

# ---------------------------------------------------------------- unresolved
NAMED = "claim rests on genes named in the text; the claim's genes field is used"
unres("reyfman2019-C03", "SPP1 up in alveolar macrophages, fibrotic vs donor",
      NAMED + " (one gene); confirmed in table E3 (SPP1 is the top up gene in macrophages); replacing it with the "
      "whole E3 list would test a different claim")
unres("reyfman2019-C04", "CHI3L1 up in alveolar macrophages, fibrotic vs donor",
      NAMED + " (one gene); confirmed in table E3 (up)")
unres("reyfman2019-C05", "CHI3L1 up in AT2 cells, fibrotic vs donor", NAMED + " (one gene); confirmed in table E3 (up)")
unres("reyfman2019-C06", "IL1RN, MMP9, MARCKS, PLA2G7 in alveolar macrophages, fibrotic vs donor",
      NAMED + " (four genes); IL1RN, MARCKS, PLA2G7 are up in table E3, MMP9 is not listed there")
for cid, ct, nes in [("C08", "macrophages", "1.24"), ("C09", "AT2 cells", "1.30"), ("C10", "fibroblasts", "1.49")]:
    unres(f"reyfman2019-{cid}", f"CTD Pulmonary Fibrosis gene set (GSEA of fibrotic vs donor DE in {ct}, NES {nes})",
          "external gene set (ctdbase.org); its members are not in the paper or supplement")
unres("reyfman2019-C11", "CTD Pulmonary Fibrosis set and GO processes in bulk RNA-seq (whole lung, sorted AT2 and AM)",
      "bulk RNA-seq DE (table E4) and an external gene set; bulk tables are not single-cell signatures")
unres("reyfman2019-C13", "Notch ligands and Notch target genes in AT2 and club cells",
      "genes are only in the Fig. 4A dot plot, not in the supplement")
unres("reyfman2019-C14", "Notch target genes in endothelial cells",
      "genes are only in the Fig. 4A dot plot, not in the supplement")
unres("reyfman2019-C15", "EMT-related genes in fibroblasts",
      "genes are only in the Fig. 4A dot plot, not in the supplement")
unres("reyfman2019-C16", "AXIN2 in epithelial cells, fibrotic vs donor", NAMED + " (one gene); AXIN2 is not in table E3")
unres("reyfman2019-C19", "replicative-senescence gene set (1,311 genes, reference 46) in epithelial cells",
      "external gene list (reference 46); not in the paper or supplement")
unres("reyfman2019-C20", "replicative-senescence score in epithelial cluster 3",
      "external gene list (reference 46); not in the paper or supplement. The cluster-3 markers (E8) define the "
      "state and are linked to C21/C22, but the claim tests the senescence score, not the markers")
unres("reyfman2019-C26", "AXIN2+ AT2 progenitor signature (Zacharias et al. 2018, 500 genes)",
      "external signature (reference 41), not in the supplement; table E9 is a mouse AT2 clustering whose clusters "
      "are not an AXIN2+ state")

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
        assert species[cid] in ("human", "any"), (cid, species[cid])  # all linked tables are human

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
