"""Gene signatures for mayr2021 claims (see claims/SIGNATURES.md).

Source: EMBO Mol Med Expanded View datasets (raw/supplements/mayr2021/EMMM-13-e12871-s*.xlsx), identified by their
legend sheets:
  s004  Dataset EV2: scanpy rank_genes_groups markers of the 49 annotated clusters of the integrated 3-cohort object
        (Munich, Chicago, Nashville), each cluster vs all other cells; top 400 per cluster (gene, score, log_FC,
        p_val, p_val_adj, cluster).
  s009  Dataset EV1: the same for the Munich cohort alone (not used: the claims rest on the integrated atlas).
  s001  Dataset EV4a: ILD vs control per cell type (43 types), sample-level regression of the square-root
        likelihood of detection on ILD status (covariates UMI, cell number, study, age, sex; n = 61 samples);
        columns '<cell type>|t.value / p.value / avg.detection / fdr'.
  s005  Dataset EV4b: the same for meta cell types (alveolar epithelium, fibroblast, AM, ...).
  s002  Dataset EV9: BALF protein vs meta lung function regression (proteomics).
  s010  Dataset EV5 BALF proteome; s014 Dataset EV8 BALF clinical data; s008 Dataset EV11 plasma proteomes;
        s007 Dataset EV7 annotation enrichment of high-CV BALF proteins: proteomics / clinical, no gene lists for
        RNA claims.
The cell-level diffxpy pericyte DE behind Fig 7C,D, the SSTR2 / CRTAC1 gene-gene correlation tables (Fig 7E, 8F-H)
and the pseudotime genes (Fig 7M, 8K,M) are not in the downloaded datasets.

All mayr2021 RNA claims are human (claims/claim_species.tsv) except C37 (mouse trajectory, not a signature claim);
every table read here is human.

Run (from the project root): python -I src/lfclaims/signatures/mayr2021.py
"""
from pathlib import Path

import pandas as pd
import yaml

PAPER = "mayr2021"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]
F_EV2, F_EV4A, F_EV4B, F_EV9 = ("EMMM-13-e12871-s004.xlsx", "EMMM-13-e12871-s001.xlsx",
                                "EMMM-13-e12871-s005.xlsx", "EMMM-13-e12871-s002.xlsx")

# Authors' cluster names (Datasets EV2 / EV4a) -> the field's cell classes (config/schema.toml). Follows
# build/_common.CLASS_RULES where it maps the label; labels the rules miss or misplace are set by hand (marked).
# Proliferating cells, megakaryocytes and the pre-AT1 intermediate have no class (None).
AUTHOR_TO_CLASS = {
    "AT-1 cells": "AT1",  # hand: rules miss the hyphen
    "AT-2 cells": "AT2",  # hand
    "preAT-1 cells": None,  # AT2 -> AT1 intermediate; no class
    "Aberrant basaloid cells": "Transitional epithelial", "Basal cells": "Basal",
    "Ciliated cells": "Ciliated", "Differentiating Ciliated cells": "Ciliated",
    "Club cells": "Secretory", "Goblet cells": "Secretory", "Mesothelial cells": "Mesothelial",
    "AdvF (PI16+)": "Fibroblasts", "AdvF (SFRP2+)": "Fibroblasts",  # hand: adventitial fibroblasts
    "Inflammatory fibroblast 1": "Fibroblasts", "Inflammatory fibroblast 3": "Fibroblasts",
    "Lipofibroblast": "Fibroblasts",
    "Transitional Lipo/Myo": "Fibroblasts",  # hand: rules send 'transitional' to epithelium; this is stromal
    "Myofibroblasts": "Myofibroblasts", "SMCs": "Smooth muscle",
    "Pericytes": "Pericytes", "Pericytes activated": "Pericytes",
    "Art_EC": "Endothelial", "Bro_EC": "Endothelial", "Cap-A_EC": "Endothelial", "Cap-B_EC": "Endothelial",
    "Vein_EC": "Endothelial",  # hand (except Vein_EC): '_EC' suffix
    "Lym_EC": "Lymphatic endothelial",  # hand
    "AM": "Macrophages", "AM activated": "Macrophages", "AM groundstate": "Macrophages",
    "Mono class": "Monocytes", "Mono NC": "Monocytes",
    "DC EREG": "Dendritic cells", "DC IGSF21": "Dendritic cells", "pDC": "Dendritic cells",
    "mDC1": "Dendritic cells", "mDC2": "Dendritic cells",  # hand: myeloid DC
    "Mast cells": "Mast cells", "Neu": "Neutrophils",  # hand
    "B cells": "B cells", "B-cells": "B cells", "Plasma cells": "Plasma cells",
    "CD4 M/E": "T cells", "CD4 Na": "T cells", "CD8 M/E": "T cells", "CD8 Na": "T cells",
    "NK": "NK cells", "NKT": "NK cells",  # NKT as CLASS_RULES (^nk)
    "MKI67+ cells": None, "MegaK": None,
}

rows, unresolved = [], []


def add(sig, claims, kind, author_ct, comparison, d, stat, padj, source, selection):
    cls = AUTHOR_TO_CLASS[author_ct]
    assert cls is not None, author_ct
    d = d.reset_index(drop=True)
    for i, r in d.iterrows():
        rows.append(dict(signature_id=f"{PAPER}__{sig}", paper=PAPER, claim_ids=";".join(claims), kind=kind,
                         cell_type=cls, cell_state=author_ct, comparison=comparison, gene=str(r["gene"]).strip(),
                         rank=i + 1, stat=r[stat], padj=r[padj] if padj else "", source=source, selection=selection))


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


def legend(fname):
    x = pd.ExcelFile(SUPP / fname)
    leg = [s for s in x.sheet_names if s.lower().startswith("legend")]
    assert len(leg) == 1, (fname, x.sheet_names)
    d = pd.read_excel(x, sheet_name=leg[0], header=None)
    return " ".join(str(v) for v in d.values.ravel() if str(v) != "nan")


def slug(s):
    return s.replace(" ", "_").replace("/", "-").replace("(", "").replace(")", "")


# ---------------------------------------------------------------- tables, identified by their legends
leg = {f: legend(f) for f in [F_EV2, F_EV4A, F_EV4B, F_EV9]}
assert "integrated object" in leg[F_EV2] and "Allmarkers" in leg[F_EV2], leg[F_EV2][:200]
assert "Multivariant DGE analysis for all cell types" in leg[F_EV4A], leg[F_EV4A][:200]
assert "metacelltypes" in leg[F_EV4B], leg[F_EV4B][:200]
ev2 = pd.read_excel(SUPP / F_EV2, sheet_name=0)
ev2["cluster"] = ev2["cluster"].astype(str).str.strip()
ev4a = pd.read_excel(SUPP / F_EV4A, sheet_name=0).set_index("genes")
ev4b = pd.read_excel(SUPP / F_EV4B, sheet_name=0).set_index("genes")
ev9 = pd.read_excel(SUPP / F_EV9, sheet_name=0)
EV2_SHEET = pd.ExcelFile(SUPP / F_EV2).sheet_names[0]
labels = set(ev2.cluster) | {c.split("|")[0] for c in ev4a.columns}
unknown = labels - set(AUTHOR_TO_CLASS)
assert not unknown, f"cell types without a class entry: {unknown}"

# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
assert "n = 61" in leg[F_EV4A] and "233,638" in leg[F_EV4A]
print("  EV4a legend: ILD status varies at the sample level (n = 61) over 233,638 cells: matches the paper "
      "(61 individuals, 233,638 cells)")
n_ev2 = ev2.cluster.nunique()
print(f"  EV2: {n_ev2} clusters vs 45 cell types in the paper (EV2 also lists AM / AM groundstate, B cells / B-cells, "
      "MKI67+ cells, MegaK); {} genes per cluster".format(sorted(int(n) for n in ev2.cluster.value_counts().unique())))
assert n_ev2 >= 45


def de(tab, ct, g):
    t, q = tab.loc[g, f"{ct}|t.value"], tab.loc[g, f"{ct}|fdr"]
    return t, q


for tab, name, ct, g, sign, what in [
    (ev4b, "EV4b", "alveolar epithelium", "KRT17", 1, "C01 KRT17 up in alveolar epithelium (Fig 2F)"),
    (ev4b, "EV4b", "alveolar epithelium", "CDKN2A", 1, "C02 CDKN2A up in alveolar epithelium (Fig 2F)"),
    (ev4b, "EV4b", "fibroblast", "DIO2", 1, "C03 DIO2 up in fibroblasts (Fig 2G)"),
    (ev4b, "EV4b", "fibroblast", "CXCL14", 1, "C03 CXCL14 up in fibroblasts (Fig 2G)"),
    (ev4b, "EV4b", "AM", "SPP1", 1, "C05 SPP1 up in macrophages (Fig 2H)"),
    (ev4b, "EV4b", "AM", "FABP4", -1, "C06 FABP4 down in macrophages (Fig 2H)"),
    (ev4b, "EV4b", "AM", "CCL7", 1, "C07 CCL7 up in macrophages (Fig 2H)"),
    (ev4b, "EV4b", "alveolar epithelium", "SFN", 1, "C22 SFN up in alveolar epithelium (Fig 6D)"),
    (ev4b, "EV4b", "alveolar epithelium", "TNC", 1, "C22 TNC up in alveolar epithelium (Fig 6D)"),
    (ev4a, "EV4a", "Basal cells", "SFN", 1, "C22 SFN up in basal cells (Fig 6C)"),
    (ev4a, "EV4a", "Basal cells", "TNC", 1, "C22 TNC up in basal cells (Fig 6C)"),
]:
    t, q = de(tab, ct, g)
    print(f"  {name} {ct} {g}: t={t:.2f} fdr={q:.3g} ({what})")
    assert t * sign > 0 and q < 0.05, what
t, q = de(ev4b, "alveolar epithelium", "CRTAC1")
print(f"  EV4b alveolar epithelium CRTAC1: t={t:.2f} fdr={q:.3g} (C31: down in all three cohorts by box plot; the "
      "pooled regression is negative but not significant)")
assert t < 0
for ct in ["Pericytes", "Pericytes activated"]:
    vals = {g: (round(float(ev4a.loc[g, f'{ct}|t.value']), 2), round(float(ev4a.loc[g, f'{ct}|fdr']), 3))
            if g in ev4a.index
            else "not tested" for g in ["CFHR1", "SSTR2"]}
    n_sig = int((ev4a[f"{ct}|fdr"] < 0.05).sum())
    print(f"  EV4a {ct}: {n_sig} genes at fdr<0.05; CFHR1/SSTR2 (t, fdr) = {vals} -> the C24/C25 pericyte DE is "
          "the cell-level diffxpy test (Fig 7C), not this table")
top = ev9.sort_values("p_value").iloc[0]
print(f"  EV9 top BALF protein for meta lung function: {top['Gene.names']} (estimate {top['estimate']:.3f}, "
      f"adj p {top['adjusted_pval']:.2g}) vs reported CRTAC1 strongest positive association (C38)")
assert top["Gene.names"] == "CRTAC1" and top["estimate"] > 0
for ct, genes in [("AM activated", ["SPP1", "FABP4"]),
                  ("Aberrant basaloid cells", ["KRT17", "SOX4", "SFN", "SPRR1A", "TNC"]),
                  ("Pericytes activated", ["SSTR2", "CFHR1", "PDGFRB", "CFH", "CXCL2", "CXCL3", "CD36", "YAP1"]),
                  ("AT-2 cells", ["CRTAC1"])]:
    d = ev2[ev2.cluster == ct].reset_index(drop=True)
    pos = {g: (int(d.index[d.gene == g][0]) + 1 if (d.gene == g).any() else "-") for g in genes}
    print(f"  EV2 {ct}: rank by score among its 400 markers {pos}")
assert {"SPP1"} <= set(ev2.loc[ev2.cluster == "AM activated", "gene"])
assert {"KRT17", "SOX4", "SFN", "TNC"} <= set(ev2.loc[ev2.cluster == "Aberrant basaloid cells", "gene"])
assert {"SSTR2", "CFHR1"} <= set(ev2.loc[ev2.cluster == "Pericytes activated", "gene"])

# ---------------------------------------------------------------- state markers (EV2)
MK_SEL = ("p_val_adj<0.05 & log_FC>0 (scanpy rank_genes_groups, cluster vs all other cells of the integrated "
          "object), top 100 by log_FC")
MARKERS = {  # author cluster -> claims
    "AM activated": ["mayr2021-C04"],
    "Aberrant basaloid cells": ["mayr2021-C11"],
    "Pericytes activated": ["mayr2021-C23"],
}
for ct, claims in MARKERS.items():
    d = ev2[(ev2.cluster == ct) & (ev2.p_val_adj < 0.05) & (ev2.log_FC > 0)]
    d = d.sort_values("log_FC", ascending=False).head(100)
    add(f"{slug(ct)}_markers", claims, "state_markers", ct, "", d, "log_FC", "p_val_adj", f"{F_EV2}|{EV2_SHEET}",
        MK_SEL)

# ---------------------------------------------------------------- unresolved
NAMED = "claim rests on genes named in the text; the claim's genes field is used"
CONF = "confirmed in Dataset EV4b ({}); the full EV4a/EV4b tables are not linked (no claim is about the whole list)"
unres("mayr2021-C01", "KRT17 up in alveolar epithelial cells, ILD vs control",
      NAMED + "; " + CONF.format("alveolar epithelium t=4.26, fdr=0.016"))
unres("mayr2021-C02", "CDKN2A up in alveolar epithelial cells, ILD vs control",
      NAMED + "; " + CONF.format("alveolar epithelium t=4.05, fdr=0.024"))
unres("mayr2021-C03", "DIO2 and CXCL14 up in fibroblasts, ILD vs control",
      NAMED + "; " + CONF.format("fibroblast meta type, both up at fdr<0.05"))
unres("mayr2021-C05", "SPP1 up in macrophages, ILD vs control", NAMED + "; " + CONF.format("AM meta type"))
unres("mayr2021-C06", "FABP4 down in macrophages, ILD vs control", NAMED + "; " + CONF.format("AM meta type"))
unres("mayr2021-C07", "CCL7 higher in ILD-associated activated macrophages",
      NAMED + "; " + CONF.format("AM meta type; in EV4a 'AM activated' alone CCL7 is n.s."))
unres("mayr2021-C22", "SFN and TNC up in basal and alveolar epithelial cells, ILD vs control",
      NAMED + "; " + CONF.format("alveolar epithelium; EV4a basal cells, both up at fdr<0.05"))
unres("mayr2021-C24", "CFHR1 and SSTR2 up in pericytes, ILD vs control (Fig 7C volcano)",
      NAMED + "; the cell-level diffxpy pericyte DE table behind Fig 7C is not in the downloaded datasets, and "
      "Dataset EV4a has no gene at fdr<0.05 in pericytes (CFHR1 not tested there)")
unres("mayr2021-C25", "chemokine activity, G-protein-coupled receptor and complement regulatory categories among "
      "pericyte genes up in ILD",
      "pathway names only; member genes come from the diffxpy pericyte DE (Fig 7C,D), not in the downloaded datasets")
unres("mayr2021-C26", "SSTR2-correlated gene program in pericytes (CFHR1, CFH, CXCL2/3, CD36, YAP1)",
      "gene-gene correlation with SSTR2 across meta-cell averages (Fig 7E); no table lists the correlated genes. "
      "The EV2 'Pericytes activated' markers define the cluster vs all cells (linked to C23), a different measure; "
      "the claim's genes field is used")
unres("mayr2021-C30", "CRTAC1 expressed in lymphatic endothelium, club cells and most prominently AT2 cells",
      NAMED + " (one gene, ranked between cell types); no table gives the ranking (EV2 lists CRTAC1 among the "
      "AT2 markers)")
unres("mayr2021-C31", "CRTAC1 down in alveolar epithelial cells, ILD vs control",
      NAMED + "; the pooled EV4b regression is negative but n.s. (t=-0.89); the claim is per-cohort box plots")
unres("mayr2021-C32", "CRTAC1 down in bulk lung, ILD vs control and COPD (GSE47460)",
      NAMED + "; bulk lung microarray, no cell-type table")
unres("mayr2021-C33", "genes correlated with CRTAC1 in AT2 cells (surfactant and cholesterol biosynthesis positive; "
      "immune, ECM, intermediate filament negative)",
      "gene-gene correlation within AT2 cells (Fig 8F,G); the correlation tables are not in the downloaded datasets; "
      "only category names are given")
unres("mayr2021-C34", "CEBPD positively and SOX4 negatively correlated with CRTAC1 in AT2 cells; NUPR1 activity",
      "correlation of named regulators (Fig 8H) and an IPA upstream-regulator prediction (Fig 8I); no table; the "
      "claim's genes field is used")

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
        assert species[cid] == "human", (cid, "human tables linked to a non-human claim")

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
