"""Gene signatures for aran2019 claims (see claims/SIGNATURES.md).

Source: the author manuscript's supplementary files (NIHMS1512141). Per the paper: Supplementary Table 1 cell and
sample statistics of the scRNA-seq; Table 2 C1, C2, C3 macrophage cluster DE genes (mouse); Table 3 human orthologues
of the C1 genes. PMC refuses author-manuscript supplementary files to scripts; only
raw/supplements/aran2019/NIHMS1512141-supplement-4.xlsx was fetched, and that file is empty (0 bytes), so which of
Tables 1-3 it is cannot be told from its header. No table is available: every claim that needs genes is recorded as
unresolved. If a non-empty table is placed in raw/supplements/aran2019/, this script stops so that it can be curated
(identify it by header, validate it, map clusters to classes).

All aran2019 claims are labelled mouse in claims/claim_species.tsv; Table 2 would be mouse (C2/C3 macrophage
clusters, bleomycin day 14), Table 3 human orthologues of mouse C1 genes.

Run (from the project root): python -I src/lfclaims/signatures/aran2019.py
"""
from pathlib import Path

import pandas as pd
import yaml

PAPER = "aran2019"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]

# Authors' cluster names -> the field's cell classes (config/schema.toml); for use once Table 2 is available.
AUTHOR_TO_CLASS = {"C1": "Macrophages", "C2": "Macrophages", "C3": "Macrophages"}

rows, unresolved = [], []


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


# ---------------------------------------------------------------- tables
files = sorted(p for p in SUPP.iterdir() if p.is_file()) if SUPP.exists() else []
print("Supplementary files present:")
for p in files:
    print(f"  {p.name}: {p.stat().st_size} bytes")
usable = [p for p in files if p.stat().st_size > 0]
if usable:
    raise NotImplementedError(f"non-empty supplementary file(s) {[p.name for p in usable]}: identify the table by its "
                              "header, validate it against the paper (C1-C3 DE genes, human C1 orthologues) and "
                              "curate the signatures before re-running")
print("Validation against numbers in the paper / claims: no readable table "
      f"({', '.join(p.name for p in files) or 'no files'}: empty), nothing to validate")

# ---------------------------------------------------------------- unresolved
NA_TAB = "table not downloadable (author manuscript refused to scripts)"
S4 = "; the one file fetched, NIHMS1512141-supplement-4.xlsx, is empty (0 bytes)"
NAMED = "claim rests on genes named in the text; the claim's genes field is used"
unres("aran2019-C05", "alveolar-interstitial macrophage continuum (SingleR scores vs GSE94135 / GSE49932 references)",
      "state defined by correlation scores against external bulk reference datasets, not by a supplementary gene "
      "list; no marker table")
unres("aran2019-C06", "macrophage subclusters C1, C2, C3 (Supplementary Table 2 DE genes)", NA_TAB + S4)
unres("aran2019-C07", "C2 and C3 (profibrotic monocyte-derived macrophages) enriched after bleomycin",
      NA_TAB + " (Supplementary Table 2, C2/C3 genes)" + S4)
unres("aran2019-C08", "Cx3cr1, Ccr2, Mafb, MHC class II genes in C2/C3 vs C1",
      NAMED + "; the full C1 vs C3 DE list is Supplementary Table 2: " + NA_TAB + S4)
unres("aran2019-C09", "C2 transitional macrophages intermediate between C1 and C3 genes",
      NA_TAB + " (Supplementary Table 2, C1 and C3 genes)" + S4)
unres("aran2019-C11", "C2/C3 macrophage genes up in the SPC-CreERT2 / Trf1fl/fl telomere model",
      NA_TAB + " (Supplementary Table 2, C3 genes)" + S4)
unres("aran2019-C12", "human orthologues of C1 alveolar macrophage genes, lower in lung fibrosis",
      NA_TAB + " (Supplementary Table 3, human orthologues of C1 genes)" + S4)
unres("aran2019-C13", "15 MHC class II genes (HLA-D*) higher in lung fibrosis",
      NAMED + " (the 15 genes listed in Methods)")
unres("aran2019-C14", "MAFB in CD68+ macrophages, IPF vs control", NAMED)
unres("aran2019-C15", "CX3CR1 higher in lung fibrosis", NAMED)
unres("aran2019-C18", "Pdgfa uniquely expressed in C2 and C3 macrophages", NAMED + "; Supplementary Table 2 would "
      "confirm it: " + NA_TAB + S4)
unres("aran2019-C21", "cluster A cycling fibroblasts (cell cycle genes)",
      "fibroblast cluster markers are not in Supplementary Tables 1-3, and the cell cycle gene set (ref. 36) is cited "
      "by name only, without members")
unres("aran2019-C22", "PDGF-AA+ macrophages in fibrotic vs non-fibrotic regions of IPF lungs", NAMED +
      " (immunofluorescence of one protein)")

# ---------------------------------------------------------------- coverage: every claim that needs genes is placed
linked = {c for r in rows for c in r["claim_ids"].split(";")} | {u["claim_id"] for u in unresolved}
claims_all = yaml.safe_load(open(ROOT / "claims" / f"{PAPER}.yaml"))
need = [c["id"] for c in claims_all if c["test_template"] in ("state_signature", "geneset_shift", "de_pseudobulk")
        or (c["test_template"] == "composition_donor" and (c.get("cell_state") or "").strip())]
missing = [c for c in need if c not in linked]
assert not missing, f"claims without signature or unresolved entry: {missing}"

# ---------------------------------------------------------------- write
OUT.mkdir(parents=True, exist_ok=True)
sig = pd.DataFrame(rows, columns=COLS)
sig.to_csv(OUT / f"{PAPER}.tsv", sep="\t", index=False)
pd.DataFrame(unresolved, columns=["claim_id", "term", "reason"]).to_csv(
    OUT / f"{PAPER}_unresolved.tsv", sep="\t", index=False)

print(f"\n{PAPER}: {sig.signature_id.nunique()} signatures, {len(sig)} rows -> {OUT / (PAPER + '.tsv')}")
print(f"unresolved: {len(unresolved)} -> {OUT / (PAPER + '_unresolved.tsv')}")
for u in unresolved:
    print(f"  {u['claim_id']}: {u['term'][:80]}")
