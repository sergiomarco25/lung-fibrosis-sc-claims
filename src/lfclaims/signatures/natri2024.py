"""Gene signatures for natri2024 claims (see claims/SIGNATURES.md).

Source: Nature Genetics Supplementary Tables (raw/supplements/natri2024/41588_2024_1702_MOESM4_ESM.xlsx), one
workbook with sheets 'Table S1'..'Table S9', each titled in its first cell:
  S1  donor demographics (114 donors);  S2 annotation marker genes (short named lists per cell type);
  S3  cell types used for eQTL mapping, donors and cells per type, # sc-eQTL and # eGenes;
  S4  percent zeros after pseudobulking;  S5 multi-state eQTL of Fig. 4 with mashr posterior effects;
  S6  TF-binding-site enrichment among disease-interaction eQTL of equally expressed eGenes;
  S7  IPF GWAS variants that are sc-eQTL, per cell type;  S8 significant eQTL-GWAS colocalisations;
  S9  WGS sample batching.
No table holds case-control DE: the per-cell-type ILD vs unaffected DE behind Fig. 5c (presto Wilcoxon) is not in
the supplement. S2 marker lists are annotation markers, and no natri2024 claim is a state-marker claim. So this paper
contributes no signature; every DE claim is recorded as unresolved.

All natri2024 claims are human (claims/claim_species.tsv); the tables are human.

Run (from the project root): python -I src/lfclaims/signatures/natri2024.py
"""
from pathlib import Path

import pandas as pd
import yaml

PAPER = "natri2024"
ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "raw" / "supplements" / PAPER
OUT = ROOT / "claims" / "signatures"
COLS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "cell_state", "comparison",
        "gene", "rank", "stat", "padj", "source", "selection"]
XLSX = SUPP / "41588_2024_1702_MOESM4_ESM.xlsx"

rows, unresolved = [], []


def unres(claim_id, term, reason):
    unresolved.append(dict(claim_id=claim_id, term=term, reason=reason))


def table(sheet, title_start):
    """One supplementary table: check its title cell, then read with the header on the third row."""
    title = str(pd.read_excel(XLSX, sheet_name=sheet, header=None, nrows=1).iloc[0, 0])
    assert title.startswith(title_start), (sheet, title)
    return pd.read_excel(XLSX, sheet_name=sheet, header=2)


# ---------------------------------------------------------------- tables, identified by their titles
s1 = table("Table S1", "Table S1. Demographic information")
s3 = table("Table S3", "Table S3. Cell type, sublineage")
s5 = table("Table S5", "Table S5. Multi-state eQTL")
s6 = table("Table S6", "Table S6. Significant enrichment of TFBSs")
s7 = table("Table S7", "Table S7. IPF GWAS meta-analysis variants")
s8 = table("Table S8", "Table S8. Significant colocalizations")
for s in ["Table S2", "Table S4", "Table S9"]:
    title = str(pd.read_excel(XLSX, sheet_name=s, header=None, nrows=1).iloc[0, 0])
    print(f"  {s}: {title[:90]} (not a DE table)")
    assert "differential" not in title.lower()

# ---------------------------------------------------------------- validation against the paper
print("Validation against numbers in the paper / claims:")
n_ild, n_ctl = int((s1["Disease Status"] == "Disease").sum()), int((s1["Disease Status"] == "Control").sum())
print(f"  S1: {s1['Sample Name'].nunique()} donors, {n_ild} ILD and {n_ctl} unaffected vs reported 114 (66 ILD, 48 "
      "unaffected)")
assert (s1["Sample Name"].nunique(), n_ild, n_ctl) == (114, 66, 48)
print(f"  S3: {len(s3)} cell types with eQTL results vs reported 38 (C01); max # eGenes per type "
      f"{int(s3['# eGenes'].max())} of 6,995 genes tested")
assert len(s3) == 38
r = s3[["n Donors With ≥5 Cells", "# eGenes"]].corr(method="spearman").iloc[0, 1]
print(f"  S3: Spearman rho(# donors, # eGenes) = {r:.2f} (C02: positive)")
assert r > 0
print(f"  S5: {len(s5)} multi-state eQTL rows ({s5['Gene symbol'].nunique()} genes) vs 3,725 pruned multi-cell-type "
      "eQTL in the text (C06) -> MISMATCH; S5 holds only the eQTL shown in Fig. 4 (title), not the full pruned set")
n_tf = s6["TF gene name"].nunique()
print(f"  S6: {len(s6)} enriched motifs ({n_tf} distinct TF gene names) vs reported 42 motifs (C12)")
assert len(s6) == 42
named = {"WT1", "SOX10", "ERG", "NF1", "PAX7", "HOXA11", "HOXD12", "NKX6-1", "SCRT1"}
miss = named - set(s6["TF gene name"].astype(str).str.upper())
print(f"  S6: TFs named in C12/C14 missing from S6: {sorted(miss) or 'none'}")
sc7 = s7[~s7["Cell type"].astype(str).str.startswith("GTEx")]
top7 = sc7.sort_values("% of GWAS", ascending=False).iloc[0]
print(f"  S7: cell type with the largest share of IPF GWAS variants that are eQTL: {top7['Cell type']} "
      f"({top7['% of GWAS']:.1%}) vs reported AT2 first (C19)")
assert top7["Cell type"] == "AT2"
co = s8[s8["PP H4"] > 0.6]
for gw, d in co.groupby("GWAS dataset"):
    print(f"  S8 {gw}: genes with PP H4 > 0.6: {sorted(d['Gene symbol'].dropna().unique())}")
genes8 = set(co["Gene symbol"].dropna())
assert {"MUC5B", "DSP", "KANSL1", "KANSL1-AS1"} <= genes8, genes8
print(f"  S8: JAML colocalisation listed: {'JAML' in genes8} (C24 says it is with a sub-threshold GWAS locus)")
for gene, cts in [("MUC5B", {"Secretory - SCGB1A1+/MUC5B+", "Secretory - SCGB3A2+"}),
                  ("DSP", {"AT2", "Transitional AT2", "AT1"}), ("KANSL1", {"Ciliated"})]:
    got = set(co.loc[(co["Gene symbol"] == gene) & (co["GWAS dataset"] == "IPF GWAS meta-analysis"),
                     "Cell type/eQTL dataset"])
    print(f"  S8 IPF meta-analysis {gene}: {sorted(got)} (C21-C23 report {sorted(cts)})")
    assert cts <= got, (gene, got)

# ---------------------------------------------------------------- unresolved
NO_DE = ("the per-cell-type ILD vs unaffected DE results (Fig. 5c) are not in Supplementary Tables S1-S9, which hold "
         "demographics, annotation markers, eQTL, motif, GWAS and colocalisation results only")
unres("natri2024-C09", "share of int-eGenes DE between ILD and unaffected samples in the same cell type (43%; 50.8% up)",
      "overlap of the interaction-eQTL gene set with DE results (a proportion, not a gene list); " + NO_DE)
unres("natri2024-C10", "int-eGenes widely expressed with no expression difference (|logFC| < 0.2; 21%)",
      "overlap / null-DE proportion of the interaction-eQTL gene set; " + NO_DE)
unres("natri2024-C13", "30 of 37 int-eQTL-disrupted TF genes DE in at least one cell type (43% higher in ILD)",
      f"overlap of the TF genes of Table S6 ({n_tf} distinct names) with DE results; Table S6 is a motif-enrichment "
      "(genetic) table, not DE; " + NO_DE)
unres("natri2024-C14", "WT1, SOX10, PAX7, HOXA11, HOXD12, NKX6-1, SCRT1 not DE between ILD and unaffected",
      "claim rests on genes named in the text (a null DE result); the claim's genes field is used; " + NO_DE)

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
