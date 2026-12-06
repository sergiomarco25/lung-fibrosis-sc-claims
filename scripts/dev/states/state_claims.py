"""Round 4 (2026-12-04): claims tested on subpopulation states (oktopy 0.4.0, config/states.toml).

Writes
  claims/state_claims.tsv            claim -> state (and reference state) and test, with a note per claim
  claims/contrast_overrides.tsv      the "needs state labels" rows replaced by the contrast each claim's comparison names
                                     (claims kept at not_available keep their row); versus claims get "within"
  claims/signatures/morse2019.tsv    Morse 2019 C01/C02: the named genes with their stated direction (FABP4hi high in
                                     FABP4/INHBA, low in SPP1/MERTK/LGMN/SIGLEC10; SPP1hi the reverse), so the
                                     state-vs-state test knows which genes go up
Run from the project root: python -I scripts/dev/states/state_claims.py"""
from pathlib import Path

import pandas as pd

# claim, state, reference state ("" = rest of the group, or none for share tests), test, contrast, note
ROWS = [
    # ---- shares of a group (share test)
    ("adams2020-C03", "Goblet", "", "share", "IPF_vs_control", "share of epithelial cells"),
    ("adams2020-C10", "Aberrant basaloid", "", "share", "IPF_vs_COPD", "share of epithelial cells"),
    ("adams2020-C14", "Systemic venous EC", "", "share", "IPF_vs_control",
     "pVE (COL15A1+ peribronchial vascular EC) = systemic venous EC; share of vascular EC"),
    ("adams2020-C15", "Systemic venous EC", "", "share", "IPF_vs_COPD", "as C14, against COPD"),
    ("adams2020-C23", "Langerhans DCs", "", "share", "IPF_vs_control", "share of dendritic cells"),
    ("adams2020-C24", "Tregs", "", "share", "IPF_vs_control", "share of T cells"),
    ("adams2020-C25", "SPP1+ macrophages", "", "share", "IPF_vs_control",
     "the profibrotic IPF macrophage archetype (SPP1, LPL, LIPA) tested as SPP1+ monocyte-derived macrophages: proxy"),
    ("aran2019-C07", "Monocyte-derived macrophages", "", "share", "bleo_fibrotic_vs_control",
     "C2/C3 profibrotic monocyte-derived macrophages; share of macrophages"),
    ("choi2020-C01", "Krt8+ ADI", "", "share", "bleo_fibrotic_vs_control",
     "DATP = Krt8+ ADI (Strunz) = PATS; share of all epithelial cells, not of AT2-lineage cells"),
    ("choi2020-C13", "Interstitial macrophages", "", "share", "bleo_early_vs_control", "day 7: early phase"),
    ("habermann2020-C02", "SCGB3A2+ secretory", "", "share", "ILD_vs_control", "PF = IPF and other fibrotic ILD"),
    ("habermann2020-C07", "Myofibroblasts", "", "share", "ILD_vs_control",
     "ACTA2+ myofibroblasts; share of fibroblasts + myofibroblasts"),
    ("habermann2020-C08", "PLIN2+ fibroblasts", "", "share", "ILD_vs_control", ""),
    ("habermann2020-C09", "HAS1hi fibroblasts", "", "share", "ILD_vs_control",
     "only Habermann's labels define the state (transferred everywhere else)"),
    ("morse2019-C08", "Goblet", "", "share", "IPF_vs_control", "share of all cells in the paper; here of epithelial cells"),
    ("morse2019-C09", "Club", "", "share", "IPF_vs_control", "share of all cells in the paper; here of epithelial cells"),
    ("morse2019-C11", "Alveolar macrophages", "", "share", "IPF_vs_control",
     "FABP4hi = alveolar macrophages; graded lobes not available, IPF vs control"),
    ("morse2019-C14", "SPP1+ macrophages", "", "share", "IPF_vs_control", "lower lobes not distinguished"),
    ("morse2019-C15", "SPP1+ macrophages", "", "share", "IPF_vs_control", "lower lobes not distinguished"),
    ("reyfman2019-C01", "SPP1+ macrophages", "", "share", "ILD_vs_control",
     "profibrotic macrophages (CHI3L1, SPP1, MMP9) tested as SPP1+ monocyte-derived macrophages: proxy"),
    ("reyfman2019-C24", "SPP1+ macrophages", "", "share", "ILD_vs_control", "as C01"),
    ("reyfman2019-C25", "SPP1+ macrophages", "", "share", "IPF_vs_ILDother", "no-difference claim"),
    ("strunz2020-C03", "Arg1+ macrophages", "", "share", "bleo_fibrotic_vs_control", "peak day 10"),
    ("strunz2020-C05", "Mfge8+ resolution macrophages", "", "share", "bleo_fibrotic_vs_control", "peak day 28"),
    ("kobayashi2020-C06", "Krt8+ ADI", "", "share", "bleo_fibrotic_vs_control", "PATS after bleomycin = Krt8+ ADI"),
    ("strunz2020-C08", "Krt8+ ADI", "", "share", "bleo_fibrotic_vs_control", "share of epithelial cells"),
    ("truchi2025-C05", "Monocyte-derived macrophages", "", "share", "bleo_fibrotic_vs_control",
     "AM3 (monocyte-derived alveolar macrophages) tested as monocyte-derived macrophages"),
    ("truchi2025-C06", "Alveolar macrophages", "", "share", "bleo_fibrotic_vs_control",
     "AM1 (resident) tested as all alveolar macrophages: AM3 are alveolar too, so a proxy"),
    ("truchi2025-C21", "Systemic venous EC", "", "share", "IPF_vs_control", "SV EC only; sCap has no human label"),
    ("tsukui2020-C01", "CTHRC1+ fibroblasts", "", "share", "bleo_fibrotic_vs_control", "share of Col1a1+ cells"),
    ("tsukui2020-C04", "Alveolar fibroblasts", "", "share", "bleo_fibrotic_vs_control", "Slc7a10+ alveolar fibroblasts"),
    ("tsukui2020-C15", "CTHRC1+ fibroblasts", "", "share", "ILD_vs_control", "IPF and scleroderma lungs"),
    ("tsukui2020-C20", "Alveolar fibroblasts", "", "share", "ILD_vs_control", ""),
    ("vannan2025-C01", "SCGB3A2+ secretory", "", "share", "ILD_vs_control", "share of epithelial cells"),
    ("vannan2025-C25", "SPP1+ macrophages", "", "share", "ILD_vs_control",
     "more affected PF vs unaffected; disease grades pooled (graded regions not used)"),
    # ---- genes of one state against the rest of its group, or against another state (versus test)
    ("choi2020-C04", "Krt8+ ADI", "", "versus", "within", "DATP vs the other epithelial cells"),
    ("choi2020-C05", "Krt8+ ADI", "", "versus", "within", "DATP vs the other epithelial cells"),
    ("choi2020-C06", "Krt8+ ADI", "", "versus", "within", "DATP vs the other epithelial cells"),
    ("choi2020-C07", "Krt8+ ADI", "", "versus", "within", "DATP vs the other epithelial cells"),
    ("choi2020-C23", "Krt8+ ADI", "", "versus", "within", "DATP vs the other epithelial cells"),
    ("choi2020-C24", "Krt8+ ADI", "", "versus", "within", "DATP vs the other epithelial cells"),
    ("choi2020-C15", "Interstitial macrophages", "Alveolar macrophages", "versus", "within",
     "uninjured lung in the paper; here all units"),
    ("choi2020-C16", "Alveolar macrophages", "Interstitial macrophages", "versus", "within",
     "uninjured lung in the paper; here all units"),
    ("kobayashi2020-C04", "Krt8+ ADI", "", "versus", "within", "PATS vs the other epithelial cells"),
    ("kobayashi2020-C12", "Krt8+ ADI", "", "versus", "within", "PATS vs the other epithelial cells"),
    ("kobayashi2020-C13", "Krt8+ ADI", "", "versus", "within", "PATS vs the other epithelial cells"),
    ("kobayashi2020-C23", "Aberrant basaloid", "", "versus", "within", "human PATS-like = KRT5-/KRT17+"),
    ("morse2019-C01", "Alveolar macrophages", "SPP1+ macrophages", "versus", "within",
     "FABP4hi vs SPP1hi; gene directions from the claim (claims/signatures/morse2019.tsv)"),
    ("morse2019-C02", "SPP1+ macrophages", "Alveolar macrophages", "versus", "within", "SPP1hi vs FABP4hi"),
    ("strunz2020-C16", "Krt8+ ADI", "", "versus", "within", "hallmark sets named only: no genes"),
    ("vannan2025-C19", "Aberrant basaloid", "", "versus", "within", "GO terms named only: no genes"),
]
# class-level claims whose override said "needs state labels" although the claim is about the whole class
CLASS_LEVEL = {"morse2019-C06": "IPF_vs_control", "strunz2020-C04": "bleo_fibrotic_vs_control",
               "tsukui2020-C19": "ILD_vs_control"}

t = pd.DataFrame(ROWS, columns=["claim_id", "state", "ref_state", "test", "contrast", "note"])
assert t.claim_id.is_unique
t[["claim_id", "state", "ref_state", "test", "note"]].to_csv("claims/state_claims.tsv", sep="\t", index=False)

ov = pd.read_csv("claims/contrast_overrides.tsv", sep="\t", dtype=str).fillna("")
ov = ov[~ov.claim_id.isin(set(t.claim_id) | set(CLASS_LEVEL))]
new = pd.concat([ov,
                 pd.DataFrame({"claim_id": t.claim_id, "contrast": t.contrast,
                               "note": "round 4: tested on state " + t.state + " (claims/state_claims.tsv)"}),
                 pd.DataFrame({"claim_id": list(CLASS_LEVEL), "contrast": list(CLASS_LEVEL.values()),
                               "note": "round 4: the claim is about the whole class; class composition test"})],
                ignore_index=True).sort_values("claim_id")
new.to_csv("claims/contrast_overrides.tsv", sep="\t", index=False)

SRC = "claims/morse2019.yaml (named genes with the direction the claim states)"
sig = []
for cid, up, down, state in (("morse2019-C01", ["FABP4", "INHBA"], ["SPP1", "MERTK", "LGMN", "SIGLEC10"], "FABP4hi"),
                             ("morse2019-C02", ["SPP1", "MERTK", "LGMN", "SIGLEC10"], ["FABP4", "INHBA"], "SPP1hi")):
    for kind, genes in (("de_up", up), ("de_down", down)):
        for i, g in enumerate(genes, 1):
            sig.append({"signature_id": f"morse2019__{state}_vs_other", "paper": "morse2019", "claim_ids": cid,
                        "kind": kind, "cell_type": "Macrophages", "cell_state": f"{state} macrophages",
                        "comparison": "vs the other macrophage population", "gene": g, "rank": i, "stat": "",
                        "padj": "", "source": SRC, "selection": "every gene the claim names, with its stated direction"})
pd.DataFrame(sig).to_csv("claims/signatures/morse2019.tsv", sep="\t", index=False)
print(len(t), "state claims;", t.test.value_counts().to_dict(), "; overrides", len(new), "; morse rows", len(sig))
