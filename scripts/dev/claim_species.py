"""Write claims/claim_species.tsv (claim_id, species, rule) for oktopy's [tests] match_species, and a species column in
inventory/papers.tsv. Single-species papers: every claim gets the paper's species. Papers with human and mouse data
(tsukui2020, mayr2021, reyfman2019, kobayashi2020, choi2020): by words in the claim's statement, comparison, region,
cell_state and notes; claims naming neither, or both, are listed for review (species "any" = no restriction)."""
import re, sys
import pandas as pd
P = {"habermann2020": "human", "adams2020": "human", "morse2019": "human", "natri2024": "human", "vannan2025": "human",
     "strunz2020": "mouse", "aran2019": "mouse", "peyser2019": "mouse", "truchi2025": "mouse",
     "tsukui2020": "mixed", "mayr2021": "mixed", "reyfman2019": "mixed", "kobayashi2020": "mixed", "choi2020": "mixed"}
c = pd.read_csv("claims/claims.tsv", sep="\t", dtype=str).fillna("")
MOUSE = r"\bmice\b|\bmouse\b|murine|bleomycin|\bbleo\b|\bpbs\b|lineage.?trac|\bsftpc.?creer|\bkrt8 adi|\bdatp|\bpats|\bd(ay)?\s?\d+\b|organoid"
HUMAN = r"\bhuman\b|patient|\bipf\b|\bild\b|donor|explant|\bssc\b|fibrotic lung|control lung"
rows = []
for _, r in c.iterrows():
    sp = P[r.paper]
    if sp != "mixed":
        rows.append((r.id, sp, "paper")); continue
    t = " ".join([r.statement, r.comparison, r.region, r.cell_state, r.notes]).lower()
    m, h = bool(re.search(MOUSE, t)), bool(re.search(HUMAN, t))
    rows.append((r.id, "mouse" if m and not h else "human" if h and not m else "any", "words" if m != h else "review"))
out = pd.DataFrame(rows, columns=["claim_id", "species", "rule"])
out.to_csv("claims/claim_species.tsv", sep="\t", index=False)
print(out.groupby(["species", "rule"]).size())
rev = out[out.rule == "review"].merge(c[["id", "statement", "comparison"]], left_on="claim_id", right_on="id")
pd.set_option("display.max_colwidth", 110); pd.set_option("display.width", 250)
print(rev[["claim_id", "statement", "comparison"]].to_string(index=False))
p = pd.read_csv("inventory/papers.tsv", sep="\t", dtype=str)
p["species"] = p.paper_id.map(P).replace({"mixed": "human;mouse"})
p.to_csv("inventory/papers.tsv", sep="\t", index=False)

# Manual species of the claims the word rule left for review (2026-12-03; read from each claim's statement)
MANUAL = {"choi2020-C02": "mouse", "choi2020-C22": "mouse", "choi2020-C29": "human", "choi2020-C30": "mouse",
          "choi2020-C31": "human", "kobayashi2020-C01": "mouse", "kobayashi2020-C02": "mouse",
          "kobayashi2020-C05": "mouse", "kobayashi2020-C14": "mouse", "mayr2021-C17": "human", "mayr2021-C19": "human",
          "mayr2021-C37": "mouse", "mayr2021-C39": "human", "reyfman2019-C17": "human", "reyfman2019-C22": "human",
          "reyfman2019-C26": "any", "tsukui2020-C01": "mouse", "tsukui2020-C09": "mouse", "tsukui2020-C21": "human",
          "tsukui2020-C26": "mouse",
          # aran2019 claims resting on human data (bulk microarray, immunofluorescence of patient lungs)
          "aran2019-C12": "human", "aran2019-C13": "human", "aran2019-C14": "human", "aran2019-C15": "human",
          "aran2019-C22": "human", "aran2019-C03": "human",
          # human re-analyses inside mouse papers (found by the signature curation, 2026-12-03)
          "strunz2020-C30": "human", "strunz2020-C31": "human", "strunz2020-C34": "human", "strunz2020-C35": "human",
          "strunz2020-C32": "any", "truchi2025-C21": "human", "truchi2025-C22": "human", "truchi2025-C23": "any",
          "truchi2025-C24": "any", "truchi2025-C38": "human"}
for k in [f"kobayashi2020-C{i}" for i in range(19, 28)]:
    MANUAL[k] = "human"
m = out.claim_id.isin(MANUAL)
out.loc[m, "species"] = out.loc[m, "claim_id"].map(MANUAL)
out.loc[m, "rule"] = "manual"
out.to_csv("claims/claim_species.tsv", sep="\t", index=False)
print(out.groupby(["species", "rule"]).size())
