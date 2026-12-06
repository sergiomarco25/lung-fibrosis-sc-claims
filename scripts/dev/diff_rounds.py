"""Round 2 (git HEAD) vs current ratings: verdict and certainty tables, every move, and its likely cause.
Round 4 (tag round4): first "state" (the claim now has state_share / state_expression / state_versus tests) and
"class_fix" (override replaced by the class test), then the causes below.
Causes, checked in this order for each claim whose verdict changed:
  species  - round 2 used tests in datasets of the other species (now not_testable under match_species)
  curated  - the claim now has a curated signature from a paper's table (claims/signatures/*.tsv)
  new_data - the claim now has tests in datasets added in the expansion
  other    - none of the above (e.g. changed random nulls, relabelled classes)
Run from the project root: python -I scripts/dev/diff_rounds.py [round tag]"""
import io
import subprocess
import sys
from pathlib import Path

import pandas as pd

tag = sys.argv[1] if len(sys.argv) > 1 else "round3"
git = lambda p: pd.read_csv(io.StringIO(subprocess.run(["git", "show", f"HEAD:{p}"], capture_output=True, text=True,
                                                        check=True).stdout), sep="\t")
r2, t2 = git("claims/store/claim_rating.tsv"), git("claims/store/rating_tests.tsv")
r3 = pd.read_csv("claims/store/claim_rating.tsv", sep="\t")
t3 = pd.read_csv("claims/store/rating_tests.tsv", sep="\t")
sp = pd.read_csv("claims/claim_species.tsv", sep="\t").set_index("claim_id")["species"]
ds = pd.read_csv("inventory/datasets.tsv", sep="\t").set_index("cohort")["species"].to_dict()
ds["pittsburgh"] = "human"
cur = set()
for f in Path("claims/signatures").glob("*.tsv"):
    if f.name.endswith("_unresolved.tsv"):
        continue
    s = pd.read_csv(f, sep="\t", dtype=str)
    for c in s["claim_ids"].dropna():
        cur |= set(c.split(";"))
first8 = {"natri2024", "adams2020", "reyfman2019", "ediga2025", "strunz2020", "truchi2025", "peyser2019", "aran2019"}

V = ["Supported", "Partly supported", "Inconclusive", "No effect", "Contradicted", "Untested"]
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 90); pd.set_option("display.max_rows", 500)
print("== verdicts", tag, "vs previous round (git HEAD)")
print(pd.DataFrame({"previous": r2.verdict.value_counts(), tag: r3.verdict.value_counts()}).reindex(V).fillna(0).astype(int))
print("\n== certainty,", tag)
print(pd.crosstab(r3.verdict, r3.certainty).reindex(columns=["High", "Moderate", "Low", "Very low"], fill_value=0))
print("\n== certainty, previous round (git HEAD)")
print(pd.crosstab(r2.verdict, r2.certainty).reindex(columns=["High", "Moderate", "Low", "Very low"], fill_value=0))

m = r2[["claim_id", "verdict", "certainty", "k_cohorts"]].merge(
    r3[["claim_id", "verdict", "certainty", "k_cohorts"]], on="claim_id", suffixes=("_2", "_3"))


STATE_T = {"state_share", "state_expression", "state_versus"}
state_claims = set(t3.loc[t3.template_used.isin(STATE_T), "claim_id"]) if "template_used" in t3 else set()
CLASS_FIX = {"morse2019-C06", "strunz2020-C04", "tsukui2020-C19"}  # round 4: overrides fixed to the class test


def cause(cid):
    if tag == "round4":  # round 3 -> 4: state tests, then the fixed class-level overrides
        if cid in state_claims:
            return "state"
        if cid in CLASS_FIX:
            return "class_fix"
    s = sp.get(cid, "any")
    d2 = set(t2.loc[t2.claim_id == cid, "dataset"]); d3 = set(t3.loc[t3.claim_id == cid, "dataset"])
    if s in ("human", "mouse") and any(ds.get(d, s) != s for d in d2):
        return "species"
    if cid in cur:
        return "curated"
    if d3 - first8:
        return "new_data"
    return "other"


mv = m[m.verdict_2 != m.verdict_3].copy()
mv["cause"] = mv.claim_id.map(cause)
mv["datasets_r3"] = mv.claim_id.map(lambda c: ",".join(sorted(set(t3.loc[t3.claim_id == c, "dataset"]))))
print("\n== verdict moves (count)")
print(mv.groupby(["verdict_2", "verdict_3"]).size().to_string())
print("\n== moves by cause")
print(pd.crosstab([mv.verdict_2, mv.verdict_3], mv.cause))
print("\n== every move")
print(mv[["claim_id", "verdict_2", "certainty_2", "verdict_3", "certainty_3", "k_cohorts_2", "k_cohorts_3", "cause",
          "datasets_r3"]].to_string(index=False))
cm = m[(m.verdict_2 == m.verdict_3) & (m.certainty_2 != m.certainty_3)]
print("\n== same verdict, certainty changed:", len(cm))
print(pd.crosstab(cm.certainty_2, cm.certainty_3))
print("\n== tests per claim: previous round (git HEAD)", len(t2), "rows; now", len(t3), "rows; datasets now", t3.dataset.nunique())
print("\n== paper x verdict now")
r3["paper"] = r3.claim_id.str.split("-").str[0]
print(pd.crosstab(r3.paper, r3.verdict).reindex(columns=V, fill_value=0))
print("\n== Contradicted now")
print(r3[r3.verdict == "Contradicted"][["claim_id", "certainty", "k_cohorts", "reasons"]].to_string(index=False))
mv.to_csv(f"reports/rounds/moves_previous_to_{tag}.tsv", sep="\t", index=False)
