import os, sqlite3, pandas as pd
R = os.path.expanduser("~/notebooks/lung_fibrosis_claims")
r = pd.read_csv(f"{R}/claims/store/claim_rating.tsv", sep="\t"); r1 = pd.read_csv(f"{R}/reports/rounds/claim_rating_round1.tsv", sep="\t")
r["paper"] = r.claim_id.str.split("-C").str[0]
print(pd.crosstab(r.paper, r.verdict, margins=True).to_string())
m = r1[["claim_id", "verdict"]].merge(r[["claim_id", "verdict"]], on="claim_id", suffixes=("_r1", "_r2"))
print(pd.crosstab(m.verdict_r1, m.verdict_r2).to_string())
db = sqlite3.connect(f"{R}/data/lung_fibrosis_claims/results/store/claim_store.sqlite")
cl = pd.read_sql("select claim_id, statement, contrast from claim", db)
cd = pd.read_sql("select * from claim_dataset", db)
mouse = {"strunz2020", "truchi2025", "peyser2019", "aran2019"}
mp = {"strunz2020", "truchi2025", "peyser2019", "aran2019", "kobayashi2020", "choi2020"}
t = cd[~cd.outcome.eq("not_testable")].copy(); t["paper"] = t.claim_id.str.split("-C").str[0]
t["cross_species"] = t.dataset.isin(mouse) != t.paper.isin(mp)
rated = r[~r.verdict.eq("Untested")]
x = t[t.claim_id.isin(rated.claim_id)].groupby("claim_id").cross_species.any()
print("rated claims with any cross-species test:", int(x.sum()), "of", len(rated), "(papers with both species counted as mouse)")
nt = cd[cd.outcome.eq("not_testable")].note.astype(str).str.replace(r"\d+", "N", regex=True).str[:80]
print(nt.value_counts().head(8).to_string())
s = rated.merge(cl, on="claim_id")
for v in ["Supported", "Partly supported", "Inconclusive"]:
    print(f"\n## {v} (High/Moderate), examples")
    print(s[s.verdict.eq(v) & s.certainty.isin(["High", "Moderate"])][["claim_id", "certainty", "k_cohorts", "statement"]].head(14).to_string(index=False, max_colwidth=120))
