import pandas as pd, sqlite3, os
R = os.path.expanduser("~/notebooks/lung_fibrosis_claims")
r = pd.read_csv(f"{R}/claims/store/claim_rating.tsv", sep="\t")
print(r.columns.tolist())
r["paper"] = r["claim_id"].str.split("-C").str[0]
print(pd.crosstab(r["paper"], r["verdict"], margins=True).to_string())
db = sqlite3.connect(f"{R}/data/lung_fibrosis_claims/results/store/claim_store.sqlite")
tabs = [t for (t,) in db.execute("select name from sqlite_master where type='table'")]
print(tabs)
cd = pd.read_sql("select * from claim_dataset", db)
print(cd.columns.tolist())
print(cd["outcome"].value_counts().to_string())
nt = cd[cd["outcome"].eq("not_testable")]
note = "note" if "note" in cd else [c for c in cd.columns if "reason" in c or "note" in c][0]
print(nt[note].astype(str).str.replace(r"\d+", "N", regex=True).str[:90].value_counts().head(20).to_string())
cl = pd.read_sql("select * from claim", db)
mouse = {"strunz2020","truchi2025","peyser2019","aran2019"}
t = cd[~cd.outcome.eq("not_testable")].copy()
t["ds_species"] = t.dataset.map(lambda d: "mouse" if d in mouse else "human")
t["paper"] = t.claim_id.str.split("-C").str[0]
print(pd.crosstab(t.paper, t.ds_species).to_string())
x = cd.merge(cl[["claim_id","statement","contrast"]] if "contrast" in cl else cl[["claim_id","statement"]], on="claim_id", suffixes=("", "_c"))
c = r[r.verdict.eq("Contradicted")].merge(cl[["claim_id","statement"]], on="claim_id")
for _, row in c.iterrows():
    print("\n", row.claim_id, row.certainty, "|", row.statement[:160])
    sub = cd[(cd.claim_id == row.claim_id) & ~cd.outcome.eq("not_testable")]
    print(sub[["dataset","role","contrast","classes_tested","outcome","effect","p","n_case","n_ref"]].to_string(index=False))
