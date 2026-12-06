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
cl = pd.read_sql("select * from claims", db)
un = r[r["verdict"].eq("Untested")].merge(cl[["claim_id", "test_template", "contrast"]] if "contrast" in cl else cl[["claim_id", "test_template"]], on="claim_id", how="left")
print(un.groupby(["test_template"] + (["contrast"] if "contrast" in un else [])).size().sort_values(ascending=False).head(25).to_string())
c = r[r["verdict"].eq("Contradicted")]
print(c.merge(cl[["claim_id", "statement"]], on="claim_id")[["claim_id", "certainty", "statement"]].to_string(max_colwidth=130))
