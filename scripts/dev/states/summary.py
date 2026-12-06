"""Round 4 summary tables for reports/states/: agreement by source, and the state claims with their verdicts and the
share of their rating weight on transferred labels. Run from the project root after a pipeline run."""
import glob

import pandas as pd

pd.set_option("display.width", 200); pd.set_option("display.max_rows", 200); pd.set_option("display.max_colwidth", 60)
a = pd.read_csv("reports/states/agreement.tsv", sep="\t")
g = a.groupby("source").agg(states=("state", "size"), usable=("usable", "sum"), median_auc=("auc", "median"))
print(g.round(2))
per = (a[a.source == "transferred"].groupby("state")
       .agg(datasets=("dataset", "size"), usable=("usable", "sum"), median_auc=("auc", "median"))
       .sort_values("median_auc", ascending=False))
print(per.round(2))
m = pd.read_csv("claims/state_claims.tsv", sep="\t")
r = pd.read_csv("claims/store/claim_rating.tsv", sep="\t").set_index("claim_id")
d = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in glob.glob("data/lung_fibrosis_claims/results/tests/*/*.tsv")])
d = d[d.template_used.fillna("").str.startswith("state_") & (d.outcome != "not_testable")]
src = d.groupby("claim_id").state_source.agg(lambda s: f"{(s == 'author').sum()} author / {(s == 'transferred').sum()} transferred")
out = m.assign(verdict=m.claim_id.map(r.verdict), certainty=m.claim_id.map(r.certainty),
               datasets=m.claim_id.map(r.k_cohorts), tests=m.claim_id.map(src).fillna("none"),
               reasons=m.claim_id.map(r.reasons))
out.to_csv("reports/states/state_claims_round4.tsv", sep="\t", index=False)
print(pd.crosstab(out.test, out.verdict))
print(out[["claim_id", "state", "test", "verdict", "certainty", "datasets", "tests"]].to_string(index=False))
