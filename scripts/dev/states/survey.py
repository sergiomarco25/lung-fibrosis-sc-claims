import pandas as pd, yaml, anndata as ad, glob, os
os.chdir(os.path.expanduser("~/notebooks/lung_fibrosis_claims"))
r=pd.read_csv("claims/store/claim_rating.tsv",sep="\t")
c=pd.read_csv("claims/contexts.tsv",sep="\t").fillna("")
cl=pd.DataFrame(yaml.safe_load(open("claims/claims.yaml"))).set_index("id")
ov=pd.read_csv("claims/contrast_overrides.tsv",sep="\t").set_index("claim_id")
u=r[r.verdict.eq("Untested")][["claim_id"]].merge(c,on="claim_id")
u=u[u.cell_state.astype(str).str.len()>0]
u["statement"]=u.claim_id.map(cl.statement); u["override"]=u.claim_id.map(ov.note)
u["genes"]=u.claim_id.map(cl.genes if "genes" in cl else {})
u.to_csv("scripts/dev/states/untested_state_claims.tsv",sep="\t",index=False)
pd.set_option("display.width",250); pd.set_option("display.max_colwidth",140)
for x in u.itertuples():
    print(f"{x.claim_id}|{x.test_template}|{x.contrast}|{x.cell_classes}|{x.cell_state}|{x.direction}|{str(x.statement)[:170]}")
print("\n== author-label columns")
for f in sorted(glob.glob("data/lung_fibrosis_claims/harmonised/*.h5ad")):
    o=ad.read_h5ad(f,backed="r").obs
    extra=[k for k in o.columns if k not in ("dataset","donor","sample","region","disease","disease_raw","sex","age","pmi","stage","cell_class","enrichment","model_day","grade","n_genes","total_counts")]
    print(os.path.basename(f), o.shape[0], {k:o[k].nunique() for k in extra})
