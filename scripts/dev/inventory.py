import glob, os, pandas as pd
R = os.path.expanduser("~/notebooks/lung_fibrosis_claims")
head = pd.read_csv(f"{R}/inventory/papers.tsv", sep="\t", nrows=0).columns
rows = []
for f in sorted(glob.glob(f"{R}/claims/notes/*.inventory.tsv")):
    d = pd.read_csv(f, sep="\t", dtype=str).rename(columns={"n_pd": "n_case", "n_ctrl": "n_control"})
    rows.append(d)
p = pd.concat(rows).reindex(columns=head)
p["screening"] = "include"
p.to_csv(f"{R}/inventory/papers.tsv", sep="\t", index=False)
print(p[["paper_id", "pmid", "doi", "n_case", "n_control"]].to_string())
ds = pd.DataFrame([
 ["natri2024", "natri2024;habermann2020", "lung", "scRNA", "67 PF (31 IPF)", "49", "CELLxGENE 07e12576 (GSE227136)", "open", "raw/natri2024", "", "", "include"],
 ["adams2020", "adams2020", "lung", "scRNA", "32 IPF (+18 COPD)", "28", "GSE136831", "open", "raw/adams2020", "", "", "include"],
 ["reyfman2019", "reyfman2019", "lung", "scRNA", "4 IPF + 4 other ILD", "8", "GSE122960", "open", "raw/reyfman2019", "", "", "include"],
 ["ediga2025", "", "lung", "snRNA", "18 IPF", "11", "GSE279404", "open", "raw/ediga2025", "", "", "include"],
 ["strunz2020", "strunz2020", "lung", "scRNA", "21 bleomycin mice (d3-d28)", "7 PBS mice", "GSE141259", "open", "raw/strunz2020", "", "", "include"],
 ["truchi2025", "truchi2025", "lung", "scRNA", "18 bleomycin mice (young/aged, d14-d60)", "18 PBS mice", "GSE234197", "open", "raw/truchi2025", "", "", "include"],
 ["peyser2019", "peyser2019", "lung", "scRNA", "4 bleomycin + 3 bleomycin-nintedanib mice (d11)", "4 saline mice", "GSE129605", "open", "raw/peyser2019", "", "", "include"],
 ["aran2019", "aran2019", "lung", "scRNA", "3 bleomycin mice (d14)", "6 water mice", "GSE111664", "open", "raw/aran2019", "", "", "include"],
], columns=pd.read_csv(f"{R}/inventory/datasets.tsv", sep="\t", nrows=0).columns)
ds.to_csv(f"{R}/inventory/datasets.tsv", sep="\t", index=False)
