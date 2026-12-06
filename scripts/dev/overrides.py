"""Write claims/contrast_overrides.tsv (rule 2026-12-03): composition claims about a subpopulation (non-empty
cell_state, class other than Transitional epithelial, where the state is the class) and claims about subpopulation
structure or ranking are not_available until state labels are curated (claims/state_labels.tsv)."""
import os, yaml, glob, pandas as pd
R = os.path.expanduser("~/notebooks/lung_fibrosis_claims")
rows = []
for f in sorted(glob.glob(f"{R}/claims/*.yaml")):
    if any(x in f for x in ("background", "findings", "questions", "claims.yaml")): continue
    for c in yaml.safe_load(open(f)) or []:
        st = str(c.get("cell_state") or "").strip()
        ct = c.get("cell_type"); ct = ct if isinstance(ct, str) else ";".join(ct or [])
        if c.get("test_template") == "composition_donor" and st and ct != "Transitional epithelial":
            rows.append([c["id"], "not_available", f"subpopulation share ({st}) tested as the whole {ct} class would be a class-level proxy; needs state labels"])
for cid in ["morse2019-C01", "morse2019-C02", "morse2019-C04", "morse2019-C31", "morse2019-C35"]:
    if cid not in {r[0] for r in rows}:
        rows.append([cid, "not_available", "subpopulation structure / ranking within macrophages: not testable on class pseudobulk (never force a test)"])
d = pd.DataFrame(rows, columns=["claim_id", "contrast", "note"])
d.to_csv(f"{R}/claims/contrast_overrides.tsv", sep="\t", index=False)
print(len(d)); print(d.to_string(max_colwidth=90))
