import yaml, glob, collections, os
c = collections.Counter()
for f in sorted(glob.glob(os.path.expanduser("~/notebooks/lung_fibrosis_claims/claims/*.yaml"))):
    if any(x in f for x in ("example2024", "background", "findings", "questions")): continue
    for r in yaml.safe_load(open(f)) or []:
        c[(r.get("comparison") or "").strip().lower()] += 1
for k, v in sorted(c.items()): print(v, "|", k)
