from pathlib import Path
p = Path("src/lfclaims/build/vannan2025.py"); s = p.read_text()
old_doc = """Region (graded, unlike natri2024 which sums grades into `lung`): meta.data `sample_affect` per core
More Affected -> lung_more_affected, Less Affected -> lung_less_affected, Unaffected (controls) -> lung. The authors'"""
new_doc = """Region: every core is `lung` (decision 2026-12-03, as natri2024: more- and less-affected cores of a donor are summed
into one donor unit, so the IPF-vs-control contrasts see Vannan's cases; graded-region claims are not_available in this
pass). The grade is kept in obs `grade` (meta.data `sample_affect`: More Affected / Less Affected / Unaffected). The authors'"""
assert old_doc in s; s = s.replace(old_doc, new_doc)
s = s.replace("A donor with both grades gives two units, one per region.", "Only 5 donors have both a more- and a less-affected core.")
old = '"region": reg.map(REGION).values,'
assert old in s; s = s.replace(old, '"region": "lung", "grade": reg.values,')
p.write_text(s); print("ok")
