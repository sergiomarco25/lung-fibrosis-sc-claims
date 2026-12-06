"""Round-3 config (2026-12-03): the expanded datasets in the pipeline, inventory rows with species, sorted classes,
enriched/shared-bank caveats, two mouse-model contrasts. Idempotent: run once on a compute node from the project root."""
from pathlib import Path

ds = Path("inventory/datasets.tsv")
lines = ds.read_text().rstrip("\n").split("\n")
have = {l.split("\t")[0] for l in lines}
new = [l for l in Path("scripts/dev/new_datasets.tsv").read_text().rstrip("\n").split("\n") if l.split("\t")[0] not in have]
for l in new:
    assert len(l.split("\t")) == 13, l
ds.write_text("\n".join(lines + new) + "\n")
print("datasets.tsv: added", [l.split("\t")[0] for l in new])

NEW = ["pittsburgh", "jaeger2022", "derooij2023", "angeleslopez2025", "serezani2026", "vannan2025", "blumhagen2026",
       "unterman2024", "zhao2024", "moore2026", "markov2025",
       "enomoto2024", "hasegawa2024", "moos2024", "wu2025", "mayr2024", "tsukui2024", "liang2022"]
p = Path("config/project.toml"); s = p.read_text()
old = 'datasets = ["natri2024", "adams2020", "reyfman2019", "ediga2025", "strunz2020", "truchi2025", "peyser2019", "aran2019"]'
if old in s:
    s = s.replace(old, old[:-1] + ",\n            " + ", ".join(f'"{d}"' for d in NEW) + "]\n"
                  "# Expansion (2026-12-03): valenzi2023 and zhou2024 enter as `pittsburgh` (shared control libraries once);\n"
                  "# habermann2020 is not in the pipeline (its donors are in natri2024; loader kept to check the authors' labels)")
s = s.replace('mem_gb = { natri2024 = 400, adams2020 = 200 }',
              'mem_gb = { natri2024 = 400, adams2020 = 200, zhao2024 = 160, vannan2025 = 160, pittsburgh = 160 }')
s = s.replace('paper_to_dataset = { habermann2020 = "natri2024" }',
              'paper_to_dataset = { habermann2020 = "natri2024", morse2019 = "pittsburgh" }  # Morse 2019 used the Pittsburgh bank (SCxx codes)')
s = s.replace('enriched_sort = []', 'enriched_sort = ["serezani2026", "mayr2024", "tsukui2024", "liang2022"]')
s = s.replace('shared_banks = {}',
              'shared_banks = { unterman2024 = ["zhao2024"], zhao2024 = ["unterman2024"] }  # New Haven blood libraries')
p.write_text(s)
for k in NEW + ["morse2019", "enriched_sort = [\"serezani", "unterman2024 = "]:
    assert k in s, k

h = Path("config/harmonise.toml"); t = h.read_text()
t = t.replace('# Datasets mixing sorted and unsorted cells (obs `enrichment` = "sorted"): none in the first pass\nsorted_classes = []',
              '# Sorted releases (obs `enrichment` = "sorted"; 2026-12-03): serezani2026 CD3+ T cells, mayr2024 and tsukui2024\n'
              '# mesenchyme, liang2022 epithelium. Their cells enter the pseudobulk only for these classes.\n'
              'sorted_classes = ["T cells", "Fibroblasts", "Myofibroblasts", "Smooth muscle", "Pericytes", "AT1", "AT2",\n'
              '                  "Transitional epithelial", "Basal", "Secretory", "Ciliated"]')
assert 'sorted_classes = ["T cells"' in t
h.write_text(t)

c = Path("config/contrasts.toml"); u = c.read_text()
if "silica_vs_control" not in u:
    u += ('\n# Other mouse models (expansion 2026-12-03). Days are in obs `model_day`, not `stage` (stage is days after bleomycin).\n'
          '[contrasts.silica_vs_control]\ncase = { disease = "silica" }\nref = { disease = "control" }\n\n'
          '[contrasts.I73T_vs_control]\ncase = { disease = "Sftpc_I73T" }\nref = { disease = "control" }\n')
    c.write_text(u)
print("configs updated")
