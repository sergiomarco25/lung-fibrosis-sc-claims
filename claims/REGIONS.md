# Region glossary

One row per region code of `config/schema.toml` and `config/harmonise.toml`. Lung papers name tissue by sampling
site and severity rather than by anatomy; claims and datasets must agree on what a code means. Mouse lungs are
`lung` (whole lung, usually dissociated as one organ) unless the paper sampled a lobe or lavage.

| code | full name | also called (in papers and datasets) | definition | datasets |
|---|---|---|---|---|
| `lung` | Lung parenchyma | distal lung, peripheral lung, explant tissue, whole lung (mouse), lobe | Dissociated distal lung tissue without a stated severity grade; the default for explants, donor lungs and mouse whole lung | adams2020, reyfman2019, ediga2025, strunz2020, truchi2025, peyser2019, aran2019 |
| `lung_more_affected` | More-fibrotic lung region | MF, more fibrotic, dense fibrosis, honeycomb, lower lobe (when chosen as most affected) | A sample chosen as the more fibrotic of paired samples from one lung, by CT or histology | natri2024 (MF) |
| `lung_less_affected` | Less-fibrotic lung region | LF, less fibrotic, preserved, upper lobe (when chosen as least affected) | A sample chosen as the less fibrotic of paired samples from one lung | natri2024 (LF) |
| `airway` | Airways | bronchial brushing, bronchus, trachea, bronchiole | Large or small airway tissue or brushings | (none yet) |
| `BAL` | Bronchoalveolar lavage | BAL, lavage cells | Cells recovered by lavage | (none yet) |
| `blood` | Peripheral blood | PBMC, whole blood | Peripheral blood cells | (none yet) |

Notes:
- `lung` is broader than `lung_more_affected` / `lung_less_affected`: a claim on `lung` is tested on both graded
  regions of a dataset (map in `config/contexts.toml` `[region_map]`); a claim on a graded region tested in ungraded
  tissue is indirect.
- Upper vs lower lobe (Morse 2019) is a sampling site, not a severity grade; record the authors' wording in `notes`.
- Decision 2026-12-03 (default, for review): control lungs are `lung` (donor lungs declined for transplant,
  tumour-free resection margins or autopsy, as each dataset states).
