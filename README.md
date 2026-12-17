# Lung fibrosis single-cell claim store

Claims of single-cell studies of lung fibrosis (human IPF and other fibrotic ILD; mouse bleomycin and other models),
each re-tested donor-level across harmonised public datasets and rated for certainty.

**This is a first pass.** The claims, contexts and curated signatures were extracted and checked once; the choices
still to review are listed in `EFFORT.md` ("Analysis choices to review", "Known problems to fix next"). Verdicts may
move as these are fixed.

A claim store for one field: published conclusions extracted as structured claims (`claims/<paper>.yaml`), re-tested
in every harmonised dataset of their species, rated for certainty (`claims/RATING.md`) and served to people and AI
tools. Made with `oktopy new` on 2026-12-03; the engine is the `oktopy` package
(https://github.com/sergiomarco25/oktopy), pinned in `requirements.txt` and `[project] oktopy` (0.10.0). Sister
fields: Parkinson's disease (https://github.com/sergiomarco25/pd-sc-claims) and Alzheimer's disease
(https://github.com/sergiomarco25/ad-sc-claims).

- Browse: the atlas at https://sergiomarco25.github.io/lung-fibrosis-sc-claims/ (`docs/index.html`): every claim with
  its rating and its re-tests, the datasets, genes and a knowledge graph.
- Compare groups: each claim's re-tests can be grouped by species, tissue and assay, each group with its own result
  and a test of whether the groups differ (`[groups]`). Human claims are also tested in the mouse datasets and mouse
  claims in the human ones, on the counterpart comparison (IPF or fibrotic ILD vs control <-> bleomycin days 10-28 vs
  control; `[tests.cross_species]`). These are context only: they never change a claim's rating.
- Ask: open an issue with the question form.
- Results, the effort it took and the choices made: `EFFORT.md`; round 4 (subpopulations): `reports/states/README.md`.
- Use it in Claude: the MCP server below.

## Use it in Claude
The atlas (https://sergiomarco25.github.io/lung-fibrosis-sc-claims/) is for reading; the MCP server lets Claude (or
any MCP client) answer questions from the same claim store and cite claim and statement ids. The server needs no
data download: the store is in this repository (`claims/store/claim_store.sqlite`), and the server uses only the
Python standard library (3.9 or later).

```bash
git clone https://github.com/sergiomarco25/lung-fibrosis-sc-claims
cd lung-fibrosis-sc-claims
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt   # oktopy at the pinned version (needs git)
```

**Claude Code.** `.mcp.json` declares the server, so starting `claude` in this folder with the venv active offers it
(accept "lung-fibrosis-claims" when asked). To add it by hand instead, run in this folder:

```bash
claude mcp add lung-fibrosis-claims -e LUNG_FIBROSIS_CLAIMS_STORE_DB="$PWD/claims/store/claim_store.sqlite" -- "$PWD/.venv/bin/oktopy" --project "$PWD" serve
```

**Claude Desktop.** Add to `claude_desktop_config.json` (Settings > Developer > Edit Config), with `/path/to` replaced
by the folder you cloned into, then restart Claude Desktop:

```json
{
  "mcpServers": {
    "lung-fibrosis-claims": {
      "command": "/path/to/lung-fibrosis-sc-claims/.venv/bin/oktopy",
      "args": ["--project", "/path/to/lung-fibrosis-sc-claims", "serve"],
      "env": {"LUNG_FIBROSIS_CLAIMS_STORE_DB": "/path/to/lung-fibrosis-sc-claims/claims/store/claim_store.sqlite"}
    }
  }
}
```

Questions to try:
- "Do SPP1+ macrophages expand in IPF lungs, and in which datasets was that tested?"
- "Which claims about KRT5-/KRT17+ aberrant basaloid cells hold up, and with what certainty?"
- "What carries over from the bleomycin mouse model to human IPF, and what does not?"
- "Which claims are contradicted, and why?"

The server reads the store only; its one writing tool, `add_question`, appends a question to `claims/questions.yaml`
in your clone (set `LUNG_FIBROSIS_CLAIMS_MCP_READONLY=1` to turn it off). After `oktopy store` in a full run, copy
the new `results/store/claim_store.sqlite` (path: `oktopy config --show`) to `claims/store/` to update it.

## Status (round 4, 2026-12-04)

416 claims from 14 papers (5 human, 4 mouse, 5 both), re-tested in 26 public datasets (15 human: lung tissue, airway,
blood and BAL, including Xenium and CosMx panels; 11 mouse). Each claim is tested only in datasets of its species.

| Verdict | Claims |
|---|---|
| Supported | 127 (High 63, Moderate 32, Low 20, Very low 12) |
| Partly supported | 21 |
| Inconclusive | 40 |
| Contradicted | 4 (all Low) |
| Untested | 224 |

- 1,088 rating tests. Untested means no dataset could test the claim (a trajectory, spatial position, graded
  pathology regions, cell communication, or a state without a reference of that species), not that it is false.
- Round 4 added tests of subpopulation (state) claims on the authors' labels and on labels transferred from them
  (`config/states.toml`, `[tests] states`); 51 claims left Untested. Ratings on transferred labels are marked as
  indirect evidence.
- Contradicted: aran2019-C15 (CX3CR1 in fibrotic-lung macrophages), natri2024-C14 (7 transcription factors not DE),
  reyfman2019-C16 (AXIN2 in epithelium) and reyfman2019-C25 (no SPP1+ macrophage share difference between IPF and
  other ILD).

The data are not in this repository: each dataset is downloaded from its public source (`inventory/datasets.tsv`,
`scripts/download_*.sh`) into `data_root` (`config/project.toml`, or `LUNG_FIBROSIS_CLAIMS_DATA_ROOT`).

## Layout
| Path | What |
|---|---|
| `config/project.toml` | every path, the dataset list, release rules and facts about this field (`oktopy.config`) |
| `config/schema.toml` | the claim schema: required fields and vocabularies (regions and cell types of this field) |
| `config/contrasts.toml` | case and reference groups of each contrast (human disease groups, mouse phases) |
| `config/harmonise.toml` | the harmonised data schema, cell classes and their marker genes |
| `config/contexts.toml` | how a claim's comparison, cell type and region map to a contrast, cell classes and regions |
| `config/states.toml` | subpopulation states per group of cell classes, their markers and the authors' labels |
| `claims/` | one YAML file of claims per paper, curated signatures (`signatures/`), overrides, the rated store tables (`store/`) |
| `inventory/` | papers screened (`papers.tsv`), datasets (`datasets.tsv`) and the survey of candidate datasets |
| `src/lfclaims/` | what is specific to this field: dataset loaders (`build/`) and signature scripts (`signatures/`) |
| `scripts/` | downloads and runs; `scripts/dev/` the one-off checks and tables of each round |
| `workflow/` | the steps as a Snakemake workflow, with a laptop and a SLURM profile |
| `tests/` | checks run by CI: the config, the schema, every claim file |
| `.claude/skills/claim-replication/` | the method step by step as a Claude Code skill |

## Commands
Install the engine (`pip install -r requirements.txt`, plus R with edgeR and data.table for `de-cache`; or oktopy's
conda environment or container), then `oktopy COMMAND` in this folder (`oktopy --help` lists them all):

| Step | Commands |
|---|---|
| claims | `schema`, `merge`, `contexts`, `supplements`, `signatures` |
| per dataset | `harmonise DATASET`, `states DATASET...`, `pseudobulk DATASET`, `de-cache DATASET` |
| re-tests | `tests internal DATASET`, `tests cross DATASET`, then `meta` |
| store | `store`, `rating`, `store` again, `serve` / `http` (MCP server), `atlas` |
| release | `release VERSION`, `config --show` |

`oktopy run` runs every step for the datasets of `[pipeline] datasets`; on a cluster,
`snakemake --profile workflow/profiles/slurm` does the same with one job per dataset and step.

## Licence
Code: Apache-2.0 (`LICENSE`). Claims and other data and text created here: CC BY 4.0 (`LICENSE-DATA.md`). The
datasets keep their original licences and access conditions.
