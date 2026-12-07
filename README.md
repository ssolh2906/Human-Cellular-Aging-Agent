# Human-Cellular-Aging-Agent

## Setup: Python environments

The project uses two environments, made with [uv](https://docs.astral.sh/uv/) (it downloads the right Python if needed). Run from the project root:

| Env | Python | Used for |
|---|---|---|
| `.venv` | 3.14 | everything: the agent, preprocessing, scBubbleTree, DE |
| `.venv-scenic` | 3.10 | only pySCENIC in the `grn` stage (`src/04_grn/run_scenic.py`); the agent calls it for you |

pySCENIC needs old numpy, pandas and dask that do not run on the main Python, so it has its own env (`requirements-scenic.txt`).

If you don't have uv: `winget install astral-sh.uv` (Windows) or `brew install uv` (macOS).

**Windows (PowerShell)**

```
uv venv .venv --python 3.14
uv pip install --python .venv/Scripts/python.exe -r requirements.txt
uv venv .venv-scenic --python 3.10
uv pip install --python .venv-scenic/Scripts/python.exe -r requirements-scenic.txt
.venv\Scripts\Activate.ps1 # Activate the environment
```

**macOS / Linux**

```bash
uv venv .venv --python 3.14
uv pip install --python .venv/bin/python -r requirements.txt
uv venv .venv-scenic --python 3.10
uv pip install --python .venv-scenic/bin/python -r requirements-scenic.txt
source .venv/bin/activate # Activate the environment
```

To start over, delete the folder (`Remove-Item -Recurse -Force .venv` in PowerShell, `rm -rf .venv` on macOS/Linux) and run the commands again. If `.venv-scenic` is missing or broken, the `grn` stage says so and stops before it starts.

## Setup: Google Drive credentials

To download data from a restricted Google Drive, you need OAuth credentials.

1. Go to [Google Cloud Console](https://console.cloud.google.com) and create a new project
2. **APIs & Services → Library** → search `Google Drive API` → Enable
3. **APIs & Services → Credentials** → Create `OAuth 2.0 Client ID` (type: **Desktop app**)
4. Download `credentials.json` → save it as `config/credentials.json`

> `config/credentials.json` and `config/token.json` are listed in `.gitignore` and will not be committed.

## Setup: Claude API key

The analysis agent (`src/agent/`) calls the Claude API.

1. Get an API key from the [Claude Console](https://platform.claude.com) (**API Keys → Create Key**)
2. Create a `.env` file in the project root:
   ```
   ANTHROPIC_API_KEY=sk-ant-...
   ```
3. The agent loads it with `python-dotenv`

> `.env` is listed in `.gitignore` and will not be committed. Don't put the key in a IDE run configuration's environment variables: a shared run configuration (`.run/`) stores it in plain text.

<details>
<summary><b>PyCharm run configuration</b></summary>

Run → Edit Configurations… → *Edit configuration templates…* → Python, then set
- **Python interpreter:** the project `.venv`
- **Working directory:** the project root
- **Paths to ".env" files:** `.env`

Every new Python run configuration inherits these.

</details>

## Running the analysis

The analysis is run by an agent (Claude) in **stages**. Each stage is one instruction file in `src/agent/prompts/<stage>.md`; the agent reads it, writes and runs the analysis code itself, and stops when the stage is done.

Run everything that is built so far, in order (use this when you take over the project):

```
python src/agent/run.py --stage all --max-iterations 60
```

- Stages run one after another: `download` → `preprocess` → `qc` → `bubbletree` → `de_markers` → `grn` → `pseudotime`.
- `download` and `preprocess` are plain scripts (no agent, no API cost). Both skip files that already exist, so a re-run only fetches or converts what is missing. The first `download` opens a browser for Google sign-in (see the credentials setup above).
- Before anything runs, the pre-checks ask their questions up front: `download` needs `config/credentials.json`; `qc` asks `[y/N]` to download the gene map (~47 MB, once) if `data/broad/gene_map.tsv` is missing; `grn` checks `.venv-scenic` and asks `[y/N]` to download the SCENIC resources to `data/scenic/` (~720 MB, once). Answer `N` and the run stops before that stage; you can download them later with `python src/01_preprocess/gene_map.py` or `python src/04_grn/scenic_resources.py`.
- Stages that are disabled or not built are listed in the terminal at the start and at the end.
- If a stage does not finish (it hits `--max-iterations` or stops on an error), the run stops there so later stages never read half-finished results. Fix it, then re-run that stage alone.
- Text in quotes is added to every stage, e.g. `--stage all "Only process heart samples."`

Run one stage (use this while you are developing or checking a stage):

```
python src/agent/run.py --stage download
python src/agent/run.py --stage preprocess
python src/agent/run.py --stage qc --max-iterations 60
python src/agent/run.py --stage bubbletree --max-iterations 60
python src/agent/run.py --stage de_markers --max-iterations 60
python src/agent/run.py --stage grn --max-iterations 80
python src/agent/run.py --stage pseudotime --max-iterations 80
```

| Stage | What it does | Reads | Writes |
|---|---|---|---|
| `download` | Script: raw archives and `metadata.json` from Google Drive | Google Drive | `data/broad/` |
| `preprocess` | Script: one raw `.h5ad` per sample from its `.tar.gz` | `data/broad/` | `data/converted_h5ad_data/` |
| `qc` | QC metrics, filtering, normalization, PCA per sample | `data/converted_h5ad_data/` | `output/processed_h5ad/` |
| `bubbletree` | Leiden clustering, young/old grouping, one tree per sample | processed h5ad | `obs['leiden']` and `obs['age_group']` in processed h5ad, `analysis/bubbletree_<time>/` |
| `de_markers` | Cell-type labels, young vs old DE per cell type (heart only), age markers | trees + processed h5ad | results folder (below) |
| `grn` | SCENIC per cell type (GRNBoost2 → cisTarget → AUCell), regulon activity vs age, hub TFs | processed h5ad, `age_markers.csv`, `data/scenic/` | results folder (below) |
| `pseudotime` | Age-anchored Palantir and DPT coordinates for perturbation; excludes Sample_1941 and roots at the youngest remaining donor (Sample_1939). Age associations are descriptive, not independent validation. | processed h5ad, GRN results, age markers | pseudotime h5ad files, age tests, gene/regulon tables and decision log |

Every agent stage run leaves three things with the **same timestamp**:

| What | Where | In git? |
|---|---|---|
| Results (reports, decision log, tables) | `analysis_results/<stage>_<YYYYMMDD_HHMMSS>/` | yes, except full DE tables (`de_*.csv`) and GRNBoost2 tables (`grn_adjacencies_*.csv`) |
| Final script that reproduces the results without the agent | `src/<NN_step>/pipeline/<stage>_<YYYYMMDD_HHMMSS>.py` | yes |
| Full conversation log, for debugging | `logs/<stage>_run_<YYYYMMDD_HHMMSS>.json` | no |

Add a new stage by writing `src/agent/prompts/<stage>.md`; `--stage <stage>` works without code changes. To include it in `--stage all`, its name must also be in `PIPELINE` in `src/agent/run.py`.

More detail: `docs/TASKS.md` (what each step is for), `docs/AGENT_CONVENTIONS.md` (how the agent saves files).

## Project layout

```
Human-Cellular-Aging-Agent/
├── data/
│   ├── broad/                 # raw Sample_<id>.tar.gz, metadata.json, gene_map.tsv
│   ├── converted_h5ad_data/   # raw h5ad, one per donor
│   └── scenic/                # SCENIC resources (downloaded by grn's pre-check)
├── output/processed_h5ad/     # processed h5ad (Step 1)
├── analysis/                  # saved scBubbleTrees
├── analysis_results/          # one dated folder per stage run
├── src/
│   ├── 00_download/
│   ├── 01_preprocess/         # tar.gz -> raw h5ad (preprocess stage), gene map
│   ├── 02_scRNA_analysis/     # pipeline/ (final qc scripts)
│   ├── 03_bubbletree/         # bubbletree.py + pipeline/ (final scripts)
│   ├── 04_grn/                # run_scenic.py (pySCENIC, .venv-scenic), scenic_resources.py, pipeline/
│   ├── 05_perturbation/
│   ├── 06_pseudotime/
│   ├── 07_validation/
│   └── agent/                 # run.py, loop.py, tools.py, kernel.py, prompts/
├── notebooks/
├── docs/
├── logs/
└── requirements.txt
```
