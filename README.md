# Human-Cellular-Aging-Agent

There are two ways to run the pipeline. Both need the Claude API key and the data setup below.

- **[Option A: Docker](#option-a-docker) (recommended, reproducible).** One image holds all four Python environments, so it runs the same on Windows, macOS and Linux, including CellOracle and scGPT.
- **[Option B: without Docker](#option-b-without-docker).** You build the three environments yourself (Windows or macOS).

## Option A: Docker

**Once**

1. Install [Docker Desktop](https://www.docker.com/products/docker-desktop/) (Windows/macOS) or Docker Engine (Linux), and start it.
2. Clone the repo and create `.env` (see *Setup: Claude API key*).
3. Put `metadata.json` and every `Sample_<id>.tar.gz` directly in `data/broad/` (do not unpack them). No Google Drive credentials are needed then.
4. Build the image from the project root. The first build takes a while (it compiles velocyto for CellOracle).
   ```
   docker compose build
   ```

**Run**

This one command runs the whole pipeline on the heart samples, the same scope as our main run. Answer `y` if it asks to download a resource.

```
docker compose run --rm agent --stage all --max-iterations 60 --tissue heart
```

The final report is `analysis_results/report_<run_id>/report.md`.

**Other run examples (optional)**

Continue a run that stopped partway:

```
docker compose run --rm agent --stage all --max-iterations 60 --resume
```

Run all tissues instead of heart only:

```
docker compose run --rm agent --stage all --max-iterations 60
```

Run a single stage:

```
docker compose run --rm agent --stage pseudotime --max-iterations 80
```

Everything after `agent` is passed to `src/agent/run.py`, so all of *Running the analysis* below applies; replace `python src/agent/run.py` with `docker compose run --rm agent`.

**GPU (optional, scGPT stage only)**

Everything runs on CPU by default; `docker-compose.yml` never asks for a GPU, so it starts on any machine. On a host with an NVIDIA GPU (Linux with the NVIDIA Container Toolkit, or Windows with Docker Desktop on WSL2), add [`docker-compose.gpu.yml`](docker-compose.gpu.yml) to use it:

```
docker compose -f docker-compose.yml -f docker-compose.gpu.yml run --rm --entrypoint nvidia-smi agent   # check the GPU is visible
docker compose -f docker-compose.yml -f docker-compose.gpu.yml run --rm agent --stage all --max-iterations 60
```

- Only the `scgpt` stage uses the GPU. If CUDA does not work in the container for any reason, it warns and continues on CPU, so a GPU problem never stops a run.
- Do not add the GPU file on a machine without an NVIDIA GPU: Docker itself then refuses to start the container. macOS cannot pass its GPU to Docker, so on a Mac use the default (CPU) command.
- On CPU the `scgpt` stage uses fewer cells per donor (30 instead of 100) and fewer random TFs (30 instead of 100), so it finishes in reasonable time.

- Code, data and results stay on your machine: `src/`, `data/`, `output/`, `analysis/`, `analysis_results/`, `logs/` and `config/` are mounted into the container. Results appear in `analysis_results/` as usual, and pipeline scripts the agent saves appear in `src/*/pipeline/`.
- The image contains only the environments (`/app/.venv`, `/app/.venv-scenic`, `/app/.venv-celloracle`, `/app/.venv-scgpt`). Rebuild it (`docker compose build`) only when a `requirements*.txt` file or a `scripts/install_*_env.sh` script changes.
- The pre-checks' `[y/N]` questions work as usual (the container is interactive). Downloaded resources go to `data/` on the host, so they are downloaded once.
- The `download` stage signs in to Google in a browser, which the container cannot open. Run `download` once without Docker (Option B), or copy a teammate's `data/broad/` folder; all later stages run in Docker.
- To reproduce a finished run exactly without the agent, run its saved script in the container:
  ```
  docker compose run --rm --entrypoint python agent src/03_bubbletree/pipeline/de_markers_<timestamp>.py
  ```

**Quick checks (tests)**

Before a long run, or after a rebuild, check that the environments and tools work. No agent stage runs and it costs no API tokens:

```
docker compose run --rm --entrypoint python agent -m pytest tests
docker compose run --rm --entrypoint python agent -m pytest tests -m "env or unit"
```

The first runs everything (about 7 minutes); the second only the fast part (under a minute). Pick parts with `-m`:

| Marker | Checks | Needs | Time |
|---|---|---|---|
| `env` | each of the four environments imports its tools; scGPT picks CPU by default and never fails when asked for a GPU | the image | ~30 s |
| `unit` | statistics, candidate flags, figure helpers, stage order, `scgpt` being optional | nothing | ~10 s |
| `tools` | Scrublet/Leiden, PyDESeq2, `run_palantir.py`, GRNBoost2 and `run_celloracle.py` + `summarize_perturbation.py` on a small made-up dataset with planted answers (`tests/synthetic.py`) | nothing (no downloads) | ~1 min |
| `data` | downloaded data and resources are readable; `run_scenic.py` and `run_scgpt.py` on a few hundred real cells | `data/`, `output/processed_h5ad/`, SCENIC resources, scGPT model | ~5 min |
| `network` | DGIdb answers; the Claude API key in `.env` works (a model lookup, no tokens) | internet, `.env` | ~5 s |

Anything a test needs but cannot find (a download, the internet, the API key) makes it **skip with the reason**, not fail, so the same command works before the data is downloaded. Add `-f docker-compose.gpu.yml` as above to also check that the GPU is used.

## Option B: without Docker

### Setup: Python environments

The project uses separate environments so incompatible scientific packages do not affect the main agent environment:

| Env | Python | Used for |
|---|---|---|
| `.venv` | 3.14 | everything: the agent, preprocessing, scBubbleTree, DE |
| `.venv-scenic` | 3.10 | only pySCENIC in the `grn` stage (`src/04_grn/run_scenic.py`); the agent calls it for you |
| `.venv-celloracle` | 3.10 | only CellOracle in the `perturbation` stage |

pySCENIC and CellOracle have separate dependency sets and run in isolated environments (`requirements-scenic.txt` and `requirements-celloracle.txt`). CellOracle officially supports Linux/macOS and recommends an independent Python 3.10 environment; it is not supported on Windows.

If you don't have uv: `winget install astral-sh.uv` (Windows) or `brew install uv` (macOS).

**Windows (PowerShell)**

```
uv venv .venv --python 3.14
uv pip install --python .venv/Scripts/python.exe -r requirements.txt
uv venv .venv-scenic --python 3.10
uv pip install --python .venv-scenic/Scripts/python.exe -r requirements-scenic.txt
.venv\Scripts\Activate.ps1 # Activate the environment
```

**Windows (WSL2, for CellOracle)**

CellOracle does not support native Windows. From a WSL2 shell, install `uv` in WSL, go to the project root, then create the isolated environment:

```bash
# Build deps first, then velocyto 0.17.17 from patched source, then CellOracle (see the script's comments)
bash scripts/install_celloracle_env.sh
```

Run both the agent and the `perturbation` stage from WSL, not PowerShell. The native Windows runner cannot use this environment.

**macOS / Linux**

```bash
uv venv .venv --python 3.14
uv pip install --python .venv/bin/python -r requirements.txt
uv venv .venv-scenic --python 3.10
uv pip install --python .venv-scenic/bin/python -r requirements-scenic.txt
# CellOracle is separate because its dependencies do not support the main Python 3.14 environment.
# Build deps first, then velocyto 0.17.17 from patched source, then CellOracle (see the script's comments)
bash scripts/install_celloracle_env.sh
source .venv/bin/activate # Activate the environment
```

To start over, delete the specific environment folder you want to rebuild and run its setup commands again. If `.venv-scenic` or `.venv-celloracle` is missing or broken, the matching `grn` or `perturbation` stage pre-check reports the issue and stops before the analysis starts.

**Which shell runs which stage on Windows:** stages up to `pseudotime`, and `validation`, run from PowerShell with `.venv`. `perturbation` must run from WSL with a Linux `.venv` and `.venv-celloracle` built there (the macOS/Linux commands above, inside WSL). To avoid switching, run every stage from WSL, or use Docker.

**Run:** once the environments, the data and the API key are ready, go to [Running the analysis](#running-the-analysis).

## Data

Either run the `download` and `preprocess` stages (needs the Google Drive credentials below), or copy a teammate's `data/broad/` and `data/converted_h5ad_data/` folders into the project. Both Docker and non-Docker runs read the same `data/` folder.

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

The analysis is run by an agent (Claude) in **stages**. Each stage is one instruction file in `src/agent/prompts/<stage>.md`; the agent reads it, runs stage-specific code (writing a dated pipeline script when applicable), and stops when the stage is done.

Run everything that is built so far, in order (use this when you take over the project):

```
python src/agent/run.py --stage all --max-iterations 60
```

- Stages run one after another: `download` → `preprocess` → `qc` → `bubbletree` → `de_markers` → `grn` → `pseudotime` → `perturbation` → `scgpt` → `validation` → `report`.
- `scgpt` is a plain script and **optional**: if its environment or model is missing, or it fails, the run skips it and goes on to `validation` and `report`. It needs Docker (`.venv-scgpt` is built only in the image).
- `report` is a plain script too: it collects the run's report figures and decision logs into one `analysis_results/report_<run_id>/report.md` (see *Report* below).
- `download` and `preprocess` are plain scripts (no agent, no API cost). Both skip files that already exist, so a re-run only fetches or converts what is missing; a fresh run never downloads the large archives again. If `data/broad/` already holds `metadata.json` and every `Sample_<id>.tar.gz`, `download` is skipped and `config/credentials.json` is not needed. The first `download` opens a browser for Google sign-in (see the credentials setup above).
- Before anything runs, the pre-checks ask their questions up front: `download` needs `config/credentials.json`; `qc` asks `[y/N]` to download the gene map (~47 MB, once) if `data/broad/gene_map.tsv` is missing; `grn` checks `.venv-scenic` and asks `[y/N]` to download the SCENIC resources to `data/scenic/` (~720 MB, once); `perturbation` checks the dedicated `.venv-celloracle` environment; `scgpt` checks `.venv-scgpt` and asks `[y/N]` to download the scGPT whole-human model to `data/scgpt/whole_human/` (~200 MB, once; or run `docker compose run --rm --entrypoint /app/.venv-scgpt/bin/python agent src/06_perturbation/scgpt_model.py`), and answering `N` only skips `scgpt`. `validation` has no pre-check, but its DGIdb lookup needs internet the first time; afterwards `analysis_results/validation_cache/dgidb_cache.json` is reused. Answer `N` to a download prompt and the run stops before that stage; you can download those resources later with `python src/01_preprocess/gene_map.py` or `python src/04_grn/scenic_resources.py`.
- Stages that are disabled or not built are listed in the terminal at the start and at the end.
- `--stage all` is a **fresh run** by default: every stage runs again from `download`. Each agent stage is told the exact results folders the earlier stages of the same run wrote, so it never reads an older run's output. Progress is recorded in `logs/pipeline_state.json`.
- If a stage does not finish (it hits `--max-iterations` or stops on an error), the run stops there so later stages never read half-finished results. Fix the cause, then continue the same run with `--resume`: finished stages are skipped and the stopped stage restarts from its beginning.
  ```
  python src/agent/run.py --stage all --max-iterations 60 --resume
  ```
- `--tissue` picks the tissues (the `tissue` field in `metadata.json`) every agent stage analyses, e.g. `--stage all --tissue heart` or `--tissue heart,brain`. Case and surrounding spaces do not matter. With no `--tissue`, or a value that matches no tissue in the data, all tissues are used (the terminal says so). Each tissue is analysed on its own, never pooled. An all-run fixes its tissues once, so `--resume` keeps them. With more than one tissue, cell type tags and DE files carry the tissue (`heart_endocardial_cells`, `de_heart_<cell type>.csv`) and the per-tissue figures end in `_<tissue>`.
  ```
  python src/agent/run.py --stage all --max-iterations 60 --tissue heart
  ```
- Text in quotes is added to every stage, e.g. `--stage all "Only process samples 1931 and 1932."`

Run one stage (use this while you are developing or checking a stage):

```
python src/agent/run.py --stage download
python src/agent/run.py --stage preprocess
python src/agent/run.py --stage qc --max-iterations 60
python src/agent/run.py --stage bubbletree --max-iterations 60
python src/agent/run.py --stage de_markers --max-iterations 60
python src/agent/run.py --stage grn --max-iterations 80
python src/agent/run.py --stage pseudotime --max-iterations 80
python src/agent/run.py --stage perturbation --max-iterations 80
python src/agent/run.py --stage scgpt
python src/agent/run.py --stage validation --max-iterations 40
python src/agent/run.py --stage report
```

| Stage | What it does | Reads | Writes |
|---|---|---|---|
| `download` | Script: raw archives and `metadata.json` from Google Drive | Google Drive | `data/broad/` |
| `preprocess` | Script: one raw `.h5ad` per sample from its `.tar.gz` | `data/broad/` | `data/converted_h5ad_data/` |
| `qc` | QC metrics, filtering, normalization, PCA per sample | `data/converted_h5ad_data/` | `output/processed_h5ad/` |
| `bubbletree` | Leiden clustering, young/old grouping, one tree per sample | processed h5ad | `obs['leiden']` and `obs['age_group']` in processed h5ad, `analysis/bubbletree_<time>/` |
| `de_markers` | Cell-type labels, young vs old DE per cell type and tissue (the `--tissue` scope), age markers | trees + processed h5ad | results folder (below) |
| `grn` | SCENIC per cell type (GRNBoost2 → cisTarget → AUCell), regulon activity vs age, hub TFs | processed h5ad, `age_markers.csv`, `data/scenic/` | results folder (below) |
| `pseudotime` | Age-anchored Palantir and DPT coordinates for perturbation; the agent excludes outlier donors (listed in `excluded_samples.txt`, e.g. a child among adults) and roots at the youngest remaining donor. Age associations are descriptive, not independent validation. | processed h5ad, GRN results, age markers | pseudotime h5ad files, age tests, gene/regulon tables and decision log |
| `perturbation` | CellOracle TF over-expression and knockout simulations, scored against donor-level young-vs-old expression contrasts | age-anchored pseudotime h5ad, GRN hub TFs, CellOracle human promoter base GRN | perturbation scores, simulated gene effects and decision log |
| `scgpt` | Script, optional: the same hub TFs knocked out / over-expressed in the pretrained scGPT foundation model (zero-shot), scored in cell-embedding space against a random-TF null, and compared with CellOracle. CPU by default, GPU with `docker-compose.gpu.yml`. | pseudotime h5ad, `hub_tfs.csv`, processed h5ad, scGPT model, CellOracle summary | `scgpt_summary.csv`, `scgpt_vs_celloracle.csv`, fig8b and an automatic decision log |
| `validation` | Step 5: ranks the perturbation candidates, looks up drug-gene interactions in DGIdb (internet, cached), and writes a proposed laboratory validation plan. No new simulation, no wet-lab work; nothing in it is tested. | `perturbation_summary.csv` of a perturbation run (read-only) | candidate table, DGIdb tables, `validation_plan.md` and decision log |
| `report` | Script: copies every stage's `fig*.png` and decision log into one report | `logs/pipeline_state.json`, the run's results folders | `analysis_results/report_<run_id>/report.md` + `figures/` |

### Report

Report figures have one fixed style, defined in `src/08_report/figures.py`. Each agent stage calls its functions at the end and saves them as `fig<N>_*.png` in its results folder:

| Figure | Stage | Shows |
|---|---|---|
| fig2 | `qc` | cells kept, doublets and other QC removals per sample (from `qc_summary.csv`) |
| fig1 | `bubbletree` | donors by age and disease, with the young/old split, one figure per tissue |
| fig3, fig4, fig5 | `de_markers` | cell type composition per donor; volcano per cell type; top genes, one point per donor |
| fig6 | `grn` | hub TF regulon activity vs age (all donors and healthy only) |
| fig7 | `pseudotime` | donor mean pseudotime vs age per cell type (descriptive) |
| fig8 | `perturbation` | hub TFs vs random-TF null per cell type, pre-specified mode only |
| fig8b | `scgpt` | each hub's null percentile in CellOracle vs scGPT |
| fig9 | `validation` | candidates left after each step, from hub TFs to BH: a dot per (cell type, TF) with the shortlist named, or a bar funnel above 32 hub pairs |

The young/old split is chosen by the agent in the `bubbletree` stage and saved as `age_groups.csv` in its results folder, with the cut age in `age_cut`; the figures read it from there, so the dashed young/old line always sits at the run's cut and is the same in every panel. Nothing about the split is hard-coded in `figures.py`.

The `report` stage then builds `report.md` from the folders recorded for the last `--stage all` run. A stage that is not in that record falls back to its newest results folder, and the report marks it as not from this run. To rebuild a report by hand: `python src/08_report/build_report.py`.

Every agent stage run leaves three things with the **same timestamp**:

| What | Where | In git? |
|---|---|---|
| Results (reports, decision log, tables) | `analysis_results/<stage>_<YYYYMMDD_HHMMSS>/` | yes, except full DE tables (`de_*.csv`) and GRNBoost2 tables (`grn_adjacencies_*.csv`) |
| Final script that reproduces the results | `src/<NN_step>/pipeline/<stage>_<YYYYMMDD_HHMMSS>.py`, or the existing fixed stage runners for perturbation and validation | yes |
| Full conversation log, for debugging | `logs/<stage>_run_<YYYYMMDD_HHMMSS>.json` | no |

Add a new stage by writing `src/agent/prompts/<stage>.md`; `--stage <stage>` works without code changes. To include it in `--stage all`, its name must also be in `PIPELINE` in `src/agent/run.py`.

More detail: `docs/TASKS.md` (what each step is for), `docs/AGENT_CONVENTIONS.md` (how the agent saves files).

## Project layout

```
Human-Cellular-Aging-Agent/
├── data/
│   ├── broad/                 # raw Sample_<id>.tar.gz, metadata.json, gene_map.tsv
│   ├── converted_h5ad_data/   # raw h5ad, one per donor
│   ├── scenic/                # SCENIC resources (downloaded by grn's pre-check)
│   └── scgpt/                 # scGPT whole-human model (downloaded by scgpt's pre-check)
├── output/processed_h5ad/     # processed h5ad (Step 1)
├── analysis/                  # saved scBubbleTrees
├── analysis_results/          # one dated folder per stage run
├── src/
│   ├── 00_download/
│   ├── 01_preprocess/         # tar.gz -> raw h5ad (preprocess stage), gene map
│   ├── 02_scRNA_analysis/     # pipeline/ (final qc scripts)
│   ├── 03_bubbletree/         # bubbletree.py + pipeline/ (final scripts)
│   ├── 04_grn/                # run_scenic.py (pySCENIC, .venv-scenic), scenic_resources.py, pipeline/
│   ├── 05_pseudotime/
│   ├── 06_perturbation/       # run_celloracle.py (.venv-celloracle), run_scgpt.py + scgpt_model.py (.venv-scgpt)
│   ├── 07_validation/        # prioritize_candidates.py, query_dgidb.py (DGIdb GraphQL)
│   └── agent/                 # run.py, loop.py, tools.py, kernel.py, prompts/
├── notebooks/
├── tests/                     # pytest: env, unit, tools (made-up data), data, network checks
├── docs/
├── logs/
├── scripts/                   # install_celloracle_env.sh, install_scgpt_env.sh
├── Dockerfile                 # one image with .venv, .venv-scenic, .venv-celloracle, .venv-scgpt
├── docker-compose.yml         # mounts code/data/results, passes .env; CPU only
├── docker-compose.gpu.yml     # optional override: NVIDIA GPU for the scgpt stage
├── requirements.txt
├── requirements-scenic.txt
├── requirements-celloracle.txt
└── requirements-scgpt.txt
```
