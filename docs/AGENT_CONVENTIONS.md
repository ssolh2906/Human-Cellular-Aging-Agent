# Agent Coding Conventions

## Pattern: ReAct (Reason → Act → Observe)

This project uses a **tool-use agentic loop** via the Anthropic API.
Claude reasons about the next step, calls a tool (e.g. `run_python`), observes the result, and repeats until the task is complete.

```
Thought  →  decide what analysis to run
Act      →  run_python(code)
Observe  →  read stdout / errors / file output
Thought  →  adjust and continue, or declare done
```

---

## Project Layout

```
src/agent/          ← one shared agent for every step (importable: no leading digit)
├── run.py          ← entry point (--stage <name>|all, --sample, --max-iterations, --confirm);
│                     also runs the plain-script stages download and preprocess
├── loop.py         ← agent loop (hand-written)
├── tools.py        ← tool definitions (hand-written)
├── kernel.py       ← persistent Python kernel for run_python
│                     (puts src/01_preprocess and src/03_bubbletree on sys.path)
└── prompts/
    ├── system.md       ← shared system prompt (tools, bubbletree API)
    ├── qc.md           ← Step 1: QC → filtering → normalization → PCA per sample
    ├── bubbletree.md   ← Step 1: Leiden clustering → young/old grouping → one tree per sample
    ├── de_markers.md   ← Step 1: young vs old DE + age markers
    └── grn.md          ← Step 2: SCENIC regulons + hub TFs

src/<NN_step>/      ← e.g. src/03_bubbletree, src/04_grn (see docs/TASKS.md)
└── pipeline/
    └── <stage>_<YYYYMMDD_HHMMSS>.py ← final confirmed script (save_pipeline_script)

logs/               ← full run logs (gitignored)
└── <stage or sample>_run_<YYYYMMDD_HHMMSS>.json
```

A new stage needs only a new `prompts/<stage>.md`; `run.py` picks it up as a `--stage` choice.

---

## What to Save

### Save: final pipeline script only

The agent calls the `save_pipeline_script` tool **only when it declares the stage complete and correct** — not on every attempt. Calling it again in the same run overwrites the file.

- Location: `src/<NN_step>/pipeline/<stage>_<YYYYMMDD_HHMMSS>.py` (stage → folder map: `PIPELINE_DIRS` in `tools.py`)
- One script per stage run, covering every sample it processed
- Must run standalone from the project root (no agent loop, no kernel variables); `tools.py` refuses code that does not parse
- Same timestamp as the run's results folder, so script and results match

### Save: one dated results folder per stage run

`run.py` creates `analysis_results/<stage>_<YYYYMMDD_HHMMSS>/` before the run and replaces `{results_dir}` in the stage prompt with it. Reports, decision logs and tables of that run go there, so a re-run never overwrites an earlier one.

### Save: full conversation log on every run

Save the entire `messages` array as JSON after each run, regardless of success or failure.

- Location: `logs/<sample>_run_<timestamp>.json`
- Contains every attempt, error, and reasoning step
- Used for debugging — never committed to git

```python
import json, datetime

def save_log(messages: list, sample: str):
    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    path = f"logs/{sample}_run_{ts}.json"
    with open(path, "w") as f:
        json.dump(messages, f, indent=2)
```

---

## What NOT to Save

| What | Why |
|---|---|
| Intermediate code attempts | Noise — the log already has them |
| Partial / erroring scripts | Misleading as standalone files |
| Raw API response objects | Redundant with the messages log |

---

## File Naming

| Type | Pattern | Example |
|---|---|---|
| Final pipeline script | `src/<NN_step>/pipeline/<stage>_<YYYYMMDD_HHMMSS>.py` | `src/03_bubbletree/pipeline/de_markers_20261201_101500.py` |
| Results folder | `analysis_results/<stage>_<YYYYMMDD_HHMMSS>/` | `analysis_results/de_markers_20261201_101500/` |
| Run log | `<stage or Sample_name>_run_<YYYYMMDD_HHMMSS>.json` | `bubbletree_run_20261104_202055.json` |
| Processed data output | `output/processed_h5ad/<Sample_name>_processed.h5ad` | `output/processed_h5ad/Sample_1931_processed.h5ad` |

---

## Authorship

Every source file, including prompts, starts with its author's initials on the first line (`#ST`, `# HH`). The agent ignores that line.

---

## Git Policy

| Path | Tracked |
|---|---|
| `src/agent/*.py`, `src/agent/prompts/` | Yes |
| `src/<step>/pipeline/*.py` | Yes — final scripts only |
| `logs/` | **No** — gitignored |
| `output/*.h5ad` | **No** — gitignored (large files) |
