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
├── run.py          ← entry point (--stage, --sample, --max-iterations, --confirm)
├── loop.py         ← agent loop (hand-written)
├── tools.py        ← tool definitions (hand-written)
├── kernel.py       ← persistent Python kernel for run_python
│                     (puts src/01_preprocess and src/03_bubbletree on sys.path)
└── prompts/
    ├── system.md       ← shared system prompt (tools, bubbletree API)
    ├── bubbletree.md   ← Step 1: QC → clustering → one tree per sample
    └── de_markers.md   ← Step 1: young vs old DE + age markers

src/<NN_step>/      ← e.g. src/03_bubbletree, src/04_grn (see docs/TASKS.md)
└── pipeline/
    ├── Sample_1.py ← final confirmed script (Claude-generated, saved once)
    └── Sample_2.py

logs/               ← full run logs (gitignored)
└── <stage or sample>_run_<YYYYMMDD_HHMMSS>.json
```

A new stage needs only a new `prompts/<stage>.md`; `run.py` picks it up as a `--stage` choice.

---

## What to Save

### Save: final pipeline script only

Save the generated script **only when Claude declares the analysis complete and correct** — not on every attempt.

- Location: `src/<step>/pipeline/<sample_name>.py`
- One file per sample per pipeline step
- The file must be runnable standalone (no agent loop required)

```python
# In tools.py — save only on success signal
def save_final_script(code: str, sample: str, step: str):
    path = f"src/{step}/pipeline/{sample}.py"
    with open(path, "w") as f:
        f.write(code)
```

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
| Final pipeline script | `<Sample_name>.py` | `Sample_1.py` |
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
