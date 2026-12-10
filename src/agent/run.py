#ST
"""
Entry point for the agent.

Usage (from the project root, API key in .env):
  python src/agent/run.py "describe data/converted_h5ad_data/Sample_3444.h5ad"
  python src/agent/run.py --sample 3444 --max-iterations 10 "describe this sample"
  python src/agent/run.py --confirm "plot counts per cell for data/converted_h5ad_data/Sample_3444.h5ad"

Stages: the task comes from src/agent/prompts/<stage>.md; text given after it is added as extra instructions.
Each stage run gets its own results folder, analysis_results/<stage>_<YYYYMMDD_HHMMSS>/; `{results_dir}` in a
stage prompt is replaced with that path. The same timestamp names the run's pipeline script.
  python src/agent/run.py --stage bubbletree --max-iterations 60
  python src/agent/run.py --stage bubbletree "Only process samples 3444 and 1931 for now."

Script stages (SCRIPT_STAGES: download, preprocess, scgpt, report) are plain code, no agent and no API calls. download
and preprocess skip files that already exist, so re-running them is cheap. scgpt runs src/06_perturbation/run_scgpt.py
per cell type on the last all-run's folders (CPU unless SCGPT_DEVICE asks for the GPU, see docker-compose.gpu.yml).
report collects the last all-run's figures and decision logs into analysis_results/report_<run_id>/report.md
(src/08_report/build_report.py).
  python src/agent/run.py --stage download
  python src/agent/run.py --stage preprocess
  python src/agent/run.py --stage scgpt
  python src/agent/run.py --stage report
Optional stages (OPTIONAL_STAGES: scgpt): if their pre-check or run fails, an all-run skips them and goes on.

All stages: runs enabled stages of PIPELINE in order (download -> preprocess -> qc -> bubbletree -> ...), up to
the first stage that is not built or is disabled, and prints which stages are not run. Extra text is added to
every agent stage. Stops early if a stage does not finish.
  python src/agent/run.py --stage all --max-iterations 60            # fresh run from the first stage (default)
  python src/agent/run.py --stage all --max-iterations 60 --resume   # skip finished stages of the last run
Each all-run records its stages in logs/pipeline_state.json. Every agent stage is told the exact results folders
of the earlier stages of the same run, so it never picks up an older run's output. --resume continues the last
recorded run from the first stage that did not finish (a stage restarts from its beginning).

Scope: --tissue picks the tissues (metadata.json `tissue`) every agent stage analyses; with no value, or one that
matches nothing in the data, all tissues are used. An all-run fixes its scope once, so --resume keeps it.
  python src/agent/run.py --stage all --tissue heart

Pre-checks (PRE_CHECKS) run on the terminal before any stage starts, e.g. qc asks y/N to download the gene
map and grn asks y/N to download the SCENIC resources if they are missing. A stage whose check fails is not run
(in all mode, the run stops before it).
"""

# IMPORTS
import argparse
import datetime
import json
import os
import re
import subprocess
import sys

from dotenv import load_dotenv

from loop import PROJECT_ROOT, PROMPT_DIR, load_prompt, run_agent

RESULTS_ROOT = PROJECT_ROOT / "analysis_results"
METADATA_PATH = PROJECT_ROOT / "data" / "broad" / "metadata.json"
# Progress of the last --stage all run, read by --resume
STATE_PATH = PROJECT_ROOT / "logs" / "pipeline_state.json"

# Stages that are temporarily unavailable for selection.
DISABLED_STAGES = set()

# Full pipeline in run order (docs/TASKS.md). An agent stage is "built" once prompts/<stage>.md exists.
PIPELINE = [
    ("download", "Data: raw tars + metadata.json from Google Drive (script)"),
    ("preprocess", "Data: tar -> raw h5ad, one per sample (script)"),
    ("qc", "Step 1: QC, filtering, normalization, PCA per sample"),
    ("bubbletree", "Step 1: clustering, young/old grouping, one bubbletree per sample"),
    ("de_markers", "Step 1: young vs old DE, age markers"),
    ("grn", "Step 2: SCENIC gene regulatory networks"),
    ("pseudotime", "Step 3: pseudotime trajectories"),
    ("perturbation", "Step 4: in silico TF perturbation"),
    ("scgpt", "Step 4: in silico TF perturbation with scGPT (script, optional)"),
    ("validation", "Step 5: candidate prioritization"),
    ("report", "Report: every stage's figures and decision log in one report.md (script)"),
]


def _src(folder):
    """src/<NN_step>/ folder names start with a digit, so they are put on sys.path instead of imported as packages."""
    path = str(PROJECT_ROOT / "src" / folder)
    if path not in sys.path:
        sys.path.insert(0, path)


def _data_present():
    """True when metadata.json and one Sample_<id>.tar.gz per donor in it are already in data/broad."""
    _src("00_download")
    import download_data
    meta = download_data.OUTPUT_DIR / "metadata.json"
    if not meta.exists():
        return False
    rows = json.loads(meta.read_text(encoding="utf-8"))
    return all((download_data.OUTPUT_DIR / f"Sample_{r['sample_id']}.tar.gz").exists() for r in rows)


def _download(results=None):
    _src("00_download")
    import download_data
    # The archives are large and never change, so without credentials we reuse what is on disk
    if not download_data.CREDENTIALS_PATH.exists() and _data_present():
        print("[download] skipped: no credentials, but metadata.json and every sample archive are already in data/broad.")
        return True
    download_data.main()
    # Every later stage needs the donor table, so its absence means the download did not work
    return (download_data.OUTPUT_DIR / "metadata.json").exists()


def _preprocess(results=None):
    _src("01_preprocess")
    import convert_to_h5ad
    return len(convert_to_h5ad.convert()) > 0


def _report(results=None):
    _src("08_report")
    import build_report
    # Reads STATE_PATH, so in an all-run it sees the folders this run's stages just wrote
    return build_report.build(STATE_PATH).exists()


SCGPT_PY = PROJECT_ROOT / ".venv-scgpt" / "bin" / "python"


def _scgpt(results=None):
    """run_scgpt.py once per cell type with a pseudotime h5ad, then the summary. Inputs are this run's
    grn, pseudotime and perturbation folders from the state file. A failed cell type is logged and skipped."""
    _src("06_perturbation")
    import summarize_scgpt
    stages = (load_state() or {}).get("stages", {})
    dirs = {s: stages.get(s, {}).get("results_dir") for s in ("grn", "pseudotime", "perturbation")}
    if not (dirs["grn"] and dirs["pseudotime"]):
        print("[scgpt] no finished grn/pseudotime folders in the last pipeline run; nothing to do.")
        return False
    out = RESULTS_ROOT / f"scgpt_{datetime.datetime.now():%Y%m%d_%H%M%S}"
    out.mkdir(parents=True)
    if results is not None:
        results["results_dir"] = out.relative_to(PROJECT_ROOT).as_posix()
    pseudo = PROJECT_ROOT / dirs["pseudotime"]
    excluded_file = pseudo / "excluded_samples.txt"
    excluded = excluded_file.read_text().split() if excluded_file.exists() else []
    print(f"[scgpt] results {out.relative_to(PROJECT_ROOT).as_posix()}; device setting "
          f"SCGPT_DEVICE={os.environ.get('SCGPT_DEVICE', 'cpu (default)')}")
    failed = []
    for h5ad in sorted(pseudo.glob("pseudotime_*.h5ad")):
        tag = h5ad.stem.removeprefix("pseudotime_")
        cmd = [str(SCGPT_PY), "src/06_perturbation/run_scgpt.py", "--input", str(h5ad), "--cell-type", tag,
               "--grn-dir", str(PROJECT_ROOT / dirs["grn"]), "--output", str(out), "--exclude-samples", *excluded]
        print(f"[scgpt] {tag} ...", flush=True)
        with open(out / f"scgpt_{tag}.log", "w", encoding="utf-8") as log:
            rc = subprocess.run(cmd, cwd=PROJECT_ROOT, stdout=log, stderr=subprocess.STDOUT, check=False).returncode
        last = (out / f"scgpt_{tag}.log").read_text(encoding="utf-8").strip().splitlines()[-1:] or [""]
        print(f"[scgpt] {tag}: {'ok' if rc == 0 else f'FAILED (exit {rc})'} | {last[0]}")
        if rc:
            failed.append(tag)
    perturbation = PROJECT_ROOT / dirs["perturbation"] if dirs["perturbation"] else None
    return summarize_scgpt.summarize(out, perturbation, failed).exists()


# Plain-code stages: no agent. Each takes the stage's state entry (results) and returns True when it finished;
# one that writes a results folder records it in results["results_dir"].
SCRIPT_STAGES = {"download": _download, "preprocess": _preprocess, "scgpt": _scgpt, "report": _report}
# Stages the pipeline can do without: a failed pre-check or run skips them and the run goes on
OPTIONAL_STAGES = {"scgpt"}


def _credentials_ready():
    _src("00_download")
    import download_data
    if download_data.CREDENTIALS_PATH.exists() or _data_present():
        return True
    print(f"\n[download] {download_data.CREDENTIALS_PATH.relative_to(PROJECT_ROOT).as_posix()} not found. "
          "See README.md -> Setup: Google Drive credentials.")
    return False


def _gene_map_ready():
    """Asks now, not mid-run: qc and every later stage need gene symbols and MT genes."""
    _src("01_preprocess")
    import gene_map
    if gene_map.GENE_MAP_PATH.exists():
        return True
    print(f"\n[qc] gene map missing: {gene_map.GENE_MAP_PATH.relative_to(PROJECT_ROOT).as_posix()}")
    if input(f"Download {gene_map.DOWNLOAD_NOTE}?\n[y/N] ").strip().lower() != "y":
        print("[qc] not downloaded. Run `python src/01_preprocess/gene_map.py` later.")
        return False
    table = gene_map.download_gene_map()
    print(f"[qc] wrote {gene_map.GENE_MAP_PATH.name}: {len(table)} genes")
    return True


def _grn_ready():
    _src("04_grn")
    import scenic_resources
    # Env first: no point asking to download ~720 MB if pySCENIC cannot run anyway
    return scenic_resources.env_ready() and scenic_resources.ensure()


def _celloracle_ready():
    """CellOracle is isolated because the main Python 3.14 environment is unsupported."""
    python = PROJECT_ROOT / ".venv-celloracle" / "bin" / "python"
    if not python.is_file():
        print("\n[perturbation] CellOracle environment missing. On Linux/macOS, create it with:")
        print("  uv venv .venv-celloracle --python 3.10")
        print('  uv pip install --python .venv-celloracle/bin/python "numpy<2" "cython<3" "setuptools<81"')
        print("  uv pip install --python .venv-celloracle/bin/python --no-build-isolation -r requirements-celloracle.txt")
        return False
    result = subprocess.run(
        [str(python), "-c",
         "import sys, celloracle as co; "
         "assert sys.version_info[:2] == (3, 10); "
         "print(f'Python {sys.version_info.major}.{sys.version_info.minor}; CellOracle {co.__version__}')"],
        capture_output=True, text=True, check=False,
    )
    if result.returncode:
        detail = result.stderr.strip() or result.stdout.strip()
        print(f"\n[perturbation] CellOracle environment check failed:\n{detail}")
        print("Repair it with the CellOracle setup commands in README.md -> Setup: Python environments.")
        return False
    print(f"\n[perturbation] {result.stdout.strip()}")
    return True


def _scgpt_ready():
    """Env importable and model on disk (asks y/N to download it). Optional stage: False only skips scgpt."""
    if not SCGPT_PY.is_file():
        print("\n[scgpt] .venv-scgpt missing (it is built in the Docker image; scripts/install_scgpt_env.sh); "
              "scgpt will be skipped.")
        return False
    check = subprocess.run([str(SCGPT_PY), "-c", "import scgpt, torch; print('torch', torch.__version__)"],
                           capture_output=True, text=True, check=False)
    if check.returncode:
        print(f"\n[scgpt] environment check failed, scgpt will be skipped:\n{(check.stderr or check.stdout).strip()[-500:]}")
        return False
    _src("06_perturbation")
    import scgpt_model
    if not scgpt_model.model_ready():
        print(f"\n[scgpt] model missing: {scgpt_model.MODEL_DIR.relative_to(PROJECT_ROOT).as_posix()}")
        if input(f"Download {scgpt_model.DOWNLOAD_NOTE}?\n[y/N] ").strip().lower() != "y":
            print("[scgpt] not downloaded; scgpt will be skipped.")
            return False
        if subprocess.run([str(SCGPT_PY), "src/06_perturbation/scgpt_model.py", "--yes"], cwd=PROJECT_ROOT).returncode:
            print("[scgpt] download failed; scgpt will be skipped.")
            return False
    print(f"\n[scgpt] ready ({check.stdout.strip()}); device: SCGPT_DEVICE="
          f"{os.environ.get('SCGPT_DEVICE', 'cpu (default)')}")
    return True


# Terminal checks before a stage starts, so a missing input is handled by a person, not by the agent mid-run.
# Each returns True when the stage can run.
PRE_CHECKS = {
    "download": _credentials_ready,
    "qc": _gene_map_ready,
    "grn": _grn_ready,
    "perturbation": _celloracle_ready,
    "scgpt": _scgpt_ready,
}


def _scenic_python():
    """.venv-scenic's interpreter for this OS, project-relative, for the grn prompt's {scenic_python}."""
    _src("04_grn")
    import scenic_resources
    return scenic_resources.SCENIC_PY.relative_to(PROJECT_ROOT).as_posix()


def built_stages():
    """Script stages, plus every prompts/*.md except the shared system prompt, so a new file needs no code change."""
    prompts = {p.stem for p in PROMPT_DIR.glob("*.md") if p.stem != "system"}
    return sorted(prompts | set(SCRIPT_STAGES))


def plan_all(built):
    """Splits PIPELINE into (stages to run, stages not run). Runs up to the first stage without a prompt
    or the first disabled stage: later stages need its output, so they are not run even if built."""
    names = [name for name, _ in PIPELINE]
    stop = next((i for i, name in enumerate(names)
                 if name not in built or name in DISABLED_STAGES), len(names))
    return PIPELINE[:stop], PIPELINE[stop:]


def print_not_built(skipped, built, not_ready=()):
    if not skipped:
        print("\n[all] every pipeline stage is built.")
        return
    print("\n[all] not run (disabled, missing prompt, or not ready):")
    for name, desc in skipped:
        if name in not_ready:
            note = "pre-check failed (see above)"
        elif name in DISABLED_STAGES:
            note = "temporarily disabled"
        elif name in built:
            note = "prompt exists, but an earlier stage is missing or not ready"
        else:
            note = "missing"
        print(f"  - {name:<13} {desc}  [{note}]")


def load_state():
    if not STATE_PATH.exists():
        return None
    return json.loads(STATE_PATH.read_text(encoding="utf-8"))


def save_state(state):
    STATE_PATH.parent.mkdir(parents=True, exist_ok=True)
    STATE_PATH.write_text(json.dumps(state, indent=2), encoding="utf-8")


def upstream_note(state):
    """Pins the earlier stages' folders of this run. Prompts say 'newest folder' (or name one), which in a
    shared results tree can be another run's output; this overrides that."""
    done = {name: info["results_dir"] for name, info in state["stages"].items()
            if info.get("status") == "done" and info.get("results_dir")}
    if not done:
        return None
    lines = [f"- {name}: `{path}`" for name, path in done.items()]
    return ("## Inputs from this pipeline run\n"
            f"This stage is part of pipeline run {state['run_id']}. Use ONLY these results folders from the earlier "
            "stages of this run, instead of the newest folder or any folder named elsewhere in this task. Ignore every "
            "other folder under `analysis_results/`; they belong to older runs. For the bubbletree trees, use the tree "
            "folder named in this run's bubbletree decision log.\n" + "\n".join(lines))


def available_tissues():
    """Tissues present in metadata.json; empty before the download stage has run."""
    if not METADATA_PATH.exists():
        return []
    rows = json.loads(METADATA_PATH.read_text(encoding="utf-8"))
    return sorted({r["tissue"] for r in rows if r.get("tissue")})


def resolve_tissues(requested, available):
    """Turns the raw --tissue value (e.g. "heart" or "heart,brain", or None) into the tissues to analyse.
    No value, or one that matches nothing in `available`, means all of `available`."""
    if not requested:
        return list(available)
    # Split on commas and drop surrounding whitespace in one go; case-insensitive
    wanted = {t for t in re.split(r"\s*,\s*", requested.strip().lower()) if t}
    tissues = [t for t in available if t.lower() in wanted]
    if not tissues:
        print(f"[scope] --tissue {requested!r} matches no tissue in metadata.json; using all: {', '.join(available)}")
        return list(available)
    return tissues


def run_scope(args, state=None):
    """Tissues this run analyses. Resolved lazily (metadata.json only exists after download); an all-run stores
    them in its state so later stages and --resume use the same scope."""
    if state is not None and state.get("tissues"):
        return state["tissues"]
    available = available_tissues()
    if not available:
        return []
    tissues = resolve_tissues(args.tissue, available)
    print(f"[scope] tissues: {', '.join(tissues)}")
    if state is not None:
        state["tissues"] = tissues
        save_state(state)
    return tissues


def scope_note(tissues):
    """Shared block for every agent stage, so the prompts themselves name no tissue."""
    return ("## Run scope\n"
            f"Tissues in this run: {', '.join(tissues)}. Use only samples whose `tissue` in `data/broad/metadata.json` "
            "is one of these, and skip every other sample even if its files exist. Analyse each tissue on its own; never "
            "pool tissues in one test or model, because they come from different 10x chemistries and a tissue "
            "difference would look like an age effect.")


# Files an agent stage must leave in its results folder (and columns a file must have) to count as done.
# The agent can end normally after deciding to stop; without this the next stage would run on nothing.
REQUIRED_OUTPUTS = {
    "qc": ["qc_summary.csv", "qc_decision_log.md"],
    "bubbletree": ["age_groups.csv", "bubbletree_decision_log.md"],
    "de_markers": ["celltype_labels.csv", "age_markers.csv", "de_markers_decision_log.md"],
    "grn": ["hub_tfs.csv", "regulon_age_tests.csv", "grn_decision_log.md"],
    "pseudotime": ["pseudotime_donor_check.csv", "excluded_samples.txt", "pseudotime_decision_log.md"],
    "perturbation": ["perturbation_summary.csv", "perturbation_decision_log.md"],
    "validation": ["candidate_table.csv", "validation_plan.md", "validation_decision_log.md"],
}
REQUIRED_COLUMNS = {
    # run_celloracle.py stops without these
    ("grn", "hub_tfs.csv"): ["TF", "cell_types", "direction_activity", "activity_change_all", "holds_healthy_only"],
}
# h5ad files (glob) that must exist and carry a layer; run_celloracle.py needs raw counts in the pseudotime h5ad
REQUIRED_H5AD_LAYERS = {
    "pseudotime": ("pseudotime_*.h5ad", "counts"),
}


def missing_outputs(stage, results_dir):
    """What a finished agent stage failed to leave behind: missing files, or 'file: column' entries."""
    folder = PROJECT_ROOT / results_dir
    missing = [name for name in REQUIRED_OUTPUTS.get(stage, []) if not (folder / name).exists()]
    for (s, name), cols in REQUIRED_COLUMNS.items():
        if s == stage and (folder / name).exists():
            header = (folder / name).read_text(encoding="utf-8").splitlines()[0].split(",")
            missing += [f"{name}: {c}" for c in cols if c not in header]
    if stage in REQUIRED_H5AD_LAYERS:
        import h5py
        pattern, layer = REQUIRED_H5AD_LAYERS[stage]
        files = sorted(folder.glob(pattern))
        if not files:
            missing.append(pattern)
        for path in files:
            with h5py.File(path, "r") as handle:
                if layer not in handle.get("layers", {}):
                    missing.append(f"{path.name}: layers['{layer}']")
    return missing


def run_stage(stage, extra, args, results=None, state=None):
    """One stage run: dated results folder, prompt with {results_dir} filled in. Returns True if it finished.
    `results`, if given, is a dict that receives the stage's results folder; `state` is the all-run's state."""
    if stage in SCRIPT_STAGES:
        return SCRIPT_STAGES[stage](results)
    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    run_ctx = {"stage": stage, "timestamp": ts}
    stage_prompt = None
    if stage:
        # One dated folder per run, so re-runs never overwrite earlier results
        results_dir = RESULTS_ROOT / f"{stage}_{ts}"
        results_dir.mkdir(parents=True)
        run_ctx["results_dir"] = results_dir.relative_to(PROJECT_ROOT).as_posix()
        # Plain replace, not str.format: prompts contain literal braces (e.g. {"CDKN1A": "high"})
        stage_prompt = (load_prompt(stage).replace("{results_dir}", run_ctx["results_dir"])
                        .replace("{scenic_python}", _scenic_python()))
        print(f"[results] {run_ctx['results_dir']}")
        if results is not None:
            results["results_dir"] = run_ctx["results_dir"]
    tissues = run_scope(args, state) if stage else []
    task = "\n\n".join(part for part in (stage_prompt, tissues and scope_note(tissues), extra) if part)
    label = f"Sample_{args.sample}" if args.sample else stage or "run"
    _, completed = run_agent(task, label=label, max_iterations=args.max_iterations,
                             confirm=args.confirm, run_ctx=run_ctx)
    if completed and stage:
        missing = missing_outputs(stage, run_ctx["results_dir"])
        if missing:
            print(f"\n[{stage}] the agent ended, but these outputs are missing: {', '.join(missing)}. "
                  "Treating the stage as not finished; see its decision log.")
            return False
    return completed


def main():
    # Windows defaults to cp1252 when output is piped; one non-Latin character from the model would end the run
    sys.stdout.reconfigure(encoding="utf-8")
    built = built_stages()

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("task", nargs="?", help="what the agent should do (with --stage: extra instructions)")
    available_stages = [stage for stage in built if stage not in DISABLED_STAGES]
    parser.add_argument("--stage", choices=available_stages + ["all"], help="take the task from prompts/<stage>.md; 'all' = every enabled built stage in order")
    parser.add_argument("--sample", help="sample id, only used to name the log file")
    parser.add_argument("--max-iterations", type=int, default=20, help="hard stop on loop steps, per stage (default 20)")
    parser.add_argument("--confirm", action="store_true", help="show each run_python code and ask before running it")
    parser.add_argument("--resume", action="store_true", help="with --stage all: skip the stages the last all-run finished (default: fresh run)")
    parser.add_argument("--tissue", help="tissues to analyse, comma-separated (e.g. heart or heart,brain); "
                                         "default, or a value matching no tissue in metadata.json: all tissues")
    args = parser.parse_args()
    if not (args.task or args.stage):
        parser.error("give a task, a --stage, or both")
    if args.resume and args.stage != "all":
        parser.error("--resume only works with --stage all")

    load_dotenv(PROJECT_ROOT / ".env")
    # Script stages make no API calls, so they run without a key
    if args.stage not in SCRIPT_STAGES and not os.environ.get("ANTHROPIC_API_KEY"):
        sys.exit("ANTHROPIC_API_KEY not set. Put it in .env (see README).")

    if args.stage != "all":
        check = PRE_CHECKS.get(args.stage)
        if check and not check():
            sys.exit(f"[{args.stage}] not run: pre-check failed.")
        run_stage(args.stage, args.task, args)
        return

    to_run, skipped = plan_all(built)
    if args.resume:
        state = load_state()
        if state is None:
            sys.exit(f"[all] nothing to resume: {STATE_PATH.relative_to(PROJECT_ROOT).as_posix()} not found. "
                     "Run without --resume for a fresh run.")
        finished = [name for name, _ in to_run if state["stages"].get(name, {}).get("status") == "done"]
        # Resume after the last unbroken finished stage; a later 'done' after a gap would rest on a stale input
        n_done = next((i for i, (name, _) in enumerate(to_run) if name not in finished), len(to_run))
        print(f"[all] resuming run {state['run_id']}; already finished: "
              + (", ".join(name for name, _ in to_run[:n_done]) or "none"))
        if args.tissue and state.get("tissues"):
            # Finished stages used the stored scope; switching now would mix scopes within one run
            print(f"[scope] --tissue ignored on resume; this run keeps: {', '.join(state['tissues'])}")
        to_run = to_run[n_done:]
        for name, _ in to_run:
            state["stages"].pop(name, None)
    else:
        run_id = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        state = {"run_id": run_id, "stages": {}}
        print(f"[all] fresh run {run_id} (use --resume to continue the last run instead)")
    if not to_run:
        print("[all] every stage of this run already finished.")
        return
    # All checks up front, so questions come now and not after hours of earlier stages
    not_ready = set()
    for i, (name, desc) in enumerate(list(to_run)):
        check = PRE_CHECKS.get(name)
        if check and not check():
            not_ready.add(name)
            if name in OPTIONAL_STAGES:
                # Later stages do not need it, so only this stage drops out
                to_run = [s for s in to_run if s[0] != name]
                skipped = [(name, desc)] + skipped
                continue
            cut = next(j for j, s in enumerate(to_run) if s[0] == name)
            to_run, skipped = to_run[:cut], to_run[cut:] + skipped
            break
    print("[all] will run: " + (" -> ".join(name for name, _ in to_run) or "nothing"))
    print_not_built(skipped, built, not_ready)
    save_state(state)
    for n, (name, desc) in enumerate(to_run, 1):
        print(f"\n{'=' * 60}\n[all] stage {n}/{len(to_run)}: {name} ({desc})\n{'=' * 60}")
        info = {"status": "running"}
        extra = "\n\n".join(part for part in (upstream_note(state), args.task) if part)
        state["stages"][name] = info
        save_state(state)
        ok = run_stage(name, extra, args, results=info, state=state)
        info["status"] = "done" if ok else "failed"
        save_state(state)
        if not ok and name in OPTIONAL_STAGES:
            print(f"\n[all] optional stage '{name}' did not finish; continuing without it.")
            continue
        if not ok:
            # Later stages read this stage's output, so running them on a half-finished result would mislead
            print(f"\n[all] stopped: '{name}' did not finish (max iterations or an error). "
                  "Check its log, then continue with --stage all --resume.")
            return
    print(f"\n[all] done: {len(to_run)} stage(s) finished.")
    print_not_built(skipped, built, not_ready)


if __name__ == "__main__":
    main()
