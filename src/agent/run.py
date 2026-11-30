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

All stages: runs every stage of PIPELINE in order, up to the first one that has no prompt yet, and prints
which stages are not built. Extra text is added to every stage. Stops early if a stage does not finish.
  python src/agent/run.py --stage all --max-iterations 60

Pre-checks (PRE_CHECKS) run on the terminal before any stage starts, e.g. grn asks y/N to download the SCENIC
resources if they are missing. A stage whose check fails is not run (in all mode, the run stops before it).
"""

# IMPORTS
import argparse
import datetime
import os
import sys

from dotenv import load_dotenv

from loop import PROJECT_ROOT, PROMPT_DIR, load_prompt, run_agent

RESULTS_ROOT = PROJECT_ROOT / "analysis_results"

# Full pipeline in run order (docs/TASKS.md). A stage is "built" once prompts/<stage>.md exists.
PIPELINE = [
    ("bubbletree", "Step 1: QC, clustering, one bubbletree per sample"),
    ("de_markers", "Step 1: young vs old DE, age markers"),
    ("grn", "Step 2: SCENIC gene regulatory networks"),
    ("pseudotime", "Step 3: pseudotime trajectories"),
    ("perturbation", "Step 4: in silico TF perturbation"),
    ("validation", "Step 5: candidate prioritization"),
]


def _grn_ready():
    # Folder names start with a digit, so they cannot be imported as packages
    sys.path.insert(0, str(PROJECT_ROOT / "src" / "04_grn"))
    import scenic_resources
    # Env first: no point asking to download ~720 MB if pySCENIC cannot run anyway
    return scenic_resources.env_ready() and scenic_resources.ensure()


# Terminal checks before a stage starts, so a missing input is handled by a person, not by the agent mid-run.
# Each returns True when the stage can run.
PRE_CHECKS = {"grn": _grn_ready}


def built_stages():
    """Every prompts/*.md except the shared system prompt is a stage, so a new file needs no code change."""
    return sorted(p.stem for p in PROMPT_DIR.glob("*.md") if p.stem != "system")


def plan_all(built):
    """Splits PIPELINE into (stages to run, stages not run). Runs up to the first stage without a prompt:
    later stages need its output, so they are not run even if their prompt exists."""
    names = [name for name, _ in PIPELINE]
    stop = next((i for i, name in enumerate(names) if name not in built), len(names))
    return PIPELINE[:stop], PIPELINE[stop:]


def print_not_built(skipped, built, not_ready=()):
    if not skipped:
        print("\n[all] every pipeline stage is built.")
        return
    print("\n[all] not run (no src/agent/prompts/<stage>.md, or not ready):")
    for name, desc in skipped:
        if name in not_ready:
            note = "pre-check failed (see above)"
        elif name in built:
            note = "prompt exists, but an earlier stage is missing or not ready"
        else:
            note = "missing"
        print(f"  - {name:<13} {desc}  [{note}]")


def run_stage(stage, extra, args):
    """One stage run: dated results folder, prompt with {results_dir} filled in. Returns True if it finished."""
    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    run_ctx = {"stage": stage, "timestamp": ts}
    stage_prompt = None
    if stage:
        # One dated folder per run, so re-runs never overwrite earlier results
        results_dir = RESULTS_ROOT / f"{stage}_{ts}"
        results_dir.mkdir(parents=True)
        run_ctx["results_dir"] = results_dir.relative_to(PROJECT_ROOT).as_posix()
        # Plain replace, not str.format: prompts contain literal braces (e.g. {"CDKN1A": "high"})
        stage_prompt = load_prompt(stage).replace("{results_dir}", run_ctx["results_dir"])
        print(f"[results] {run_ctx['results_dir']}")
    task = "\n\n".join(part for part in (stage_prompt, extra) if part)
    label = f"Sample_{args.sample}" if args.sample else stage or "run"
    _, completed = run_agent(task, label=label, max_iterations=args.max_iterations,
                             confirm=args.confirm, run_ctx=run_ctx)
    return completed


def main():
    # Windows defaults to cp1252 when output is piped; one non-Latin character from the model would end the run
    sys.stdout.reconfigure(encoding="utf-8")
    built = built_stages()

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("task", nargs="?", help="what the agent should do (with --stage: extra instructions)")
    parser.add_argument("--stage", choices=built + ["all"], help="take the task from prompts/<stage>.md; 'all' = every built stage in order")
    parser.add_argument("--sample", help="sample id, only used to name the log file")
    parser.add_argument("--max-iterations", type=int, default=20, help="hard stop on loop steps, per stage (default 20)")
    parser.add_argument("--confirm", action="store_true", help="show each run_python code and ask before running it")
    args = parser.parse_args()
    if not (args.task or args.stage):
        parser.error("give a task, a --stage, or both")

    load_dotenv(PROJECT_ROOT / ".env")
    if not os.environ.get("ANTHROPIC_API_KEY"):
        sys.exit("ANTHROPIC_API_KEY not set. Put it in .env (see README).")

    if args.stage != "all":
        check = PRE_CHECKS.get(args.stage)
        if check and not check():
            sys.exit(f"[{args.stage}] not run: pre-check failed.")
        run_stage(args.stage, args.task, args)
        return

    to_run, skipped = plan_all(built)
    # All checks up front, so questions come now and not after hours of earlier stages
    not_ready = set()
    for i, (name, _) in enumerate(to_run):
        check = PRE_CHECKS.get(name)
        if check and not check():
            not_ready.add(name)
            to_run, skipped = to_run[:i], to_run[i:] + skipped
            break
    print("[all] will run: " + (" -> ".join(name for name, _ in to_run) or "nothing"))
    print_not_built(skipped, built, not_ready)
    for n, (name, desc) in enumerate(to_run, 1):
        print(f"\n{'=' * 60}\n[all] stage {n}/{len(to_run)}: {name} ({desc})\n{'=' * 60}")
        if not run_stage(name, args.task, args):
            # Later stages read this stage's output, so running them on a half-finished result would mislead
            print(f"\n[all] stopped: '{name}' did not finish (max iterations or an error). "
                  f"Check its log, then re-run from it with --stage {name}.")
            return
    print(f"\n[all] done: {len(to_run)} stage(s) finished.")
    print_not_built(skipped, built, not_ready)


if __name__ == "__main__":
    main()
