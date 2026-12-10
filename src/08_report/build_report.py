#ST
"""
Collects one pipeline run into a single report: every stage's fig*.png and decision log, in run order,
in analysis_results/report_<run_id>/report.md (figures copied next to it). Plain code, no agent.

Folders come from logs/pipeline_state.json (the last --stage all run). A stage missing there falls back
to its newest results folder, and the report says so, because that folder may belong to another run.

  python src/08_report/build_report.py
  python src/08_report/build_report.py --state logs/pipeline_state.json --out analysis_results/report_test
"""

# IMPORTS
import argparse
import datetime
import json
import re
import shutil
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
RESULTS_ROOT = PROJECT_ROOT / "analysis_results"
STATE_PATH = PROJECT_ROOT / "logs" / "pipeline_state.json"

# Agent stages in run order, with what the report section shows
STAGES = [
    ("qc", "QC and normalization", "Cells kept per sample."),
    ("bubbletree", "Clustering and young/old grouping", "Heart donors by age and disease, with the young/old split."),
    ("de_markers", "Cell types and young vs old DE", "Cell type composition, volcano plots, top genes per donor."),
    ("grn", "Gene regulatory networks (SCENIC)", "Hub TF regulon activity vs age."),
    ("pseudotime", "Pseudotime (Palantir)", "Donor mean pseudotime vs age (descriptive)."),
    ("perturbation", "In silico TF perturbation (CellOracle)", "Hub TFs vs random TFs."),
    ("scgpt", "In silico TF perturbation (scGPT foundation model)",
     "The same hub TFs scored with scGPT, against CellOracle (optional stage)."),
    ("validation", "Candidate prioritization", "From hub TFs to bench candidates."),
]
EXTRA_FILES = {"validation": ["validation_plan.md"]}


def _rel(path):
    path = Path(path).resolve()
    return path.relative_to(PROJECT_ROOT).as_posix() if path.is_relative_to(PROJECT_ROOT) else path.as_posix()


def _newest(stage):
    """Newest analysis_results/<stage>_* folder that holds a decision log (pseudotime has named variants)."""
    found = [p for p in RESULTS_ROOT.glob(f"{stage}_*") if p.is_dir() and any(p.glob("*decision_log.md"))]
    return max(found, key=lambda p: p.stat().st_mtime) if found else None


def stage_folders(state):
    """{stage: (folder or None, source)}; source is 'run' or 'newest folder'."""
    recorded = (state or {}).get("stages", {})
    out = {}
    for stage, _, _ in STAGES:
        info = recorded.get(stage, {})
        if info.get("status") == "done" and info.get("results_dir"):
            out[stage] = (PROJECT_ROOT / info["results_dir"], "run")
        else:
            out[stage] = (_newest(stage), "newest folder")
    return out


def _fig_key(path):
    """fig2_x before fig10_y: sort by the number after 'fig', then by name."""
    m = re.match(r"fig(\d+)", path.name)
    return (int(m.group(1)) if m else 999, path.name)


def _demote(markdown, levels=3):
    """Push a decision log's headings down so they sit under the report's stage heading."""
    return re.sub(r"^(#+)", lambda m: "#" * min(6, len(m.group(1)) + levels), markdown, flags=re.M)


def build(state_path=STATE_PATH, out_dir=None):
    state_path = Path(state_path)
    state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.exists() else None
    run_id = state["run_id"] if state else "unrecorded"
    out = Path(out_dir) if out_dir else RESULTS_ROOT / f"report_{run_id}"
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    folders = stage_folders(state)

    lines = [f"# Human cellular aging: pipeline report",
             "",
             f"Run `{run_id}`, built {datetime.datetime.now():%Y-%m-%d %H:%M}. "
             "Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log "
             "for what passed multiple-testing correction.",
             "",
             "| Stage | Results folder | Source |",
             "|---|---|---|"]
    for stage, title, _ in STAGES:
        folder, source = folders[stage]
        where = f"`{_rel(folder)}`" if folder else "missing"
        note = source if source == "run" else f"**{source}** (not from this run)" if folder else ""
        lines.append(f"| {stage} | {where} | {note} |")

    missing = []
    for n, (stage, title, shows) in enumerate(STAGES, 1):
        folder, source = folders[stage]
        lines += ["", f"## {n}. {title}", ""]
        if folder is None:
            lines.append("_No results folder found for this stage._")
            missing.append(stage)
            continue
        lines.append(f"_{shows}_ Folder: `{_rel(folder)}`" + ("" if source == "run" else " (newest folder, not from a recorded run)"))
        figs = sorted(folder.glob("fig*.png"), key=_fig_key)
        if not figs:
            lines += ["", "_No report figures (fig*.png) in this folder._"]
        for fig in figs:
            target = fig_dir / f"{stage}_{fig.name}"
            shutil.copy2(fig, target)
            lines += ["", f"![{fig.stem}](figures/{target.name})"]
        for name in EXTRA_FILES.get(stage, []):
            if (folder / name).exists():
                shutil.copy2(folder / name, out / name)
                lines += ["", f"See [{name}]({name})."]
        for log in sorted(folder.glob("*decision_log.md")):
            lines += ["", f"### Decision log (`{log.name}`)", "", _demote(log.read_text(encoding="utf-8").strip())]

    report = out / "report.md"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[report] wrote {_rel(report)}" + (f"; no folder for: {', '.join(missing)}" if missing else ""))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--state", default=STATE_PATH, help="pipeline state file (default logs/pipeline_state.json)")
    parser.add_argument("--out", help="output folder (default analysis_results/report_<run_id>)")
    args = parser.parse_args()
    build(args.state, args.out)


if __name__ == "__main__":
    main()
