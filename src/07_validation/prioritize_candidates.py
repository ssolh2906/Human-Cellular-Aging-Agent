# HH
"""Step 5a: rank perturbation candidates for validation.

Reads perturbation_summary.csv from a perturbation run (never writes there) and writes to --output:
  candidate_table.csv   one row per (cell type, hub TF), pre-specified mode only, with flags and a rank
  candidate_genes.txt   unique TF symbols of the shortlist (input for query_dgidb.py)

Run from the project root:
  python src/07_validation/prioritize_candidates.py \
      --perturbation-dir analysis_results/perturbation_<stamp> \
      --output analysis_results/validation_<stamp>

Flags added:
  beats_null_both  empirical p < --alpha in BOTH all-donor and healthy-only scoring. Both scores come from
                   one network fitted on all donors, so this is a consistency check, not two tests.
  near_miss        not beats_null_both, but both p < --near-miss
  passes_bh        BH q < --alpha in both scorings
  stress_gene      immediate-early / dissociation-stress TF (FOS*, JUN*, EGR*, ATF*, NR4A*, KLF2/4/6,
                   IER2, NFIL3): these respond to tissue handling in minutes, so treat an age signal
                   in them with extra caution
  shortlist        beats_null_both or near_miss
  lab_direction    loss_of_function for a knockout hit, gain_of_function for an over-expression hit
  evidence_tier    always "exploratory" in this design: nothing survives multiple-testing correction
  scgpt_*          with --scgpt-dir: the same hub's scGPT scores (pre-specified mode) and scgpt_near
                   (both scGPT p < --near-miss). Reported next to CellOracle; it does not change the shortlist.
Sort: shortlist first, then the worse of the two empirical p values, then mean cosine descending.
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

STRESS_PATTERN = re.compile(r"^(FOS|FOSB|FOSL\d|JUN|JUNB|JUND|EGR\d|ATF\d+|NR4A\d|KLF2|KLF4|KLF6|IER2|NFIL3)$")

KEEP = ["cell_type", "TF", "direction_activity", "holds_healthy_only", "expected_mode",
        "ko_oe_effect_correlation",
        "all_expected_cosine", "all_expected_null_percentile", "all_expected_empirical_p",
        "all_expected_bh_all_types",
        "healthy_expected_cosine", "healthy_expected_null_percentile", "healthy_expected_empirical_p",
        "healthy_expected_bh_all_types", "same_sign_all_and_healthy", "all_n_null", "healthy_n_null"]


def is_stress_gene(symbol):
    return bool(STRESS_PATTERN.match(str(symbol).upper()))


def build_table(summary, alpha=0.05, near_miss=0.10):
    missing = [c for c in KEEP if c not in summary.columns]
    if missing:
        raise SystemExit(f"perturbation_summary.csv is missing columns: {missing}")
    t = summary[KEEP].copy()
    p_all, p_h = t["all_expected_empirical_p"], t["healthy_expected_empirical_p"]
    t["worst_empirical_p"] = np.fmax(p_all, p_h)
    t["mean_expected_cosine"] = t[["all_expected_cosine", "healthy_expected_cosine"]].mean(axis=1)
    t["beats_null_both"] = (p_all < alpha) & (p_h < alpha)
    t["near_miss"] = ~t["beats_null_both"] & (p_all < near_miss) & (p_h < near_miss)
    t["passes_bh"] = (t["all_expected_bh_all_types"] < alpha) & (t["healthy_expected_bh_all_types"] < alpha)
    t["stress_gene"] = t["TF"].map(is_stress_gene)
    t["shortlist"] = t["beats_null_both"] | t["near_miss"]
    t["lab_direction"] = t["expected_mode"].map({"knockout": "loss_of_function",
                                                 "overexpression": "gain_of_function"})
    t["evidence_tier"] = "exploratory"
    shortlisted = t[t["shortlist"]].groupby("TF").size()
    t["n_cell_types_shortlisted"] = t["TF"].map(shortlisted).fillna(0).astype(int)
    t = t.sort_values(["shortlist", "worst_empirical_p", "mean_expected_cosine"],
                      ascending=[False, True, False]).reset_index(drop=True)
    t.insert(0, "rank", np.arange(1, len(t) + 1))
    return t


def add_scgpt(t, scgpt, near_miss=0.10):
    """Second-model view from the scgpt stage, matched on cell type, TF and the pre-specified mode."""
    cols = {"all_expected_cosine": "scgpt_all_cosine", "all_expected_empirical_p": "scgpt_all_p",
            "healthy_expected_cosine": "scgpt_healthy_cosine", "healthy_expected_empirical_p": "scgpt_healthy_p"}
    s = scgpt[["cell_type", "TF", "expected_mode", *cols]].rename(columns=cols)
    t = t.merge(s, on=["cell_type", "TF", "expected_mode"], how="left")
    t["scgpt_near"] = (t["scgpt_all_p"] < near_miss) & (t["scgpt_healthy_p"] < near_miss)
    return t


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--perturbation-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--near-miss", type=float, default=0.10)
    parser.add_argument("--scgpt-dir", type=Path, default=None,
                        help="scgpt stage folder (scgpt_summary.csv); adds scgpt_* columns, shortlist unchanged")
    args = parser.parse_args()

    src = args.perturbation_dir / "perturbation_summary.csv"
    if not src.is_file():
        raise SystemExit(f"{src} not found; run summarize_perturbation.py on that perturbation run first")
    if args.output.resolve() == args.perturbation_dir.resolve():
        raise SystemExit("--output must be a new folder, not the perturbation results folder")
    args.output.mkdir(parents=True, exist_ok=True)

    table = build_table(pd.read_csv(src), args.alpha, args.near_miss)
    if args.scgpt_dir is not None:
        scgpt_path = args.scgpt_dir / "scgpt_summary.csv"
        scgpt = pd.read_csv(scgpt_path) if scgpt_path.is_file() else pd.DataFrame()
        if scgpt.empty:
            print(f"[scgpt] {scgpt_path} missing or empty; no scgpt columns added")
        else:
            table = add_scgpt(table, scgpt, args.near_miss)
            print(f"[scgpt] {int(table['scgpt_near'].sum())} hubs with scGPT p < {args.near_miss} in both scorings; "
                  f"{int((table['shortlist'] & table['scgpt_near']).sum())} of them shortlisted")
    table.to_csv(args.output / "candidate_table.csv", index=False)
    genes = list(dict.fromkeys(table.loc[table["shortlist"], "TF"]))
    (args.output / "candidate_genes.txt").write_text("\n".join(genes) + ("\n" if genes else ""),
                                                     encoding="utf-8")

    cols = ["rank", "cell_type", "TF", "expected_mode", "all_expected_cosine", "all_expected_empirical_p",
            "healthy_expected_cosine", "healthy_expected_empirical_p", "all_expected_bh_all_types",
            "healthy_expected_bh_all_types", "beats_null_both", "near_miss", "stress_gene"]
    with pd.option_context("display.width", 220, "display.max_columns", 20):
        print(table[cols].round(3).to_string(index=False))
    print(f"[source] {src}")
    print(f"[shortlist] {int(table['shortlist'].sum())} rows; "
          f"{int(table['beats_null_both'].sum())} beat the null in both scorings, "
          f"{int(table['near_miss'].sum())} near misses; "
          f"{int(table['passes_bh'].sum())} pass BH (q<{args.alpha})")
    print(f"[genes] {', '.join(genes) if genes else '(none)'} -> candidate_genes.txt")
    print(f"[done] {args.output / 'candidate_table.csv'}")


if __name__ == "__main__":
    main()
