#ST
"""
Combine per-cell-type run_scgpt.py outputs, compare them with CellOracle, and write the stage's figure and log.
Runs in the main env (report figure style). The scgpt stage in src/agent/run.py calls summarize() at its end:
  python src/06_perturbation/summarize_scgpt.py --results-dir analysis_results/scgpt_<stamp> \
      --perturbation-dir analysis_results/perturbation_<stamp>

Writes to --results-dir:
  scgpt_summary.csv               one row per (cell type, hub TF), pre-specified mode, BH across all hubs
  scgpt_vs_celloracle.csv         the same hubs with both models' scores side by side
  fig8b_scgpt_vs_celloracle.png   null percentile of each hub, CellOracle vs scGPT
  scgpt_decision_log.md           what ran, on which device, with what settings, and the agreement counts
"""

# IMPORTS
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "08_report"))
import figures as rf  # noqa: E402

NEAR = 0.10


def _bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q = p[ok]
        order = np.argsort(q)
        ranked = np.minimum.accumulate((q[order] * len(q) / np.arange(1, len(q) + 1))[::-1])[::-1]
        adj = np.empty_like(q)
        adj[order] = np.minimum(ranked, 1.0)
        out[ok] = adj
    return out


def _read_all(folder, pattern):
    frames = [pd.read_csv(p) for p in sorted(folder.glob(pattern))]
    frames = [f for f in frames if not f.empty]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def compare(scgpt, celloracle):
    """Hubs scored by both models. Agreement uses the pre-specified mode of each."""
    keep = ["cell_type", "TF", "expected_mode", "all_expected_cosine", "all_expected_null_percentile",
            "all_expected_empirical_p", "healthy_expected_empirical_p"]
    # Only cell types scGPT scored, so a skipped or failed cell type does not show up as disagreement
    celloracle = celloracle[celloracle["cell_type"].isin(set(scgpt["cell_type"]))]
    both = scgpt[keep].merge(celloracle[keep], on=["cell_type", "TF", "expected_mode"], how="outer",
                             suffixes=("_scgpt", "_celloracle"))
    both["same_sign"] = (np.sign(both["all_expected_cosine_scgpt"])
                         == np.sign(both["all_expected_cosine_celloracle"]))
    for m in ("scgpt", "celloracle"):
        both[f"near_{m}"] = (both[f"all_expected_empirical_p_{m}"] < NEAR) & (both[f"healthy_expected_empirical_p_{m}"] < NEAR)
    both["both_models_near"] = both["near_scgpt"] & both["near_celloracle"]
    return both.sort_values(["both_models_near", "all_expected_empirical_p_scgpt"], ascending=[False, True])


def _fmt(x, nd=2):
    return "" if pd.isna(x) else f"{x:.{nd}f}"


def write_log(out, runs, summary, both, failed, celloracle_dir):
    lines = ["# scGPT perturbation decision log (script stage, no agent)", ""]
    lines.append("Zero-shot in silico perturbation with the pretrained scGPT whole-human model "
                 "(`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null "
                 "as CellOracle, scored in scGPT's cell-embedding space instead of gene space.")
    if not runs.empty:
        r = runs.iloc[0]
        lines += ["", "## Settings",
                  f"- Model: `{r['model_dir']}`; tokens per cell {r['max_genes']} (top expressed genes, no random "
                  "sampling); binning ties sent to the middle bin (deterministic).",
                  f"- Cells per donor (max): {r['max_cells_per_donor']}; random null TFs requested: "
                  f"{r['n_null_requested']}; seed {r['seed']}.",
                  "- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, "
                  "on all donors and on healthy donors; empirical p against the random TFs in the same mode."]
        lines += ["", "## Cell types", "| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |",
                  "|---|---|---|---|---|---|---|---|"]
        for _, r in runs.iterrows():
            note = r.get("device_fallback") if isinstance(r.get("device_fallback"), str) else ""
            donors = (f"{int(r['n_young_donors'])}/{int(r['n_old_donors'])}"
                      if pd.notna(r.get("n_young_donors")) else "-")
            lines.append(f"| {r['cell_type']} | {r['device']} | {donors} | {r.get('n_cells', '-')} | "
                         f"{r.get('n_hubs_simulated', 0)} of {r['n_hubs']} | {r.get('n_null_tfs', '-')} | "
                         f"{r.get('seconds', '-')} | {note} |")
    if failed:
        lines += ["", "**Failed cell types** (see `scgpt_<tag>.log`): " + ", ".join(failed)]
    if not summary.empty:
        n_all = int((summary["all_expected_empirical_p"] < 0.05).sum())
        n_both = int(((summary["all_expected_empirical_p"] < NEAR) & (summary["healthy_expected_empirical_p"] < NEAR)).sum())
        n_bh = int((summary["all_expected_bh_all_types"] < 0.05).sum())
        lines += ["", "## Results (exploratory)",
                  f"- {len(summary)} hub pairs scored; all-donor p<0.05: {n_all}; p<0.10 in both scorings: {n_both}; "
                  f"BH q<0.05 across all hubs: {n_bh}."]
    if not both.empty and celloracle_dir:
        paired = both.dropna(subset=["all_expected_null_percentile_scgpt", "all_expected_null_percentile_celloracle"])
        rho = (paired["all_expected_null_percentile_scgpt"].corr(paired["all_expected_null_percentile_celloracle"],
                                                                 method="spearman") if len(paired) > 2 else np.nan)
        lines += [f"- Compared with CellOracle (`{celloracle_dir}`): {len(paired)} hubs scored by both; "
                  f"Spearman rho of null percentiles {_fmt(rho)}; same cosine sign {int(paired['same_sign'].sum())}/{len(paired)}; "
                  f"p<0.10 in both scorings in both models: {int(paired['both_models_near'].sum())}."]
        top = both[both["near_scgpt"] | both["near_celloracle"]]
        if not top.empty:
            lines += ["", "| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |", "|---|---|---|---|---|"]
            for _, r in top.iterrows():
                lines.append(f"| {r['cell_type']} | {r['TF']} | {r['expected_mode']} | "
                             f"{_fmt(r['all_expected_empirical_p_scgpt'], 3)} / {_fmt(r['healthy_expected_empirical_p_scgpt'], 3)} | "
                             f"{_fmt(r['all_expected_empirical_p_celloracle'], 3)} / {_fmt(r['healthy_expected_empirical_p_celloracle'], 3)} |")
    lines += ["", "## Limitations",
              "- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among "
              "~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not "
              "beat simple baselines at predicting perturbation effects, so this is a second, differently built "
              "model view, not stronger evidence.",
              "- The score lives in embedding space, not gene space; it cannot say which genes would change.",
              "- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not "
              "matched on expression.",
              "- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency "
              "under the same selection, not independent replication."]
    (out / "scgpt_decision_log.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def summarize(results_dir, perturbation_dir=None, failed=()):
    out = Path(results_dir)
    vs_null = _read_all(out, "scgpt_vs_null_*.csv")
    runs = _read_all(out, "scgpt_run_summary_*.csv")
    if not vs_null.empty:
        for short in ("all", "healthy"):
            vs_null[f"{short}_expected_bh_all_types"] = _bh(vs_null[f"{short}_expected_empirical_p"])
        vs_null = vs_null.sort_values("all_expected_empirical_p")
    vs_null.to_csv(out / "scgpt_summary.csv", index=False)

    both = pd.DataFrame()
    co_path = Path(perturbation_dir) / "perturbation_summary.csv" if perturbation_dir else None
    if co_path is not None and co_path.is_file() and not vs_null.empty:
        both = compare(vs_null, pd.read_csv(co_path))
        both.to_csv(out / "scgpt_vs_celloracle.csv", index=False)
        rf.fig_model_agreement(both, out / "fig8b_scgpt_vs_celloracle.png")
    write_log(out, runs, vs_null, both, list(failed), perturbation_dir)
    print(f"[scgpt] summary: {len(vs_null)} hub rows -> {out / 'scgpt_summary.csv'}")
    return out / "scgpt_summary.csv"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--perturbation-dir", type=Path, default=None, help="CellOracle run to compare with")
    args = parser.parse_args()
    summarize(args.results_dir, args.perturbation_dir)


if __name__ == "__main__":
    main()
