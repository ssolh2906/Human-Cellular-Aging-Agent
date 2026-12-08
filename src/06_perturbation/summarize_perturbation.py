# HH
"""Combine per-cell-type CellOracle outputs into one hub-vs-null table and summary plots.

Run after run_celloracle.py has finished for every cell type:
  python src/06_perturbation/summarize_perturbation.py --results-dir analysis_results/perturbation_<stamp>

Writes to --results-dir:
  perturbation_summary.csv        one row per (cell type, hub TF); KO/OE counted once (pre-specified mode)
  perturbation_summary_null.png   hub pre-specified-mode cosines over each cell type's random-TF null
  perturbation_ko_vs_oe.png       KO vs OE cosine for hubs and null TFs (shows they mirror each other)
  perturbation_all_vs_healthy.png null percentile, all-donor vs healthy-only scoring
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def bh(pvalues):
    p = np.asarray(pvalues, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q = p[ok]
        order = np.argsort(q)
        ranked = q[order] * len(q) / np.arange(1, len(q) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        adjusted = np.empty_like(q)
        adjusted[order] = np.minimum(ranked, 1.0)
        out[ok] = adjusted
    return out


def read_all(results_dir, pattern):
    frames = [pd.read_csv(path) for path in sorted(results_dir.glob(pattern))]
    frames = [f for f in frames if not f.empty]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results-dir", type=Path, required=True)
    args = parser.parse_args()
    out = args.results_dir

    vs_null = read_all(out, "perturbation_vs_null_*.csv")
    scores = read_all(out, "perturbation_scores_*.csv")
    null = read_all(out, "perturbation_null_scores_*.csv")
    fits = read_all(out, "celloracle_fit_summary_*.csv")
    if vs_null.empty:
        raise SystemExit(f"No perturbation_vs_null_*.csv with rows in {out}; run run_celloracle.py first")

    for short in ("all", "healthy"):
        vs_null[f"{short}_expected_bh_all_types"] = bh(vs_null[f"{short}_expected_empirical_p"])
    vs_null["same_sign_all_and_healthy"] = (
        np.sign(vs_null["all_expected_cosine"]) == np.sign(vs_null["healthy_expected_cosine"]))
    vs_null = vs_null.sort_values("all_expected_empirical_p")
    vs_null.to_csv(out / "perturbation_summary.csv", index=False)

    # 1. Pre-specified-mode cosine over each cell type's null
    types = list(dict.fromkeys(vs_null["cell_type"]))
    fig, axes = plt.subplots(1, 2, figsize=(13, 0.9 * len(types) + 2.5), sharey=True)
    for ax, short, key in zip(axes, ("all", "healthy"), ("all_donor_reversal_cosine", "healthy_donor_reversal_cosine")):
        for y, ct in enumerate(types):
            cand = vs_null[vs_null["cell_type"] == ct]
            for mode, offset, color in (("knockout", -0.12, "#8d99ae"), ("overexpression", 0.12, "#bfc5cf")):
                vals = null.loc[(null["cell_type"] == ct) & (null["perturbation"] == mode), key].dropna()
                if len(vals):
                    ax.boxplot(vals, positions=[y + offset], vert=False, widths=0.2, whis=(5, 95),
                               showfliers=False, patch_artist=True,
                               boxprops=dict(facecolor=color, edgecolor=color), medianprops=dict(color="white"))
            for _, r in cand.iterrows():
                off = -0.12 if r["expected_mode"] == "knockout" else 0.12
                p = r[f"{short}_expected_empirical_p"]
                ax.scatter(r[f"{short}_expected_cosine"], y + off, s=40, zorder=3,
                           color="#d1495b" if np.isfinite(p) and p < 0.05 else "#2e86ab", edgecolor="black", lw=0.4)
                ax.annotate(r["TF"], (r[f"{short}_expected_cosine"], y + off), fontsize=7,
                            xytext=(3, 4), textcoords="offset points")
        ax.axvline(0, color="black", lw=0.6)
        ax.set_yticks(range(len(types)))
        ax.set_yticklabels(types)
        ax.set_xlabel("reversal cosine, pre-specified mode")
        ax.set_title(f"{'all donors' if short == 'all' else 'healthy donors only'}\n"
                     "boxes: random-TF null (5-95%), lower = KO, upper = OE; red: empirical p < 0.05", fontsize=9)
    fig.suptitle("Hub TFs vs random-TF null (exploratory CellOracle predictions)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "perturbation_summary_null.png", dpi=130)
    plt.close(fig)

    # 2. KO vs OE: shows that the two modes are close to mirror images
    fig, ax = plt.subplots(figsize=(6, 6))
    for frame, label, style in ((null, "random TFs", dict(s=10, color="#bfc5cf")),
                                (scores, "hub TFs", dict(s=35, color="#d1495b", edgecolor="black", lw=0.4))):
        if frame.empty:
            continue
        wide = frame.pivot_table(index=["cell_type", "TF"], columns="perturbation",
                                 values="all_donor_reversal_cosine").dropna()
        if {"knockout", "overexpression"} <= set(wide.columns):
            ax.scatter(wide["knockout"], wide["overexpression"], label=f"{label} (n={len(wide)})", **style)
            if label == "random TFs" and len(wide) > 2:
                r = np.corrcoef(wide["knockout"], wide["overexpression"])[0, 1]
                ax.text(0.02, 0.02, f"null r(KO, OE) = {r:.2f}", transform=ax.transAxes, fontsize=8)
    lim = ax.get_xlim()
    ax.plot(lim, [-lim[0], -lim[1]], color="black", lw=0.6, ls="--", label="perfect mirror")
    ax.axhline(0, color="grey", lw=0.4); ax.axvline(0, color="grey", lw=0.4)
    ax.set_xlabel("knockout reversal cosine (all donors)")
    ax.set_ylabel("over-expression reversal cosine (all donors)")
    ax.set_title("KO and OE are not independent evidence", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "perturbation_ko_vs_oe.png", dpi=130)
    plt.close(fig)

    # 3. All-donor vs healthy-only percentile
    fig, ax = plt.subplots(figsize=(6, 6))
    for ct in types:
        cand = vs_null[vs_null["cell_type"] == ct]
        ax.scatter(cand["all_expected_null_percentile"], cand["healthy_expected_null_percentile"], s=35, label=ct)
        for _, r in cand.iterrows():
            ax.annotate(r["TF"], (r["all_expected_null_percentile"], r["healthy_expected_null_percentile"]),
                        fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.axhline(50, color="grey", lw=0.5); ax.axvline(50, color="grey", lw=0.5)
    ax.set_xlim(-2, 102); ax.set_ylim(-2, 102)
    ax.set_xlabel("null percentile, all donors")
    ax.set_ylabel("null percentile, healthy donors only")
    ax.set_title("Pre-specified-mode reversal vs random-TF null", fontsize=10)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "perturbation_all_vs_healthy.png", dpi=130)
    plt.close(fig)

    cols = ["cell_type", "TF", "expected_mode", "all_expected_cosine", "all_expected_null_percentile",
            "all_expected_empirical_p", "all_expected_bh_all_types", "healthy_expected_cosine",
            "healthy_expected_null_percentile", "healthy_expected_empirical_p", "ko_oe_effect_correlation"]
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(vs_null[cols].round(3).to_string(index=False))
    if not fits.empty:
        print(fits[["cell_type", "n_genes", "n_hub_candidates", "n_simulated_candidates", "n_null_tfs"]].to_string(index=False))
    print(f"[done] {out / 'perturbation_summary.csv'} and 3 plots")


if __name__ == "__main__":
    main()
