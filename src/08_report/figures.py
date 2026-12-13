#ST
"""
Fixed-style report figures. Stage agents call these instead of drawing their own plots, so every run
produces the same figures with the same look. Functions take tables (DataFrames), not result folders,
and write one PNG each.

  import sys; sys.path.insert(0, "src/08_report")
  import figures as rf
  # donors of one tissue (or a list, or None = all) from data/broad/metadata.json, with the bubbletree young/old groups
  donors = rf.load_donors(tissue="heart", age_groups=rf.read_age_groups("<bubbletree results folder>"))
  rf.fig_donors(donors, "<results_dir>/fig1_donors.png")
  rf.fig_qc_cells(qc_summary, donors, "<results_dir>/fig2_qc_cells.png")
  rf.fig_celltype_composition(labels, donors, "<results_dir>/fig3_celltype_composition.png")
  rf.fig_volcano(de_table, "fibroblasts", "<results_dir>/fig4_volcano_fibroblasts.png")
  rf.fig_genes_by_age(values, donors, "fibroblasts", "<results_dir>/fig5_genes_fibroblasts.png")
  rf.fig_regulon_heatmap(hub_tfs, regulon_age_tests, "<results_dir>/fig6_regulon_heatmap.png")
  rf.fig_pseudotime_by_age(donor_check, "<results_dir>/fig7_pseudotime_by_age.png")
  rf.fig_perturbation_null(vs_null, null_scores, "fibroblasts", "<results_dir>/fig8_null_fibroblasts.png")
  rf.fig_model_agreement(scgpt_vs_celloracle, "<results_dir>/fig8b_scgpt_vs_celloracle.png")  # scgpt stage
  # F9: dot grid up to GRID_MAX_CANDIDATES (cell type, hub TF) pairs, bar funnel above that
  rf.fig_candidate_grid(hub_tfs, candidate_table, "<results_dir>/fig9_candidates.png")
  rf.fig_candidate_funnel(hub_tfs, perturbation_summary, candidate_table, "<results_dir>/fig9_funnel.png")
"""

# IMPORTS
import itertools
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # agents run headless
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import rankdata

PROJECT_ROOT = Path(__file__).resolve().parents[2]
METADATA_PATH = PROJECT_ROOT / "data" / "broad" / "metadata.json"

# Style: change it here, never inside a figure function
# The young/old split is not set here: the bubbletree stage chooses it per run and saves age_groups.csv
AGE_GROUPS_FILE = "age_groups.csv"
# metadata disease_status of healthy donors: heart says "normal", brain says "healthy"
HEALTHY = {"normal", "healthy"}
COLORS = {"healthy": "#257de0", "diseased": "#f47230", "kept": "#257de0",
          "doublets": "#888780", "qc_removed": "#d3d1c7", "other": "#b4b2a9",
          "fdr": "#ec4647", "nominal": "#257de0", "ns": "#c9c7bf", "null": "#c9c7bf", "hub": "#ec4647"}
ALPHA = 0.05  # p / padj cut used in every figure
NEAR_MISS = 0.10  # shortlist cut, same as the --near-miss default in prioritize_candidates.py
GRID_MAX_CANDIDATES = 32  # above this many hub pairs the F9 dot grid gets too wide; use the bar funnel
LFC_CUT = 0.5  # |log2FC| for a nominal DE hit, as in the de_markers stage
EXPECTED_MODE = {"up_with_age": "knockout", "down_with_age": "overexpression"}
MARKERS = {"healthy": "o", "diseased": "^"}
# Main cell types get fixed colors so they match across figures; the rest fold into "other"
CELL_TYPE_COLORS = {
    "cardiomyocytes": "#257de0",
    "fibroblasts": "#f47230",
    "endothelial cells": "#00b894",
    "endocardial cells": "#f2a600",
    "macrophages": "#ee7fac",
    "pericytes": "#6a4ce2",
}
DPI = 200


def _setup():
    sns.set_theme(style="whitegrid", context="paper", font_scale=1.1)
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.titleweight": "regular", "savefig.bbox": "tight"})


def _save(fig, out_path):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=DPI)
    plt.close(fig)
    return out_path


def _sample_key(value):
    """'1931', 1931 and 'Sample_1931' all become 'Sample_1931'."""
    value = str(value)
    return value if value.startswith("Sample_") else f"Sample_{value}"


def _donor_labels(donors):
    return [f"{int(a)}" for a in donors["age"]]


def _qualify(df, col="cell_type"):
    """In a multi-tissue run the same label can occur in two tissues; the perturbation runners then name a cell type
    "<tissue> <label>" (from its tissue-prefixed tag). Tables with a `tissue` column get the same names here, so
    merges between them match. Single-tissue tables are returned unchanged."""
    if "tissue" not in df or df["tissue"].nunique() < 2:
        return df
    return df.assign(**{col: df["tissue"].astype(str) + " " + df[col].astype(str)})


def _base_type(cell_type):
    """'heart endothelial cells' -> 'endothelial cells' when the plain label has a fixed color."""
    head, _, rest = str(cell_type).partition(" ")
    return rest if cell_type not in CELL_TYPE_COLORS and rest in CELL_TYPE_COLORS else cell_type


def _type_color(cell_type):
    return CELL_TYPE_COLORS.get(_base_type(cell_type), COLORS["other"])


def _type_order(cell_types):
    """Cell types with a fixed color first (in that order), the rest alphabetically."""
    rank = {c: i for i, c in enumerate(CELL_TYPE_COLORS)}
    return sorted(dict.fromkeys(cell_types), key=lambda c: (rank.get(_base_type(c), len(rank)), c))


def read_age_groups(folder):
    """The bubbletree stage's <folder>/age_groups.csv: one row per donor with sample and age_group."""
    return pd.read_csv(Path(folder) / AGE_GROUPS_FILE)


def load_donors(metadata_path=METADATA_PATH, tissue=None, exclude=(), age_groups=None):
    """One row per donor, sorted by age: sample, tissue, age, sex, disease_status, healthy, age_group.
    tissue: one tissue, a list of tissues, or None for all (the run scope decides which).
    age_groups: the bubbletree stage's table (read_age_groups); without it age_group is empty and
    figures draw no young/old line (fine before the bubbletree stage has run)."""
    rows = json.loads(Path(metadata_path).read_text(encoding="utf-8"))
    donors = pd.DataFrame(rows)
    if tissue:
        donors = donors[donors["tissue"].isin([tissue] if isinstance(tissue, str) else list(tissue))]
    donors = donors.assign(sample=donors["sample_id"].map(_sample_key),
                           age=donors["age"].astype(float))
    donors = donors[~donors["sample"].isin([_sample_key(s) for s in exclude])]
    donors["healthy"] = donors["disease_status"].isin(HEALTHY)
    donors["age_group"] = None
    donors["age_cut"] = np.nan
    if age_groups is not None:
        keep = ["sample", "age_group"] + (["age_cut"] if "age_cut" in age_groups else [])
        groups = age_groups.assign(sample=age_groups["sample"].map(_sample_key))[keep]
        donors = donors.drop(columns=keep[1:]).merge(groups, on="sample", how="left")
    cols = ["sample", "tissue", "age", "sex", "disease_status", "healthy", "age_group", "age_cut"]
    return donors[cols].sort_values("age").reset_index(drop=True)


def _age_cut(df):
    """The young/old line as (x, label). Uses the bubbletree stage's age_cut when given; otherwise
    halfway between the oldest young and the youngest old donor in df. None when there are no
    groups or they overlap in age (then no single line describes them)."""
    if "age_group" not in df:
        return None
    young = df.loc[df["age_group"] == "young", "age"]
    old = df.loc[df["age_group"] == "old", "age"]
    if young.empty or old.empty or young.max() >= old.min():
        return None
    cut = df["age_cut"].dropna().unique() if "age_cut" in df else []
    if len(cut) == 1 and young.max() < cut[0] <= old.min():
        return float(cut[0]), f"young < {cut[0]:g} | old ≥ {cut[0]:g}"
    return (young.max() + old.min()) / 2, f"young ≤ {young.max():g} | old ≥ {old.min():g}"


def _draw_cut(ax, cut, label=True):
    """cut: the result of _age_cut, computed once from all donors so every panel shares one line."""
    if cut is None:
        return
    x, text = cut
    ax.axvline(x, color="0.4", linestyle="--", linewidth=1)
    if label:
        ax.text(x + 0.8, 0.97, text, transform=ax.get_xaxis_transform(), fontsize=8, color="0.3", va="top")


def _disease_short(status):
    return "healthy" if status in HEALTHY else status.replace("dilated cardiomyopathy", "DCM").replace(", ", " + ")


def fig_donors(donors, out_path):
    """F1: donor ages, one row per disease status, with the young/old cut. Shows that age and disease overlap."""
    _setup()
    rows = donors.assign(status=donors["disease_status"].map(_disease_short))
    # Healthy on top, then diseased groups by size
    order = ["healthy"] + [s for s in rows["status"].value_counts().index if s != "healthy"]
    ypos = {s: len(order) - 1 - i for i, s in enumerate(order)}
    fig, ax = plt.subplots(figsize=(7, 0.55 * len(order) + 1.4))
    for status in order:
        part = rows[rows["status"] == status]
        kind = "healthy" if status == "healthy" else "diseased"
        ax.scatter(part["age"], [ypos[status]] * len(part), s=70, marker=MARKERS[kind],
                   color=COLORS[kind], edgecolor="white", linewidth=1, zorder=3)
    _draw_cut(ax, _age_cut(donors))
    # Outside the axes, so it never covers points whatever rows the disease statuses give
    handles = [plt.Line2D([], [], linestyle="", marker=MARKERS[k], markersize=8, color=COLORS[k],
                          markeredgecolor="white", label=k) for k in ("healthy", "diseased")]
    ax.legend(handles=handles, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    ax.set_yticks(list(ypos.values()), list(ypos.keys()))
    ax.set_ylim(-0.6, len(order) - 0.3)
    ax.set_xlabel("donor age (years)")
    ax.set_ylabel("")
    tissues = ", ".join(sorted(donors["tissue"].dropna().unique())) if "tissue" in donors else ""
    ax.set_title(f"{tissues.capitalize() or 'All'} donors (n = {len(donors)}): "
                 f"{donors['healthy'].sum()} healthy, {(~donors['healthy']).sum()} diseased")
    return _save(fig, out_path)


def fig_qc_cells(qc_summary, donors, out_path):
    """F2: cells per sample before and after QC, split into kept, doublets and other QC removals.
    qc_summary: one row per sample with sample, cells_before, cells_after, doublets_removed."""
    _setup()
    # qc_summary.csv carries its own age column; take age from donors so the merge does not clash
    qc = qc_summary.drop(columns=["age"], errors="ignore").assign(sample=qc_summary["sample"].map(_sample_key))
    qc = donors[["sample", "age"]].merge(qc, on="sample", how="inner").sort_values("age")
    doublets = qc["doublets_removed"].fillna(0)
    other = (qc["cells_before"] - qc["cells_after"] - doublets).clip(lower=0)
    x = range(len(qc))
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    ax.bar(x, qc["cells_after"], color=COLORS["kept"], label="kept", width=0.7)
    ax.bar(x, doublets, bottom=qc["cells_after"], color=COLORS["doublets"], label="doublets removed", width=0.7)
    ax.bar(x, other, bottom=qc["cells_after"] + doublets, color=COLORS["qc_removed"],
           label="other QC removed", width=0.7)
    # Removals can be a few cells per sample (pre-filtered data), too thin to see as a bar: print the count
    removed = qc["cells_before"] - qc["cells_after"]
    for xi, top, n in zip(x, qc["cells_before"], removed):
        if n > 0:
            ax.text(xi, top, f"−{int(n):,}", ha="center", va="bottom", fontsize=7, color="0.35")
    ax.set_xticks(list(x), _donor_labels(qc))
    ax.set_xlabel("donor age (years)")
    ax.set_ylabel("cells")
    ax.set_title(f"Cells per sample: {int(qc['cells_after'].sum()):,} kept "
                 f"of {int(qc['cells_before'].sum()):,}")
    # Headroom so the legend never covers the tallest bar or its count
    ax.set_ylim(0, qc["cells_before"].max() * 1.25)
    ax.legend(frameon=False, ncols=3, loc="upper left", fontsize=8)
    ax.grid(axis="x", visible=False)
    return _save(fig, out_path)


def fig_celltype_composition(labels, donors, out_path):
    """F3: share of each cell type per donor, ordered by age. labels: one row per bubble with
    sample, cell_type, n_cells (the de_markers stage's celltype_labels.csv)."""
    _setup()
    lab = labels.assign(sample=labels["sample"].map(_sample_key))
    lab["group"] = lab["cell_type"].where(lab["cell_type"].isin(CELL_TYPE_COLORS), "other")
    table = lab.pivot_table(index="sample", columns="group", values="n_cells", aggfunc="sum", fill_value=0)
    order = donors[donors["sample"].isin(table.index)]
    share = table.loc[order["sample"]].div(table.loc[order["sample"]].sum(axis=1), axis=0) * 100
    groups = [g for g in [*CELL_TYPE_COLORS, "other"] if g in share.columns]
    colors = {**CELL_TYPE_COLORS, "other": COLORS["other"]}
    fig, ax = plt.subplots(figsize=(8, 3.6))
    bottom = pd.Series(0.0, index=share.index)
    x = range(len(share))
    for g in groups:
        ax.bar(x, share[g], bottom=bottom, color=colors[g], label=g, width=0.75,
               edgecolor="white", linewidth=0.6)
        bottom += share[g]
    ax.set_xticks(list(x), _donor_labels(order))
    # Mark the young/old boundary between bars (bars are in age order, so it is one gap)
    if _age_cut(order) is not None:
        n_young = int((order["age_group"] == "young").sum())
        ax.axvline(n_young - 0.5, color="0.3", linestyle="--", linewidth=1)
    ax.set_xlabel("donor age (years)")
    ax.set_ylabel("% of cells")
    ax.set_ylim(0, 100)
    ax.set_title("Cell type composition per donor")
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    ax.grid(axis="x", visible=False)
    return _save(fig, out_path)


def _status_scatter(ax, df, x, y, size=55):
    """Healthy circles, diseased triangles: the donor-level point style shared by F5 and F7."""
    for kind, healthy in (("healthy", True), ("diseased", False)):
        part = df[df["healthy"] == healthy]
        ax.scatter(part[x], part[y], s=size, marker=MARKERS[kind], color=COLORS[kind],
                   edgecolor="white", linewidth=0.8, zorder=3, label=kind)


def _fmt_p(p):
    return "p<0.001" if p < 0.001 else f"p={p:.3f}" if p < 0.01 else f"p={p:.2f}"


def _hub_pairs(hub_tfs):
    """hub_tfs.csv has one row per (TF, cell type) in `cell_types`; `all_hub_cell_types` repeats the TF's
    other cell types, so counting that column double-counts."""
    pairs = hub_tfs.rename(columns={"cell_types": "cell_type"})
    return _qualify(pairs)[["TF", "cell_type"]].drop_duplicates()


def _spearman_perm(x, y, max_exact=8, n_perm=100_000, seed=0):
    """Spearman rho with a two-sided permutation p: exact up to max_exact donors, else n_perm random
    permutations. Same rule as the pseudotime stage, so titles match its CSV; scipy's t-approximation is
    off with 5-6 donors."""
    rx, ry = rankdata(x), rankdata(y)
    rx, ry = rx - rx.mean(), ry - ry.mean()
    rho = rx @ ry / np.sqrt((rx @ rx) * (ry @ ry))
    n = len(rx)
    if n <= max_exact:
        perms = np.array(list(itertools.permutations(range(n))))
    else:
        perms = np.random.default_rng(seed).random((n_perm, n)).argsort(axis=1)
    null = ry[perms] @ rx / np.sqrt((rx @ rx) * (ry @ ry))
    hits = (np.abs(null) >= abs(rho) - 1e-12).sum()
    # Random permutations count the observed order once (+1), so p is never 0
    p = hits / len(perms) if n <= max_exact else (hits + 1) / (n_perm + 1)
    return rho, p


def _rho_label(df, x, y):
    """Spearman over donors, for all and healthy-only; descriptive, printed in the panel title."""
    out = []
    for name, part in (("all", df), ("healthy", df[df["healthy"]])):
        if len(part) >= 3 and part[y].nunique() > 1:
            rho, p = _spearman_perm(part[x].to_numpy(), part[y].to_numpy())
            out.append(f"{name} ρ={rho:.2f} ({_fmt_p(p)})")
    return ", ".join(out)


def _grid(n, ncols=3, size=(3.3, 2.8)):
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, min(n, ncols), figsize=(size[0] * min(n, ncols), size[1] * nrows),
                             squeeze=False)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    return fig, axes.flat


def fig_volcano(de, cell_type, out_path, lfc="log2FoldChange", pvalue="pvalue", padj="padj",
                symbol="symbol", n_labels=10):
    """F4: volcano for one cell type, old vs young. Red = padj < 0.05, blue = nominal hit (p < 0.05 and
    |log2FC| >= 0.5), gray = rest. Column names default to PyDESeq2's results_df plus a symbol column."""
    _setup()
    d = de[[symbol, lfc, pvalue, padj]].dropna(subset=[lfc, pvalue]).copy()
    d["nlp"] = -np.log10(d[pvalue].clip(lower=1e-300))
    fdr = d[padj] < ALPHA
    nominal = ~fdr & (d[pvalue] < ALPHA) & (d[lfc].abs() >= LFC_CUT)
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    for mask, key, label, s in ((~fdr & ~nominal, "ns", "other", 6),
                                (nominal, "nominal", f"p<{ALPHA}, |LFC|≥{LFC_CUT} ({nominal.sum()})", 12),
                                (fdr, "fdr", f"padj<{ALPHA} ({fdr.sum()})", 22)):
        ax.scatter(d.loc[mask, lfc], d.loc[mask, "nlp"], s=s, color=COLORS[key], label=label,
                   linewidth=0, zorder=3 if key != "ns" else 2)
    ax.axhline(-np.log10(ALPHA), color="0.5", linestyle=":", linewidth=0.8)
    for xv in (-LFC_CUT, LFC_CUT):
        ax.axvline(xv, color="0.5", linestyle=":", linewidth=0.8)
    # Label FDR hits first, then the strongest nominal hits
    top = pd.concat([d[fdr].nsmallest(n_labels, pvalue), d[nominal].nsmallest(n_labels, pvalue)]).head(n_labels)
    for _, row in top.iterrows():
        ax.annotate(row[symbol], (row[lfc], row["nlp"]), xytext=(3, 2), textcoords="offset points", fontsize=7)
    lim = min(max(d[lfc].abs().quantile(0.999), 1.5), 6)
    ax.set_xlim(-lim * 1.1, lim * 1.1)
    ax.set_xlabel("log2 fold change (old / young)")
    ax.set_ylabel("-log10 p")
    ax.set_title(f"{cell_type}: old vs young ({len(d):,} genes)")
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    return _save(fig, out_path)


def fig_genes_by_age(values, donors, cell_type, out_path, ylabel="CPM"):
    """F5: one panel per gene, one point per donor, expression vs age. values: long table with
    sample, gene, value (e.g. pseudobulk CPM of that cell type). Shows the unit is the donor."""
    _setup()
    v = values.assign(sample=values["sample"].map(_sample_key))
    v = v.merge(donors[["sample", "age", "healthy", "age_group"]], on="sample", how="inner")
    cut = _age_cut(donors)
    genes = list(dict.fromkeys(v["gene"]))
    fig, axes = _grid(len(genes))
    for ax, gene in zip(axes, genes):
        part = v[v["gene"] == gene]
        _status_scatter(ax, part, "age", "value")
        _draw_cut(ax, cut, label=False)
        ax.set_title(f"{gene}\n{_rho_label(part, 'age', 'value')}", fontsize=8)
        ax.set_xlabel("age")
        ax.set_ylabel(ylabel)
    axes[0].legend(frameon=False, fontsize=7)
    fig.suptitle(f"{cell_type}: top genes, one point per donor", y=1.0)
    fig.tight_layout()
    return _save(fig, out_path)


def fig_regulon_heatmap(hub_tfs, regulon_tests, out_path, rho_all="spearman_rho_all",
                        rho_healthy="spearman_rho_healthy", p_all="spearman_p_all"):
    """F6: hub TF x cell type, Spearman rho of donor-mean regulon activity with age, all donors and
    healthy only side by side. Blank = not a hub there; * = p < 0.05 (all donors)."""
    _setup()
    pairs = _hub_pairs(hub_tfs)
    tests = _qualify(regulon_tests.rename(columns={"tf": "TF"}))
    d = pairs.merge(tests[["cell_type", "TF", rho_all, rho_healthy, p_all]], on=["cell_type", "TF"], how="left")
    tf_order = d.groupby("TF")[rho_all].apply(lambda s: s.abs().max()).sort_values(ascending=False).index
    ct_order = _type_order(d["cell_type"])
    fig, axes = plt.subplots(1, 2, figsize=(0.62 * len(ct_order) * 2 + 3, 0.26 * len(tf_order) + 1.8),
                             sharey=True)
    for ax, col, title in ((axes[0], rho_all, "all donors"), (axes[1], rho_healthy, "healthy only")):
        grid = d.pivot_table(index="TF", columns="cell_type", values=col).reindex(index=tf_order, columns=ct_order)
        star = d.pivot_table(index="TF", columns="cell_type", values=p_all).reindex(index=tf_order, columns=ct_order)
        annot = grid.map(lambda v: "" if pd.isna(v) else f"{v:.1f}")
        if col == rho_all:
            annot = annot + star.map(lambda p: "*" if pd.notna(p) and p < ALPHA else "")
        sns.heatmap(grid, ax=ax, cmap="RdBu_r", vmin=-1, vmax=1, center=0, annot=annot, fmt="",
                    annot_kws={"fontsize": 7}, linewidths=1, linecolor="white",
                    cbar=col == rho_healthy, cbar_kws={"label": "Spearman ρ with age", "shrink": 0.6})
        ax.set_title(title)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.grid(False)  # whitegrid lines would show through the blank (non-hub) cells
        ax.tick_params(axis="x", rotation=40)
        for t in ax.get_xticklabels():
            t.set_ha("right")
    fig.suptitle("Hub TF regulon activity vs age (red = up with age; * p<0.05, all donors)")
    fig.tight_layout()
    return _save(fig, out_path)


def fig_pseudotime_by_age(donor_check, out_path, value="mean_pseudotime", age_groups=None):
    """F7: donor mean pseudotime vs age, one panel per cell type. donor_check: the pseudotime stage's
    pseudotime_donor_check.csv. age_groups (read_age_groups): gives the bubbletree age_cut for the
    young/old line; without it the line sits halfway between the groups. The root donor was picked
    by age, so this is descriptive only."""
    _setup()
    d = donor_check.copy()
    d["healthy"] = d["healthy"].astype(str).str.lower() == "true"
    # One line for all panels, from every donor in the table (a panel may lack some donors)
    donors = d.drop_duplicates("sample")[["sample", "age", "age_group"]]
    if age_groups is not None and "age_cut" in age_groups:
        # Only this table's donors: in a multi-tissue run each tissue may have its own cut
        ag = age_groups.assign(sample=age_groups["sample"].map(_sample_key))
        cuts = ag.loc[ag["sample"].isin(donors["sample"].map(_sample_key)), "age_cut"].dropna().unique()
        donors = donors.assign(age_cut=cuts[0] if len(cuts) == 1 else np.nan)
    cut = _age_cut(donors)
    # The pseudotime stage writes file-safe tags (endocardial_cells); match the labels used elsewhere
    d["cell_type"] = d["cell_type"].str.replace("_", " ")
    types = _type_order(d["cell_type"])
    fig, axes = _grid(len(types))
    for ax, ct in zip(axes, types):
        part = d[d["cell_type"] == ct]
        _status_scatter(ax, part, "age", value)
        _draw_cut(ax, cut, label=False)
        ax.set_title(f"{ct}\n{_rho_label(part, 'age', value)}", fontsize=8)
        ax.set_xlabel("age")
        ax.set_ylabel("mean pseudotime")
    axes[0].legend(frameon=False, fontsize=7)
    fig.suptitle("Donor mean pseudotime vs age (descriptive; root = youngest healthy donor)", y=1.0)
    fig.tight_layout()
    return _save(fig, out_path)


def fig_perturbation_null(vs_null, null_scores, cell_type, out_path):
    """F8: one row per hub TF, in its pre-specified mode only (KO and OE mirror each other, so each TF is
    shown once). Gray band = 5-95% of random TFs in the same mode, tick = their median, red dot = the hub.
    Panels: all donors, healthy only. vs_null / null_scores: perturbation_vs_null_<tag>.csv and
    perturbation_null_scores_<tag>.csv."""
    _setup()
    hubs = vs_null
    if "cell_type" in vs_null:
        # Accept the label ("endocardial cells") or the file tag ("endocardial_cells")
        hubs = vs_null[vs_null["cell_type"].str.replace("_", " ") == cell_type.replace("_", " ")]
        cell_type = cell_type.replace("_", " ")
    hubs = hubs.sort_values("all_expected_cosine").reset_index(drop=True)
    scores = (("all_donor_reversal_cosine", "all_expected_cosine", "all_expected_empirical_p", "all donors"),
              ("healthy_donor_reversal_cosine", "healthy_expected_cosine", "healthy_expected_empirical_p",
               "healthy only"))
    fig, axes = plt.subplots(1, 2, figsize=(9, 0.38 * len(hubs) + 1.6), sharey=True)
    for ax, (null_col, cos_col, p_col, label) in zip(axes, scores):
        for y, r in hubs.iterrows():
            null = null_scores.loc[null_scores["perturbation"] == r["expected_mode"], null_col].dropna()
            lo, mid, hi = null.quantile([0.05, 0.5, 0.95])
            ax.plot([lo, hi], [y, y], color=COLORS["null"], linewidth=6, solid_capstyle="butt", zorder=1)
            ax.plot([mid, mid], [y - 0.25, y + 0.25], color="0.45", linewidth=1, zorder=2)
            strong = r[p_col] < ALPHA
            ax.scatter(r[cos_col], y, s=40, color=COLORS["hub"] if strong else "white",
                       edgecolor=COLORS["hub"], linewidth=1.2, zorder=3)
            # p value just outside the panel's right edge, so it never sits on a point
            ax.text(1.01, y, _fmt_p(r[p_col]), transform=ax.get_yaxis_transform(), clip_on=False,
                    ha="left", va="center", fontsize=7, color=COLORS["hub"] if strong else "0.4")
        ax.axvline(0, color="0.2", linewidth=0.6)
        ax.set_title(label)
        ax.set_xlabel("reversal cosine (shift vs young − old)")
        ax.grid(axis="y", visible=False)
    mode_short = {"knockout": "KO", "overexpression": "OE"}
    axes[0].set_yticks(range(len(hubs)), [f"{t} ({mode_short.get(m, m)})"
                                          for t, m in zip(hubs["TF"], hubs["expected_mode"])])
    fig.suptitle(f"{cell_type}: hub TFs vs random TFs (gray = 5–95% of random TFs; filled = p<{ALPHA})")
    fig.tight_layout()
    return _save(fig, out_path)


def fig_candidate_funnel(hub_tfs, perturbation_summary, candidate_table, out_path):
    """F9: how many (cell type, TF) candidates survive each step, from GRN hubs to BH-corrected hits."""
    _setup()
    n_hubs = len(_hub_pairs(hub_tfs))
    steps = [
        ("GRN hub TFs", n_hubs),
        ("simulated (CellOracle)", len(perturbation_summary)),
        (f"beat random TFs, p<{ALPHA} (all donors)", int((candidate_table["all_expected_empirical_p"] < ALPHA).sum())),
        (f"shortlisted, p<{NEAR_MISS:.2f} (both scorings)", int(candidate_table["shortlist"].astype(bool).sum())),
        (f"pass BH q<{ALPHA}", int(candidate_table["passes_bh"].astype(bool).sum())),
    ]
    labels, counts = zip(*steps)
    fig, ax = plt.subplots(figsize=(6.5, 2.8))
    y = range(len(steps))[::-1]
    colors = [COLORS["kept"]] * (len(steps) - 1) + [COLORS["fdr"]]
    ax.barh(list(y), counts, color=colors, height=0.6)
    for yi, c in zip(y, counts):
        ax.text(c + max(counts) * 0.01, yi, str(c), va="center", fontsize=9)
    ax.set_yticks(list(y), labels)
    ax.set_xlim(0, max(counts) * 1.12)
    ax.set_xlabel("(cell type, TF) candidates")
    ax.set_title("From hub TFs to bench candidates")
    ax.grid(axis="y", visible=False)
    return _save(fig, out_path)


def fig_candidate_grid(hub_tfs, candidate_table, out_path):
    """F9 (dot grid): one column per (cell type, hub TF), one row per step. A filled dot means the candidate
    passed that step, so the filled area narrows like a funnel. Steps are nested, unlike the bar funnel's
    all-donor bar. Only for up to GRID_MAX_CANDIDATES hub pairs; use fig_candidate_funnel above that."""
    pairs = _hub_pairs(hub_tfs)
    if len(pairs) > GRID_MAX_CANDIDATES:
        raise ValueError(f"{len(pairs)} hub pairs > {GRID_MAX_CANDIDATES}: use fig_candidate_funnel instead")
    _setup()
    d = pairs.merge(candidate_table, on=["cell_type", "TF"], how="left")
    simulated = d["all_expected_empirical_p"].notna()
    steps = [
        ("GRN hub TFs", pd.Series(True, index=d.index)),
        ("simulated (CellOracle)", simulated),
        (f"p<{NEAR_MISS:.2f}, both scorings", simulated & d["shortlist"].fillna(False).astype(bool)),
        (f"p<{ALPHA}, both scorings", simulated & d["beats_null_both"].fillna(False).astype(bool)),
        (f"BH q<{ALPHA}, both scorings", simulated & d["passes_bh"].fillna(False).astype(bool)),
    ]
    # Survivors first, then the worse of the two p values, so the filled dots stay on the left
    depth = sum(mask.astype(int) for _, mask in steps)
    worst = np.fmax(d["all_expected_empirical_p"], d["healthy_expected_empirical_p"]).fillna(np.inf)
    order = np.lexsort((d["TF"].values, worst.values, -depth.values))
    d = d.iloc[order].reset_index(drop=True)
    steps = [(label, mask.iloc[order].reset_index(drop=True)) for label, mask in steps]
    color = d["cell_type"].map(_type_color)

    n = len(d)
    named = steps[2][1]  # label the shortlist columns
    fig, ax = plt.subplots(figsize=(max(5.0, 0.28 * n + 3.0), 3.4))
    for row, (label, mask) in enumerate(steps):
        y = len(steps) - 1 - row
        ax.scatter(np.flatnonzero(mask), [y] * int(mask.sum()), s=60, c=color[mask], zorder=3)
        ax.scatter(np.flatnonzero(~mask), [y] * int((~mask).sum()), s=60, facecolor="none",
                   edgecolor=COLORS["qc_removed"], linewidth=0.8, zorder=2)
        ax.text(n + 0.1, y, str(int(mask.sum())), va="center", fontsize=10)
    mode = {"knockout": "KO", "overexpression": "OE"}
    for x in np.flatnonzero(named):
        ax.text(x, -0.7, f"{d.at[x, 'TF']} ({mode.get(d.at[x, 'expected_mode'], '')})", rotation=90,
                ha="center", va="top", fontsize=8.5)
    ax.set_yticks(range(len(steps)), [label for label, _ in steps][::-1])
    ax.set_xticks([])
    ax.set_xlim(-0.8, n + 1.0)
    ax.set_ylim(-0.5 - (2.0 if named.any() else 0), len(steps) - 0.5)
    ax.grid(False)
    for side in ["bottom", "left"]:
        ax.spines[side].set_visible(False)
    handles = [plt.Line2D([], [], marker="o", linestyle="", color=_type_color(c), label=c)
               for c in _type_order(d["cell_type"])]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=8.5)
    ax.set_title("From hub TFs to bench candidates (one dot per cell type, TF)")
    return _save(fig, out_path)


def fig_model_agreement(both, out_path):
    """F8b: each hub's null percentile (pre-specified mode, all donors) in CellOracle vs scGPT. both: the scgpt
    stage's scgpt_vs_celloracle.csv. Top-right = beats most random TFs in both models; the two models share
    hubs and donors, so agreement is consistency, not replication."""
    _setup()
    x, y = "all_expected_null_percentile_celloracle", "all_expected_null_percentile_scgpt"
    d = both.dropna(subset=[x, y])
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    for ct, part in d.groupby("cell_type"):
        ax.scatter(part[x], part[y], s=40, color=_type_color(ct), label=ct,
                   edgecolor="white", linewidth=0.6, zorder=3)
    # Name the hubs that beat 90% of random TFs in either model
    for _, r in d[(d[x] >= 90) | (d[y] >= 90)].iterrows():
        ax.annotate(r["TF"], (r[x], r[y]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    for v in (50, 90):
        ax.axvline(v, color="0.6" if v == 50 else "0.35", linestyle=":" if v == 50 else "--", linewidth=0.8)
        ax.axhline(v, color="0.6" if v == 50 else "0.35", linestyle=":" if v == 50 else "--", linewidth=0.8)
    ax.set_xlim(-2, 102)
    ax.set_ylim(-2, 102)
    ax.set_xlabel("CellOracle: % of random TFs beaten")
    ax.set_ylabel("scGPT: % of random TFs beaten")
    rho = d[x].corr(d[y], method="spearman") if len(d) > 2 else float("nan")
    ax.set_title(f"Hub TFs in two perturbation models (n = {len(d)}, Spearman ρ = {rho:.2f})", fontsize=10)
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    return _save(fig, out_path)
