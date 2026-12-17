#ST
# Agent-generated final script for stage 'grn', run 20261210_053940.
# Results: analysis_results/grn_20261210_053940
# Run from the project root: python src/04_grn/pipeline/grn_20261210_053940.py

#!/usr/bin/env python
"""SCENIC stage (heart only): matrices per cell type -> run_scenic.py (.venv-scenic) -> regulon age tests, hub TFs, figure.
Run from the project root in the main env."""
import json, os, re, subprocess, sys
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests

OUT = "analysis_results/grn_20261210_053940"
DE = "analysis_results/de_markers_20261210_053159"
BT = "analysis_results/bubbletree_20261210_053010"
SEED = 0
CELL_TYPES = ["cardiomyocytes", "fibroblasts", "endocardial cells", "macrophages", "pericytes"]
SEED2_TYPE = "fibroblasts"        # re-run with seed 1 as a stability check
os.makedirs(f"{OUT}/scenic_input", exist_ok=True)

tag = lambda c: re.sub(r"[^a-z0-9]+", "_", c.lower()).strip("_")

# ---- metadata / design
md = pd.DataFrame(json.load(open("data/broad/metadata.json")))
md["sample"] = "Sample_" + md.sample_id.astype(str); md["age"] = md.age.astype(float)
ag = pd.read_csv(f"{BT}/age_groups.csv")
heart = md[md.tissue == "heart"].merge(ag[["sample", "age_group"]], on="sample").set_index("sample")
ages, grp = heart.age, heart.age_group
healthy = heart.disease_status == "normal"
am = pd.read_csv(f"{DE}/age_markers.csv")
markers_sym = set(am.symbol)
tfs = [l.strip() for l in open("data/scenic/allTFs_hg38.txt") if l.strip()]; tfset = set(tfs)

ad = {s: sc.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad") for s in heart.index}
cnt = pd.concat([a.obs.cell_type.value_counts().rename(s) for s, a in ad.items()], axis=1).fillna(0).astype(int).T


def build(ct, min_frac=0.10, tf_frac=0.05):
    rng = np.random.default_rng(SEED)
    d = cnt[ct][cnt[ct] >= 20]
    cap = int(max(200, np.floor(d.quantile(.25))))
    blocks, n_used = [], {}
    for s in d.index:
        a = ad[s]; idx = np.where(a.obs.cell_type.values == ct)[0]
        if len(idx) > cap: idx = np.sort(rng.choice(idx, cap, replace=False))
        sub = a[idx]
        symv = sub.var["symbol"].astype(str).values
        keep = ~pd.Series(symv).str.startswith("ENSG").values
        X = sub.X[:, np.where(keep)[0]]; X = X.toarray() if sp.issparse(X) else np.asarray(X)
        df = pd.DataFrame(X, columns=symv[keep], index=[f"{s}_{b}" for b in sub.obs_names])
        if df.columns.duplicated().any(): df = df.T.groupby(level=0).sum().T
        blocks.append(df); n_used[s] = len(idx)
    M = pd.concat(blocks, axis=0, sort=False).fillna(0).astype("float32")
    frac = (M > 0).mean()
    keep = (frac >= min_frac) | M.columns.isin(markers_sym) | (M.columns.isin(tfset) & (frac >= tf_frac))
    M = M.loc[:, keep]
    cs = pd.DataFrame({"cell": M.index, "sample": ["_".join(i.split("_")[:2]) for i in M.index]})
    return M, cs, cap, n_used


def run_scenic(ct, seed, name):
    log = open(f"{OUT}/scenic_{name}.log", "a")
    subprocess.run([".venv-scenic/bin/python", "src/04_grn/run_scenic.py", "--expr", f"{OUT}/scenic_input/{tag(ct)}.parquet",
                    "--name", name, "--out", OUT, "--seed", str(seed), "--workers", "8"], stdout=log, stderr=subprocess.STDOUT, check=True)


summary = []
for ct in CELL_TYPES:
    M, cs, cap, nu = build(ct)
    M.to_parquet(f"{OUT}/scenic_input/{tag(ct)}.parquet"); cs.to_csv(f"{OUT}/scenic_input/{tag(ct)}_cells.csv", index=False)
    print(ct, M.shape, "cap", cap, "ratio", max(nu.values()) / min(nu.values()))
    summary.append((ct, M.shape[0], M.shape[1], cap, round(max(nu.values()) / min(nu.values()), 2)))
    run_scenic(ct, SEED, tag(ct))
pd.DataFrame(summary, columns=["cell_type", "cells", "genes", "cap", "max_min_ratio"]).to_csv(f"{OUT}/grn_summary.csv", index=False)
run_scenic(SEED2_TYPE, 1, tag(SEED2_TYPE) + "_seed1")


# ---- analysis
def bh(p):
    p = np.array(p, float); out = np.full(len(p), np.nan); ok = ~np.isnan(p)
    if ok.sum(): out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def ct_markers(ct):
    m = am[am.cell_types.fillna("").apply(lambda s: ct in s.split(";"))]
    return set(m[m.direction == "up"].symbol), set(m[m.direction == "down"].symbol)


def analyze(ct):
    t = tag(ct)
    reg = pd.read_csv(f"{OUT}/regulons_{t}.csv"); au = pd.read_parquet(f"{OUT}/aucell_{t}.parquet")
    cs = pd.read_csv(f"{OUT}/scenic_input/{t}_cells.csv").set_index("cell")
    reg = reg[reg.n_targets >= 10]
    au = au[reg.regulon]; au["sample"] = cs.loc[au.index, "sample"].values
    don = au.groupby("sample").mean()
    long = don.reset_index().melt(id_vars="sample", var_name="regulon", value_name="mean_aucell")
    long["cell_type"] = ct; long["tf"] = long.regulon.str.replace(r"\(.\)$", "", regex=True)
    long["n_cells"] = long["sample"].map(au.groupby("sample").size())
    for c in ["age", "age_group", "disease_status", "sex"]: long[c] = long["sample"].map(heart[c])
    rows = []
    for r in don.columns:
        row = {"cell_type": ct, "regulon": r, "tf": re.sub(r"\(.\)$", "", r)}
        for lab, mask in [("all", pd.Series(True, index=don.index)), ("healthy", healthy.reindex(don.index))]:
            d = don.index[mask.values]
            y = don.loc[[s for s in d if grp[s] == "young"], r]; o = don.loc[[s for s in d if grp[s] == "old"], r]
            row[f"n_young_{lab}"] = len(y); row[f"n_old_{lab}"] = len(o)
            row[f"mean_young_{lab}"] = y.mean(); row[f"mean_old_{lab}"] = o.mean(); row[f"diff_old_minus_young_{lab}"] = o.mean() - y.mean()
            row[f"t_p_{lab}"] = stats.ttest_ind(o, y, equal_var=False).pvalue if len(y) >= 2 and len(o) >= 2 else np.nan
            row[f"mwu_p_{lab}"] = stats.mannwhitneyu(o, y).pvalue if len(y) >= 2 and len(o) >= 2 else np.nan
            rho, p = stats.spearmanr(ages[d], don.loc[d, r]); row[f"spearman_rho_{lab}"] = rho; row[f"spearman_p_{lab}"] = p
        rows.append(row)
    T = pd.DataFrame(rows)
    for lab in ["all", "healthy"]:
        T[f"t_padj_{lab}"] = bh(T[f"t_p_{lab}"]); T[f"spearman_padj_{lab}"] = bh(T[f"spearman_p_{lab}"])
    universe = set(pd.read_parquet(f"{OUT}/scenic_input/{t}.parquet").columns)
    up, down = ct_markers(ct); up &= universe; down &= universe; mk = up | down
    allup = set(am[am.direction == "up"].symbol) & universe; alldown = set(am[am.direction == "down"].symbol) & universe
    ov = []
    for _, g in reg.iterrows():
        tg = set(g.targets.split(";")) & universe
        nu_, nd = len(tg & up), len(tg & down); k = nu_ + nd
        c = len(mk) - k; d_ = len(universe) - len(tg) - c
        p = stats.fisher_exact([[k, len(tg) - k], [c, d_]], alternative="greater")[1]
        ov.append({"regulon": g.regulon, "n_targets": g.n_targets, "n_up_markers": nu_, "n_down_markers": nd, "n_markers_total_ct": len(mk),
                   "p_overlap": p, "n_up_markers_allct": len(tg & allup), "n_down_markers_allct": len(tg & alldown),
                   "motif_support": g.motif_support, "marker_targets": ";".join(sorted(tg & mk))})
    O = pd.DataFrame(ov); O["padj_overlap"] = bh(O.p_overlap)
    return long, T.merge(O, on="regulon")


res = [analyze(ct) for ct in CELL_TYPES]
L_all = pd.concat([r[0] for r in res], ignore_index=True)
T = pd.concat([r[1] for r in res], ignore_index=True)
T["n_markers"] = T.n_up_markers + T.n_down_markers
q90 = T.groupby("cell_type").n_targets.transform(lambda x: x.quantile(.9))
T["hub_enriched"] = (T.n_markers >= 2) & (T.p_overlap < 0.05)
T["hub_large"] = (T.n_targets >= q90) & (T.n_markers >= 2)
T["hub"] = T.hub_enriched | T.hub_large
T["activity_change_all"] = (T.t_p_all < 0.05) | (T.spearman_p_all < 0.05)
T["direction_activity"] = np.where(T.diff_old_minus_young_all > 0, "up_with_age", "down_with_age")
T["holds_healthy_only"] = (T.activity_change_all & (np.sign(T.diff_old_minus_young_healthy) == np.sign(T.diff_old_minus_young_all))
                           & ((T.t_p_healthy < 0.05) | (T.spearman_p_healthy < 0.05)))
T.to_csv(f"{OUT}/regulon_age_tests.csv", index=False)
L_all.to_csv(f"{OUT}/regulon_activity_donor.csv", index=False)

H = T[T.hub].copy()
H["TF"] = H.tf; H["cell_types"] = H.cell_type
H["all_hub_cell_types"] = H.TF.map(H.groupby("TF").cell_type.apply(lambda x: ";".join(sorted(x))))
H["hub_reason"] = np.where(H.hub_enriched & H.hub_large, "enriched+large", np.where(H.hub_enriched, "marker_enriched", "large_regulon"))
req = ["TF", "cell_types", "all_hub_cell_types", "n_targets", "n_up_markers", "n_down_markers", "p_overlap", "padj_overlap",
       "diff_old_minus_young_all", "t_p_all", "spearman_rho_all", "spearman_p_all", "diff_old_minus_young_healthy", "t_p_healthy",
       "spearman_rho_healthy", "spearman_p_healthy", "direction_activity", "activity_change_all", "holds_healthy_only"]
extra = ["hub_reason", "marker_targets", "t_padj_all", "spearman_padj_all", "n_markers_total_ct", "motif_support"]
H[req + extra].sort_values(["cell_types", "p_overlap"]).to_csv(f"{OUT}/hub_tfs.csv", index=False)

# seed stability (fibroblasts)
r0 = pd.read_csv(f"{OUT}/regulons_{tag(SEED2_TYPE)}.csv"); r1 = pd.read_csv(f"{OUT}/regulons_{tag(SEED2_TYPE)}_seed1.csv")
a, b = set(r0[r0.n_targets >= 10].regulon), set(r1[r1.n_targets >= 10].regulon)
print("seed stability:", len(a), len(b), len(a & b))

# report figure
sys.path.insert(0, "src/08_report"); import figures as rf
rf.fig_regulon_heatmap(pd.read_csv(f"{OUT}/hub_tfs.csv"), pd.read_csv(f"{OUT}/regulon_age_tests.csv"), f"{OUT}/fig6_regulon_heatmap.png")
