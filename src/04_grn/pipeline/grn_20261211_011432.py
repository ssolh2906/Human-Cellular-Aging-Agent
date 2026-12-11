#ST
# Agent-generated final script for stage 'grn', run 20261211_011432.
# Results: analysis_results/grn_20261211_011432
# Run from the project root: python src/04_grn/pipeline/grn_20261211_011432.py

#!/usr/bin/env python
"""SCENIC stage (brain + heart): matrices -> run_scenic.py (.venv-scenic) -> regulon age tests, marker overlap, hub TFs, figure.
Run from the project root with the main env. Takes ~1 h (11 cell types, ~4-8 min each)."""
import json, os, re, subprocess, sys, time
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests

OUT = "analysis_results/grn_20261211_011432"
DE = "analysis_results/de_markers_20261211_005715"
AGE_GROUPS = "analysis_results/bubbletree_20261211_005533/age_groups.csv"
SEED, WORKERS = 0, 16
os.makedirs(OUT + "/scenic_input", exist_ok=True)
print("age markers from", DE)

run_types = {"brain": ["astrocytes", "neurons", "oligodendrocytes", "oligodendrocyte progenitor cells"],
             "heart": ["cardiomyocytes", "endocardial cells", "endothelial cells", "fibroblasts", "macrophages",
                       "pericytes", "smooth muscle cells"]}
# order: small first
order_prefer = ["brain_astrocytes", "heart_smooth_muscle_cells", "brain_oligodendrocyte_progenitor_cells", "heart_pericytes",
                "heart_endocardial_cells", "brain_oligodendrocytes", "heart_endothelial_cells", "heart_macrophages",
                "heart_fibroblasts", "brain_neurons", "heart_cardiomyocytes"]
healthy_status = {"heart": "normal", "brain": "healthy"}
tag = lambda t, ct: t + "_" + re.sub(r"[^a-z0-9]+", "_", ct.lower()).strip("_")

meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
meta = meta[meta.tissue.isin(["brain", "heart"])].copy()
meta["sample"] = "Sample_" + meta.sample_id.astype(str)
agi = pd.read_csv(AGE_GROUPS).set_index("sample")
ap = pd.read_csv(DE + "/age_markers_per_celltype.csv")
tfs = set(l.strip() for l in open("data/scenic/allTFs_hg38.txt") if l.strip())

# ---- step 1: choose cells (>=20 cells/donor, cap per donor)
obs = {}
for s in meta["sample"]:
    a = ad.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad", backed="r")
    obs[s] = a.obs[["cell_type"]].copy()
cnt = pd.concat([o.assign(sample=s) for s, o in obs.items()]).groupby(["sample", "cell_type"]).size().unstack(fill_value=0)
cnt = cnt.join(agi[["tissue", "age_group"]])
caps, sel = {}, {}
for t, cts in run_types.items():
    c = cnt[cnt.tissue == t]
    for ct in cts:
        v = c[ct][c[ct] >= 20]
        caps[(t, ct)] = int(min(max(200, np.percentile(v, 25)), 400))
for (t, ct), cap in caps.items():
    for s in meta[meta.tissue == t]["sample"]:
        idx = np.where(obs[s].cell_type.values == ct)[0]
        if len(idx) < 20:
            continue
        if len(idx) > cap:
            idx = np.sort(np.random.default_rng(0).choice(idx, cap, replace=False))
        sel.setdefault((t, ct), {})[s] = idx

# ---- step 2: matrices
parts = {k: [] for k in sel}
for s in meta["sample"]:
    a = ad.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad")
    t = meta.set_index("sample").loc[s, "tissue"]
    sym = a.var["symbol"].astype(str).values
    for (tt, ct), d in sel.items():
        if tt != t or s not in d:
            continue
        sub = a[d[s]]
        X = sub.X.toarray() if sp.issparse(sub.X) else np.asarray(sub.X)
        parts[(tt, ct)].append(pd.DataFrame(X.astype(np.float32), index=[f"{s}_{b}" for b in sub.obs_names], columns=sym))
    del a


def collapse(df):
    df = df.loc[:, ~df.columns.str.match(r"^ENSG\d+")]
    if df.columns.is_unique:
        return df
    dup = df.columns[df.columns.duplicated(keep=False)].unique()
    b = np.log1p(np.expm1(df[dup]).T.groupby(level=0).sum().T).astype(np.float32)
    return pd.concat([df.drop(columns=dup), b], axis=1)


mats, info = {}, []
for (t, ct), lst in parts.items():
    full = pd.concat([collapse(d) for d in lst], axis=0, join="outer").fillna(0).astype(np.float32)
    mk = set(ap[(ap.tissue == t) & (ap.cell_type == ct)].gene)
    frac = (full > 0).mean()
    keep = (frac >= 0.10) | full.columns.isin(mk) | ((frac >= 0.05) & full.columns.isin(tfs))
    m = full.loc[:, keep]
    name = tag(t, ct)
    mats[name] = m
    m.to_parquet(f"{OUT}/scenic_input/{name}.parquet")
    per = m.index.str.extract(r"^(Sample_\d+)_")[0].value_counts()
    info.append(dict(tag=name, tissue=t, cell_type=ct, cells=m.shape[0], genes=m.shape[1], cap=caps[(t, ct)],
                     ratio=round(per.max() / per.min(), 1)))
info = pd.DataFrame(info).set_index("tag")
print(info)
pd.concat([pd.DataFrame({"cell": m.index, "tag": k}) for k, m in mats.items()]).assign(
    sample=lambda d: d.cell.str.extract(r"^(Sample_\d+)_")[0]).to_csv(OUT + "/scenic_input/cell_to_sample.csv", index=False)

# ---- step 3: SCENIC, one cell type at a time
def run_scenic(name, seed, expr=None):
    if os.path.exists(f"{OUT}/aucell_{name}.parquet"):
        return
    expr = expr or f"{OUT}/scenic_input/{name}.parquet"
    with open(f"{OUT}/scenic_{name}.log", "w") as lf:
        r = subprocess.run([".venv-scenic/bin/python", "src/04_grn/run_scenic.py", "--expr", expr, "--name", name,
                            "--out", OUT, "--seed", str(seed), "--workers", str(WORKERS)], stdout=lf, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise SystemExit(f"run_scenic failed for {name}; see {OUT}/scenic_{name}.log")


order = [n for n in order_prefer if n in mats]
for n in order:
    run_scenic(n, SEED)

# optional stability check: heart fibroblasts with a second seed (same cells, new name)
n2 = "heart_fibroblasts_seed1"
if "heart_fibroblasts" in mats:
    mats["heart_fibroblasts"].to_parquet(f"{OUT}/scenic_input/{n2}.parquet")
    run_scenic(n2, 1)

# ---- step 4/5: activity vs age, marker overlap
def bh(p):
    p = np.array(p, float); out = np.full(len(p), np.nan); ok = ~np.isnan(p)
    if ok.sum():
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def tests(df, col):
    y = df[df.age_group == "young"][col]; o = df[df.age_group == "old"][col]
    res = dict(n_young=len(y), n_old=len(o))
    res["diff"] = o.mean() - y.mean() if len(y) and len(o) else np.nan
    res["t_p"] = stats.ttest_ind(o, y, equal_var=False).pvalue if len(y) >= 2 and len(o) >= 2 else np.nan
    res["mw_p"] = stats.mannwhitneyu(o, y).pvalue if len(y) >= 2 and len(o) >= 2 else np.nan
    if len(df) >= 4 and df[col].nunique() > 1:
        r = stats.spearmanr(df.age, df[col]); res["rho"], res["sp_p"] = r.statistic, r.pvalue
    else:
        res["rho"] = res["sp_p"] = np.nan
    return res


def analyse(name):
    t, ct = info.loc[name, "tissue"], info.loc[name, "cell_type"]
    reg = pd.read_csv(f"{OUT}/regulons_{name}.csv"); reg = reg[reg.n_targets >= 10].copy()
    auc = pd.read_parquet(f"{OUT}/aucell_{name}.parquet")
    auc = auc[[r for r in reg.regulon if r in auc.columns]]
    smp = auc.index.str.extract(r"^(Sample_\d+)_")[0].values
    don = auc.groupby(smp).mean()
    d = don.join(agi[["age", "age_group"]]).join(meta.set_index("sample")["disease_status"])
    d["age"] = d.age.astype(float)
    hs = d.disease_status == healthy_status[t]
    act = d.reset_index().rename(columns={"index": "sample"}).melt(
        id_vars=["sample", "age", "age_group", "disease_status"], var_name="regulon", value_name="mean_aucell")
    act.insert(0, "cell_type", ct); act.insert(0, "tissue", t)
    rows = []
    for r in don.columns:
        a, h = tests(d, r), tests(d[hs], r)
        rows.append(dict(tissue=t, cell_type=ct, regulon=r, n_young_all=a["n_young"], n_old_all=a["n_old"],
                         diff_old_minus_young_all=a["diff"], t_p_all=a["t_p"], mw_p_all=a["mw_p"],
                         spearman_rho_all=a["rho"], spearman_p_all=a["sp_p"],
                         n_young_healthy=h["n_young"], n_old_healthy=h["n_old"],
                         diff_old_minus_young_healthy=h["diff"], t_p_healthy=h["t_p"], mw_p_healthy=h["mw_p"],
                         spearman_rho_healthy=h["rho"], spearman_p_healthy=h["sp_p"]))
    T = pd.DataFrame(rows)
    for c in ["t_p_all", "spearman_p_all", "t_p_healthy", "spearman_p_healthy"]:
        T[c.replace("_p_", "_padj_")] = bh(T[c])
    T = T.merge(reg[["regulon", "tf", "n_targets"]], on="regulon")
    genes = set(mats[name].columns); N = len(genes)
    mk = ap[(ap.tissue == t) & (ap.cell_type == ct)]
    up = set(mk[mk.direction == "up"].gene) & genes; dn = set(mk[mk.direction == "down"].gene) & genes
    ov = []
    for _, r in reg.iterrows():
        tg = set(r.targets.split(";")) & genes
        nu, nd, K = len(tg & up), len(tg & dn), len(up | dn)
        fe = lambda k, M: stats.fisher_exact([[k, M - k], [len(tg) - k, N - M - len(tg) + k]], alternative="greater")[1]
        ov.append(dict(regulon=r.regulon, n_up_markers=nu, n_down_markers=nd, p_overlap=fe(nu + nd, K),
                       p_overlap_up=fe(nu, len(up)), p_overlap_down=fe(nd, len(dn)),
                       up_markers=";".join(sorted(tg & up)), down_markers=";".join(sorted(tg & dn))))
    ov = pd.DataFrame(ov)
    for c in ["p_overlap", "p_overlap_up", "p_overlap_down"]:
        ov[c.replace("p_", "padj_")] = bh(ov[c])
    return act, T.merge(ov, on="regulon")


res = [analyse(n) for n in order]
ACT = pd.concat([r[0] for r in res]); TT = pd.concat([r[1] for r in res])
TT["n_markers"] = TT.n_up_markers + TT.n_down_markers
TT["activity_change_all"] = (TT.t_p_all < 0.05) | (TT.spearman_p_all < 0.05)
TT["direction_activity"] = np.where(TT.diff_old_minus_young_all > 0, "up_with_age", "down_with_age")
hc = ((TT.t_p_healthy < 0.05) | (TT.spearman_p_healthy < 0.05)) & \
     (np.sign(TT.diff_old_minus_young_healthy) == np.sign(TT.diff_old_minus_young_all))
TT["holds_healthy_only"] = TT.activity_change_all & hc

# ---- hubs
g = TT.groupby(["tissue", "cell_type"])
rank_m = g.n_markers.rank(ascending=False, method="min")
q75 = g.n_targets.transform(lambda x: x.quantile(.75))
c1 = (TT.n_markers >= 3) & (TT.p_overlap < 0.05)
c2 = (TT.n_markers >= 5) & (rank_m <= 5)
c3 = TT.activity_change_all & (TT.n_markers >= 3) & (TT.n_targets >= q75)
TT["hub_reason"] = np.where(c1, "overlap_p<0.05;", "") + np.where(c2, "top5_markers;", "") + np.where(c3, "large_regulon_activity_change;", "")
H = TT[TT.hub_reason != ""].sort_values("p_overlap").drop_duplicates(["tissue", "cell_type", "tf"]).copy()
H["TF"] = H.tf
H["all_hub_cell_types"] = H.groupby(["tissue", "TF"]).cell_type.transform(lambda x: ";".join(sorted(x)))
H["cell_types"] = H.cell_type
cols = ["TF", "cell_types", "tissue", "all_hub_cell_types", "n_targets", "n_up_markers", "n_down_markers", "p_overlap", "padj_overlap",
        "diff_old_minus_young_all", "t_p_all", "spearman_rho_all", "spearman_p_all",
        "diff_old_minus_young_healthy", "t_p_healthy", "spearman_rho_healthy", "spearman_p_healthy",
        "direction_activity", "activity_change_all", "holds_healthy_only"]
extra = ["regulon", "hub_reason", "up_markers", "down_markers", "p_overlap_up", "p_overlap_down", "t_padj_all", "mw_p_all",
         "n_young_healthy", "n_old_healthy"]
H = H[cols + extra].sort_values(["tissue", "cell_types", "p_overlap"]).reset_index(drop=True)


def loo(row):
    s = ACT[(ACT.tissue == row.tissue) & (ACT.cell_type == row.cell_types) & (ACT.regulon == row.regulon)]
    rhos = [stats.spearmanr(s.drop(s.index[i]).age, s.drop(s.index[i]).mean_aucell).statistic for i in range(len(s))]
    return pd.Series({"loo_sign_consistent": bool(all(np.sign(rhos) == np.sign(row.spearman_rho_all))),
                      "loo_rho_min_abs": float(np.min(np.abs(rhos)))})


H = pd.concat([H, H.apply(loo, axis=1)], axis=1)
H.to_csv(OUT + "/hub_tfs.csv", index=False)
T2 = TT.drop(columns=[]).copy(); T2.insert(0, "tf", T2.pop("tf"))
T2.to_csv(OUT + "/regulon_age_tests.csv", index=False)
ACT.to_csv(OUT + "/regulon_activity_donor.csv", index=False)

# seed stability
if os.path.exists(f"{OUT}/regulons_{n2}.csv"):
    r0 = pd.read_csv(f"{OUT}/regulons_heart_fibroblasts.csv"); r1 = pd.read_csv(f"{OUT}/regulons_{n2}.csv")
    r0, r1 = r0[r0.n_targets >= 10], r1[r1.n_targets >= 10]
    print("fibroblast regulons seed0/seed1/shared:", len(r0), len(r1), len(set(r0.regulon) & set(r1.regulon)))

# ---- figure
sys.path.insert(0, "src/08_report")
import figures as rf
rf.fig_regulon_heatmap(pd.read_csv(OUT + "/hub_tfs.csv"), pd.read_csv(OUT + "/regulon_age_tests.csv"), OUT + "/fig6_regulon_heatmap.png")
print("done")
