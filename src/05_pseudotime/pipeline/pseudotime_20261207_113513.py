#ST
# Agent-generated final script for stage 'pseudotime', run 20261207_113513.
# Results: analysis_results/pseudotime_20261207_113513
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261207_113513.py

#ST
# Final script, stage 'pseudotime', run 20261207_113513. Run from project root with the main env:
#   python src/05_pseudotime/pipeline/pseudotime_20261207_113513.py
"""Heart pseudotime: pooled matrices per cell type -> run_pseudotime.py (Palantir, unchanged, via subprocess) -> orientation,
donor-level age tests, within-donor gene / regulon / hub TF trends. Seeds: cell sampling 0, Palantir 0, permutations 0."""
import itertools, json, os, subprocess, sys, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc, anndata as an
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
from scipy.stats import binomtest
from sklearn.neighbors import NearestNeighbors
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")

OUT = os.environ.get("PT_OUT", "analysis_results/pseudotime_20261207_113513")
GRN = "analysis_results/grn_20261206_163454"; DE = "analysis_results/de_markers_20261206_162541"
SCRIPT = "src/05_pseudotime/run_pseudotime.py"   # the task calls it run_palantir.py; only run_pseudotime.py exists
SEED, MIN_CAP, N_HVG = 0, 200, 2000
CT = {"cardiomyocytes": "cardiomyocytes", "endocardial_cells": "endocardial cells", "endothelial_cells": "endothelial cells",
      "fibroblasts": "fibroblasts", "macrophages": "macrophages", "pericytes": "pericytes"}
os.makedirs(f"{OUT}/palantir_input", exist_ok=True)

meta = pd.DataFrame(json.load(open("data/broad/metadata.json"))); meta = meta[meta.tissue == "heart"].copy()
meta["sid"] = meta.sample_id.astype(int); meta["age"] = meta.age.astype(float)
lab = pd.read_csv(f"{DE}/celltype_labels.csv"); lab["sid"] = lab["sample"].str.replace("Sample_", "").astype(int)
flag = lab.set_index(["sid", "bubble"]).flag      # flags are per bubble (= leiden); processed files have no cell_type_flag
am = pd.read_csv(f"{DE}/age_markers.csv")
print("grn:", GRN, "| de_markers:", DE)

# ---------- 1. pooled cells (cell sampling identical to the GRN stage, then flagged cells removed)
cnt = pd.concat([sc.read_h5ad(f"output/processed_h5ad/Sample_{s}_processed.h5ad", backed="r").obs.assign(sid=s)[["cell_type", "sid"]]
                 for s in meta.sid]).groupby(["cell_type", "sid"]).size().unstack(fill_value=0)
caps, rngs = {}, {}
for t, c in CT.items():
    n = cnt.loc[c]; n = n[n > 0]
    caps[t] = int(max(MIN_CAP, np.percentile(n.values, 25))); rngs[t] = np.random.default_rng(SEED)
pool = {t: [] for t in CT}
for sid in meta.sid:
    a = sc.read_h5ad(f"output/processed_h5ad/Sample_{sid}_processed.h5ad")
    a.obs["cell_type_flag"] = [flag.get((sid, int(l)), np.nan) for l in a.obs.leiden.astype(str)]
    a.obs["cell_type_flag"] = a.obs.cell_type_flag.fillna("").astype(str).values
    m = meta.set_index("sid").loc[sid]
    for t, c in CT.items():
        sub = a[a.obs.cell_type == c]
        if sub.n_obs == 0: continue
        pick = np.sort(rngs[t].choice(sub.n_obs, min(caps[t], sub.n_obs), replace=False))
        s = sub[pick].copy(); s = s[s.obs.cell_type_flag == ""].copy()
        s.obs_names = [f"{sid}_{b}" for b in s.obs_names]
        s.obs["sample"] = f"Sample_{sid}"; s.obs["age"] = m.age; s.obs["sex"] = m.sex
        s.obs["disease_status"] = m.disease_status; s.obs["healthy"] = (m.disease_status == "normal")
        pool[t].append(s)
    del a
agegrp = pd.concat([x.obs for v in pool.values() for x in v]).drop_duplicates("sample").set_index("sample").age_group

# ---------- 2/3. HVG, PCA, UMAP, donor mixing, save palantir input
prep_info, PUR = {}, {}
for t, c in CT.items():
    ad = an.concat(pool[t], join="inner", merge="first"); ad.obs = pd.concat([x.obs for x in pool[t]])
    ad.var = pool[t][0].var.loc[ad.var_names]
    sexg = pd.Series((ad.var.symbol.astype(str).isin(["XIST", "TSIX"]) | ad.var.chrom.astype(str).isin(["Y", "chrY"])).values, index=ad.var_names)
    sc.pp.filter_genes(ad, min_cells=10)
    sexg = sexg.loc[ad.var_names].values
    adg = ad[:, ~sexg].copy()
    sc.pp.highly_variable_genes(adg, flavor="seurat", n_top_genes=N_HVG)
    h = adg[:, adg.var_names[adg.var.highly_variable]].copy()
    h.obs = h.obs.rename(columns={"pct_counts_is_mt": "pct_counts_mt"})[["sample", "age", "sex", "disease_status", "healthy", "age_group", "total_counts", "pct_counts_mt"]].copy()
    h.obs["healthy"] = h.obs.healthy.astype(bool)
    z = h.copy(); sc.pp.scale(z, max_value=10); sc.tl.pca(z, n_comps=50, random_state=0)
    vr = z.uns["pca"]["variance_ratio"]; k = int(np.clip((vr > 2 * vr[30:].mean()).sum(), 10, 40))
    h.obsm["X_pca"] = z.obsm["X_pca"][:, :k].copy(); h.uns["pca_variance_ratio"] = vr
    sc.pp.neighbors(h, n_neighbors=30, use_rep="X_pca", random_state=0); sc.tl.umap(h, random_state=0)
    X = h.obsm["X_pca"]; idx = NearestNeighbors(n_neighbors=31).fit(X).kneighbors(X)[1][:, 1:]
    d = h.obs["sample"].astype(str).to_numpy(dtype=object); same = (d[idx] == d[:, None]).mean(1)
    PUR[t] = pd.Series(same, index=h.obs_names).groupby(d).median()
    mk = set(am.symbol[am.cell_types_all_donors.fillna("").str.split(";").apply(lambda l: c in l) & ~am.symbol_is_ensembl])
    prep_info[t] = dict(n_cells=h.n_obs, n_hvg=h.n_vars, pcs=k, median_purity=float(PUR[t].median()), markers_in_hvg=len(mk & set(h.var.symbol)), n_markers=len(mk))
    h.write_h5ad(f"{OUT}/palantir_input/{t}.h5ad")
    fig, ax = plt.subplots(1, 3, figsize=(18, 5)); U = h.obsm["X_umap"]
    for i, col in enumerate(["sample", "age", "disease_status"]):
        if col == "age": s_ = ax[i].scatter(U[:, 0], U[:, 1], c=h.obs.age, s=2, cmap="viridis"); plt.colorbar(s_, ax=ax[i])
        else:
            for j, l in enumerate(sorted(h.obs[col].unique())):
                mm = (h.obs[col] == l).values; ax[i].scatter(U[mm, 0], U[mm, 1], s=2, label=l.replace("Sample_", ""))
            ax[i].legend(markerscale=4, fontsize=6)
        ax[i].set_title(f"{t}: {col}")
    plt.tight_layout(); plt.savefig(f"{OUT}/umap_pooled_{t}.png", dpi=80); plt.close()
    PUR[t].rename("median_same_donor_share").to_csv(f"{OUT}/donor_purity_{t}.csv")
pd.DataFrame(prep_info).T.to_csv(f"{OUT}/pooled_matrix_summary.csv")

# ---------- 4. Palantir, one cell type at a time
for t in CT:
    with open(f"{OUT}/palantir_{t}.log", "w") as lf:
        subprocess.run([sys.executable, SCRIPT, "--in", f"{OUT}/palantir_input/{t}.h5ad", "--name", t, "--out", OUT, "--seed", "0"],
                       stdout=lf, stderr=subprocess.STDOUT, check=True)

# ---------- 5/6. orientation + donor-level tests
rng = np.random.default_rng(0)
def perm_spearman(x, y, exact_max=8, nperm=100000):
    rho = stats.spearmanr(x, y)[0]
    if len(x) <= exact_max:
        rs = np.array([stats.spearmanr(x, np.array(p))[0] for p in itertools.permutations(y)])
        return rho, float((np.abs(rs) >= abs(rho) - 1e-12).mean()), "exact"
    ry = stats.rankdata(y); rx = stats.rankdata(x)
    P = np.array([rng.permutation(ry) for _ in range(nperm)]); Pc = P - P.mean(1, keepdims=True); xc = rx - rx.mean()
    rs = (Pc @ xc) / (np.sqrt((Pc ** 2).sum(1)) * np.sqrt((xc ** 2).sum()))
    return rho, float(((np.abs(rs) >= abs(rho) - 1e-12).sum() + 1) / (nperm + 1)), "perm100k"
age_rows, donor_rows, TB = [], [], {}
for t in CT:
    ad = an.read_h5ad(f"{OUT}/pseudotime_{t}.h5ad"); ob = ad.obs
    dm = ob.groupby("sample", observed=True).palantir_pseudotime.mean(); dage = ob.groupby("sample", observed=True).age.first().loc[dm.index]
    flip = stats.spearmanr(dage, dm)[0] < 0     # age used only for this orientation
    ob["pseudotime_age"] = 1 - ob.palantir_pseudotime if flip else ob.palantir_pseudotime
    ob["dpt_pseudotime_age"] = 1 - ob.dpt_pseudotime if flip else ob.dpt_pseudotime
    ad.obs = ob; ad.write_h5ad(f"{OUT}/pseudotime_{t}.h5ad"); TB[t] = ad
    cells = pd.read_csv(f"{OUT}/pseudotime_cells_{t}.csv", index_col=0)
    for col in ["age", "healthy", "pseudotime_age", "dpt_pseudotime_age"]: cells[col] = ob[col].loc[cells.index].values
    cells.to_csv(f"{OUT}/pseudotime_cells_{t}.csv")
    g_ = ob.groupby("sample", observed=True)
    D = pd.DataFrame({"age": g_.age.first(), "healthy": g_.healthy.first(), "sex": g_.sex.first(), "disease_status": g_.disease_status.first(),
                      "age_group": g_.age_group.first(), "n_cells": g_.size(), "mean_pseudotime": g_.pseudotime_age.mean(),
                      "median_pseudotime": g_.pseudotime_age.median(), "mean_dpt": g_.dpt_pseudotime_age.mean()})
    D.insert(0, "cell_type", t); donor_rows.append(D.reset_index())
    rs = pd.read_csv(f"{OUT}/root_stability_{t}.csv")
    rec = {"cell_type": t, "reversed": bool(flip), "n_donors": len(D), "n_healthy": int(D.healthy.sum())}
    for lab_, d in [("all", D), ("healthy", D[D.healthy])]:
        rho, p, m_ = perm_spearman(d.age.values, d.mean_pseudotime.values)
        rec[f"spearman_rho_{lab_}"] = rho; rec[f"spearman_p_{lab_}"] = p; rec[f"p_method_{lab_}"] = m_
        loo = [stats.spearmanr(d.drop(i).age, d.drop(i).mean_pseudotime)[0] for i in d.index]
        rec[f"loo_rho_min_{lab_}"] = min(loo); rec[f"loo_rho_max_{lab_}"] = max(loo)
        y = d[d.age_group == "young"].mean_pseudotime; o_ = d[d.age_group == "old"].mean_pseudotime
        rec[f"n_young_{lab_}"] = len(y); rec[f"n_old_{lab_}"] = len(o_); rec[f"mean_young_{lab_}"] = y.mean(); rec[f"mean_old_{lab_}"] = o_.mean()
        rec[f"mwu_p_{lab_}"] = stats.mannwhitneyu(o_, y, alternative="two-sided").pvalue
    rec["root_cell"] = ob.index[ob.is_root][0]; rec["root_donor"] = rec["root_cell"].split("_")[0]
    rec["root_stability_min"] = rs.spearman_vs_main.min(); rec["root_stability_median"] = rs.spearman_vs_main.median()
    rec["palantir_vs_dpt_rho"] = stats.spearmanr(ob.palantir_pseudotime, ob.dpt_pseudotime)[0]
    rec["rho_total_counts"] = stats.spearmanr(ob.pseudotime_age, ob.total_counts)[0]; rec["rho_pct_mt"] = stats.spearmanr(ob.pseudotime_age, ob.pct_counts_mt)[0]
    rec["n_multiscale_dc"] = int(np.asarray(ad.obsm["DM_EigenVectors_multiscaled"]).shape[1]); rec["median_donor_purity"] = prep_info[t]["median_purity"]
    age_rows.append(rec)
tests = pd.DataFrame(age_rows); donors = pd.concat(donor_rows)
lbl = {r.cell_type: ("follows_age" if (r.spearman_p_all < .05 and r.spearman_p_healthy < .05) else
                     ("weak_trend_all_donors_only" if r.spearman_p_all < .05 else "axis does not follow age")) for r in tests.itertuples()}
tests["axis_label"] = tests.cell_type.map(lbl)
tests.to_csv(f"{OUT}/pseudotime_age_tests.csv", index=False); donors.to_csv(f"{OUT}/pseudotime_donor_check.csv", index=False)

fig, axs = plt.subplots(6, 4, figsize=(16, 24))
for r, t in enumerate(CT):
    ad = TB[t]; U = ad.obsm["X_umap"]; E = np.asarray(ad.obsm["DM_EigenVectors"])
    for c_, (nm, v) in enumerate([("pseudotime_age", ad.obs.pseudotime_age.values), ("DC1", E[:, 0]), ("DC2", E[:, 1]), ("DC3", E[:, 2])]):
        s_ = axs[r, c_].scatter(U[:, 0], U[:, 1], c=v, s=1.5, cmap="viridis" if c_ == 0 else "coolwarm"); plt.colorbar(s_, ax=axs[r, c_]); axs[r, c_].set_title(f"{t}: {nm}", fontsize=9)
plt.tight_layout(); plt.savefig(f"{OUT}/umap_pseudotime_all.png", dpi=55); plt.close()
mk_ = {"male": "o", "female": "s"}; dc = {"normal": "tab:green", "diabetes": "tab:orange", "dilated cardiomyopathy": "tab:red", "dilated cardiomyopathy, diabetes": "tab:purple"}
fig, axs = plt.subplots(2, 3, figsize=(15, 8))
for ax, t in zip(axs.ravel(), CT):
    for _, r in donors[donors.cell_type == t].iterrows(): ax.scatter(r.age, r.mean_pseudotime, c=dc[r.disease_status], marker=mk_[r.sex], s=70, edgecolor="k")
    rr = tests.set_index("cell_type").loc[t]; ax.set_title(f"{t}\nrho all {rr.spearman_rho_all:.2f} (p {rr.spearman_p_all:.2f}), healthy {rr.spearman_rho_healthy:.2f} (p {rr.spearman_p_healthy:.2f})", fontsize=9)
    ax.set_xlabel("age"); ax.set_ylabel("donor mean pseudotime")
plt.tight_layout(); plt.savefig(f"{OUT}/donor_mean_pseudotime_by_age.png", dpi=70); plt.close()
fig, axs = plt.subplots(2, 3, figsize=(18, 9))
for ax, t in zip(axs.ravel(), CT):
    ob = TB[t].obs; order = donors[donors.cell_type == t].sort_values("age")
    ax.boxplot([ob.pseudotime_age[ob["sample"] == s].values for s in order["sample"]], tick_labels=[f"{int(a)}" for a in order.age], showfliers=False); ax.set_title(t)
plt.tight_layout(); plt.savefig(f"{OUT}/donor_pseudotime_distributions.png", dpi=70); plt.close()

# ---------- 7. genes, regulons, hub TFs (within-donor Spearman, summarised over donors)
def within_donor(M, pt, donors_):
    out = {}
    for d in pd.unique(donors_):
        m = donors_ == d; x = stats.rankdata(pt[m]); x = x - x.mean()
        Y = np.apply_along_axis(stats.rankdata, 0, M[m]); Y = Y - Y.mean(0)
        with np.errstate(all="ignore"): out[d] = (x @ Y) / (np.sqrt((Y ** 2).sum(0)) * np.sqrt((x ** 2).sum()))
    return pd.DataFrame(out)
def summarize(R_, names):
    A = R_.values; nv = (~np.isnan(A)).sum(1); med = np.nanmedian(A, 1); npos = (A > 0).sum(1); nneg = (A < 0).sum(1); same = np.where(med >= 0, npos, nneg)
    df = pd.DataFrame({"feature": names, "median_rho": med, "n_donors_valid": nv, "n_pos": npos, "n_neg": nneg, "n_same_sign": same,
                       "sign_test_p": [binomtest(int(s), int(n), 0.5).pvalue if n > 0 else np.nan for s, n in zip(same, nv)]})
    df["sign_test_padj"] = np.nan; ok = ~df.sign_test_p.isna(); df.loc[ok, "sign_test_padj"] = multipletests(df.sign_test_p[ok], method="fdr_bh")[1]
    df["direction"] = np.where(med > 0, "up_along_pseudotime", "down_along_pseudotime")
    df["consistent"] = (df.n_same_sign >= 0.77 * df.n_donors_valid) & (df.median_rho.abs() >= 0.1) & (df.n_donors_valid >= 10)
    return df
hub = pd.read_csv(f"{GRN}/hub_tfs.csv"); seed1 = pd.read_csv(f"{GRN}/regulons_cardiomyocytes_seed1.csv")
gene_rows, reg_rows, match_rows = [], [], []
for t, c in CT.items():
    ad = TB[t]; ob = ad.obs; pt = ob.pseudotime_age.values; dn = ob["sample"].astype(str).values
    full = an.concat(pool[t], join="inner", merge="first")[ob.index]
    fsym = pool[t][0].var.loc[full.var_names].symbol.astype(str)
    de = pd.read_csv(f"{DE}/de_heart_{t}.csv").drop_duplicates("symbol").set_index("symbol")
    sel = am[am.cell_types_all_donors.fillna("").str.split(";").apply(lambda l: c in l) & ~am.symbol_is_ensembl]
    mdir = pd.Series(np.where(de.loc[sel.symbol, "log2FC_old_vs_young_all"].values > 0, "up", "down"), index=sel.symbol.values)
    hv_ids = list(ad.var_names); mk_ids = [fsym.index[fsym == s][0] for s in mdir.index if (fsym == s).any()]
    ids = list(dict.fromkeys(hv_ids + mk_ids))
    Xg = full[:, ids].X; Xg = Xg.toarray() if sp.issparse(Xg) else np.asarray(Xg)
    S = summarize(within_donor(Xg, pt, dn), fsym.loc[ids].values).rename(columns={"feature": "gene"}); S.insert(0, "cell_type", t)
    S["in_hvg"] = [i in set(hv_ids) for i in ids]; S["is_age_marker"] = S.gene.isin(mdir.index); S["age_marker_direction"] = S.gene.map(mdir)
    S["marker_direction_matches"] = [bool((r.age_marker_direction == "up") == (r.median_rho > 0)) if (r.is_age_marker and r.consistent) else np.nan for r in S.itertuples()]
    S["axis_label"] = lbl[t]; gene_rows.append(S)
    au = pd.read_parquet(f"{GRN}/aucell_{t}.parquet"); reg = pd.read_csv(f"{GRN}/regulons_{t}.csv"); reg = reg[reg.n_targets >= 10]
    common = ob.index.intersection(au.index); dnc = pd.Series(dn, index=ob.index).loc[common].values
    match_rows.append(pd.DataFrame({"cell_type": t, "sample": pd.unique(dnc), "n_matched": [int((dnc == s).sum()) for s in pd.unique(dnc)],
                                    "n_cells_total": [int((dn == s).sum()) for s in pd.unique(dnc)]}))
    Sr = summarize(within_donor(au.loc[common, reg.regulon].values, ob.loc[common, "pseudotime_age"].values, dnc), reg.regulon.values).rename(columns={"feature": "regulon"})
    Sr.insert(0, "cell_type", t); Sr["tf"] = reg.tf.values; Sr["n_targets"] = reg.n_targets.values
    Sr["is_hub_tf"] = Sr.tf.isin(set(hub[hub.cell_types == c].TF)); Sr["n_cells_matched"] = len(common); Sr["axis_label"] = lbl[t]; reg_rows.append(Sr)
genes = pd.concat(gene_rows); regs = pd.concat(reg_rows)
genes.to_csv(f"{OUT}/pseudotime_genes.csv", index=False); regs.to_csv(f"{OUT}/pseudotime_regulons.csv", index=False)
pd.concat(match_rows).to_csv(f"{OUT}/aucell_match_per_donor.csv", index=False)
inv = {v: k for k, v in CT.items()}; rows = []
for _, h_ in hub.iterrows():
    t = inv[h_.cell_types]; rn = f"{h_.TF}(+)"; r = regs[(regs.cell_type == t) & (regs.regulon == rn)]
    rec = {"cell_type": t, "tf": h_.TF, "regulon": rn, "axis_label": lbl[t], "direction_activity": h_.direction_activity, "activity_change_all": h_.activity_change_all,
           "grn_spearman_rho_all": h_.spearman_rho_all, "grn_spearman_rho_healthy": h_.spearman_rho_healthy, "holds_healthy_only": h_.holds_healthy_only}
    if len(r) == 0: rec["direction_along_pseudotime"] = "regulon not tested (<10 targets)"
    else:
        r = r.iloc[0]
        rec.update(median_rho=r.median_rho, n_donors_valid=r.n_donors_valid, n_same_sign=r.n_same_sign, sign_test_p=r.sign_test_p, consistent=bool(r.consistent),
                   direction_along_pseudotime=(r.direction if r.consistent else "no consistent trend"), raw_direction_sign=r.direction,
                   agrees_with_grn_age_direction=(bool((r.median_rho > 0) == (h_.direction_activity == "up_with_age")) if r.consistent else np.nan))
    if t == "cardiomyocytes":
        s1 = seed1[seed1.regulon == rn]; rec["found_in_seed1"] = str(len(s1) > 0)
        if len(s1):
            a_ = set(pd.read_csv(f"{GRN}/regulons_cardiomyocytes.csv").set_index("regulon").loc[rn, "targets"].split(";")); b_ = set(s1.targets.iloc[0].split(";"))
            rec["seed1_target_jaccard"] = len(a_ & b_) / len(a_ | b_)
    else: rec["found_in_seed1"] = "not_tested"
    rows.append(rec)
pd.DataFrame(rows).to_csv(f"{OUT}/pseudotime_hub_tfs.csv", index=False)
print(tests[["cell_type", "reversed", "spearman_rho_all", "spearman_p_all", "spearman_rho_healthy", "spearman_p_healthy", "axis_label"]].round(3).to_string())
