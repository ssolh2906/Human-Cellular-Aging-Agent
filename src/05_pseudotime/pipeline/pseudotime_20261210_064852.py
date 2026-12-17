#ST
# Agent-generated final script for stage 'pseudotime', run 20261210_064852.
# Results: analysis_results/pseudotime_20261210_064852
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261210_064852.py

#!/usr/bin/env python
"""Pseudotime stage (heart only, age-anchored Palantir), run 20261210_064852.
Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261210_064852.py
Builds pooled inputs per cell type, calls src/05_pseudotime/run_palantir.py via subprocess, then donor-level
age tests, per-donor gene/regulon/hub-TF summaries, report figure and decision log."""
import itertools, json, os, re, subprocess, sys, time, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as an, scanpy as sc
from scipy.stats import spearmanr, mannwhitneyu, rankdata, binomtest
from sklearn.neighbors import NearestNeighbors
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
sys.path.insert(0, "src/08_report"); import figures as rf

OUT = "analysis_results/pseudotime_20261210_064852"
GRN = "analysis_results/grn_20261210_053940"; DE = "analysis_results/de_markers_20261210_053159"; BT = "analysis_results/bubbletree_20261210_053010"
CTS = ["cardiomyocytes", "fibroblasts", "endocardial cells", "macrophages", "pericytes"]   # GRN tags
EXCL = ["Sample_1941"]      # age 9, DCM: far below the adult range (27-75)
ROOT = "Sample_1939"        # youngest included donor (27, diabetes)
SEED = 0; N_HVG = 2000
os.makedirs(f"{OUT}/palantir_input", exist_ok=True); os.makedirs("output", exist_ok=True)
tag = lambda c: re.sub(r"[^a-z0-9]+", "_", c.lower()).strip("_")
open(f"{OUT}/excluded_samples.txt", "w").write("\n".join(EXCL) + "\n")

md = pd.DataFrame(json.load(open("data/broad/metadata.json"))); md["sample"] = "Sample_" + md.sample_id.astype(str); md["age"] = md.age.astype(float)
ag = pd.read_csv(f"{BT}/age_groups.csv")
heart = md[md.tissue == "heart"].merge(ag[["sample", "age_group"]], on="sample").set_index("sample")
heart["healthy"] = heart.disease_status == "normal"
am = pd.read_csv(f"{DE}/age_markers.csv"); msym = set(am.symbol)
hub = pd.read_csv(f"{GRN}/hub_tfs.csv")
inc = [s for s in heart.index if s not in EXCL]
print("root", ROOT, heart.loc[ROOT, ["age", "disease_status"]].tolist())

# ---- load each processed file once; keep cells of the 5 cell types
sub = {}; varall = {}; cnt = {}
for s in heart.index:
    a = an.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad")
    varall[s] = a.var[["symbol", "chrom"]].copy(); cnt[s] = a.obs.cell_type.value_counts()
    for ct in CTS:
        idx = np.where(a.obs.cell_type.values == ct)[0]
        b = an.AnnData(X=sp.csr_matrix(a.X[idx]).astype(np.float32), obs=a.obs.iloc[idx][["total_counts", "pct_counts_is_mt"]].copy(), var=pd.DataFrame(index=a.var_names))
        b.layers["counts"] = sp.csr_matrix(a.layers["counts"][idx]).astype(np.float32); b.obs["barcode"] = a.obs_names[idx].astype(str)
        sub[(s, ct)] = b
    del a
cnt = pd.DataFrame(cnt).fillna(0).astype(int).T
vall = pd.concat(varall.values()); vall = vall[~vall.index.duplicated()]


def pooled(ct):
    rng = np.random.default_rng(SEED)
    d = cnt[ct][cnt[ct] >= 20]; cap = int(max(200, np.floor(d.quantile(.25))))   # GRN rule on all 13 donors
    blocks = []
    for s in d.index:   # same draw order as GRN (excluded donor drawn, then dropped) so AUCell cells are a superset
        b = sub[(s, ct)]; idx = np.arange(b.n_obs)
        if len(idx) > cap: idx = np.sort(rng.choice(idx, cap, replace=False))
        if s in EXCL: continue
        x = b[idx].copy(); x.obs_names = [f"{s.replace('Sample_', '')}_{bc}" for bc in x.obs.barcode]
        x.obs["sample"] = s; x.obs["age"] = heart.loc[s, "age"]; x.obs["age_group"] = heart.loc[s, "age_group"]
        x.obs["sex"] = heart.loc[s, "sex"]; x.obs["disease_status"] = heart.loc[s, "disease_status"]; x.obs["healthy"] = bool(heart.loc[s, "healthy"])
        blocks.append(x)
    A = an.concat(blocks, join="outer", fill_value=0, merge="first")
    A.var = vall.loc[A.var_names].copy()
    A.obs = A.obs.rename(columns={"pct_counts_is_mt": "pct_counts_mt"}).drop(columns="barcode")
    return A, cap


def npcs(vr): return max(int(np.sum(vr > 1.5 * np.mean(vr[-10:]))), 8)


info = {}
for ct in CTS:
    A, cap = pooled(ct)
    sexg = A.var.symbol.astype(str).isin(["XIST", "TSIX"]) | (A.var.chrom.astype(str) == "Y")
    A = A[:, ~sexg.values].copy(); sc.pp.filter_genes(A, min_cells=20)
    sc.pp.highly_variable_genes(A, n_top_genes=N_HVG, flavor="seurat")
    hv = A[:, A.var.highly_variable].copy()
    P = hv.copy(); sc.pp.scale(P, max_value=10); sc.tl.pca(P, n_comps=50, svd_solver="arpack", random_state=0)
    n = npcs(P.uns["pca"]["variance_ratio"]); hv.obsm["X_pca"] = P.obsm["X_pca"][:, :n].astype(np.float32)
    sc.pp.neighbors(hv, n_neighbors=30, use_rep="X_pca", random_state=0); sc.tl.umap(hv, random_state=0)
    ind = NearestNeighbors(n_neighbors=31).fit(hv.obsm["X_pca"]).kneighbors(hv.obsm["X_pca"], return_distance=False)[:, 1:]
    smp = hv.obs["sample"].values; hv.obs["knn_same_donor"] = (smp[ind] == smp[:, None]).mean(1)
    info[ct] = dict(med=hv.obs.groupby("sample").knn_same_donor.median(), expected=float((hv.obs["sample"].value_counts(normalize=True) ** 2).sum()), cap=cap, npcs=n)
    fig, ax = plt.subplots(1, 4, figsize=(22, 5))
    for a_, c_ in zip(ax, ["sample", "age", "disease_status", "knn_same_donor"]): sc.pl.umap(hv, color=c_, ax=a_, show=False, s=6, title=c_)
    plt.tight_layout(); plt.savefig(f"output/ptime_input_umap_{tag(ct)}.png", dpi=70); plt.close()
    hv.obs = hv.obs[["sample", "age", "age_group", "sex", "disease_status", "healthy", "total_counts", "pct_counts_mt", "knn_same_donor"]].copy()
    for c in ["sample", "age_group", "sex", "disease_status"]: hv.obs[c] = hv.obs[c].astype(str)
    hv.obs["healthy"] = hv.obs["healthy"].astype(bool); hv.obs["age"] = hv.obs["age"].astype(float); hv.obs["pct_counts_mt"] = hv.obs["pct_counts_mt"].astype(float)
    hv.var = hv.var[["symbol", "chrom"]].astype(str); hv.obsm["X_umap"] = np.asarray(hv.obsm["X_umap"], dtype=np.float32)
    hv.uns = {}
    for k in list(hv.obsp): del hv.obsp[k]
    hv.write_h5ad(f"{OUT}/palantir_input/{tag(ct)}.h5ad")
    # ---- Palantir, one cell type at a time
    with open(f"{OUT}/palantir_{tag(ct)}.log", "w") as lg:
        subprocess.run([sys.executable, "src/05_pseudotime/run_palantir.py", "--in", f"{OUT}/palantir_input/{tag(ct)}.h5ad", "--name", tag(ct),
                        "--out", OUT, "--seed", "0", "--root-sample", ROOT], stdout=lg, stderr=subprocess.STDOUT, check=True)
    assert open(f"{OUT}/palantir_{tag(ct)}.log").read().strip().splitlines()[-1].endswith("done")

# ---- axis checks, raw (not reoriented) columns
R = {}
for ct in CTS:
    t = tag(ct); ad = an.read_h5ad(f"{OUT}/pseudotime_{t}.h5ad")
    ad.obs["pseudotime_age"] = ad.obs["palantir_pseudotime"].astype(float); ad.obs["dpt_pseudotime_age"] = ad.obs["dpt_pseudotime"].astype(float)
    ad.write_h5ad(f"{OUT}/pseudotime_{t}.h5ad")
    c = pd.read_csv(f"{OUT}/pseudotime_cells_{t}.csv").set_index("cell")
    for col in ["age", "healthy", "pseudotime_age", "dpt_pseudotime_age"]: c[col] = ad.obs.loc[c.index, col].values
    c.to_csv(f"{OUT}/pseudotime_cells_{t}.csv", index_label="cell")
    L = open(f"{OUT}/palantir_{t}.log").read(); rs = pd.read_csv(f"{OUT}/root_stability_{t}.csv")
    R[ct] = dict(ad=ad, root_stab=rs.spearman_vs_main.round(3).tolist(), n_ms=int(re.search(r"(\d+) multiscale components", L).group(1)),
                 root=re.search(r"root (\S+) \(", L).group(1), pal_dpt=float(re.search(r"DPT vs Palantir: rho (\S+)", L).group(1)),
                 rho_counts=spearmanr(ad.obs.pseudotime_age, ad.obs.total_counts)[0], rho_mt=spearmanr(ad.obs.pseudotime_age, ad.obs.pct_counts_mt)[0])
    fig, ax = plt.subplots(1, 4, figsize=(22, 5))
    sc.pl.umap(ad, color="pseudotime_age", ax=ax[0], show=False, s=6); sc.pl.umap(ad, color="sample", ax=ax[1], show=False, s=6, legend_loc=None)
    for i in (0, 1): ax[2 + i].scatter(ad.obsm["DM_EigenVectors"][:, i + 1], ad.obsm["DM_EigenVectors"][:, i + 2], c=ad.obs.pseudotime_age, s=3)
    plt.tight_layout(); plt.savefig(f"output/ptime_axis_{t}.png", dpi=70); plt.close()

# ---- donor-level tests
rng = np.random.default_rng(0)
def perm_p(x, y, nperm=100000):
    x = np.asarray(x); y = np.asarray(y); r0 = spearmanr(x, y)[0]
    if len(x) <= 8:
        rs_ = np.array([spearmanr(x, np.array(p))[0] for p in itertools.permutations(y)]); return r0, float(np.mean(np.abs(rs_) >= abs(r0) - 1e-12)), "exact"
    rx = rankdata(x); ry = rankdata(y); rx = (rx - rx.mean()) / rx.std(); k = 0
    for _ in range(nperm):
        rp = rng.permutation(ry); rp = (rp - rp.mean()) / rp.std(); k += abs(np.mean(rx * rp)) >= abs(r0) - 1e-12
    return r0, (k + 1) / (nperm + 1), "perm100k"

dcheck = []; tests = []
for ct in CTS:
    o = R[ct]["ad"].obs; g = o.groupby("sample")
    d = pd.DataFrame({"n_cells": g.size(), "mean_pseudotime": g.pseudotime_age.mean(), "median_pseudotime": g.pseudotime_age.median()})
    d = d.join(heart[["age", "healthy", "sex", "disease_status", "age_group"]]).reset_index(); d.insert(1, "cell_type", ct); dcheck.append(d)
    t = dict(cell_type=ct)
    for lab, dd in [("all", d), ("healthy", d[d.healthy])]:
        r, p, m = perm_p(dd.age, dd.mean_pseudotime); t[f"spearman_{lab}"] = r; t[f"p_{lab}"] = p; t[f"p_method_{lab}"] = m; t[f"n_donors_{lab}"] = len(dd)
        loo = [spearmanr(dd.age.drop(i), dd.mean_pseudotime.drop(i))[0] for i in dd.index]; t[f"loo_min_{lab}"] = min(loo); t[f"loo_max_{lab}"] = max(loo)
        y_ = dd[dd.age_group == "young"].mean_pseudotime; o_ = dd[dd.age_group == "old"].mean_pseudotime
        t[f"young_mean_{lab}"] = y_.mean(); t[f"old_mean_{lab}"] = o_.mean(); t[f"mwu_p_{lab}"] = mannwhitneyu(y_, o_, alternative="two-sided").pvalue
        t[f"n_young_{lab}"] = len(y_); t[f"n_old_{lab}"] = len(o_)
    dn = d[d["sample"] != ROOT]; t["spearman_all_excl_root"] = spearmanr(dn.age, dn.mean_pseudotime)[0]
    t["no_post_hoc_reversal"] = True; t["root_stability_min"] = min(R[ct]["root_stab"]); t["root_stability_all"] = ";".join(map(str, R[ct]["root_stab"]))
    t["palantir_vs_dpt_rho"] = R[ct]["pal_dpt"]; t["rho_total_counts"] = R[ct]["rho_counts"]; t["rho_pct_mt"] = R[ct]["rho_mt"]
    t["n_multiscale_components"] = R[ct]["n_ms"]; t["root_cell"] = R[ct]["root"]
    t["median_same_donor_knn"] = float(info[ct]["med"].median()); t["expected_same_donor_if_mixed"] = info[ct]["expected"]; tests.append(t)
DC = pd.concat(dcheck)[["sample", "cell_type", "age", "healthy", "sex", "disease_status", "age_group", "n_cells", "mean_pseudotime", "median_pseudotime"]]
DC.to_csv(f"{OUT}/pseudotime_donor_check.csv", index=False); T = pd.DataFrame(tests); T.to_csv(f"{OUT}/pseudotime_age_tests.csv", index=False)
rf.fig_pseudotime_by_age(pd.read_csv(f"{OUT}/pseudotime_donor_check.csv"), f"{OUT}/fig7_pseudotime_by_age.png", age_groups=rf.read_age_groups(BT))
fig, axs = plt.subplots(1, 5, figsize=(26, 5)); order = heart.loc[inc].sort_values("age").index.tolist()
for ax, ct in zip(axs, CTS):
    o = R[ct]["ad"].obs; ax.violinplot([o[o["sample"] == s].pseudotime_age.values for s in order], showmedians=True)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels([f"{s[-4:]}\n{int(heart.loc[s, 'age'])}" for s in order], fontsize=7); ax.set_title(ct)
plt.tight_layout(); plt.savefig("output/ptime_donor_violins.png", dpi=70); plt.close()

# ---- genes / regulons / hub TFs, within donor
def within_donor(M, pt, samples, min_n=20):
    out = {}
    for s in pd.unique(samples):
        m = samples == s
        if m.sum() < min_n: continue
        y = rankdata(pt[m]); y = (y - y.mean()) / y.std(); rx = rankdata(M[m], axis=0); sd = rx.std(0); ok = sd > 0
        z = (rx - rx.mean(0)) / np.where(ok, sd, 1); r = (z * y[:, None]).mean(0); r[~ok] = np.nan; out[s] = r
    return pd.DataFrame(out)

hd = set(heart.index[heart.healthy])
def summarize(rho):
    med = rho.median(axis=1); sgn = np.sign(med.values)[:, None]
    nv = (~rho.isna()).sum(axis=1).values; ns = ((np.sign(rho.values) == sgn) & ~rho.isna().values).sum(1)
    h = [c for c in rho.columns if c in hd]; sameh = ((np.sign(rho[h].values) == sgn) & ~rho[h].isna().values).sum(1)
    p = np.array([binomtest(int(k), int(n), .5).pvalue if n > 0 else np.nan for k, n in zip(ns, nv)])
    return pd.DataFrame({"median_rho": med.values, "mean_rho": rho.mean(axis=1).values, "n_donors": nv, "n_same_sign": ns, "frac_same_sign": ns / np.maximum(nv, 1),
                         "n_healthy_same_sign": sameh, "n_healthy_donors": len(h), "sign_test_p": p}, index=rho.index)

mm = am.drop_duplicates("symbol").set_index("symbol")
G = []; RG = []; HB = []; match = []
for ct in CTS:
    t = tag(ct); ad = R[ct]["ad"]; Tt = T[T.cell_type == ct].iloc[0]
    follows = bool(Tt.p_all < 0.05 and Tt.spearman_all > 0 and Tt.spearman_healthy > 0)
    A, _ = pooled(ct); A = A[ad.obs_names]
    genes = list(dict.fromkeys(list(ad.var_names) + list(A.var.index[A.var.symbol.isin(msym)])))
    X = A[:, genes].X; X = X.toarray() if sp.issparse(X) else np.asarray(X)
    pt = ad.obs.pseudotime_age.values; sm = ad.obs["sample"].values
    rho = within_donor(X, pt, sm); rho.index = genes; S = summarize(rho)
    S["ensembl"] = genes; S["symbol"] = A.var.loc[genes, "symbol"].values; S["is_hvg"] = [g in set(ad.var_names) for g in genes]
    S["is_age_marker"] = S.symbol.isin(msym); S["age_marker_direction"] = S.symbol.map(mm.direction)
    S["age_marker_for_this_cell_type"] = S.symbol.map(lambda x: ct in str(mm.cell_types.get(x, "")).split(";"))
    S["direction_along_pseudotime"] = np.where(S.median_rho > 0, "rises", "falls")
    S["matches_age_marker_direction"] = np.where(S.is_age_marker, ((S.median_rho > 0) & (S.age_marker_direction == "up")) | ((S.median_rho < 0) & (S.age_marker_direction == "down")), np.nan)
    S["consistent"] = (S.frac_same_sign >= 0.75) & (S.n_donors >= 8); S["padj_sign"] = multipletests(S.sign_test_p.fillna(1), method="fdr_bh")[1]
    S.insert(0, "cell_type", ct); S["axis_follows_age"] = follows; S["note"] = np.where(follows, "", "axis does not follow age"); G.append(S.reset_index(drop=True))
    au = pd.read_parquet(f"{GRN}/aucell_{t}.parquet"); au.index = au.index.str.replace("Sample_", "", n=1)
    reg = pd.read_csv(f"{GRN}/regulons_{t}.csv"); reg = reg[reg.n_targets >= 10]
    au = au.loc[au.index.isin(ad.obs_names), [c for c in au.columns if c in set(reg.regulon)]]; so = ad.obs.loc[au.index]
    mt = so["sample"].value_counts().rename("n_cells_matched").reset_index(); mt.insert(0, "cell_type", ct); match.append(mt)
    rr = within_donor(au.values, so.pseudotime_age.values, so["sample"].values); rr.index = au.columns; Sr = summarize(rr)
    Sr.insert(0, "cell_type", ct); Sr["regulon"] = au.columns; Sr["tf"] = reg.set_index("regulon").loc[au.columns, "tf"].values; Sr["n_targets"] = reg.set_index("regulon").loc[au.columns, "n_targets"].values
    Sr["direction_along_pseudotime"] = np.where(Sr.median_rho > 0, "rises", "falls"); Sr["consistent"] = (Sr.frac_same_sign >= 0.75) & (Sr.n_donors >= 8)
    hubct = hub[hub.cell_types == ct]; Sr["is_hub_tf"] = Sr.tf.isin(hubct.TF); Sr["axis_follows_age"] = follows; Sr["note"] = np.where(follows, "", "axis does not follow age")
    Sr["padj_sign"] = multipletests(Sr.sign_test_p.fillna(1), method="fdr_bh")[1]; RG.append(Sr.reset_index(drop=True))
    seed1 = None
    if os.path.exists(f"{GRN}/regulons_{t}_seed1.csv"):
        s1 = pd.read_csv(f"{GRN}/regulons_{t}_seed1.csv"); seed1 = set(s1[s1.n_targets >= 10].regulon)
    for _, h in hubct.iterrows():
        rg = f"{h.TF}(+)"; row = Sr[Sr.regulon == rg]
        d = dict(cell_type=ct, TF=h.TF, regulon=rg, direction_activity=h.direction_activity, activity_change_all=h.activity_change_all, spearman_rho_age_grn=h.spearman_rho_all, hub_reason=h.hub_reason, n_targets=h.n_targets)
        if len(row):
            r = row.iloc[0]; d.update(median_rho_pseudotime=r.median_rho, direction_along_pseudotime=r.direction_along_pseudotime, n_donors=r.n_donors, n_same_sign=r.n_same_sign,
                                      n_healthy_same_sign=r.n_healthy_same_sign, consistent_across_donors=r.consistent, sign_test_p=r.sign_test_p)
            d["agrees_with_grn_age_direction"] = (r.direction_along_pseudotime == "rises") == (h.direction_activity == "up_with_age")
        else: d["direction_along_pseudotime"] = "not_testable"; d["agrees_with_grn_age_direction"] = np.nan
        d["found_in_seed1"] = "not_tested" if seed1 is None else str(rg in seed1); d["axis_follows_age"] = follows; d["note"] = "" if follows else "axis does not follow age"; HB.append(d)
pd.concat(G).to_csv(f"{OUT}/pseudotime_genes.csv", index=False); pd.concat(RG).to_csv(f"{OUT}/pseudotime_regulons.csv", index=False)
pd.DataFrame(HB).to_csv(f"{OUT}/pseudotime_hub_tfs.csv", index=False); pd.concat(match).to_csv(f"{OUT}/aucell_cells_matched_per_donor.csv", index=False)
print("done; decision log (pseudotime_decision_log.md) was written by hand from these outputs")
