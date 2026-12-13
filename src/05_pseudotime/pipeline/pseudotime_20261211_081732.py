#ST
# Agent-generated final script for stage 'pseudotime', run 20261211_081732.
# Results: analysis_results/pseudotime_20261211_081732
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261211_081732.py

# Pseudotime stage (brain): pooled per-cell-type inputs -> run_palantir.py -> donor-level age tests -> genes/regulons/hub TFs.
# Run from the project root with the main env python. Seeds: cell sampling rng 0, HVG/PCA/UMAP 0, Palantir --seed 0.
import os, re, sys, json, itertools, subprocess, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as an, scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu, binomtest, rankdata
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
STAMP = "20261211_081732"; OUT = f"analysis_results/pseudotime_{STAMP}"
GRN = "analysis_results/grn_20261211_072447/"; DE = "analysis_results/de_markers_20261211_071939/"
BT = "analysis_results/bubbletree_20261211_071828"
os.makedirs(OUT + "/palantir_input", exist_ok=True)
TISSUE = "brain"
TAGS = {"brain_astrocytes": "astrocytes", "brain_neurons": "neurons",
        "brain_oligodendrocyte_progenitor_cells": "oligodendrocyte progenitor cells",
        "brain_oligodendrocytes": "oligodendrocytes"}          # brain_phagocytes skipped: no cells in root donor
CAPS = {"brain_astrocytes": 270, "brain_neurons": 600, "brain_oligodendrocyte_progenitor_cells": 200, "brain_oligodendrocytes": 500}
ROOT = "Sample_3458"      # youngest (34 y, tie with 3447 MS; healthy donor chosen)
EXCLUDED = []             # all brain donors are adults 34-68
open(OUT + "/excluded_samples.txt", "w").write("".join(s + "\n" for s in EXCLUDED))

# ---- metadata, groups, flags
meta = pd.DataFrame(json.load(open("data/broad/metadata.json"))); meta = meta[meta.tissue == TISSUE]
meta = meta[~meta.sample_id.apply(lambda s: f"Sample_{s}" in EXCLUDED)].set_index(meta.sample_id.astype(int))
samples = sorted(meta.index)
agr = pd.read_csv(BT + "/age_groups.csv").set_index("sample").age_group
cl = pd.read_csv(DE + "celltype_labels.csv"); cl["bubble"] = cl.bubble.astype(str)
flagmap = {(r["sample"], r["bubble"]) for _, r in cl.iterrows() if isinstance(r["flag"], str)}
cells = {}
for s in samples:
    o = an.read_h5ad(f"output/processed_h5ad/Sample_{s}_processed.h5ad", backed="r").obs.copy()
    o["flagged"] = [(f"Sample_{s}", str(l)) in flagmap for l in o["leiden"]]
    cells[s] = o

def pool(tag, cap, seed=0):
    ct = TAGS[tag]; rng = np.random.default_rng(seed); parts = []
    for s in samples:
        o = cells[s]; sid = f"Sample_{s}"
        keep = np.flatnonzero((o.cell_type.values == ct) & ~o.flagged.values)
        if len(keep) < 20: continue
        if len(keep) > cap: keep = np.sort(rng.choice(keep, cap, replace=False))
        a = an.read_h5ad(f"output/processed_h5ad/{sid}_processed.h5ad")[keep].copy()
        a.obs_names = [f"{s}_{bc}" for bc in a.obs_names]
        a.obs["sample"] = sid; a.obs["age"] = float(meta.loc[s, "age"]); a.obs["sex"] = meta.loc[s, "sex"]
        a.obs["disease_status"] = meta.loc[s, "disease_status"]
        a.obs["healthy"] = bool(meta.loc[s, "disease_status"] in ("healthy", "normal")); a.obs["age_group"] = agr[sid]
        a.obs["total_counts"] = a.obs["total_counts"].astype(float); a.obs["pct_counts_mt"] = a.obs["pct_counts_is_mt"].astype(float)
        a.var = a.var[["symbol", "chrom"]]
        a.obs = a.obs[["sample", "age", "age_group", "sex", "disease_status", "healthy", "total_counts", "pct_counts_mt"]]
        for k in list(a.obsm): del a.obsm[k]
        for k in list(a.obsp): del a.obsp[k]
        a.uns = {}; a.varm.clear(); parts.append(a)
    ad = an.concat(parts, join="inner", merge="first"); ad.var = parts[0].var.loc[ad.var_names]
    return ad

am = pd.read_csv(DE + "age_markers.csv"); am = am[am.tissue == TISSUE]
def markers_for(ct):
    return am[am.cell_types.fillna("").apply(lambda s: ct in [x.strip() for x in s.split(";")])]

FULL, INFO = {}, {}
def prep(tag, ad, n_hvg=2000, seed=0):
    sym = ad.var.symbol.astype(str); chrom = ad.var.chrom.astype(str)
    sexg = sym.isin(["XIST", "TSIX"]) | chrom.isin(["Y", "chrY"])
    FULL[tag] = ad.copy()
    cand = ad[:, ~sexg.values].copy(); sc.pp.filter_genes(cand, min_cells=10)
    sc.pp.highly_variable_genes(cand, n_top_genes=n_hvg, flavor="seurat")
    ad = ad[:, cand.var_names[cand.var.highly_variable]].copy()
    z = ad.copy(); sc.pp.scale(z, max_value=10); sc.tl.pca(z, n_comps=50, random_state=seed, svd_solver="arpack")
    vr = z.uns["pca"]["variance_ratio"]; k = int(np.clip((vr > 1.25 * vr[30:50].mean()).sum(), 10, 30))
    ad.obsm["X_pca"] = z.obsm["X_pca"][:, :k].copy()
    sc.pp.neighbors(ad, n_neighbors=30, use_rep="X_pca", random_state=seed); sc.tl.umap(ad, random_state=seed)
    D = ad.obsp["distances"].tocsr(); lab = ad.obs["sample"].values; same = np.zeros(ad.n_obs)
    for i in range(ad.n_obs):
        same[i] = (lab[D.indices[D.indptr[i]:D.indptr[i + 1]]] == lab[i]).mean()
    ad.obs["same_donor_nn"] = same
    INFO[tag] = dict(n_hvg=ad.n_vars, n_pcs=k, var_explained=float(vr[:k].sum()),
                     purity=ad.obs.groupby("sample")["same_donor_nn"].median().to_dict(),
                     expected=ad.obs["sample"].value_counts(normalize=True).to_dict(),
                     age_markers_in_hvg=sorted(set(ad.var.symbol) & set(markers_for(TAGS[tag]).symbol)))
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.5))
    for a_, c_ in zip(axs, ["sample", "age", "disease_status"]): sc.pl.umap(ad, color=c_, ax=a_, show=False, title=f"{tag} {c_}", size=8)
    fig.tight_layout(); fig.savefig(f"output/pt_umap_donor_{tag}.png", dpi=80); plt.close(fig)
    return ad

for tag in TAGS:
    ad = prep(tag, pool(tag, CAPS[tag]))
    ad.X = sp.csr_matrix(ad.X); ad.layers["counts"] = sp.csr_matrix(ad.layers["counts"])
    ad.write_h5ad(f"{OUT}/palantir_input/{tag}.h5ad")
    cmd = [sys.executable, "src/05_pseudotime/run_palantir.py", "--in", f"{OUT}/palantir_input/{tag}.h5ad", "--name", tag,
           "--out", OUT, "--seed", "0", "--root-sample", ROOT]
    with open(f"{OUT}/palantir_{tag}.log", "w") as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True)

# ---- add raw root-defined columns, donor-level tests
def perm_spearman(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float); n = len(x)
    if n < 3: return np.nan, np.nan
    r = spearmanr(x, y)[0]
    if np.isnan(r): return np.nan, np.nan
    xr = pd.Series(x).rank().values
    rs = np.array([spearmanr(xr, np.array(p))[0] for p in itertools.permutations(y)])   # exact (n<=8)
    return r, float(np.mean(np.abs(rs) >= abs(r) - 1e-12))

RES, rows, dcheck = {}, [], []
for tag in TAGS:
    ad = an.read_h5ad(f"{OUT}/pseudotime_{tag}.h5ad")
    ad.obs["pseudotime_age"] = ad.obs["palantir_pseudotime"].astype(float); ad.obs["dpt_pseudotime_age"] = ad.obs["dpt_pseudotime"].astype(float)
    ad.write_h5ad(f"{OUT}/pseudotime_{tag}.h5ad")
    cdf = pd.read_csv(f"{OUT}/pseudotime_cells_{tag}.csv", index_col=0)
    cdf["age"] = ad.obs.loc[cdf.index, "age"].values; cdf["healthy"] = ad.obs.loc[cdf.index, "healthy"].values
    cdf["pseudotime_age"] = cdf["palantir_pseudotime"]; cdf["dpt_pseudotime_age"] = cdf["dpt_pseudotime"]
    cdf.to_csv(f"{OUT}/pseudotime_cells_{tag}.csv", index_label="cell")
    RES[tag] = ad; o = ad.obs; ct = tags_ct = tag.replace("brain_", "")
    d = o.groupby("sample").agg(age=("age", "first"), healthy=("healthy", "first"), sex=("sex", "first"), disease_status=("disease_status", "first"),
        age_group=("age_group", "first"), n_cells=("age", "size"), mean_pseudotime=("pseudotime_age", "mean"), median_pseudotime=("pseudotime_age", "median")).reset_index()
    d.insert(1, "tissue", TISSUE); d.insert(2, "cell_type", ct); dcheck.append(d)
    rs = pd.read_csv(f"{OUT}/root_stability_{tag}.csv")
    dpt_rho = float(re.search(r"DPT vs Palantir: rho ([-\d.]+)", open(f"{OUT}/palantir_{tag}.log").read()).group(1))
    r_all, p_all = perm_spearman(d.age, d.mean_pseudotime); h = d[d.healthy]; r_h, p_h = perm_spearman(h.age, h.mean_pseudotime)
    lo = [spearmanr(d.drop(i).age, d.drop(i).mean_pseudotime)[0] for i in d.index]
    lo_h = [spearmanr(h.drop(i).age, h.drop(i).mean_pseudotime)[0] for i in h.index]
    y = d[d.age_group == "young"].mean_pseudotime; ol = d[d.age_group == "old"].mean_pseudotime
    yh = h[h.age_group == "young"].mean_pseudotime; oh = h[h.age_group == "old"].mean_pseudotime
    rows.append(dict(tissue=TISSUE, cell_type=ct, n_donors=len(d), n_young=len(y), n_old=len(ol), n_healthy=len(h), n_healthy_young=len(yh),
        spearman_all=r_all, p_all_exact=p_all, spearman_healthy=r_h, p_healthy_exact=p_h, loo_rho_min=min(lo), loo_rho_max=max(lo),
        loo_healthy_rho_min=np.nanmin(lo_h), loo_healthy_rho_max=np.nanmax(lo_h),
        mean_old_minus_young=ol.mean() - y.mean(), mw_p_all=mannwhitneyu(ol, y, method="exact").pvalue,
        mean_old_minus_young_healthy=oh.mean() - yh.mean(), mw_p_healthy=mannwhitneyu(oh, yh, method="exact").pvalue,
        reversal_applied="none (raw root-defined)", root_donor=ROOT, root_stability_min=rs.spearman_vs_main.min(), root_stability_median=rs.spearman_vs_main.median(),
        palantir_vs_dpt_rho=dpt_rho, rho_pt_total_counts=spearmanr(o.pseudotime_age, o.total_counts)[0], rho_pt_pct_mt=spearmanr(o.pseudotime_age, o.pct_counts_mt)[0],
        rho_dpt_total_counts=spearmanr(o.dpt_pseudotime_age, o.total_counts)[0], rho_dpt_pct_mt=spearmanr(o.dpt_pseudotime_age, o.pct_counts_mt)[0],
        axis_follows_age=False, n_hvg=INFO[tag]["n_hvg"], n_pcs=INFO[tag]["n_pcs"]))
tests = pd.DataFrame(rows); dc = pd.concat(dcheck)
tests.to_csv(OUT + "/pseudotime_age_tests.csv", index=False); dc.to_csv(OUT + "/pseudotime_donor_check.csv", index=False)
pd.DataFrame([dict(tissue=TISSUE, cell_type=t.replace("brain_", ""), sample=s, median_same_donor_nn_share=v, expected_if_mixed=INFO[t]["expected"][s])
              for t in TAGS for s, v in INFO[t]["purity"].items()]).to_csv(OUT + "/donor_separation.csv", index=False)

# ---- figures
for tag in TAGS:
    ad = RES[tag]; um = ad.obsm["X_umap"]; E = ad.obsm["DM_EigenVectors"]
    fig, axs = plt.subplots(2, 4, figsize=(18, 8)); axs = axs.ravel()
    for a_, (c, t_) in zip(axs[:2], [(ad.obs.pseudotime_age, "pseudotime_age"), (ad.obs.dpt_pseudotime_age, "dpt")]):
        s_ = a_.scatter(um[:, 0], um[:, 1], c=c, s=4); a_.set_title(t_); plt.colorbar(s_, ax=a_)
    r = ad.obs.is_root.values; axs[2].scatter(um[:, 0], um[:, 1], c="lightgrey", s=4); axs[2].scatter(um[r, 0], um[r, 1], c="red", s=60, marker="*"); axs[2].set_title("root")
    for j in range(5):
        s_ = axs[3 + j].scatter(um[:, 0], um[:, 1], c=E[:, j + 1], s=4, cmap="coolwarm"); axs[3 + j].set_title(f"DC{j + 1}"); plt.colorbar(s_, ax=axs[3 + j])
    fig.suptitle(tag); fig.tight_layout(); fig.savefig(f"output/pt_umap_pseudotime_{tag}.png", dpi=65); plt.close(fig)
sys.path.insert(0, "src/08_report"); import figures as rf
rf.fig_pseudotime_by_age(dc[dc.tissue == TISSUE], f"{OUT}/fig7_pseudotime_by_age_{TISSUE}.png", age_groups=rf.read_age_groups(BT))
fig, axs = plt.subplots(1, len(TAGS), figsize=(5 * len(TAGS), 4.5))
for a_, tag in zip(axs, TAGS):
    o = RES[tag].obs; order = o.groupby("sample").age.first().sort_values().index.tolist()
    a_.violinplot([o.loc[o["sample"] == s, "pseudotime_age"] for s in order], showmedians=True)
    a_.set_xticks(range(1, len(order) + 1)); a_.set_xticklabels([f"{s[-4:]}\n{int(o.loc[o['sample'] == s, 'age'].iloc[0])}" for s in order], fontsize=8); a_.set_title(tag)
fig.tight_layout(); fig.savefig(f"{OUT}/pseudotime_donor_violin_{TISSUE}.png", dpi=80); plt.close(fig)

# ---- genes, regulons, hub TFs (per-donor Spearman; no imputation)
def donor_rhos(M, pt, donors, min_cells=20):
    out = {}
    for d_ in pd.unique(donors):
        idx = np.flatnonzero(donors == d_)
        if len(idx) < min_cells: continue
        Pm = rankdata(pt[idx]); Pm = Pm - Pm.mean()
        Rm = np.apply_along_axis(rankdata, 0, M[idx]); Rm = Rm - Rm.mean(0)
        with np.errstate(all="ignore"): out[d_] = (Rm * Pm[:, None]).sum(0) / np.sqrt((Pm ** 2).sum() * (Rm ** 2).sum(0))
    return pd.DataFrame(out)
def summarize(R, names, frac=0.8):
    n_valid = R.notna().sum(1); npos = (R > 0).sum(1); nneg = (R < 0).sum(1); med = R.median(1)
    same = np.where(med >= 0, npos, nneg)
    pv = [binomtest(int(s), int(n), 0.5).pvalue if n > 0 else np.nan for s, n in zip(same, n_valid)]
    df = pd.DataFrame({"name": names, "median_rho": med.values, "n_donors": n_valid.values, "n_pos": npos.values, "n_neg": nneg.values, "donors_same_sign": same, "sign_test_p": pv})
    df["consistent_sign"] = (df.donors_same_sign >= np.ceil(frac * df.n_donors)) & (df.n_donors >= 4)
    ok = df.sign_test_p.notna(); df["sign_padj"] = np.nan; df.loc[ok, "sign_padj"] = multipletests(df.sign_test_p[ok], method="fdr_bh")[1]
    return df
hub = pd.read_csv(GRN + "hub_tfs.csv"); GENES, REGS, HUBS, MATCH = [], [], [], []
for tag in TAGS:
    ct = TAGS[tag]; ad = RES[tag]; full = FULL[tag]; assert (full.obs_names == ad.obs_names).all()
    pt = ad.obs.pseudotime_age.values; dn = ad.obs["sample"].values
    mk = markers_for(ct).drop_duplicates("symbol").set_index("symbol")
    sym = full.var.symbol.astype(str); symidx = {s: i for i, s in reversed(list(enumerate(sym.values)))}
    sel = sorted(set(symidx[s] for s in ad.var.symbol.astype(str) if s in symidx) | {symidx[s] for s in mk.index if s in symidx})
    Xs = full.X[:, sel]; Xs = Xs.toarray() if sp.issparse(Xs) else np.asarray(Xs)
    S = summarize(donor_rhos(Xs, pt, dn), sym.values[sel]).rename(columns={"name": "gene"})
    S.insert(0, "cell_type", ct); S.insert(0, "tissue", TISSUE)
    S["in_hvg"] = S.gene.isin(set(ad.var.symbol.astype(str))); S["is_age_marker"] = S.gene.isin(mk.index)
    S["age_marker_direction"] = S.gene.map(mk["list"]); S["along_pt_direction"] = np.where(S.median_rho > 0, "up", "down")
    S["matches_age_marker_direction"] = np.where(S.is_age_marker, S.along_pt_direction == S.age_marker_direction, np.nan)
    S["axis_follows_age"] = False; S["label"] = "axis does not follow age"; GENES.append(S)
    auc = pd.read_parquet(GRN + f"aucell_{tag}.parquet"); auc.index = auc.index.str.replace("Sample_", "", n=1)   # GRN index Sample_<id>_<barcode> -> <id>_<barcode>
    rg10 = pd.read_csv(GRN + f"regulons_{tag}.csv"); rg10 = rg10[rg10.n_targets >= 10]
    common = auc.index.intersection(ad.obs_names)
    mc = ad.obs.loc[common, "sample"].value_counts().reindex(sorted(ad.obs["sample"].unique())).fillna(0).astype(int)
    MATCH.append(pd.DataFrame({"tissue": TISSUE, "cell_type": ct, "sample": mc.index, "n_cells_in_pseudotime": ad.obs["sample"].value_counts().reindex(mc.index).values, "n_matched_aucell": mc.values}))
    A_ = auc.loc[common, [r for r in rg10.regulon if r in auc.columns]]
    Sr = summarize(donor_rhos(A_.values, ad.obs.loc[common, "pseudotime_age"].values, ad.obs.loc[common, "sample"].values), A_.columns).rename(columns={"name": "regulon"})
    Sr.insert(0, "cell_type", ct); Sr.insert(0, "tissue", TISSUE); Sr["tf"] = Sr.regulon.str.replace(r"\(.\)$", "", regex=True)
    Sr["n_targets"] = Sr.regulon.map(rg10.set_index("regulon").n_targets)
    hh = hub[hub.cell_type_tag == tag]; Sr["is_hub_tf"] = Sr.regulon.isin(hh.regulon)
    sd = GRN + f"regulons_{tag}_seed1.csv"
    if os.path.exists(sd):
        s1 = set(pd.read_csv(sd).regulon); Sr["found_in_seed1"] = Sr.regulon.map(lambda r: str(r in s1))
    else: Sr["found_in_seed1"] = "not_tested"
    Sr["axis_follows_age"] = False; Sr["label"] = "axis does not follow age"; REGS.append(Sr)
    for _, h in hh.iterrows():
        row = Sr[Sr.regulon == h.regulon]
        if len(row) == 0: continue
        row = row.iloc[0]; dirp = "up" if row.median_rho > 0 else "down"; grn_dir = "up" if h.direction_activity == "up_with_age" else "down"
        HUBS.append(dict(tissue=TISSUE, cell_type=ct, cell_type_tag=tag, tf=h.TF, regulon=h.regulon, median_rho_along_pseudotime=row.median_rho, n_donors=row.n_donors,
            donors_same_sign=row.donors_same_sign, consistent_sign=row.consistent_sign, direction_along_pseudotime=dirp, direction_activity=h.direction_activity,
            activity_change_all=h.activity_change_all, agrees_with_grn_age_direction=(dirp == grn_dir), found_in_seed1=row.found_in_seed1,
            axis_follows_age=False, label="axis does not follow age"))
pd.concat(GENES).to_csv(OUT + "/pseudotime_genes.csv", index=False); pd.concat(REGS).to_csv(OUT + "/pseudotime_regulons.csv", index=False)
pd.DataFrame(HUBS).to_csv(OUT + "/pseudotime_hub_tfs.csv", index=False); pd.concat(MATCH).to_csv(OUT + "/aucell_match_per_donor.csv", index=False)
print("done")
