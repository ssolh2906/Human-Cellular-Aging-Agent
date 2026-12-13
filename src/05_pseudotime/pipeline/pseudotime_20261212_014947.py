#ST
# Agent-generated final script for stage 'pseudotime', run 20261212_014947.
# Results: analysis_results/pseudotime_20261212_014947
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261212_014947.py

"""Pseudotime stage (Palantir, age-anchored root) - heart only (brain skipped: 1 healthy young donor).
Run from the project root with the main env. Output folder can be changed with PT_OUT (for testing)."""
import os, re, sys, json, time, itertools, subprocess, warnings
import numpy as np, pandas as pd, anndata as an, scanpy as sc, scipy.sparse as sp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu, rankdata, wilcoxon
from sklearn.neighbors import NearestNeighbors
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
sys.path.insert(0, "src/08_report"); import figures as rf

OUT = os.environ.get("PT_OUT", "analysis_results/pseudotime_20261212_014947")
GRN = "analysis_results/grn_20261212_004623"
DEM = "analysis_results/de_markers_20261212_003854"
BT = "analysis_results/bubbletree_20261212_003719"
PROC = "output/processed_h5ad"
os.makedirs(OUT + "/palantir_input", exist_ok=True)
SEED = 0

# ---------------- metadata, exclusions, root (decided from metadata only) ----------------
md = pd.DataFrame(json.load(open("data/broad/metadata.json")))
md = md[md.tissue.isin(["brain", "heart"])].copy(); md["age"] = md.age.astype(float)
md["sample"] = "Sample_" + md.sample_id.astype(str)
md["healthy"] = md.disease_status.isin(["normal", "healthy"])
ag = pd.read_csv(f"{BT}/age_groups.csv"); md = md.merge(ag[["sample", "age_group"]], on="sample")
hmap = md.set_index("sample")
EXCL = ["Sample_1941"]        # age 9 among adults 27-75 (gap 18 y to next donor); heart only. Brain: none (34-68).
open(OUT + "/excluded_samples.txt", "w").write("\n".join(EXCL) + "\n")
ROOT = "Sample_1945"          # youngest included healthy heart donor (39 y, female, normal)
# brain: healthy young donors = 1 (Sample_3458) -> every brain group fails ">=2 healthy donors per age group" -> skipped
tags = {"heart_cardiomyocytes": "cardiomyocytes", "heart_endocardial_cells": "endocardial cells",
        "heart_fibroblasts": "fibroblasts", "heart_macrophages": "macrophages",
        "heart_pericytes": "pericytes", "heart_smooth_muscle_cells": "smooth muscle cells"}

# ---------------- cell selection (unknown + flagged bubbles removed), caps ----------------
cl = pd.read_csv(f"{DEM}/celltype_labels.csv")
heart = md[md.tissue == "heart"].sample_id.tolist()
rows = []
for sid in heart:
    a_ = an.read_h5ad(f"{PROC}/Sample_{sid}_processed.h5ad", backed="r")
    o = a_.obs[["sample", "leiden", "cell_type"]].copy().reset_index(drop=True); a_.file.close(); rows.append(o)
O = pd.concat(rows); O["bubble"] = O.leiden.astype(int)
f = cl[cl.tissue == "heart"][["sample", "bubble", "flag"]]
O = O.merge(f, on=["sample", "bubble"], how="left"); O["flagged"] = O.flag.notna()
O2 = O[(~O["sample"].isin(EXCL)) & (~O.flagged) & (O.cell_type != "unknown")]
info = {}
for tag, lab in tags.items():
    n = O2[O2.cell_type == lab].groupby("sample").size(); n = n[n >= 20]
    t = hmap.loc[n.index]; hh = t[t.healthy].groupby("age_group").size().to_dict()
    ok = hh.get("young", 0) >= 2 and hh.get("old", 0) >= 2 and ROOT in n.index
    cap = int(np.clip(np.percentile(n.values, 25), 200, 300))
    info[tag] = dict(donors=n.index.tolist(), cap=cap, ok=ok)
    print(tag, "donors", len(n), "healthy", hh, "cap", cap, "run" if ok else "SKIP")
tags = {k: v for k, v in tags.items() if info[k]["ok"]}

cache = {t: [] for t in tags}
for sid in heart:
    s = f"Sample_{sid}"
    if s in EXCL: continue
    a_ = an.read_h5ad(f"{PROC}/{s}_processed.h5ad"); a_.obs["leiden"] = a_.obs["leiden"].astype(int)
    fl = cl[cl["sample"] == s].set_index("bubble")["flag"]
    flagged = a_.obs["leiden"].map(fl.notna()).to_numpy()
    for tag, lab in tags.items():
        if s not in info[tag]["donors"]: continue
        idx = np.flatnonzero((a_.obs.cell_type.astype(str) == lab).to_numpy() & ~flagged)
        rng = np.random.default_rng(SEED)
        if len(idx) > info[tag]["cap"]: idx = np.sort(rng.choice(idx, info[tag]["cap"], replace=False))
        b = a_[idx].copy(); b.obs_names = [f"{sid}_{x}" for x in b.obs_names]; cache[tag].append(b)
    del a_

age_m = pd.read_csv(f"{DEM}/age_markers.csv"); age_m = age_m[age_m.tissue == "heart"]
am_ids = set(age_m.gene_id)

def build(tag):
    parts = cache[tag]; genes = set(parts[0].var_names)
    for p in parts: genes &= set(p.var_names)
    genes = sorted(genes); xs, cs, obs = [], [], []
    for p in parts:
        q = p[:, genes]; xs.append(sp.csr_matrix(q.X)); cs.append(sp.csr_matrix(q.layers["counts"])); obs.append(q.obs)
    var = parts[0].var.loc[genes, ["symbol", "chrom"]].copy(); ob = pd.concat(obs)
    ad = an.AnnData(X=sp.vstack(xs).tocsr(), obs=pd.DataFrame(index=ob.index), var=var)
    ad.layers["counts"] = sp.vstack(cs).tocsr()
    ad.obs["sample"] = ob["sample"].astype(str).values; ad.obs["age"] = ob["age"].astype(float).values
    ad.obs["sex"] = ob["sex"].astype(str).values; ad.obs["disease_status"] = ob["disease_status"].astype(str).values
    ad.obs["age_group"] = ad.obs["sample"].map(hmap.age_group).values
    ad.obs["healthy"] = ad.obs["sample"].map(hmap.healthy).astype(bool).values
    ad.obs["total_counts"] = ob["total_counts"].astype(float).values
    ad.obs["pct_counts_mt"] = ob["pct_counts_is_mt"].astype(float).values
    sexg = ad.var.symbol.astype(str).isin(["XIST", "TSIX"]) | (ad.var.chrom.astype(str) == "Y")
    ad = ad[:, ~sexg.values].copy()
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, flavor="seurat")
    ad = ad[:, ad.var.highly_variable.values].copy()
    z = ad.copy(); sc.pp.scale(z, max_value=10); sc.tl.pca(z, n_comps=50, random_state=SEED)
    npc = 10   # elbow: variance ratio flattens (~0.3%/PC) after ~PC10 in all cell types
    ad.obsm["X_pca"] = z.obsm["X_pca"][:, :npc].copy()
    sc.pp.neighbors(ad, n_neighbors=30, use_rep="X_pca", random_state=SEED); sc.tl.umap(ad, random_state=SEED)
    ind = NearestNeighbors(n_neighbors=31).fit(ad.obsm["X_pca"]).kneighbors(ad.obsm["X_pca"], return_distance=False)[:, 1:]
    smp = pd.Categorical(ad.obs["sample"]).codes
    ad.obs["same_donor_nn"] = (smp[ind] == smp[:, None]).mean(1)
    print(tag, ad.shape, "median same-donor share per donor:", ad.obs.groupby("sample").same_donor_nn.median().round(2).to_dict())
    ad.uns = {}
    return ad

pooled = {}
for tag in tags:
    ad = build(tag); pooled[tag] = ad
    fig, axs = plt.subplots(1, 3, figsize=(17, 5)); u = ad.obsm["X_umap"]
    for ax, col in zip(axs, ["sample", "age", "disease_status"]):
        v = ad.obs[col]
        if col == "age":
            hh_ = ax.scatter(u[:, 0], u[:, 1], c=v, s=3); plt.colorbar(hh_, ax=ax)
        else:
            for i, cn in enumerate(sorted(v.unique())):
                mk = (v == cn).values; ax.scatter(u[mk, 0], u[mk, 1], s=3, label=cn, color=plt.get_cmap("tab20")(i / 20))
            ax.legend(markerscale=3, fontsize=6)
        ax.set_title(f"{tag} by {col}")
    plt.tight_layout(); plt.savefig(f"{OUT}/umap_pre_{tag}.png", dpi=60); plt.close()
    ad.write_h5ad(f"{OUT}/palantir_input/{tag}.h5ad")

# ---------------- Palantir, one cell type at a time ----------------
for tag in tags:
    with open(f"{OUT}/palantir_{tag}.log", "w") as lf:
        r = subprocess.run([sys.executable, "src/05_pseudotime/run_palantir.py", "--in", f"{OUT}/palantir_input/{tag}.h5ad",
                            "--name", tag, "--out", OUT, "--seed", str(SEED), "--root-sample", ROOT], stdout=lf, stderr=subprocess.STDOUT)
    last = open(f"{OUT}/palantir_{tag}.log").read().strip().splitlines()[-1]
    if r.returncode != 0 or not last.endswith("done"): raise SystemExit(f"palantir failed for {tag}; see log")

# ---------------- donor-level tests ----------------
def sp_(x, y):
    x = np.asarray(x); y = np.asarray(y)
    return np.nan if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0 else spearmanr(x, y)[0]
def perm_p(x, y, rho):
    n = len(x)
    if n <= 8:
        r = np.array([spearmanr(x, np.asarray(y)[list(p)])[0] for p in itertools.permutations(range(n))])
        return np.mean(np.abs(r) >= abs(rho) - 1e-12)
    rng = np.random.default_rng(SEED); r = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(20000)])
    return (np.sum(np.abs(r) >= abs(rho) - 1e-12) + 1) / (len(r) + 1)

res, donor_rows, tests = {}, [], []
for tag in tags:
    ad = an.read_h5ad(f"{OUT}/pseudotime_{tag}.h5ad")
    ad.obs["pseudotime_age"] = ad.obs["palantir_pseudotime"].astype(float)       # raw, no reversal
    ad.obs["dpt_pseudotime_age"] = ad.obs["dpt_pseudotime"].astype(float)
    ad.obs["healthy"] = ad.obs["healthy"].astype(bool)
    ad.write_h5ad(f"{OUT}/pseudotime_{tag}.h5ad"); res[tag] = ad; ob = ad.obs
    csv = pd.read_csv(f"{OUT}/pseudotime_cells_{tag}.csv", index_col="cell")
    for c in ["age", "healthy", "pseudotime_age", "dpt_pseudotime_age"]: csv[c] = ob.loc[csv.index, c].values
    if "tissue" not in csv: csv.insert(0, "tissue", "heart")
    csv.to_csv(f"{OUT}/pseudotime_cells_{tag}.csv", index_label="cell")
    dc = ob.groupby("sample").agg(age=("age", "first"), healthy=("healthy", "first"), sex=("sex", "first"),
        disease_status=("disease_status", "first"), age_group=("age_group", "first"), n_cells=("pseudotime_age", "size"),
        mean_pseudotime=("pseudotime_age", "mean"), median_pseudotime=("pseudotime_age", "median")).reset_index()
    dc.insert(1, "tissue", "heart"); dc.insert(2, "cell_type", tag.replace("heart_", "")); donor_rows.append(dc)
    def block(d):
        rho = sp_(d.age, d.mean_pseudotime); p = perm_p(d.age.values, d.mean_pseudotime.values, rho)
        loo = [sp_(d.age.drop(i), d.mean_pseudotime.drop(i)) for i in d.index]
        y = d[d.age_group == "young"].mean_pseudotime; o = d[d.age_group == "old"].mean_pseudotime
        return dict(n=len(d), rho=rho, p=p, loo_min=np.nanmin(loo), loo_max=np.nanmax(loo), n_young=len(y), n_old=len(o),
                    mw_p=mannwhitneyu(y, o, alternative="two-sided").pvalue, my=y.mean(), mo=o.mean())
    A = block(dc); H = block(dc[dc.healthy].reset_index(drop=True))
    rs = pd.read_csv(f"{OUT}/root_stability_{tag}.csv").spearman_vs_main
    L = open(f"{OUT}/palantir_{tag}.log").read()
    trend = bool(A["rho"] > 0 and H["rho"] > 0 and A["loo_min"] > 0 and A["p"] < 0.05)
    tests.append(dict(tissue="heart", cell_type=tag.replace("heart_", ""), n_donors_all=A["n"], spearman_all=A["rho"], p_all=A["p"],
        loo_rho_min_all=A["loo_min"], loo_rho_max_all=A["loo_max"], n_donors_healthy=H["n"], spearman_healthy=H["rho"], p_healthy=H["p"],
        loo_rho_min_healthy=H["loo_min"], loo_rho_max_healthy=H["loo_max"], mw_p_all=A["mw_p"], n_young_all=A["n_young"], n_old_all=A["n_old"],
        mean_pt_young_all=A["my"], mean_pt_old_all=A["mo"], mw_p_healthy=H["mw_p"], n_young_healthy=H["n_young"], n_old_healthy=H["n_old"],
        mean_pt_young_healthy=H["my"], mean_pt_old_healthy=H["mo"], posthoc_reversal="none", root_donor=ROOT,
        root_stability_min=rs.min(), root_stability_median=rs.median(), n_alt_roots_rho_gt_0p9=int((rs > 0.9).sum()),
        palantir_vs_dpt_rho=float(re.search(r"DPT vs Palantir: rho ([-\d.]+)", L).group(1)),
        n_multiscale_components=int(re.search(r"(\d+) multiscale", L).group(1)),
        rho_pt_total_counts=spearmanr(ob.pseudotime_age, ob.total_counts)[0], rho_pt_pct_mt=spearmanr(ob.pseudotime_age, ob.pct_counts_mt)[0],
        median_within_donor_rho_total_counts=ob.groupby("sample").apply(lambda d: sp_(d.pseudotime_age, d.total_counts)).median(),
        median_within_donor_rho_pct_mt=ob.groupby("sample").apply(lambda d: sp_(d.pseudotime_age, d.pct_counts_mt)).median(),
        age_trend_consistent=trend))
DC = pd.concat(donor_rows); DC.to_csv(f"{OUT}/pseudotime_donor_check.csv", index=False)
T = pd.DataFrame(tests); T.to_csv(f"{OUT}/pseudotime_age_tests.csv", index=False)

agr = rf.read_age_groups(BT)
rf.fig_pseudotime_by_age(DC[DC.tissue == "heart"], f"{OUT}/fig7_pseudotime_by_age_heart.png", age_groups=agr)
for tag, ad in res.items():
    u = ad.obsm["X_umap"]; dm = ad.obsm["DM_EigenVectors"]
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.5))
    h_ = axs[0].scatter(u[:, 0], u[:, 1], c=ad.obs.pseudotime_age, s=3, cmap="plasma"); plt.colorbar(h_, ax=axs[0]); axs[0].set_title(tag + " pseudotime_age")
    h_ = axs[1].scatter(u[:, 0], u[:, 1], c=ad.obs.dpt_pseudotime_age, s=3, cmap="plasma"); plt.colorbar(h_, ax=axs[1]); axs[1].set_title("DPT")
    axs[2].scatter(dm[:, 1], dm[:, 2], c=ad.obs.pseudotime_age, s=3, cmap="plasma"); axs[2].set_title("DC1 vs DC2")
    plt.tight_layout(); plt.savefig(f"{OUT}/pt_umap_{tag}.png", dpi=60); plt.close()
    d = DC[DC.cell_type == tag.replace("heart_", "")].sort_values("age"); order = d["sample"].tolist()
    fig, ax = plt.subplots(figsize=(9, 4)); ax.violinplot([ad.obs.loc[ad.obs["sample"] == s_, "pseudotime_age"] for s_ in order], showmedians=True)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels([f"{s[7:]}\n{int(a_)}{'' if hh_ else '*'}" for s, a_, hh_ in zip(order, d.age, d.healthy)], fontsize=7)
    plt.tight_layout(); plt.savefig(f"{OUT}/violin_pseudotime_{tag}.png", dpi=70); plt.close()

# ---------------- genes, regulons, hub TFs along the axis (per-donor Spearman) ----------------
HUB = pd.read_csv(f"{GRN}/hub_tfs.csv"); hmap_s = hmap.healthy.to_dict()
def donor_rho_matrix(M, pt, donors, min_cells=20):
    out = {}
    for s_ in pd.unique(donors):
        mk = donors == s_
        if mk.sum() < min_cells: continue
        p = rankdata(pt[mk]); p = p - p.mean(); R = np.apply_along_axis(rankdata, 0, M[mk]); R = R - R.mean(0)
        den = np.sqrt((R ** 2).sum(0) * (p ** 2).sum())
        with np.errstate(all="ignore"): rho = (R * p[:, None]).sum(0) / den
        rho[den == 0] = np.nan; out[s_] = rho
    return pd.DataFrame(out).T
def summarize(RH, names):
    n = RH.notna().sum(axis=0); pos = (RH > 0).sum(axis=0); neg = (RH < 0).sum(axis=0); med = RH.median(axis=0)
    hm = RH.loc[[s for s in RH.index if hmap_s[s]]].median(axis=0); same = np.where(med >= 0, pos, neg)
    pw = [wilcoxon(RH.iloc[:, j].dropna().values).pvalue if RH.iloc[:, j].notna().sum() >= 5 and np.any(RH.iloc[:, j].dropna().values != 0) else np.nan for j in range(RH.shape[1])]
    return pd.DataFrame({"median_rho": med.values, "median_rho_healthy_donors": hm.values, "n_donors_tested": n.values, "n_donors_positive": pos.values,
        "n_donors_negative": neg.values, "n_donors_same_sign_as_median": same, "frac_same_sign": same / np.maximum(n.values, 1), "wilcoxon_p_donor_rhos": pw}, index=names)

G, R, Hh, match = [], [], [], []
for tag, ad in res.items():
    ct = tag.replace("heart_", ""); ob = ad.obs; hv_ids = set(ad.var_names); want = sorted(hv_ids | am_ids)
    follows = bool(T.set_index("cell_type").loc[ct, "age_trend_consistent"]); note = "" if follows else "axis does not follow age"
    RHd = {}
    for p in cache[tag]:
        sname = p.obs["sample"].iloc[0]; cells = list(p.obs_names); sub = p[:, [g for g in want if g in p.var_names]]
        M = np.asarray(sub.X.todense()) if sp.issparse(sub.X) else np.asarray(sub.X)
        r = donor_rho_matrix(M, ob.loc[cells, "pseudotime_age"].values, np.array([sname] * len(cells)))
        if len(r): r.columns = sub.var_names; RHd[sname] = r.iloc[0].reindex(want)
    RH = pd.DataFrame(RHd).T; symmap = {}
    for p in cache[tag]:
        for g, s_ in p.var["symbol"].items(): symmap.setdefault(g, s_)
    S = summarize(RH, want); S.insert(0, "gene_id", want); S.insert(0, "gene", [symmap.get(g) for g in want])
    S["in_hvg"] = S.gene_id.isin(hv_ids); S["is_age_marker"] = S.gene_id.isin(am_ids)
    S["age_marker_direction"] = S.gene_id.map(age_m.drop_duplicates("gene_id").set_index("gene_id")["direction"])
    S["axis_direction"] = np.where(S.median_rho > 0, "up", "down")
    S["matches_age_marker_direction"] = np.where(S.is_age_marker, S.axis_direction == S.age_marker_direction, np.nan)
    S["consistent_sign"] = (S.frac_same_sign >= 0.8) & (S.n_donors_tested >= 5)
    S["padj_bh"] = multipletests(S.wilcoxon_p_donor_rhos.fillna(1), method="fdr_bh")[1]
    S.insert(0, "cell_type", ct); S.insert(0, "tissue", "heart"); S["axis_follows_age"] = follows; S["note"] = note; G.append(S.reset_index(drop=True))
    au = pd.read_parquet(f"{GRN}/aucell_{tag}.parquet"); au.index = au.index.str.replace("^Sample_", "", regex=True)   # -> <id>_<barcode>
    reg = pd.read_csv(f"{GRN}/regulons_{tag}.csv"); okreg = [r_ for r_ in reg[reg.n_targets >= 10].regulon if r_ in au.columns]
    common = au.index.intersection(ob.index); oc = ob.loc[common]; mm = oc["sample"].value_counts()
    match.append(pd.DataFrame({"tissue": "heart", "cell_type": ct, "sample": mm.index, "n_aucell_cells_matched": mm.values}))
    Sr = summarize(donor_rho_matrix(au.loc[common, okreg].values, oc.pseudotime_age.values, oc["sample"].values), okreg)
    Sr.insert(0, "regulon", okreg); Sr["n_targets"] = reg.set_index("regulon").loc[okreg, "n_targets"].values
    hub = HUB[HUB.cell_type_tag == tag]; Sr["is_hub_tf"] = Sr.regulon.isin(hub.regulon)
    Sr["axis_direction"] = np.where(Sr.median_rho > 0, "up", "down"); Sr["consistent_sign"] = (Sr.frac_same_sign >= 0.8) & (Sr.n_donors_tested >= 5)
    Sr["padj_bh"] = multipletests(Sr.wilcoxon_p_donor_rhos.fillna(1), method="fdr_bh")[1]
    Sr.insert(0, "cell_type", ct); Sr.insert(0, "tissue", "heart"); Sr["axis_follows_age"] = follows; Sr["note"] = note
    Sr["n_aucell_cells_matched_total"] = len(common); R.append(Sr.reset_index(drop=True))
    s1 = f"{GRN}/regulons_{tag}_seed1.csv"; s1set = set(pd.read_csv(s1).regulon) if os.path.exists(s1) else None
    for _, hr in hub.iterrows():
        row = Sr[Sr.regulon == hr.regulon].iloc[0]; updir = "up" if row.median_rho > 0 else "down"; gd = "up" if hr.direction_activity == "up_with_age" else "down"
        Hh.append(dict(tissue="heart", cell_type=ct, TF=hr.TF, regulon=hr.regulon, n_targets=hr.n_targets, median_rho_pseudotime=row.median_rho,
            median_rho_healthy_donors=row.median_rho_healthy_donors, n_donors_tested=row.n_donors_tested, n_donors_same_sign=row.n_donors_same_sign_as_median,
            wilcoxon_p=row.wilcoxon_p_donor_rhos, direction_along_pseudotime=updir, consistent_sign=row.consistent_sign,
            direction_activity=hr.direction_activity, activity_change_all=hr.activity_change_all, spearman_rho_age_grn=hr.spearman_rho_all,
            agrees_with_grn_age_direction=(updir == gd), agrees_and_consistent_sign=(updir == gd) and bool(row.consistent_sign),
            axis_follows_age=follows, found_in_seed1="not_tested" if s1set is None else str(hr.regulon in s1set), note=note))
pd.concat(G).to_csv(f"{OUT}/pseudotime_genes.csv", index=False); pd.concat(R).to_csv(f"{OUT}/pseudotime_regulons.csv", index=False)
pd.DataFrame(Hh).to_csv(f"{OUT}/pseudotime_hub_tfs.csv", index=False); pd.concat(match).to_csv(f"{OUT}/aucell_cells_matched_per_donor.csv", index=False)
print("done")
