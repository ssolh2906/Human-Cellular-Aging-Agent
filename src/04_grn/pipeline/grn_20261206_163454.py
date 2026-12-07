#ST
# Agent-generated final script for stage 'grn', run 20261206_163454.
# Results: analysis_results/grn_20261206_163454
# Run from the project root: python src/04_grn/pipeline/grn_20261206_163454.py

"""Heart SCENIC stage: matrices -> run_scenic.py (.venv-scenic) per cell type -> regulon age tests -> hub TFs.
Run from the project root with the main env. Seed 0 (+ seed 1 check for cardiomyocytes)."""
import glob, json, os, subprocess, time, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy import stats
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")

OUT = "analysis_results/grn_20261206_163454"
DE = "analysis_results/de_markers_20261206_162541"
CTS = ["cardiomyocytes", "endocardial cells", "endothelial cells", "fibroblasts", "macrophages", "pericytes"]
SEED, MINFRAC, MIN_CAP, MIN_TARGETS = 0, 0.10, 200, 10
tag = lambda s: s.replace("/", "_").replace(" ", "_")
os.makedirs(f"{OUT}/scenic_input", exist_ok=True)

def bh(p):
    p = np.asarray(p, float); o = np.full(len(p), np.nan); ok = ~np.isnan(p)
    if ok.sum(): o[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return o

# ---- metadata, data (heart only)
meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
meta = meta[meta.tissue == "heart"].copy(); meta["sid"] = meta.sample_id.astype(int)
dis = meta.set_index("sid")[["age", "disease_status"]]; dis["age"] = dis.age.astype(float)
A = {}
for sid in meta.sid:
    A[sid] = sc.read_h5ad(f"output/processed_h5ad/Sample_{sid}_processed.h5ad")
obs = pd.concat([a.obs.assign(sid=sid)[["age_group", "cell_type", "sid"]] for sid, a in A.items()])
agegrp = obs.drop_duplicates("sid").set_index("sid").age_group
ct = obs.groupby(["cell_type", "sid"]).size().unstack(fill_value=0)
tfs = set(l.strip() for l in open("data/scenic/allTFs_hg38.txt") if l.strip())

# ---- age markers per cell type (nominal all-donor hits; direction from that cell type's DE table)
m = pd.read_csv(f"{DE}/age_markers.csv"); print("age markers:", DE)
mk = {}
for c in CTS:
    d = pd.read_csv(f"{DE}/de_heart_{tag(c)}.csv").drop_duplicates("symbol").set_index("symbol")
    sel = m[m.cell_types_all_donors.fillna("").str.split(";").apply(lambda l: c in l) & ~m.symbol_is_ensembl]
    dd = d.loc[sel.symbol]
    rob = sel.cell_types_robust.fillna("").str.split(";").apply(lambda l: c in l).values
    mk[c] = pd.DataFrame({"symbol": sel.symbol.values, "direction": np.where(dd.log2FC_old_vs_young_all > 0, "up", "down"), "robust": rob})

# ---- matrices
cellmaps, info = {}, {}
def build(c):
    rng = np.random.default_rng(SEED)
    n = ct.loc[c]; n = n[n > 0]
    cap = int(max(MIN_CAP, np.percentile(n.values, 25)))
    mats, idx = [], []
    for sid, a in A.items():
        sub = a[a.obs.cell_type == c]
        if sub.n_obs == 0: continue
        pick = np.sort(rng.choice(sub.n_obs, min(cap, sub.n_obs), replace=False))
        s = sub[pick]
        sym = s.var["symbol"].astype(str).values
        keep = ~pd.Series(sym).str.match(r"^ENSG\d+").values & (sym != "nan")
        X = s.X[:, keep] if sp.issparse(s.X) else sp.csr_matrix(s.X[:, keep])
        mats.append((X, sym[keep])); idx += [(f"{sid}_{b}", sid) for b in s.obs_names]
    allsyms = sorted(set(np.concatenate([x[1] for x in mats]))); pos = {g: i for i, g in enumerate(allsyms)}
    blocks = []
    for X, sym in mats:
        cols = np.array([pos[g] for g in sym])
        P = sp.csr_matrix((np.ones(len(cols)), (np.arange(len(cols)), cols)), shape=(len(cols), len(allsyms)))
        blocks.append(sp.csr_matrix(X) @ P)       # sums genes sharing a symbol
    X = sp.vstack(blocks).tocsr().astype(np.float32)
    frac = np.asarray((X > 0).mean(0)).ravel(); syms = np.array(allsyms)
    keepg = (frac >= MINFRAC) | np.isin(syms, list(mk[c].symbol))
    df = pd.DataFrame(X[:, keepg].toarray(), index=[i[0] for i in idx], columns=syms[keepg]).astype(np.float32)
    cm = pd.DataFrame(idx, columns=["cell", "sid"]).set_index("cell")
    cm = cm.join(dis, on="sid"); cm["age_group"] = cm.sid.map(agegrp); cm["cell_type"] = c
    df.to_parquet(f"{OUT}/scenic_input/{tag(c)}.parquet"); cm.to_csv(f"{OUT}/scenic_input/{tag(c)}_cells.csv")
    per = cm.groupby("sid").size()
    info[c] = dict(cap=cap, cells=df.shape[0], genes=df.shape[1], ratio=per.max() / per.min())
    cellmaps[c] = cm; print(c, info[c])
for c in CTS: build(c)

# ---- SCENIC, one cell type at a time (re-uses outputs if present)
def run_scenic(name, expr, seed):
    if os.path.exists(f"{OUT}/aucell_{name}.parquet"): return
    with open(f"{OUT}/scenic_{name}.log", "w") as lf:
        subprocess.run([".venv-scenic/bin/python", "src/04_grn/run_scenic.py", "--expr", expr, "--name", name,
                        "--out", OUT, "--seed", str(seed), "--workers", "16"], stdout=lf, stderr=subprocess.STDOUT, check=True)
for c in CTS: run_scenic(tag(c), f"{OUT}/scenic_input/{tag(c)}.parquet", 0)
run_scenic("cardiomyocytes_seed1", f"{OUT}/scenic_input/cardiomyocytes.parquet", 1)

# ---- regulon activity vs age
donor_rows, test_rows, ov_rows = [], [], []
for c in CTS:
    t = tag(c)
    reg = pd.read_csv(f"{OUT}/regulons_{t}.csv"); reg = reg[reg.n_targets >= MIN_TARGETS].copy()
    auc = pd.read_parquet(f"{OUT}/aucell_{t}.parquet")[reg.regulon]
    cm = cellmaps[c].loc[auc.index]
    dm = auc.groupby(cm.sid.values).mean(); ncell = cm.groupby("sid").size()
    long = dm.reset_index(names="sid").melt(id_vars="sid", var_name="regulon", value_name="mean_aucell")
    long["cell_type"] = c; long["age"] = long.sid.map(dis.age); long["disease_status"] = long.sid.map(dis.disease_status)
    long["age_group"] = long.sid.map(agegrp); long["n_cells"] = long.sid.map(ncell); donor_rows.append(long)
    sids = dm.index.values; ag = agegrp[sids].values; ages = dis.age[sids].values
    healthy = np.array([dis.disease_status[s] == "normal" for s in sids])
    rows = []
    for r in reg.regulon:
        v = dm[r].values; rec = {"cell_type": c, "regulon": r}
        for lab, mask in [("all", np.ones(len(v), bool)), ("healthy", healthy)]:
            y = v[mask & (ag == "young")]; o = v[mask & (ag == "old")]
            rec[f"n_young_{lab}"] = len(y); rec[f"n_old_{lab}"] = len(o)
            rec[f"mean_young_{lab}"] = y.mean(); rec[f"mean_old_{lab}"] = o.mean(); rec[f"diff_old_minus_young_{lab}"] = o.mean() - y.mean()
            rec[f"t_p_{lab}"] = stats.ttest_ind(o, y).pvalue if min(len(y), len(o)) >= 2 else np.nan
            rec[f"mwu_p_{lab}"] = stats.mannwhitneyu(o, y).pvalue if min(len(y), len(o)) >= 2 else np.nan
            rho, p = stats.spearmanr(ages[mask], v[mask]); rec[f"spearman_rho_{lab}"] = rho; rec[f"spearman_p_{lab}"] = p
        rows.append(rec)
    T = pd.DataFrame(rows)
    for k in ["t_p_all", "mwu_p_all", "spearman_p_all", "t_p_healthy", "mwu_p_healthy", "spearman_p_healthy"]:
        T[k.replace("_p_", "_padj_")] = bh(T[k])
    test_rows.append(T)
    # overlap with age markers
    bgset = set(pd.read_parquet(f"{OUT}/scenic_input/{t}.parquet").columns); N = len(bgset)
    M = mk[c]; up = set(M.symbol[M.direction == "up"]); down = set(M.symbol[M.direction == "down"]); rob = set(M.symbol[M.robust]); allm = up | down
    for _, r in reg.iterrows():
        tg = set(r.targets.split(";")) & bgset
        fe = lambda k, K: fisher_exact([[k, len(tg) - k], [K - k, N - len(tg) - (K - k)]], alternative="greater")[1]
        ov_rows.append(dict(cell_type=c, regulon=r.regulon, tf=r.tf, n_targets=r.n_targets, n_targets_in_matrix=len(tg), n_markers_total=len(allm),
            n_up_markers=len(tg & up), n_down_markers=len(tg & down), n_markers=len(tg & allm), n_robust_markers=len(tg & rob),
            up_markers=";".join(sorted(tg & up)), down_markers=";".join(sorted(tg & down)),
            p_overlap=fe(len(tg & allm), len(allm)), p_overlap_up=fe(len(tg & up), len(up)), p_overlap_down=fe(len(tg & down), len(down)),
            n_background=N, motif_support=r.motif_support))
donor = pd.concat(donor_rows); tests = pd.concat(test_rows); ov = pd.DataFrame(ov_rows)
ov["padj_overlap"] = ov.groupby("cell_type").p_overlap.transform(bh)

# ---- robustness for nominal regulons (leave-one-donor-out, drop DCM, drop diabetes)
def robust(c, r):
    d = donor[(donor.cell_type == c) & (donor.regulon == r)].set_index("sid")
    sp_ = lambda dd: stats.spearmanr(dd.age, dd.mean_aucell)
    rho0 = sp_(d)[0]; loo = [sp_(d.drop(s)) for s in d.index]
    a = sp_(d[~d.disease_status.str.contains("dilated")]); b = sp_(d[~d.disease_status.str.contains("diabetes")])
    return dict(loo_all_same_sign=all(np.sign(x[0]) == np.sign(rho0) for x in loo), loo_max_p=max(x[1] for x in loo),
                loo_min_rho=min(abs(x[0]) for x in loo), rho_no_DCM=a[0], p_no_DCM=a[1], rho_no_diabetes=b[0], p_no_diabetes=b[1])
flag = tests[(tests.t_p_all < .05) | (tests.spearman_p_all < .05)]
R = pd.DataFrame([dict(cell_type=r.cell_type, regulon=r.regulon, **robust(r.cell_type, r.regulon)) for r in flag.itertuples()])
tests = tests.merge(R, on=["cell_type", "regulon"], how="left")

# ---- hub TFs
H = ov.merge(tests, on=["cell_type", "regulon"])
q90 = H.groupby("cell_type").n_targets.transform(lambda s: s.quantile(.9))
A_ = (H.p_overlap < .05) & (H.n_markers >= 3); B_ = H.n_markers >= 6; C_ = (H.n_targets >= q90) & (H.n_markers >= 3)
H["hub"] = A_ | B_ | C_
H["hub_reason"] = [";".join(n for n, f in zip(["overlap_p<0.05", ">=6_markers", "top10%_targets+>=3_markers"], fl) if f) for fl in zip(A_, B_, C_)]
H["activity_change_all"] = (H.t_p_all < .05) | (H.spearman_p_all < .05)
H["direction_activity"] = np.where(H.diff_old_minus_young_all > 0, "up_with_age", "down_with_age")
H["activity_healthy_same_direction"] = np.sign(H.diff_old_minus_young_healthy) == np.sign(H.diff_old_minus_young_all)
H["holds_healthy_only"] = H.activity_change_all & H.activity_healthy_same_direction & ((H.t_p_healthy < .05) | (H.spearman_p_healthy < .05))
hub = H[H.hub].copy()
hub["all_hub_cell_types"] = hub.tf.map(hub.groupby("tf").cell_type.apply(lambda s: ";".join(sorted(s))))
hub["n_hub_cell_types"] = hub.tf.map(hub.groupby("tf").cell_type.nunique())
out = hub.rename(columns={"tf": "TF", "cell_type": "cell_types"})[["TF", "cell_types", "n_hub_cell_types", "all_hub_cell_types", "n_targets",
    "n_up_markers", "n_down_markers", "n_markers", "n_robust_markers", "up_markers", "down_markers", "p_overlap", "padj_overlap", "p_overlap_up",
    "p_overlap_down", "hub_reason", "direction_activity", "diff_old_minus_young_all", "t_p_all", "t_padj_all", "spearman_rho_all", "spearman_p_all",
    "diff_old_minus_young_healthy", "t_p_healthy", "spearman_rho_healthy", "spearman_p_healthy", "activity_change_all",
    "activity_healthy_same_direction", "holds_healthy_only"]].copy()
out["regulon"] = out.TF + "(+)"
out = out.merge(R[["cell_type", "regulon", "loo_all_same_sign", "loo_max_p", "rho_no_DCM", "p_no_DCM", "rho_no_diabetes", "p_no_diabetes"]],
                left_on=["cell_types", "regulon"], right_on=["cell_type", "regulon"], how="left").drop(columns=["cell_type", "regulon"])
out = out.sort_values(["padj_overlap", "p_overlap"]).reset_index(drop=True)

tests_out = tests.merge(ov[["cell_type", "regulon", "tf", "n_targets"]], on=["cell_type", "regulon"], how="left")
tests_out.insert(2, "tf", tests_out.pop("tf")); tests_out.insert(3, "n_targets", tests_out.pop("n_targets"))
tests_out.to_csv(f"{OUT}/regulon_age_tests.csv", index=False)
donor.sort_values(["cell_type", "regulon", "age"])[["cell_type", "regulon", "sid", "age", "age_group", "disease_status", "n_cells", "mean_aucell"]] \
    .rename(columns={"sid": "sample_id"}).to_csv(f"{OUT}/regulon_activity_donor.csv", index=False)
ov.to_csv(f"{OUT}/regulon_marker_overlap.csv", index=False)
out.to_csv(f"{OUT}/hub_tfs.csv", index=False)

# ---- seed check (cardiomyocytes)
r0 = pd.read_csv(f"{OUT}/regulons_cardiomyocytes.csv").set_index("regulon"); r1 = pd.read_csv(f"{OUT}/regulons_cardiomyocytes_seed1.csv").set_index("regulon")
sh = set(r0.index) & set(r1.index)
jac = [len(set(r0.targets[r].split(";")) & set(r1.targets[r].split(";"))) / len(set(r0.targets[r].split(";")) | set(r1.targets[r].split(";"))) for r in sh]
print("seed check: regulons", len(r0), len(r1), "shared", len(sh), "median target Jaccard", np.median(jac))
print("hub TFs:", len(out)); print(out.head(10)[["TF", "cell_types", "n_targets", "p_overlap", "padj_overlap", "holds_healthy_only"]])
