#ST
# Agent-generated final script for stage 'grn', run 20261209_022950.
# Results: analysis_results/grn_20261209_022950
# Run from the project root: python src/04_grn/pipeline/grn_20261209_022950.py

"""Heart GRN stage: per-cell-type pySCENIC (via .venv-scenic) + regulon age tests + hub TFs. Run from the project root in the main env."""
import json, os, re, subprocess, sys, time
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc, pyarrow.parquet as pq
from scipy import stats
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

OUT = "analysis_results/grn_20261209_022950"
DE = "analysis_results/de_markers_20261209_022513"
SEED, SEED2, WORKERS = 0, 1, 16
CTS = ["cardiomyocytes", "endocardial cells", "endothelial cells", "fibroblasts", "macrophages", "pericytes", "smooth muscle cells"]
tag = lambda s: re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")
os.makedirs(f"{OUT}/scenic_input", exist_ok=True)
print("age markers from", DE)

meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
heart = meta[meta.tissue == "heart"].copy(); heart["age"] = heart.age.astype(float)
hm = heart.set_index("sample_id"); hm["group"] = np.where(hm.age < 55, "young", "old"); hm["healthy"] = hm.disease_status.eq("normal")
m = pd.read_csv(f"{DE}/age_markers.csv")
tfs = [l.strip() for l in open("data/scenic/allTFs_hg38.txt") if l.strip()]

# ---------- 1-2. matrices ----------
paths = {sid: f"output/processed_h5ad/Sample_{sid}_processed.h5ad" for sid in heart.sample_id}
syms = set()
counts = {}
for sid, p in paths.items():
    b = sc.read_h5ad(p, backed="r")
    syms |= {s for s in b.var.symbol.astype(str) if not s.startswith("ENSG")}
    counts[sid] = b.obs.cell_type.value_counts()
gsyms = sorted(syms); gidx = {s: i for i, s in enumerate(gsyms)}; gs = np.array(gsyms)
cnt = pd.DataFrame(counts).T.fillna(0).astype(int)
cap = {ct: int(max(200, round(cnt[ct].quantile(.25)))) for ct in CTS}
mk = {ct: set(m[m.cell_types.apply(lambda s: ct in str(s).split(";"))].symbol) for ct in CTS}
store = {ct: [] for ct in CTS}
for sid, p in paths.items():
    a = sc.read_h5ad(p)
    sy = a.var.symbol.astype(str).values; keep = np.array([not s.startswith("ENSG") for s in sy])
    M = sp.csr_matrix((np.ones(keep.sum()), (np.where(keep)[0], [gidx[s] for s in sy[keep]])), shape=(a.n_vars, len(gsyms)))
    X = sp.csr_matrix(a.X) @ M          # sums genes sharing a symbol
    for ct in CTS:
        idx = np.where(a.obs.cell_type.values == ct)[0]
        store[ct].append((sid, X[idx], a.obs.index.values[idx]))
info = {}
for ct in CTS:
    rng = np.random.default_rng(SEED); mats, ids, sm = [], [], []
    for sid, Xc, bc in store[ct]:
        n = Xc.shape[0]
        if n == 0: continue
        sel = np.sort(rng.choice(n, cap[ct], replace=False)) if n > cap[ct] else np.arange(n)
        mats.append(Xc[sel]); ids += [f"{sid}_{b}" for b in bc[sel]]; sm += [sid] * len(sel)
    X = sp.vstack(mats).tocsc()
    frac = np.asarray((X > 0).mean(0)).ravel()
    keep = ((frac >= 0.10) | np.isin(gs, list(mk[ct]))) & (frac > 0)
    df = pd.DataFrame(X[:, np.where(keep)[0]].toarray().astype("float32"), index=ids, columns=gs[keep])
    df.to_parquet(f"{OUT}/scenic_input/{tag(ct)}.parquet")
    s = pd.Series(sm, index=ids, name="sample"); s.to_frame().to_csv(f"{OUT}/scenic_input/{tag(ct)}_cell_to_sample.csv")
    info[ct] = dict(cells=df.shape[0], genes=df.shape[1], cap=cap[ct], ratio=s.value_counts().max() / s.value_counts().min())
print(pd.DataFrame(info).T)

# ---------- 3. SCENIC, one at a time ----------
def run_scenic(ct, name, seed):
    with open(f"{OUT}/scenic_{name}.log", "w") as lg:
        subprocess.run([".venv-scenic/bin/python", "src/04_grn/run_scenic.py", "--expr", f"{OUT}/scenic_input/{tag(ct)}.parquet",
                        "--name", name, "--out", OUT, "--seed", str(seed), "--workers", str(WORKERS)], stdout=lg, stderr=subprocess.STDOUT, check=True)
for ct in CTS:
    if not Path(f"{OUT}/aucell_{tag(ct)}.parquet").exists():
        run_scenic(ct, tag(ct), SEED)
if not Path(f"{OUT}/aucell_cardiomyocytes_seed1.parquet").exists():
    run_scenic("cardiomyocytes", "cardiomyocytes_seed1", SEED2)

# ---------- 4. donor-level activity + tests ----------
D, REG = [], {}
for ct in CTS:
    t = tag(ct); auc = pd.read_parquet(f"{OUT}/aucell_{t}.parquet"); reg = pd.read_csv(f"{OUT}/regulons_{t}.csv")
    reg = reg[reg.n_targets >= 10]; auc = auc[[c for c in auc.columns if c in set(reg.regulon)]]
    s = pd.read_csv(f"{OUT}/scenic_input/{t}_cell_to_sample.csv", index_col=0)["sample"].reindex(auc.index)
    d = auc.groupby(s.values).mean().reset_index().rename(columns={"index": "sample"}).melt(id_vars="sample", var_name="regulon", value_name="mean_auc")
    d["cell_type"] = ct; d["n_cells"] = d["sample"].map(s.value_counts()); D.append(d); REG[ct] = reg
D = pd.concat(D).merge(hm[["age", "group", "disease_status", "sex", "healthy"]].reset_index().rename(columns={"sample_id": "sample"}), on="sample")
D["tf"] = D.regulon.str.replace("(+)", "", regex=False)
D[["cell_type", "regulon", "tf", "sample", "age", "group", "sex", "disease_status", "healthy", "n_cells", "mean_auc"]].rename(columns={"sample": "sample_id"}).to_csv(f"{OUT}/regulon_activity_donor.csv", index=False)

rows = []
for (ct, reg), g in D.groupby(["cell_type", "regulon"]):
    r = dict(cell_type=ct, regulon=reg, tf=reg.replace("(+)", ""))
    for lab, gg in [("all", g), ("healthy", g[g.healthy])]:
        y = gg[gg.group == "young"].mean_auc; o = gg[gg.group == "old"].mean_auc
        r[f"n_young_{lab}"] = len(y); r[f"n_old_{lab}"] = len(o)
        r[f"mean_young_{lab}"] = y.mean(); r[f"mean_old_{lab}"] = o.mean(); r[f"diff_old_minus_young_{lab}"] = o.mean() - y.mean()
        r[f"t_p_{lab}"] = stats.ttest_ind(o, y, equal_var=False).pvalue if len(y) > 1 and len(o) > 1 else np.nan
        r[f"mwu_p_{lab}"] = stats.mannwhitneyu(o, y).pvalue if len(y) > 1 and len(o) > 1 else np.nan
        rho, p = stats.spearmanr(gg.age, gg.mean_auc); r[f"spearman_rho_{lab}"] = rho; r[f"spearman_p_{lab}"] = p
    rows.append(r)
T = pd.DataFrame(rows)
for lab in ["all", "healthy"]:
    for k in ["t_p", "mwu_p", "spearman_p"]:
        col = f"{k}_{lab}"; qc = col.replace("_p", "_q"); T[qc] = np.nan
        for ct, ix in T.groupby("cell_type").groups.items():
            p = T.loc[ix, col]; ok = p.notna()
            if ok.sum(): T.loc[p[ok].index, qc] = multipletests(p[ok], method="fdr_bh")[1]
T.to_csv(f"{OUT}/regulon_age_tests.csv", index=False)

# ---------- 5. markers vs regulons, hubs ----------
def universe(ct):
    return set(pq.ParquetFile(f"{OUT}/scenic_input/{tag(ct)}.parquet").schema.names) - {"__index_level_0__"}
def overlap(ct, reg):
    U = universe(ct)
    up = set(m[(m.direction == "up") & m.cell_types.apply(lambda s: ct in str(s).split(";"))].symbol) & U
    dn = set(m[(m.direction == "down") & m.cell_types.apply(lambda s: ct in str(s).split(";"))].symbol) & U
    allm = up | dn; rr = []
    for _, r in reg.iterrows():
        tg = set(r.targets.split(";")) & U; a = len(tg & allm); b = len(tg) - a; c = len(allm) - a; dd = len(U) - len(tg) - c
        rr.append(dict(cell_type=ct, regulon=r.regulon, tf=r.tf, n_targets=r.n_targets, n_up_markers=len(tg & up), n_down_markers=len(tg & dn),
                       n_markers=a, markers_up=";".join(sorted(tg & up)), markers_down=";".join(sorted(tg & dn)),
                       overlap_p=fisher_exact([[a, b], [c, dd]], alternative="greater")[1]))
    o = pd.DataFrame(rr); o["overlap_q"] = multipletests(o.overlap_p, method="fdr_bh")[1]; return o
O = pd.concat([overlap(ct, REG[ct]) for ct in CTS], ignore_index=True)
A = O.merge(T, on=["cell_type", "regulon", "tf"])
A.to_csv(f"{OUT}/regulon_marker_overlap_all.csv", index=False)
A["marker_hub"] = (A.n_markers >= 3) & (A.overlap_p < 0.05)
A["size_hub"] = A.groupby("cell_type").n_targets.transform(lambda s: s >= s.quantile(.9)) & (A.spearman_p_all < 0.05)
H = A[A.marker_hub | A.size_hub].copy()
H["hub_reason"] = np.where(H.marker_hub & H.size_hub, "markers+size", np.where(H.marker_hub, "age-marker overlap", "many targets + activity change"))
H["activity_change"] = np.where(H.diff_old_minus_young_all > 0, "up", "down")
H["holds_healthy"] = ((np.sign(H.diff_old_minus_young_healthy) == np.sign(H.diff_old_minus_young_all)) &
                      (np.sign(H.spearman_rho_healthy) == np.sign(H.spearman_rho_all)) & (H.spearman_rho_healthy.abs() >= 0.5))
def loo(r):
    g = D[(D.cell_type == r.cell_type) & (D.regulon == r.regulon)]
    rh = [stats.spearmanr(g[g["sample"] != s].age, g[g["sample"] != s].mean_auc)[0] for s in g["sample"]]
    g2 = g[g["sample"] != 1941]
    return pd.Series(dict(loo_same_sign=all(np.sign(x) == np.sign(r.spearman_rho_all) for x in rh),
                          rho_no1941=stats.spearmanr(g2.age, g2.mean_auc)[0] if len(g2) > 3 else np.nan))
H = pd.concat([H, H.apply(loo, axis=1)], axis=1).rename(columns={"tf": "TF"})
H["cell_types"] = H.cell_type
H["all_hub_cell_types"] = H.groupby("TF").cell_type.transform(lambda s: ";".join(sorted(s)))
H[["TF", "cell_types", "all_hub_cell_types", "n_targets", "n_up_markers", "n_down_markers", "markers_up", "markers_down", "overlap_p", "overlap_q",
   "hub_reason", "activity_change", "diff_old_minus_young_all", "t_p_all", "spearman_rho_all", "spearman_p_all", "diff_old_minus_young_healthy",
   "t_p_healthy", "spearman_rho_healthy", "spearman_p_healthy", "holds_healthy", "loo_same_sign", "rho_no1941"]
  ].sort_values(["cell_types", "overlap_p"]).to_csv(f"{OUT}/hub_tfs.csv", index=False)

# seed stability (cardiomyocytes)
r0 = pd.read_csv(f"{OUT}/regulons_cardiomyocytes.csv"); r1 = pd.read_csv(f"{OUT}/regulons_cardiomyocytes_seed1.csv")
both = set(r0.regulon) & set(r1.regulon)
print("seed stability: regulons", len(r0), len(r1), "shared", len(both))

# ---------- figure ----------
sys.path.insert(0, "src/08_report"); import figures as rf
rf.fig_regulon_heatmap(pd.read_csv(f"{OUT}/hub_tfs.csv"), pd.read_csv(f"{OUT}/regulon_age_tests.csv"), f"{OUT}/fig6_regulon_heatmap.png")
