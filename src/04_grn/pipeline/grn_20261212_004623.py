#ST
# Agent-generated final script for stage 'grn', run 20261212_004623.
# Results: analysis_results/grn_20261212_004623
# Run from the project root: python src/04_grn/pipeline/grn_20261212_004623.py

"""Reproduce the GRN stage (run grn_20261212_004623): per-tissue, per-cell-type pySCENIC + regulon age tests + hub TFs."""
import json, re, subprocess, sys, os, time
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests

OUT = "analysis_results/grn_20261212_004623"
DE = "analysis_results/de_markers_20261212_003854"
AGE = "analysis_results/bubbletree_20261212_003719/age_groups.csv"
SEED = 0
HEALTHY = {'heart': 'normal', 'brain': 'healthy'}
targets = {'brain': ['astrocytes', 'neurons', 'oligodendrocytes', 'oligodendrocyte progenitor cells'],
           'heart': ['cardiomyocytes', 'endocardial cells', 'fibroblasts', 'macrophages', 'pericytes', 'smooth muscle cells']}
order = ['heart_fibroblasts', 'heart_endocardial_cells', 'heart_cardiomyocytes', 'brain_oligodendrocytes', 'brain_astrocytes', 'brain_neurons',
         'brain_oligodendrocyte_progenitor_cells', 'heart_pericytes', 'heart_macrophages', 'heart_smooth_muscle_cells']
os.makedirs(f"{OUT}/scenic_input", exist_ok=True)
tag = lambda t, c: t + '_' + re.sub(r'[^a-z0-9]+', '_', c.lower()).strip('_')

md = pd.DataFrame(json.load(open("data/broad/metadata.json"))); md['sample'] = 'Sample_' + md.sample_id.astype(str)
ag = pd.read_csv(AGE).merge(md[['sample', 'disease_status', 'sex']], on='sample'); ag = ag[ag.tissue.isin(targets)]
am = pd.read_csv(f"{DE}/age_markers.csv")
tfs = set(l.strip() for l in open("data/scenic/allTFs_hg38.txt") if l.strip())

# ---- cell counts per donor x cell type, caps
rows = []
for s in ag['sample']:
    a = ad.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad", backed='r')
    for k, v in a.obs.cell_type.value_counts().items(): rows.append((s, k, v))
cc = pd.DataFrame(rows, columns=['sample', 'cell_type', 'n']).merge(ag, on='sample')
caps = {}
for t, cs in targets.items():
    for c in cs:
        n = cc[(cc.tissue == t) & (cc.cell_type == c) & (cc.n >= 20)].n
        caps[(t, c)] = int(min(max(np.percentile(n, 25), 200), 300))

# ---- matrices
parts = {k: [] for k in caps}
for t in targets:
    for s in ag[ag.tissue == t]['sample']:
        a = ad.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad"); sym = a.var['symbol'].astype(str).values
        for c in targets[t]:
            idx = np.where(a.obs.cell_type.values == c)[0]
            if len(idx) < 20: continue
            if len(idx) > caps[(t, c)]: idx = np.sort(np.random.default_rng(0).choice(idx, caps[(t, c)], replace=False))
            parts[(t, c)].append((s, a.obs_names[idx].astype(str), a.X[idx], sym))
mats, info = {}, {}
for (t, c), lst in parts.items():
    dfs, samp = [], []
    for s, bc, X, sym in lst:
        keep = ~pd.Series(sym).str.match(r'^ENSG\d+').values
        X = X[:, np.where(keep)[0]]; sy = sym[keep]
        u, inv = np.unique(sy, return_inverse=True)
        M = sp.csr_matrix((np.ones(len(inv)), (np.arange(len(inv)), inv)), shape=(len(inv), len(u)))
        dfs.append(pd.DataFrame((X @ M).toarray().astype('float32'), columns=u, index=[f"{s}_{b}" for b in bc])); samp += [s] * len(bc)
    df = pd.concat(dfs).fillna(0).astype('float32')
    mk_t = set(am[(am.tissue == t) & am.cell_types.fillna('').apply(lambda x: c in x.split(';'))].gene)
    keepg = ((df > 0).mean() >= 0.10) | (df.columns.isin(mk_t) & ((df > 0).sum() >= 10))
    df = df.loc[:, keepg]; tg = tag(t, c)
    df.to_parquet(f"{OUT}/scenic_input/{tg}.parquet")
    pd.DataFrame({'cell': df.index, 'sample': samp}).to_csv(f"{OUT}/scenic_input/{tg}_cells.csv", index=False)
    mats[tg] = df; info[tg] = dict(tissue=t, cell_type=c)

# ---- SCENIC, one cell type at a time (+ seed-1 re-run of fibroblasts)
def run(tg, name, seed):
    if os.path.exists(f"{OUT}/aucell_{name}.parquet"): return
    src = f"{OUT}/scenic_input/{tg}.parquet"
    if name != tg:
        import shutil; shutil.copy(src, f"{OUT}/scenic_input/{name}.parquet"); src = f"{OUT}/scenic_input/{name}.parquet"
    with open(f"{OUT}/scenic_{name}.log", "w") as f:
        subprocess.run([".venv-scenic/bin/python", "src/04_grn/run_scenic.py", "--expr", src, "--name", name, "--out", OUT,
                        "--seed", str(seed), "--workers", "8"], stdout=f, stderr=subprocess.STDOUT, check=True)
for tg in order: run(tg, tg, SEED)
run('heart_fibroblasts', 'heart_fibroblasts_seed1', 1)

# ---- analysis
ageinfo = ag.set_index('sample')
def analyse(tg):
    t, c = info[tg]['tissue'], info[tg]['cell_type']
    reg = pd.read_csv(f"{OUT}/regulons_{tg}.csv"); reg = reg[reg.n_targets >= 10].copy()
    au = pd.read_parquet(f"{OUT}/aucell_{tg}.parquet")[reg.regulon.values]
    cm = pd.read_csv(f"{OUT}/scenic_input/{tg}_cells.csv").set_index('cell')
    don = au.groupby(cm.loc[au.index, 'sample'].values).mean()
    d = don.copy(); d['sample'] = d.index
    long = d.melt(id_vars='sample', var_name='regulon', value_name='mean_aucell')
    long['tf'] = long.regulon.str.replace(r'\(.\)$', '', regex=True)
    long = long.merge(ag[['sample', 'age', 'age_group', 'disease_status']], on='sample')
    long['healthy'] = long.disease_status == HEALTHY[t]; long['n_cells'] = long['sample'].map(cm['sample'].value_counts())
    long['tissue'] = t; long['cell_type'] = c; long['cell_type_tag'] = tg
    ages = ageinfo.loc[don.index]; ag_ = ages.age_group.values; a = ages.age.values.astype(float)
    hm = (ages.disease_status == HEALTHY[t]).values
    def cmp(x, m):
        y = x[m & (ag_ == 'young')]; o = x[m & (ag_ == 'old')]
        diff = o.mean() - y.mean() if len(y) and len(o) else np.nan
        ok = len(y) >= 2 and len(o) >= 2
        p = stats.ttest_ind(o, y, equal_var=False).pvalue if ok else np.nan
        mw = stats.mannwhitneyu(o, y).pvalue if ok else np.nan
        rho, sp_ = stats.spearmanr(x[m], a[m]) if m.sum() >= 4 else (np.nan, np.nan)
        return diff, p, mw, rho, sp_, len(y), len(o)
    rows = []
    for rg in reg.regulon:
        x = don[rg].values; A = cmp(x, np.ones(len(don), bool)); H = cmp(x, hm)
        rows.append(dict(regulon=rg, diff_old_minus_young_all=A[0], t_p_all=A[1], mw_p_all=A[2], spearman_rho_all=A[3], spearman_p_all=A[4], n_young_all=A[5], n_old_all=A[6],
                         diff_old_minus_young_healthy=H[0], t_p_healthy=H[1], mw_p_healthy=H[2], spearman_rho_healthy=H[3], spearman_p_healthy=H[4], n_young_healthy=H[5], n_old_healthy=H[6]))
    T = pd.DataFrame(rows)
    for col in ['t_p_all', 't_p_healthy', 'spearman_p_all', 'spearman_p_healthy']:
        ok = T[col].notna(); T.loc[ok, col.replace('_p_', '_padj_')] = multipletests(T.loc[ok, col], method='fdr_bh')[1]
    sub = am[(am.tissue == t) & am.cell_types.fillna('').apply(lambda x: c in x.split(';'))]
    bg = set(mats[tg].columns); up = set(sub[sub.direction == 'up'].gene) & bg; dn = set(sub[sub.direction == 'down'].gene) & bg; mkr = up | dn
    ov = []
    for _, r in reg.iterrows():
        tg_ = set(r.targets.split(';')); nu = len(tg_ & up); nd = len(tg_ & dn); k = nu + nd
        tab = [[k, len(mkr) - k], [len(tg_) - k, len(bg) - len(tg_) - (len(mkr) - k)]]
        ov.append(dict(regulon=r.regulon, n_up_markers=nu, n_down_markers=nd, p_overlap=stats.fisher_exact(tab, alternative='greater')[1],
                       up_markers=';'.join(sorted(tg_ & up)), down_markers=';'.join(sorted(tg_ & dn))))
    O = pd.DataFrame(ov); O['padj_overlap'] = multipletests(O.p_overlap, method='fdr_bh')[1]
    R = reg[['regulon', 'tf', 'n_targets', 'motif_support']].merge(T, on='regulon').merge(O, on='regulon')
    R['tissue'] = t; R['cell_type'] = c; R['cell_type_tag'] = tg; R['n_age_markers_in_matrix'] = len(mkr)
    return R, long

res = [analyse(tg) for tg in order]
RR = pd.concat([r for r, _ in res], ignore_index=True); LL = pd.concat([l for _, l in res], ignore_index=True)
LL.to_csv(f"{OUT}/regulon_activity_donor.csv", index=False)

def loo(grp):
    x = grp.sort_values('sample'); v = x.mean_aucell.values; a = x.age.values; r0 = stats.spearmanr(v, a)[0]
    rs = [stats.spearmanr(np.delete(v, i), np.delete(a, i))[0] for i in range(len(v))]
    return pd.Series(dict(loo_min_rho=min(rs), loo_max_rho=max(rs), loo_stable=bool(np.sign(min(rs)) == np.sign(max(rs)) == np.sign(r0))))
lo = LL.groupby(['cell_type_tag', 'regulon']).apply(loo, include_groups=False).reset_index()
RR = RR.merge(lo, on=['cell_type_tag', 'regulon'])
RR['activity_change_all'] = (RR.t_p_all < 0.05) | (RR.spearman_p_all < 0.05)
RR['direction_activity'] = np.where(RR.diff_old_minus_young_all > 0, 'up_with_age', 'down_with_age')
same = np.sign(RR.diff_old_minus_young_healthy) == np.sign(RR.diff_old_minus_young_all)
RR['holds_healthy_only'] = (RR.activity_change_all & same & ((RR.t_p_healthy < 0.05) | (RR.spearman_p_healthy < 0.05))
                            & (RR.n_young_healthy >= 2) & (RR.n_old_healthy >= 2))   # brain: only 1 healthy young donor -> False
RR['n_age_markers'] = RR.n_up_markers + RR.n_down_markers
q = RR.groupby('cell_type_tag').n_targets.transform(lambda x: x.quantile(0.9))
RR['hub_overlap'] = (RR.n_age_markers >= 2) & (RR.p_overlap < 0.05)
RR['hub_large_active'] = (RR.n_targets >= q) & RR.activity_change_all
RR['is_hub'] = RR.hub_overlap | RR.hub_large_active
RR['hub_reason'] = np.select([RR.hub_overlap & RR.hub_large_active, RR.hub_overlap, RR.hub_large_active], ['markers+large_active', 'marker_overlap', 'large_and_active'], '')
RR.drop(columns=['targets'], errors='ignore').to_csv(f"{OUT}/regulon_age_tests.csv", index=False)

H = RR[RR.is_hub].copy().rename(columns={'tf': 'TF'}); H['cell_types'] = H.cell_type
H['all_hub_cell_types'] = H.groupby(['TF', 'tissue']).cell_type.transform(lambda x: ';'.join(sorted(x)))
cols = ['TF', 'cell_types', 'tissue', 'all_hub_cell_types', 'n_targets', 'n_up_markers', 'n_down_markers', 'p_overlap', 'padj_overlap', 'diff_old_minus_young_all', 't_p_all',
        'spearman_rho_all', 'spearman_p_all', 'diff_old_minus_young_healthy', 't_p_healthy', 'spearman_rho_healthy', 'spearman_p_healthy', 'direction_activity',
        'activity_change_all', 'holds_healthy_only', 'hub_reason', 'loo_stable', 'loo_min_rho', 'loo_max_rho', 'up_markers', 'down_markers', 'regulon', 'cell_type_tag']
H[cols].sort_values(['tissue', 'cell_types', 'p_overlap']).to_csv(f"{OUT}/hub_tfs.csv", index=False)

sys.path.insert(0, "src/08_report"); import figures as rf
rf.fig_regulon_heatmap(pd.read_csv(f"{OUT}/hub_tfs.csv"), pd.read_csv(f"{OUT}/regulon_age_tests.csv"), f"{OUT}/fig6_regulon_heatmap.png")
