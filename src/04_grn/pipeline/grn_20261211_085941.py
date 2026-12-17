#ST
# Agent-generated final script for stage 'grn', run 20261211_085941.
# Results: analysis_results/grn_20261211_085941
# Run from the project root: python src/04_grn/pipeline/grn_20261211_085941.py

"""Standalone SCENIC stage (heart). Run from project root in the main env."""
import os, re, json, subprocess, sys, time
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from math import factorial
from scipy import stats
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

OUT = "analysis_results/grn_20261211_085941"
DE = "analysis_results/de_markers_20261211_085439"
AGEG = "analysis_results/bubbletree_20261211_085325/age_groups.csv"
SEED, WORKERS = 0, 8
CTS = ['cardiomyocytes','endocardial cells','endothelial cells','fibroblasts','macrophages','pericytes','smooth muscle cells','neurons']
os.makedirs(OUT + "/scenic_input", exist_ok=True)
print("de_markers folder:", DE)

am = pd.read_csv(f"{DE}/age_markers.csv"); am['ctl'] = am.cell_types.str.split(';')
ag = pd.read_csv(AGEG); agm = ag.set_index('sample').age_group; agev = ag.set_index('sample').age
meta = pd.DataFrame(json.load(open("data/broad/metadata.json"))); meta = meta[meta.tissue == 'heart']
dis = {f"Sample_{s}": d for s, d in meta.set_index('sample_id').disease_status.items()}
healthy = lambda s: dis[s] in ('normal', 'healthy')
tfs = set(open("data/scenic/allTFs_hg38.txt").read().split())
tag = lambda c: "heart_" + re.sub(r'[^a-z0-9]+', '_', c.lower()).strip('_')
tags = {c: tag(c) for c in CTS}
ads = {s: sc.read_h5ad(f"output/processed_h5ad/Sample_{s}_processed.h5ad") for s in meta.sample_id}

def sym_matrix(a, idx):
    X = a.X[idx]; X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    sy = a.var['symbol'].astype(str).values
    keep = np.array([not s.startswith('ENSG') and s not in ('nan', '') for s in sy])
    X = X[:, keep]; sy = sy[keep]
    E = X.copy(); E.data = np.expm1(E.data)
    codes, uni = pd.factorize(sy)
    M = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(uni)))
    S = E @ M; S.data = np.log1p(S.data)
    return S.tocsr(), uni

def build(ct, seed=SEED, minfrac=0.10, tffrac=0.05):
    n = {s: (ads[s].obs.cell_type == ct).sum() for s in ads}
    ok = {s: v for s, v in n.items() if v >= 20}
    cap = int(min(300, max(200, np.percentile(list(ok.values()), 25))))
    rng = np.random.default_rng(seed); mats = []; info = []
    for s, v in ok.items():
        idx = np.where(ads[s].obs.cell_type.values == ct)[0]
        if v > cap: idx = np.sort(rng.choice(idx, cap, replace=False))
        mats.append(sym_matrix(ads[s], idx))
        info += [(f"Sample_{s}_{b}", f"Sample_{s}") for b in ads[s].obs_names[idx]]
    allg = sorted(set().union(*[set(u) for _, u in mats])); gi = {g: i for i, g in enumerate(allg)}
    blocks = []
    for S, u in mats:
        S = S.tocoo(); cols = np.array([gi[g] for g in u])[S.col]
        blocks.append(sp.csr_matrix((S.data, (S.row, cols)), shape=(S.shape[0], len(allg))))
    X = sp.vstack(blocks).tocsr()
    frac = np.asarray((X > 0).mean(0)).ravel(); allg = np.array(allg)
    marks = set(am[am.ctl.apply(lambda l: ct in l)].symbol)
    keep = ((frac >= minfrac) | np.isin(allg, list(marks)) | ((frac >= tffrac) & np.isin(allg, list(tfs)))) & (frac > 0)
    df = pd.DataFrame(X[:, keep].toarray().astype('float32'), index=[x[0] for x in info], columns=allg[keep])
    c2s = pd.DataFrame(info, columns=['cell', 'sample']).set_index('cell')
    return df, c2s, cap, c2s['sample'].value_counts(), marks, ok

built = {}
for ct in CTS:
    df, c2s, cap, per, marks, ok = build(ct); built[ct] = (df, c2s, cap, per, marks, ok)
    df.to_parquet(f"{OUT}/scenic_input/{tags[ct]}.parquet"); c2s.to_csv(f"{OUT}/scenic_input/{tags[ct]}_cell2sample.csv")
    print(ct, df.shape, "cap", cap, "max/min donor", round(per.max() / per.min(), 1))

def run_scenic(name, expr, seed):
    if os.path.exists(f"{OUT}/aucell_{name}.parquet"): return
    t0 = time.time()
    with open(f"{OUT}/scenic_{name}.log", "w") as f:
        subprocess.run([".venv-scenic/bin/python", "src/04_grn/run_scenic.py", "--expr", expr, "--name", name, "--out", OUT,
                        "--seed", str(seed), "--workers", str(WORKERS)], stdout=f, stderr=subprocess.STDOUT, check=True)
    print(name, "done in", int(time.time() - t0), "s")

for ct in CTS:   # one at a time
    run_scenic(tags[ct], f"{OUT}/scenic_input/{tags[ct]}.parquet", SEED)
run_scenic("heart_cardiomyocytes_seed1", f"{OUT}/scenic_input/heart_cardiomyocytes.parquet", 1)  # stability check

def analyse(ct):
    t = tags[ct]; df, c2s, cap, per, marks, ok = built[ct]
    reg = pd.read_csv(f"{OUT}/regulons_{t}.csv"); au = pd.read_parquet(f"{OUT}/aucell_{t}.parquet")
    reg = reg[reg.n_targets >= 10].copy(); au = au[[r for r in reg.regulon if r in au.columns]]
    donor = au.join(c2s['sample']).groupby('sample').mean()
    act = donor.reset_index().melt(id_vars='sample', var_name='regulon', value_name='aucell')
    act['tf'] = act.regulon.str.replace(r'\(.*\)', '', regex=True)
    act['age'] = act['sample'].map(agev); act['age_group'] = act['sample'].map(agm); act['disease_status'] = act['sample'].map(dis)
    act['cell_type'] = ct; act['tissue'] = 'heart'
    rows = []
    for r, g in act.groupby('regulon'):
        d = {'tissue': 'heart', 'cell_type': ct, 'regulon': r, 'tf': g.tf.iloc[0]}
        for nm, sub in [('all', g), ('healthy', g[g['sample'].map(healthy)])]:
            y = sub[sub.age_group == 'young'].aucell; o = sub[sub.age_group == 'old'].aucell
            d[f'n_young_{nm}'] = len(y); d[f'n_old_{nm}'] = len(o)
            d[f'diff_old_minus_young_{nm}'] = o.mean() - y.mean()
            d[f't_p_{nm}'] = stats.ttest_ind(o, y, equal_var=False).pvalue if len(y) > 1 and len(o) > 1 else np.nan
            d[f'mw_p_{nm}'] = stats.mannwhitneyu(o, y).pvalue if len(y) > 1 and len(o) > 1 else np.nan
            rho, p = stats.spearmanr(sub.age, sub.aucell)
            if abs(rho) >= 0.999999: p = min(1.0, 2 / factorial(len(sub)))
            d[f'spearman_rho_{nm}'] = rho; d[f'spearman_p_{nm}'] = p
        rows.append(d)
    tests = pd.DataFrame(rows)
    for nm in ['all', 'healthy']: tests[f't_padj_{nm}'] = multipletests(tests[f't_p_{nm}'].fillna(1), method='fdr_bh')[1]
    tests['spearman_padj_all'] = multipletests(tests.spearman_p_all.fillna(1), method='fdr_bh')[1]
    ups = set(am[(am.direction == 'up') & am.ctl.apply(lambda l: ct in l)].symbol)
    dns = set(am[(am.direction == 'down') & am.ctl.apply(lambda l: ct in l)].symbol)
    bg = set(df.columns); mk = (ups | dns) & bg; N = len(bg); ov = []
    for _, r in reg.iterrows():
        tg = set(r.targets.split(';')) if isinstance(r.targets, str) else set()
        nu = len(tg & ups & bg); nd = len(tg & dns & bg); k = nu + nd
        p = fisher_exact([[k, len(mk) - k], [len(tg & bg) - k, N - len(mk) - (len(tg & bg) - k)]], alternative='greater')[1]
        ov.append({'regulon': r.regulon, 'n_targets': r.n_targets, 'n_up_markers': nu, 'n_down_markers': nd, 'n_markers_total': k,
                   'p_overlap': p, 'marker_targets': ';'.join(sorted(tg & (ups | dns)))})
    ov = pd.DataFrame(ov); ov['padj_overlap'] = multipletests(ov.p_overlap, method='fdr_bh')[1]
    return act, tests.merge(ov, on='regulon')

res = {ct: analyse(ct) for ct in CTS}
alla = pd.concat([res[c][0] for c in CTS], ignore_index=True)
allt = pd.concat([res[c][1] for c in CTS], ignore_index=True)
alla.to_csv(f"{OUT}/regulon_activity_donor.csv", index=False)
allt.to_csv(f"{OUT}/regulon_age_tests.csv", index=False)

def hubs(t_):
    t_ = t_.copy()
    A = t_.padj_overlap < 0.1; B = (t_.p_overlap < 0.05) & (t_.n_markers_total >= 3)
    top = t_.sort_values(['n_markers_total', 'n_targets'], ascending=False).head(3).index
    C = t_.index.isin(top) & (t_.n_markers_total >= 3)
    t_['hub_reason'] = np.where(A, 'padj_overlap<0.1', np.where(B, 'p_overlap<0.05 & >=3 markers', np.where(C, 'top3 by n markers (>=3)', '')))
    return t_[t_.hub_reason != '']
H = pd.concat([hubs(allt[allt.cell_type == c]) for c in CTS], ignore_index=True)
H['TF'] = H.tf; H['cell_types'] = H.cell_type
H['direction_activity'] = np.where(H.diff_old_minus_young_all > 0, 'up_with_age', 'down_with_age')
H['activity_change_all'] = (H.t_p_all < 0.05) | (H.spearman_p_all < 0.05)
H['holds_healthy_only'] = H.activity_change_all & (np.sign(H.diff_old_minus_young_healthy) == np.sign(H.diff_old_minus_young_all)) & ((H.t_p_healthy < 0.05) | (H.spearman_p_healthy < 0.05))
H['all_hub_cell_types'] = H.groupby('TF').cell_types.transform(lambda s: ';'.join(s)); H['ct_tag'] = H.cell_types.map(tags)
cols = ['TF','cell_types','tissue','all_hub_cell_types','n_targets','n_up_markers','n_down_markers','p_overlap','padj_overlap',
        'diff_old_minus_young_all','t_p_all','spearman_rho_all','spearman_p_all','diff_old_minus_young_healthy','t_p_healthy',
        'spearman_rho_healthy','spearman_p_healthy','direction_activity','activity_change_all','holds_healthy_only']
extra = ['hub_reason','regulon','ct_tag','marker_targets','t_padj_all','spearman_padj_all','mw_p_all','mw_p_healthy']
H = H[cols + extra].sort_values(['cell_types', 'p_overlap']); H.to_csv(f"{OUT}/hub_tfs.csv", index=False)

# seed stability
r0 = pd.read_csv(f"{OUT}/regulons_heart_cardiomyocytes.csv"); r1 = pd.read_csv(f"{OUT}/regulons_heart_cardiomyocytes_seed1.csv")
r0 = r0[r0.n_targets >= 10]; r1 = r1[r1.n_targets >= 10]
print("cardiomyocyte regulons seed0/seed1/common:", len(r0), len(r1), len(set(r0.tf) & set(r1.tf)))

sys.path.insert(0, "src/08_report"); import figures as rf
rf.fig_regulon_heatmap(pd.read_csv(f"{OUT}/hub_tfs.csv"), pd.read_csv(f"{OUT}/regulon_age_tests.csv"), f"{OUT}/fig6_regulon_heatmap.png")
print("done (decision log written by hand)")
