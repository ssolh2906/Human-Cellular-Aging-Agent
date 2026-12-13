#ST
# Agent-generated final script for stage 'grn', run 20261211_072447.
# Results: analysis_results/grn_20261211_072447
# Run from the project root: python src/04_grn/pipeline/grn_20261211_072447.py

import json, os, sys, subprocess, time, shutil
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy.stats import fisher_exact, spearmanr, ttest_ind, mannwhitneyu
from statsmodels.stats.multitest import multipletests

OUT = 'analysis_results/grn_20261211_072447'
DE = 'analysis_results/de_markers_20261211_071939'
AG = 'analysis_results/bubbletree_20261211_071828/age_groups.csv'
os.makedirs(OUT + '/scenic_input', exist_ok=True)
print('age markers from', DE)
# cell type -> (cap per donor, min fraction of cells expressing a gene)
CFG = {'astrocytes': (270, .05), 'neurons': (600, .10), 'oligodendrocyte progenitor cells': (200, .05),
       'oligodendrocytes': (500, .05), 'phagocytes': (200, .05)}
tag = lambda c: 'brain_' + c.replace('/', '_').replace(' ', '_')
md = json.load(open('data/broad/metadata.json'))
brain = [m for m in md if m['tissue'] == 'brain']
ag = pd.read_csv(AG).set_index('sample')
meta = pd.DataFrame([{'sample': f"Sample_{m['sample_id']}", 'age': float(m['age']), 'disease_status': m['disease_status']} for m in brain]).set_index('sample')
meta['age_group'] = ag.age_group
meta['healthy'] = meta.disease_status.eq('healthy')
am = pd.read_csv(DE + '/age_markers.csv')
TF = set(open('data/scenic/allTFs_hg38.txt').read().split())

ads = {s: sc.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad') for s in meta.index}
sym_map = {}
for a in ads.values():
    sym_map.update(dict(zip(a.var_names, a.var['symbol'])))

mats = {}
for c, (cap, minfrac) in CFG.items():
    rng = np.random.default_rng(0)
    parts, smp = [], []
    for s, a in ads.items():
        w = np.where(a.obs.cell_type.values == c)[0]
        if len(w) > cap:
            w = rng.choice(w, cap, replace=False)
        if len(w) == 0:
            continue
        sub = a[w]
        Xd = sub.X.toarray() if sp.issparse(sub.X) else sub.X
        parts.append(pd.DataFrame(Xd, index=[f'{s}_{b}' for b in sub.obs_names], columns=sub.var_names).astype('float32'))
        smp += [s] * len(w)
    X = pd.concat(parts).fillna(0).astype('float32')
    X.columns = [sym_map[g] for g in X.columns]
    X = X.loc[:, ~X.columns.str.startswith('ENSG')]
    X = X.T.groupby(level=0).sum().T
    mk = set(sy for sy, cc in zip(am.symbol, am.cell_types) if c in cc.split('; '))
    X = X.loc[:, ((X > 0).mean() >= minfrac) | X.columns.isin(mk)].astype('float32')
    pd.Series(smp, index=X.index, name='sample').to_frame().to_csv(f'{OUT}/scenic_input/{tag(c)}_cells.csv')
    X.to_parquet(f'{OUT}/scenic_input/{tag(c)}.parquet')
    mats[c] = X
    print(c, X.shape, 'donor ratio', pd.Series(smp).value_counts().agg(lambda v: v.max() / v.min()))

def run(name, seed):
    t = time.time()
    with open(f'{OUT}/scenic_{name}.log', 'w') as lf:
        subprocess.run(['.venv-scenic/bin/python', 'src/04_grn/run_scenic.py', '--expr', f'{OUT}/scenic_input/{name}.parquet',
                        '--name', name, '--out', OUT, '--seed', str(seed), '--workers', '8'], stdout=lf, stderr=subprocess.STDOUT, check=True)
    print(name, 'done', round((time.time() - t) / 60, 1), 'min')

for c in CFG:
    run(tag(c), 0)
# stability check: astrocytes, seed 1
shutil.copy(f'{OUT}/scenic_input/{tag("astrocytes")}.parquet', f'{OUT}/scenic_input/{tag("astrocytes")}_seed1.parquet')
run(tag('astrocytes') + '_seed1', 1)

def analyze(c):
    t = tag(c)
    A = pd.read_parquet(f'{OUT}/aucell_{t}.parquet')
    R = pd.read_csv(f'{OUT}/regulons_{t}.csv')
    R = R[R.n_targets >= 10]
    A = A[[r for r in R.regulon if r in A.columns]]
    smp = pd.read_csv(f'{OUT}/scenic_input/{t}_cells.csv', index_col=0)['sample'].reindex(A.index)
    D = A.groupby(smp.values).mean()
    act = D.stack().rename('mean_aucell').reset_index()
    act.columns = ['sample', 'regulon', 'mean_aucell']
    act = act.join(meta, on='sample')
    act['cell_type'] = c
    act['tissue'] = 'brain'
    rows = []
    for r in D.columns:
        row = dict(tissue='brain', cell_type=c, regulon=r, tf=R.set_index('regulon').loc[r, 'tf'])
        for lab, sel in [('all', meta.index), ('healthy', meta.index[meta.healthy])]:
            d = D.loc[[s for s in sel if s in D.index], r]
            m = meta.loc[d.index]
            y = d[m.age_group == 'young']; o = d[m.age_group == 'old']
            row[f'n_young_{lab}'] = len(y); row[f'n_old_{lab}'] = len(o)
            row[f'diff_old_minus_young_{lab}'] = o.mean() - y.mean()
            row[f't_p_{lab}'] = ttest_ind(o, y, equal_var=False).pvalue if len(y) >= 2 and len(o) >= 2 else np.nan
            row[f'mw_p_{lab}'] = mannwhitneyu(o, y).pvalue if len(y) >= 1 and len(o) >= 1 else np.nan
            if len(d) >= 4:
                rho, p = spearmanr(m.age, d)
            else:
                rho, p = np.nan, np.nan
            row[f'spearman_rho_{lab}'] = rho; row[f'spearman_p_{lab}'] = p
        rows.append(row)
    T = pd.DataFrame(rows)
    for lab in ['all', 'healthy']:
        for k in ['t_p', 'spearman_p']:
            ok = T[f'{k}_{lab}'].notna()
            T.loc[ok, f'{k.replace("_p", "")}_padj_{lab}'] = multipletests(T.loc[ok, f'{k}_{lab}'], method='fdr_bh')[1]
    genes = set(mats[c].columns)
    inc = am.cell_types.apply(lambda s: c in s.split('; '))
    up = set(am.symbol[(am.list == 'up') & inc]) & genes
    dn = set(am.symbol[(am.list == 'down') & inc]) & genes
    mk = up | dn; N = len(genes); ov = []
    for _, r in R.iterrows():
        tg = set(r.targets.split(';')) & genes
        nu, nd = len(tg & up), len(tg & dn); k = nu + nd
        p = fisher_exact([[k, len(tg) - k], [len(mk) - k, N - len(tg) - len(mk) + k]], alternative='greater')[1]
        ov.append(dict(regulon=r.regulon, n_targets=r.n_targets, n_up_markers=nu, n_down_markers=nd, p_overlap=p, motif_support=r.motif_support))
    ov = pd.DataFrame(ov)
    ov['padj_overlap'] = multipletests(ov.p_overlap, method='fdr_bh')[1]
    T = T.merge(ov, on='regulon')
    T['n_markers_in_matrix'] = len(mk)
    return act, T

acts, Ts = [], []
for c in CFG:
    a_, T_ = analyze(c); acts.append(a_); Ts.append(T_)
ACT = pd.concat(acts); TT = pd.concat(Ts)
TT['n_markers'] = TT.n_up_markers + TT.n_down_markers
TT['direction_activity'] = np.where(TT.diff_old_minus_young_all > 0, 'up_with_age', 'down_with_age')
TT['activity_change_all'] = (TT.t_p_all < 0.05) | (TT.spearman_p_all < 0.05)
hc = ((TT.t_p_healthy < 0.05) | (TT.spearman_p_healthy < 0.05)) & (np.sign(TT.diff_old_minus_young_healthy) == np.sign(TT.diff_old_minus_young_all))
TT['holds_healthy_only'] = TT.activity_change_all & hc
TT['hub'] = (TT.padj_overlap < 0.1) | ((TT.p_overlap < 0.05) & (TT.n_markers >= 3)) | (TT.activity_change_all & (TT.n_markers >= 3))
TT['cell_type_tag'] = TT.cell_type.map(tag)

def basis(r):
    b = []
    if r.padj_overlap < 0.1: b.append('overlap_padj<0.1')
    if r.p_overlap < 0.05 and r.n_markers >= 3: b.append('overlap_p<0.05&>=3markers')
    if r.activity_change_all and r.n_markers >= 3: b.append('activity_change&>=3markers')
    return ';'.join(b)

H = TT[TT.hub].copy()
H['hub_basis'] = H.apply(basis, axis=1)
H['TF'] = H.tf; H['cell_types'] = H.cell_type
H['all_hub_cell_types'] = H.TF.map(H.groupby('TF').cell_types.apply(lambda s: ';'.join(sorted(s))))
cols = ['TF', 'cell_types', 'tissue', 'all_hub_cell_types', 'n_targets', 'n_up_markers', 'n_down_markers', 'p_overlap', 'padj_overlap',
        'diff_old_minus_young_all', 't_p_all', 'spearman_rho_all', 'spearman_p_all', 'diff_old_minus_young_healthy', 't_p_healthy',
        'spearman_rho_healthy', 'spearman_p_healthy', 'direction_activity', 'activity_change_all', 'holds_healthy_only']
H = H[cols + ['hub_basis', 'cell_type_tag', 'regulon']].sort_values(['cell_types', 'p_overlap'])
H.to_csv(f'{OUT}/hub_tfs.csv', index=False)
TT.to_csv(f'{OUT}/regulon_age_tests.csv', index=False)
ACT.to_csv(f'{OUT}/regulon_activity_donor.csv', index=False)

sys.path.insert(0, 'src/08_report')
import figures as rf
rf.fig_regulon_heatmap(pd.read_csv(f'{OUT}/hub_tfs.csv'), pd.read_csv(f'{OUT}/regulon_age_tests.csv'), f'{OUT}/fig6_regulon_heatmap.png')
print('hubs', len(H))
