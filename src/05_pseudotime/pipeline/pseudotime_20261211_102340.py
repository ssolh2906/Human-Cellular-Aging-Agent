#ST
# Agent-generated final script for stage 'pseudotime', run 20261211_102340.
# Results: analysis_results/pseudotime_20261211_102340
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261211_102340.py

"""Heart pseudotime stage (age-anchored Palantir axis), run pseudotime_20261211_102340. Run from the project root."""
import os, sys, glob, json, itertools, subprocess, warnings
import numpy as np, pandas as pd, anndata as an, scanpy as sc, scipy.sparse as sp
from scipy.stats import spearmanr, mannwhitneyu, binomtest, rankdata
from sklearn.neighbors import NearestNeighbors
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
sys.path.insert(0, 'src/08_report'); import figures as rf

OUT = 'analysis_results/pseudotime_20261211_102340'
GRN = 'analysis_results/grn_20261211_085941/'
DE = 'analysis_results/de_markers_20261211_085439/'
BT = 'analysis_results/bubbletree_20261211_085325'
os.makedirs(OUT + '/palantir_input', exist_ok=True)
EXCLUDED = ['Sample_1941']; ROOT = 'Sample_1939'

# ---- metadata, age groups, flags, tags
md = pd.DataFrame(json.load(open('data/broad/metadata.json')))
meta = md[md.tissue == 'heart'].copy(); meta['sample'] = 'Sample_' + meta.sample_id.astype(str); meta = meta.set_index('sample')
meta['age'] = meta.age.astype(float)
meta['age_group'] = pd.read_csv(BT + '/age_groups.csv').set_index('sample').age_group
meta['healthy'] = meta.disease_status == 'normal'
open(OUT + '/excluded_samples.txt', 'w').write('\n'.join(EXCLUDED) + '\n')
inc = [s for s in meta.index if s not in EXCLUDED]
cl = pd.read_csv(DE + 'celltype_labels.csv'); cl['bubble'] = cl.bubble.astype(str)
fl = cl[cl.flag.notna()]; flagged = set(zip(fl['sample'], fl.bubble))
am = pd.read_csv(DE + 'age_markers.csv')
hub = pd.read_csv(GRN + 'hub_tfs.csv')
tags = sorted(os.path.basename(f)[len('regulons_'):-4] for f in glob.glob(GRN + 'regulons_heart_*.csv') if 'seed1' not in f)

recs = []
for s in meta.index:
    b = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad', backed='r')
    o = b.obs[['cell_type', 'leiden']].copy(); o['fl'] = [(s, str(l)) in flagged for l in o.leiden]; o['s'] = s; recs.append(o)
al = pd.concat(recs); okc = al[(al.cell_type != 'unknown') & ~al.fl & al.s.isin(inc)]
plan = {}
for t in tags:
    lab = t[len('heart_'):].replace('_', ' ')
    n = okc[okc.cell_type == lab].groupby('s').size(); n = n[n >= 20]
    hh = meta.loc[n.index][meta.loc[n.index].healthy].groupby('age_group').size()
    run = hh.get('young', 0) >= 2 and hh.get('old', 0) >= 2 and ROOT in n.index
    plan[t] = dict(label=lab, donors=list(n.index), cap=int(np.clip(np.floor(n.quantile(.25)), 200, 300)), run=run)
    print(t, 'run' if run else 'SKIP', plan[t]['cap'])
tags = [t for t in tags if plan[t]['run']]

# ---- pool one sample at a time
pieces = {t: [] for t in tags}
cols = ['sample', 'age', 'sex', 'disease_status', 'total_counts', 'pct_counts_is_mt', 'leiden', 'cell_type']
for s in inc:
    ad = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad')
    fm = np.array([(s, str(l)) in flagged for l in ad.obs.leiden])
    for t in tags:
        P = plan[t]
        if s not in P['donors']: continue
        idx = np.flatnonzero((ad.obs.cell_type == P['label']).to_numpy() & ~fm)
        if len(idx) > P['cap']: idx = np.sort(np.random.default_rng(0).choice(idx, P['cap'], replace=False))
        sub = ad[idx]
        c = an.AnnData(X=sp.csr_matrix(sub.X), obs=sub.obs[cols].copy(), var=sub.var[['symbol', 'chrom']].copy())
        c.layers['counts'] = sp.csr_matrix(sub.layers['counts'])
        c.obs_names = [f"{s.replace('Sample_', '')}_{n}" for n in sub.obs_names]
        c.obs = c.obs.rename(columns={'pct_counts_is_mt': 'pct_counts_mt'})
        pieces[t].append(c)

pooled, info = {}, {}
for t in tags:
    ad = an.concat(pieces[t], join='inner', merge='first'); ad.var = pieces[t][0].var.loc[ad.var_names]
    ad.obs['age'] = ad.obs.age.astype(float); ad.obs['sample'] = ad.obs['sample'].astype(str)
    ad.obs['healthy'] = ad.obs.disease_status.eq('normal').values
    ad.obs['age_group'] = ad.obs['sample'].map(meta.age_group).values
    sex = ad.var.chrom.astype(str).isin(['Y', 'chrY']) | ad.var.symbol.isin(['XIST', 'TSIX'])
    ad = ad[:, ~sex.values].copy()
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, flavor='seurat', batch_key='sample')
    hv = ad[:, ad.var.highly_variable].copy()
    z = hv.copy(); sc.pp.scale(z, max_value=10); sc.tl.pca(z, n_comps=50, random_state=0)
    vr = z.uns['pca']['variance_ratio']; tail = np.median(vr[30:50]); npc = int(np.clip(np.argmax(vr < 1.3 * tail), 10, 40))
    hv.obsm['X_pca'] = z.obsm['X_pca'][:, :npc].copy()
    sc.pp.neighbors(hv, n_neighbors=30, use_rep='X_pca', random_state=0); sc.tl.umap(hv, random_state=0)
    X = hv.obsm['X_pca']; _, I = NearestNeighbors(n_neighbors=31).fit(X).kneighbors(X)
    smp = hv.obs['sample'].values; hv.obs['nn_same_donor'] = (smp[I[:, 1:]] == smp[:, None]).mean(1)
    o = hv.obs[['sample', 'age', 'age_group', 'sex', 'disease_status', 'healthy', 'total_counts', 'pct_counts_mt', 'nn_same_donor']].copy()
    for c in ['sample', 'age_group', 'sex', 'disease_status']: o[c] = o[c].astype(str)
    o['healthy'] = o.healthy.astype(bool)
    w = an.AnnData(X=hv.X.copy(), obs=o, var=hv.var[['symbol', 'chrom']].astype(str).copy())
    w.layers['counts'] = hv.layers['counts'].copy(); w.obsm['X_pca'] = hv.obsm['X_pca']; w.obsm['X_umap'] = hv.obsm['X_umap']
    w.write_h5ad(f'{OUT}/palantir_input/{t}.h5ad'); pooled[t] = hv

# ---- Palantir, one at a time
for t in tags:
    with open(f'{OUT}/palantir_{t}.log', 'w') as lf:
        r = subprocess.run([sys.executable, 'src/05_pseudotime/run_palantir.py', '--in', f'{OUT}/palantir_input/{t}.h5ad', '--name', t,
                            '--out', OUT, '--seed', '0', '--root-sample', ROOT], stdout=lf, stderr=subprocess.STDOUT)
    if r.returncode != 0 or open(f'{OUT}/palantir_{t}.log').read().strip().splitlines()[-1].split('] ')[-1] != 'done':
        raise SystemExit(f'Palantir failed for {t}, see {OUT}/palantir_{t}.log')

# ---- add raw (unreoriented) columns
R = {}
for t in tags:
    p = f'{OUT}/pseudotime_{t}.h5ad'; d = an.read_h5ad(p)
    d.obs['pseudotime_age'] = d.obs.palantir_pseudotime.astype(float); d.obs['dpt_pseudotime_age'] = d.obs.dpt_pseudotime.astype(float)
    d.write_h5ad(p); R[t] = d
    c = pd.read_csv(f'{OUT}/pseudotime_cells_{t}.csv', index_col=0)
    c['age'] = d.obs.loc[c.index, 'age'].values; c['healthy'] = d.obs.loc[c.index, 'healthy'].values
    c['pseudotime_age'] = c.palantir_pseudotime; c['dpt_pseudotime_age'] = c.dpt_pseudotime; c['tissue'] = 'heart'; c['cell_type'] = plan[t]['label']
    c.to_csv(f'{OUT}/pseudotime_cells_{t}.csv')

# ---- donor-level tests
rng = np.random.default_rng(0)
def perm_p(x, y, nperm=100000):
    n = len(x); r0 = spearmanr(x, y)[0]
    if np.isnan(r0): return r0, np.nan
    ry = pd.Series(y).rank().values; rx = pd.Series(x).rank().values
    if n <= 9: rs = np.array([np.corrcoef(rx, ry[list(p)])[0, 1] for p in itertools.permutations(range(n))])
    else: rs = np.array([np.corrcoef(rx, rng.permutation(ry))[0, 1] for _ in range(nperm)])
    return r0, float(np.mean(np.abs(rs) >= abs(r0) - 1e-9))
dc_rows, tests = [], []
for t in tags:
    d = R[t]; o = d.obs; g = o.groupby('sample')
    dd = pd.DataFrame({'n_cells': g.size(), 'mean_pseudotime': g.pseudotime_age.mean(), 'median_pseudotime': g.pseudotime_age.median()})
    for c in ['age', 'healthy', 'sex', 'disease_status', 'age_group']: dd[c] = g[c].first()
    dd['age'] = dd.age.astype(float); dd['healthy'] = dd.healthy.astype(bool)
    dd = dd.reset_index(); dd.insert(1, 'tissue', 'heart'); dd.insert(2, 'cell_type', plan[t]['label']); dd['cell_type_tag'] = t
    dc_rows.append(dd); hd = dd[dd.healthy]
    ra, pa = perm_p(dd.age.values, dd.mean_pseudotime.values); rh, ph = perm_p(hd.age.values, hd.mean_pseudotime.values)
    loo = [spearmanr(dd.drop(i).age, dd.drop(i).mean_pseudotime)[0] for i in dd.index]
    loo_h = [spearmanr(hd.drop(i).age, hd.drop(i).mean_pseudotime)[0] for i in hd.index]
    def mw(df):
        y = df[df.age_group == 'young'].mean_pseudotime; ol = df[df.age_group == 'old'].mean_pseudotime
        return mannwhitneyu(y, ol, alternative='two-sided').pvalue, ol.mean() - y.mean()
    mwa, mwh = mw(dd), mw(hd); rs = pd.read_csv(f'{OUT}/root_stability_{t}.csv').spearman_vs_main
    tests.append(dict(tissue='heart', cell_type=plan[t]['label'], cell_type_tag=t, n_donors=len(dd), n_donors_healthy=len(hd), n_cells=d.n_obs,
        rho_all=ra, p_all_perm=pa, rho_healthy=rh, p_healthy_perm=ph,
        p_method_all='exact' if len(dd) <= 9 else 'permutation 1e5 seed0', p_method_healthy='exact' if len(hd) <= 9 else 'permutation',
        loo_rho_min=min(loo), loo_rho_max=max(loo), loo_healthy_rho_min=min(loo_h), loo_healthy_rho_max=max(loo_h),
        mw_p_all=mwa[0], mean_diff_old_minus_young_all=mwa[1], mw_p_healthy=mwh[0], mean_diff_old_minus_young_healthy=mwh[1],
        post_hoc_reversal=False, root_donor=ROOT, root_stab_min=rs.min(), root_stab_median=rs.median(),
        palantir_vs_dpt_rho=spearmanr(o.pseudotime_age, o.dpt_pseudotime_age)[0],
        rho_total_counts=spearmanr(o.pseudotime_age, o.total_counts)[0], rho_pct_mt=spearmanr(o.pseudotime_age, o.pct_counts_mt)[0],
        nn_same_donor_median=float(o.nn_same_donor.median())))
dcheck = pd.concat(dc_rows); dcheck.to_csv(f'{OUT}/pseudotime_donor_check.csv', index=False)
T = pd.DataFrame(tests)
T['axis_follows_age'] = (T.rho_all >= 0.5) & (T.p_all_perm < 0.05) & (T.rho_healthy > 0) & (T.loo_rho_min > 0) & (T.root_stab_min >= 0.9)
T['note'] = np.where(T.cell_type == 'neurons', 'nominal all-donor rho but 6 donors, unstable alternative root (min rho 0.74), healthy p=0.33',
                     np.where(T.axis_follows_age, '', 'axis does not follow age'))
T.to_csv(f'{OUT}/pseudotime_age_tests.csv', index=False)
rf.fig_pseudotime_by_age(dcheck[dcheck.tissue == 'heart'], f'{OUT}/fig7_pseudotime_by_age_heart.png', age_groups=rf.read_age_groups(BT))

# ---- genes / regulons / hub TFs
mk_ids = {t: sorted(set(am[am.cell_types.str.split(';').apply(lambda l: plan[t]['label'] in l)].gene_id)) for t in tags}
need = {t: [g for g in mk_ids[t] if g not in R[t].var_names] for t in tags}; cols_e = {t: [] for t in tags}
for s in inc:
    ad = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad'); sid = s.replace('Sample_', '') + '_'
    for t in tags:
        cells = [n for n in R[t].obs_names if n.startswith(sid) and R[t].obs.loc[n, 'sample'] == s]
        if not cells: continue
        genes = [g for g in need[t] if g in ad.var_names]; sub = ad[[n[len(sid):] for n in cells], genes].X
        cols_e[t].append(pd.DataFrame(sub.toarray() if sp.issparse(sub) else np.asarray(sub), index=cells, columns=genes))
extra = {t: (pd.concat(cols_e[t]).reindex(R[t].obs_names) if cols_e[t] else pd.DataFrame(index=R[t].obs_names)) for t in tags}

def donor_rhos(M, pt, donors, min_cells=10):
    out = {}
    for s in pd.unique(donors):
        m = donors == s; sub = M.values[m]; p = rankdata(pt[m]); p = p - p.mean(); ok_ = ~np.isnan(sub).any(0); r = np.full(sub.shape[1], np.nan)
        if m.sum() >= min_cells and ok_.any():
            rk = np.apply_along_axis(rankdata, 0, sub[:, ok_]); rk = rk - rk.mean(0)
            with np.errstate(invalid='ignore', divide='ignore'): r[ok_] = (rk * p[:, None]).sum(0) / (np.sqrt((rk ** 2).sum(0)) * np.sqrt((p ** 2).sum()))
        out[s] = r
    return pd.DataFrame(out, index=M.columns).T
def summarize(rh, hmap):
    n = rh.notna().sum(0); med = rh.median(0); npos = (rh > 0).sum(0); nneg = (rh < 0).sum(0); same = np.where(med >= 0, npos, nneg)
    hh = rh.loc[[s for s in rh.index if hmap[s]]]; medh = hh.median(0)
    s = pd.DataFrame({'n_donors': n, 'median_rho': med, 'n_pos': npos, 'n_neg': nneg, 'n_same_sign': same, 'frac_same_sign': same / n.replace(0, np.nan),
                      'median_rho_healthy': medh, 'n_donors_healthy': hh.notna().sum(0),
                      'n_same_sign_healthy': np.where(medh >= 0, (hh > 0).sum(0), (hh < 0).sum(0))})
    s['direction'] = np.where(s.median_rho > 0, 'rises', np.where(s.median_rho < 0, 'falls', 'none'))
    s['consistent'] = (s.frac_same_sign >= 0.75) & (s.n_donors >= 4)
    s['sign_test_p'] = [binomtest(int(a), int(b), 0.5).pvalue if b > 0 else np.nan for a, b in zip(s.n_same_sign, s.n_donors)]
    return s
am_dir = am.drop_duplicates('gene_id').set_index('gene_id'); symmap0 = dict(zip(am.gene_id, am.symbol)); hmap = meta.healthy.to_dict()
seed1 = pd.read_csv(GRN + 'regulons_heart_cardiomyocytes_seed1.csv')
gene_rows, reg_rows, hub_rows, match_rows = [], [], [], []
for t in tags:
    d = R[t]; o = d.obs; pt = o.pseudotime_age.values; donors = o['sample'].astype(str).values
    label = '' if bool(T.set_index('cell_type_tag').loc[t, 'axis_follows_age']) else 'axis does not follow age'
    Xh = pd.DataFrame(d.X.toarray() if sp.issparse(d.X) else d.X, index=d.obs_names, columns=d.var_names)
    S = summarize(donor_rhos(pd.concat([Xh, extra[t]], axis=1), pt, donors), hmap)
    symmap = dict(symmap0); symmap.update(d.var.symbol.to_dict())
    S.insert(0, 'symbol', [symmap.get(g, g) for g in S.index]); S.insert(0, 'gene_id', S.index)
    S['in_hvg'] = S.gene_id.isin(d.var_names); S['is_age_marker'] = S.gene_id.isin(mk_ids[t])
    S['age_marker_direction'] = [am_dir.loc[g, 'direction'] if m_ else '' for g, m_ in zip(S.gene_id, S.is_age_marker)]
    S['axis_direction_matches_age_marker'] = [(('up' if r > 0 else 'down') == dr) if dr else np.nan for r, dr in zip(S.median_rho, S.age_marker_direction)]
    S.insert(0, 'cell_type', plan[t]['label']); S.insert(0, 'tissue', 'heart'); S['axis_note'] = label
    S['q_sign_test'] = multipletests(S.sign_test_p.fillna(1), method='fdr_bh')[1]; gene_rows.append(S.reset_index(drop=True))
    au = pd.read_parquet(f'{GRN}aucell_{t}.parquet'); au.index = [i.replace('Sample_', '', 1) for i in au.index]
    common = au.index.intersection(d.obs_names); mt = pd.Series(donors, index=d.obs_names).loc[common].value_counts()
    for s_ in sorted(set(donors)): match_rows.append(dict(tissue='heart', cell_type=plan[t]['label'], sample=s_, n_cells=int((donors == s_).sum()), n_aucell_matched=int(mt.get(s_, 0))))
    rg = pd.read_csv(f'{GRN}regulons_{t}.csv')[['regulon', 'tf', 'n_targets']]; rg = rg[rg.n_targets >= 10]
    A = au.loc[common, [r for r in rg.regulon if r in au.columns]]; dn2 = pd.Series(donors, index=d.obs_names).loc[common].values
    SR = summarize(donor_rhos(A, o.loc[common, 'pseudotime_age'].values, dn2), hmap); SR.insert(0, 'regulon', SR.index); SR = SR.merge(rg, on='regulon').reset_index(drop=True)
    hubs = hub[hub.ct_tag == t]; SR['is_hub_tf'] = SR.tf.isin(hubs.TF)
    SR['found_in_seed1'] = SR.regulon.isin(set(seed1.regulon)).map({True: 'True', False: 'False'}) if t == 'heart_cardiomyocytes' else 'not_tested'
    SR.insert(0, 'cell_type', plan[t]['label']); SR.insert(0, 'tissue', 'heart'); SR['axis_note'] = label; reg_rows.append(SR)
    for _, hr in hubs.iterrows():
        r = SR[SR.regulon == hr.regulon]
        if len(r) == 0:
            hub_rows.append(dict(tissue='heart', cell_type=plan[t]['label'], TF=hr.TF, regulon=hr.regulon, direction_pseudotime='not_tested', direction_activity=hr.direction_activity,
                                 activity_change_all=hr.activity_change_all, agrees_with_GRN_direction=np.nan, found_in_seed1='not_tested', axis_note=label)); continue
        r = r.iloc[0]; dirn = 'rises' if r.median_rho > 0 else 'falls'
        hub_rows.append(dict(tissue='heart', cell_type=plan[t]['label'], TF=hr.TF, regulon=hr.regulon, direction_pseudotime=dirn, median_rho=r.median_rho, n_donors=r.n_donors,
                             n_same_sign=r.n_same_sign, consistent=r.consistent, median_rho_healthy=r.median_rho_healthy, direction_activity=hr.direction_activity,
                             activity_change_all=hr.activity_change_all, spearman_rho_age_GRN=hr.spearman_rho_all,
                             agrees_with_GRN_direction=(dirn == 'rises') == (hr.direction_activity == 'up_with_age'), found_in_seed1=r.found_in_seed1, axis_note=label))
pd.concat(gene_rows).to_csv(f'{OUT}/pseudotime_genes.csv', index=False); pd.concat(reg_rows).to_csv(f'{OUT}/pseudotime_regulons.csv', index=False)
pd.DataFrame(hub_rows).to_csv(f'{OUT}/pseudotime_hub_tfs.csv', index=False); pd.DataFrame(match_rows).to_csv(f'{OUT}/pseudotime_aucell_matched_cells.csv', index=False)
print('done (decision log pseudotime_decision_log.md was written by hand from these outputs)')
