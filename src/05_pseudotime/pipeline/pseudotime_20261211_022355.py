#ST
# Agent-generated final script for stage 'pseudotime', run 20261211_022355.
# Results: analysis_results/pseudotime_20261211_022355
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261211_022355.py

#!/usr/bin/env python
"""Pseudotime stage (heart; brain skipped: only 1 healthy young donor). Run from the project root.
Builds pooled per-cell-type inputs, runs run_palantir.py (age-anchored root = youngest included donor),
then donor-level age tests and gene / regulon / hub TF tables."""
import os, re, sys, json, time, itertools, subprocess, warnings
import numpy as np, pandas as pd, anndata as an, scanpy as sc, scipy.sparse as sp
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu, rankdata, binomtest
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
sys.path.insert(0, 'src/08_report'); import figures as rf

OUT = 'analysis_results/pseudotime_20261211_022355/'
GRN = 'analysis_results/grn_20261211_011432/'
DE = 'analysis_results/de_markers_20261211_005715/'
BT = 'analysis_results/bubbletree_20261211_005533/'
os.makedirs(OUT + 'palantir_input', exist_ok=True)
TISSUES = ['brain', 'heart']
EXCLUDED = {'heart': ['Sample_1941'], 'brain': []}   # heart 1941: age 9 among adults 27-75
ROOT = {'heart': 'Sample_1939', 'brain': 'Sample_3458'}   # youngest remaining donor (27 y, diabetes)
SEED = 0
N_HVG = 2000

# ---------------- metadata, labels
meta = pd.DataFrame(json.load(open('data/broad/metadata.json')))
meta['sample'] = 'Sample_' + meta.sample_id.astype(str); meta['age'] = meta.age.astype(float)
meta = meta[meta.tissue.isin(TISSUES)]
agr_df = pd.read_csv(BT + 'age_groups.csv')
meta = meta.merge(agr_df[['sample', 'age_group']], on='sample')
meta['healthy'] = meta.disease_status.isin(['normal', 'healthy'])
labels = pd.read_csv(DE + 'celltype_labels.csv'); labels['bubble'] = labels.bubble.astype(str)
lab = labels.set_index(['sample', 'bubble'])
mk_all = pd.read_csv(DE + 'age_markers_per_celltype.csv'); mk_all = mk_all[mk_all.tissue == 'heart']
hub_all = pd.read_csv(GRN + 'hub_tfs.csv'); hub_all = hub_all[hub_all.tissue == 'heart']
open(OUT + 'excluded_samples.txt', 'w').write('\n'.join(sum(EXCLUDED.values(), [])) + '\n')


def flagged_mask(s, ad):
    fl = lab['flag'].reindex(pd.MultiIndex.from_arrays([[s] * ad.n_obs, ad.obs.leiden.astype(str)])).values
    return pd.notna(fl)


# ---------------- pass 1: donor x cell type counts (unknown / flagged removed)
rows = []
for s in meta['sample']:
    ad = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad', backed='r')
    o = ad.obs[['leiden', 'cell_type']].copy()
    bad = flagged_mask(s, ad) | (o.cell_type.values == 'unknown')
    for ct, n in o[~bad].cell_type.value_counts().items():
        if n > 0: rows.append((s, ct, n))
    ad.file.close()
cnt = pd.DataFrame(rows, columns=['sample', 'cell_type', 'n']).merge(meta[['sample', 'tissue', 'age', 'age_group', 'healthy']], on='sample')
grn_tags = {f.replace('regulons_', '').replace('.csv', '') for f in os.listdir(GRN) if f.startswith('regulons_') and 'seed' not in f}
plan = []
for tissue in TISSUES:
    c = cnt[(cnt.tissue == tissue) & (~cnt['sample'].isin(EXCLUDED[tissue])) & (cnt.n >= 20)]
    for ct, d in c.groupby('cell_type'):
        hh = d[d.healthy].groupby('age_group')['sample'].nunique()
        tg = f"{tissue}_" + ct.replace(' ', '_')
        ok = hh.get('young', 0) >= 2 and hh.get('old', 0) >= 2 and ROOT[tissue] in set(d['sample']) and tg in grn_tags
        cap = int(min(max(200, np.percentile(d.n.values, 25)), 400))
        plan.append(dict(tissue=tissue, cell_type=ct, tag=tg, donors=len(d), healthy_young_donors=hh.get('young', 0),
                         healthy_old_donors=hh.get('old', 0), cap=cap, status='run' if ok else 'skipped'))
plan = pd.DataFrame(plan); plan.to_csv(OUT + 'pseudotime_groups.csv', index=False)
# GRN's pericyte cap was 213 (it still included donor 1941); use the GRN cap so every cell matches AUCell
GRN_CAP = {'heart_pericytes': 213}
run = plan[plan.status == 'run']; print(run)
run_types = list(run.cell_type); tags = list(run.tag)
caps = {r.cell_type: GRN_CAP.get(r.tag, r.cap) for r in run.itertuples()}
heart_samples = [s for s in meta[meta.tissue == 'heart'].sort_values('age')['sample'] if s not in EXCLUDED['heart']]

# ---------------- pass 2: capped sampling
store = {ct: [] for ct in run_types}; genes_by_sample = {}
for s in heart_samples:
    ad = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad'); ad.obs['leiden'] = ad.obs.leiden.astype(str)
    good = ~flagged_mask(s, ad); genes_by_sample[s] = ad.var_names.copy()
    for ct in run_types:
        idx = np.flatnonzero(good & (ad.obs.cell_type.values == ct))
        if len(idx) < 20: continue
        rng = np.random.default_rng(SEED)
        if len(idx) > caps[ct]: idx = np.sort(rng.choice(idx, caps[ct], replace=False))
        sub = ad[idx]
        store[ct].append(dict(obs=sub.obs[['sample', 'age', 'sex', 'disease_status', 'age_group', 'total_counts', 'pct_counts_is_mt']].copy(),
                              X=sp.csr_matrix(sub.X), C=sp.csr_matrix(sub.layers['counts']), names=ad.obs_names[idx], genes=ad.var_names,
                              sym=ad.var['symbol'].values, chrom=ad.var['chrom'].values))
common = set.intersection(*[set(g) for g in genes_by_sample.values()])


def build(ct):
    parts = store[ct]
    g0 = [g for g in parts[0]['genes'] if g in common]
    cols = [pd.Index(p['genes']).get_indexer(g0) for p in parts]
    X = sp.vstack([p['X'][:, c] for p, c in zip(parts, cols)]).tocsr()
    C = sp.vstack([p['C'][:, c] for p, c in zip(parts, cols)]).tocsr()
    obs = pd.concat([p['obs'] for p in parts])
    obs.index = [f"{s.replace('Sample_', '')}_{n}" for p in parts for s, n in zip(p['obs']['sample'], p['names'])]
    obs = obs.rename(columns={'pct_counts_is_mt': 'pct_counts_mt'})
    obs['healthy'] = obs['sample'].map(meta.set_index('sample').healthy); obs['age'] = obs.age.astype(float)
    sym = pd.Series(parts[0]['sym'], index=parts[0]['genes']).loc[g0]
    sym = sym.where(sym.notna() & (sym.astype(str) != 'nan'), pd.Series(g0, index=g0))
    var = pd.DataFrame({'symbol': sym.astype(str).values, 'chrom': pd.Series(parts[0]['chrom'], index=parts[0]['genes']).loc[g0].astype(str).values}, index=g0)
    return an.AnnData(X=X, obs=obs, var=var, layers={'counts': C})


def neighbor_purity(a):
    D = a.obsp['distances'].tocsr(); samp = a.obs['sample'].astype(str).values
    return np.array([(samp[D.indices[D.indptr[i]:D.indptr[i + 1]]] == samp[i]).mean() for i in range(a.n_obs)])


pooled = {}; info = {}
for ct in run_types:
    tg = 'heart_' + ct.replace(' ', '_')
    ad = build(ct)
    sexl = ad.var.symbol.isin(['XIST', 'TSIX']) | ad.var.chrom.isin(['Y'])
    full = ad[:, ~sexl.values].copy(); sc.pp.filter_genes(full, min_cells=10)
    sc.pp.highly_variable_genes(full, flavor='seurat', n_top_genes=N_HVG)
    hv = full.var_names[full.var.highly_variable]
    h = ad[:, hv].copy(); z = h.copy(); sc.pp.scale(z, max_value=10); sc.tl.pca(z, n_comps=50, random_state=SEED)
    vr = z.uns['pca']['variance_ratio']; k = int(np.clip((vr > 1.25 * vr[40:50].mean()).sum(), 10, 30))
    h.obsm['X_pca'] = z.obsm['X_pca'][:, :k].copy(); h.uns['pca'] = {'variance_ratio': vr[:k]}
    sc.pp.neighbors(h, n_neighbors=30, use_rep='X_pca', random_state=SEED); sc.tl.umap(h, random_state=SEED)
    h.obs['nn_same_donor'] = neighbor_purity(h)
    p = h.obs['sample'].value_counts(normalize=True)
    mset = set(mk_all[mk_all.cell_type == ct].gene)
    h.obs['age_group'] = h.obs.age_group.astype(str); h.obs['healthy'] = h.obs.healthy.astype(bool)
    h.obs['sex'] = h.obs.sex.astype(str); h.obs['disease_status'] = h.obs.disease_status.astype(str); h.obs['sample'] = h.obs['sample'].astype(str)
    h.obs = h.obs[['sample', 'age', 'age_group', 'sex', 'disease_status', 'healthy', 'total_counts', 'pct_counts_mt', 'nn_same_donor']]
    del h.obsp, h.uns['neighbors']
    h.write_h5ad(f'{OUT}palantir_input/{tg}.h5ad')
    info[tg] = dict(cell_type=ct, n_cells=h.n_obs, n_hvg=h.n_vars, n_pcs=k, cap=caps[ct], median_nn_same=float(h.obs.nn_same_donor.median()),
                    chance=float((p ** 2).sum()), markers_in_hvg=sorted(mset & set(h.var.symbol)), n_markers=len(mset),
                    ratio=float(h.obs['sample'].value_counts().max() / h.obs['sample'].value_counts().min()))
    pooled[tg] = (h, ad)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    for a_, c in zip(ax, ['sample', 'age', 'disease_status']): sc.pl.umap(h, color=c, ax=a_, show=False, size=6, title=f'{tg}: {c}', legend_fontsize=6)
    plt.tight_layout(); plt.savefig(f'{OUT}pt_umap_input_{tg}.png', dpi=70); plt.close()

# ---------------- Palantir, one cell type at a time
for tg in tags:
    with open(f'{OUT}palantir_{tg}.log', 'w') as lg:
        r = subprocess.run([sys.executable, 'src/05_pseudotime/run_palantir.py', '--in', f'{OUT}palantir_input/{tg}.h5ad', '--name', tg,
                            '--out', OUT.rstrip('/'), '--seed', '0', '--root-sample', ROOT['heart']], stdout=lg, stderr=subprocess.STDOUT)
    last = open(f'{OUT}palantir_{tg}.log').read().strip().splitlines()[-1]
    if r.returncode != 0 or not last.endswith('done'): raise SystemExit(f'Palantir failed for {tg}; see {OUT}palantir_{tg}.log')

# ---------------- axis checks (no reorientation)
P = {}; qc = {}; res = {}
for tg in tags:
    L = open(f'{OUT}palantir_{tg}.log').read()
    rs = pd.read_csv(f'{OUT}root_stability_{tg}.csv')
    res[tg] = dict(dpt_rho=float(re.search(r'DPT vs Palantir: rho (\S+)', L).group(1)), rs=rs.spearman_vs_main.values)
    a_ = an.read_h5ad(f'{OUT}pseudotime_{tg}.h5ad')
    a_.obs['pseudotime_age'] = a_.obs['palantir_pseudotime'].astype(float); a_.obs['dpt_pseudotime_age'] = a_.obs['dpt_pseudotime'].astype(float)
    a_.write_h5ad(f'{OUT}pseudotime_{tg}.h5ad')
    c = pd.read_csv(f'{OUT}pseudotime_cells_{tg}.csv', index_col=0)[['sample', 'palantir_pseudotime', 'palantir_entropy', 'dpt_pseudotime', 'is_root']]
    c['age'] = a_.obs.loc[c.index, 'age'].values; c['healthy'] = a_.obs.loc[c.index, 'healthy'].values
    c['pseudotime_age'] = c.palantir_pseudotime; c['dpt_pseudotime_age'] = c.dpt_pseudotime
    c.insert(1, 'tissue', 'heart'); c.insert(2, 'cell_type', info[tg]['cell_type'])
    c.to_csv(f'{OUT}pseudotime_cells_{tg}.csv', index_label='cell')
    P[tg] = a_
    qc[tg] = dict(rho_total_counts=spearmanr(a_.obs.pseudotime_age, a_.obs.total_counts)[0],
                  rho_pct_mt=spearmanr(a_.obs.pseudotime_age, a_.obs.pct_counts_mt)[0], n_ms=a_.obsm['DM_EigenVectors_multiscaled'].shape[1])
fig, axes = plt.subplots(len(tags), 3, figsize=(13, 4 * len(tags)))
for r_, tg in enumerate(tags):
    a_ = P[tg]; a_.obs['DC2'] = a_.obsm['DM_EigenVectors'][:, 1]; a_.obs['DC3'] = a_.obsm['DM_EigenVectors'][:, 2]
    for cax, c in zip(axes[r_], ['pseudotime_age', 'DC2', 'DC3']): sc.pl.umap(a_, color=c, ax=cax, show=False, size=5, title=f'{tg}: {c}')
plt.tight_layout(); plt.savefig(OUT + 'pt_umap_pseudotime_all.png', dpi=55); plt.close()


# ---------------- donor-level tests
def perm_p(x, y):
    x = np.asarray(x); y = np.asarray(y); n = len(x); r0 = spearmanr(x, y)[0]
    if np.isnan(r0): return r0, np.nan
    rx = rankdata(x)
    if n <= 9: vals = np.array([spearmanr(rx, np.array(p))[0] for p in itertools.permutations(rankdata(y))])
    else:
        rng = np.random.default_rng(0); ry = rankdata(y); vals = np.array([np.corrcoef(rx, rng.permutation(ry))[0, 1] for _ in range(100000)])
    return r0, float((np.abs(vals) >= abs(r0) - 1e-12).mean())


rows = []; tests = []
for tg in tags:
    a_ = P[tg]
    d = a_.obs.groupby('sample').agg(age=('age', 'first'), healthy=('healthy', 'first'), sex=('sex', 'first'), disease_status=('disease_status', 'first'),
                                     age_group=('age_group', 'first'), n_cells=('age', 'size'), mean_pseudotime=('pseudotime_age', 'mean'),
                                     median_pseudotime=('pseudotime_age', 'median')).reset_index()
    d.insert(1, 'tissue', 'heart'); d.insert(2, 'cell_type', tg.replace('heart_', '')); rows.append(d)
    t = dict(tissue='heart', cell_type=tg.replace('heart_', ''), n_donors=len(d), n_healthy=int(d.healthy.sum()))
    for lab_, dd in [('all', d), ('healthy', d[d.healthy])]:
        r, p = perm_p(dd.age, dd.mean_pseudotime); t[f'rho_{lab_}'] = r; t[f'p_perm_{lab_}'] = p
        loo = [spearmanr(dd.drop(i).age, dd.drop(i).mean_pseudotime)[0] for i in dd.index]
        t[f'loo_min_{lab_}'] = min(loo); t[f'loo_max_{lab_}'] = max(loo)
        y = dd[dd.age_group == 'young'].mean_pseudotime; o = dd[dd.age_group == 'old'].mean_pseudotime
        t[f'n_young_{lab_}'] = len(y); t[f'n_old_{lab_}'] = len(o); t[f'young_mean_{lab_}'] = y.mean(); t[f'old_mean_{lab_}'] = o.mean()
        t[f'mw_p_{lab_}'] = mannwhitneyu(y, o, alternative='two-sided').pvalue
    t.update(pseudotime_reversed=False, root_donor=ROOT['heart'], root_age=27.0, root_disease='diabetes',
             root_stability_min=res[tg]['rs'].min(), root_stability_median=float(np.median(res[tg]['rs'])), palantir_vs_dpt_rho=res[tg]['dpt_rho'],
             rho_total_counts=qc[tg]['rho_total_counts'], rho_pct_mt=qc[tg]['rho_pct_mt'], median_nn_same_donor=info[tg]['median_nn_same'],
             chance_nn_same_donor=info[tg]['chance'], n_cells=info[tg]['n_cells'], cap=info[tg]['cap'], n_hvg=info[tg]['n_hvg'],
             n_pcs=info[tg]['n_pcs'], n_multiscale_dc=qc[tg]['n_ms'])
    tests.append(t)
donor = pd.concat(rows); tests = pd.DataFrame(tests)
tests['axis_follows_age'] = (tests.rho_all > 0) & (tests.loo_min_all > 0) & (tests.rho_healthy > 0) & (tests.loo_min_healthy > 0)
tests['young_old_split'] = 'age_group from bubbletree (heart: old if age>=53)'
tests['axis_label'] = np.where(tests.axis_follows_age, 'weak positive trend with age (not significant)', 'axis does not follow age')
donor['age_group'] = donor.age_group.astype(str)
donor.to_csv(OUT + 'pseudotime_donor_check.csv', index=False); tests.to_csv(OUT + 'pseudotime_age_tests.csv', index=False)
agr = rf.read_age_groups(BT)
rf.fig_pseudotime_by_age(donor[donor.tissue == 'heart'], OUT + 'fig7_pseudotime_by_age_heart.png', age_groups=agr)
fig, axes = plt.subplots(4, 2, figsize=(14, 15)); axes = axes.ravel()
for ax, tg in zip(axes, tags):
    o = P[tg].obs; order = o.groupby('sample').age.first().sort_values().index
    ax.violinplot([o.loc[o['sample'] == s, 'pseudotime_age'].values for s in order], showmedians=True)
    ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels([f"{int(o.loc[o['sample'] == s, 'age'].iloc[0])}{'' if o.loc[o['sample'] == s, 'healthy'].iloc[0] else '*'}" for s in order], fontsize=8)
    ax.set_title(tg + ' (root = 27y; * = not healthy)', fontsize=9); ax.set_xlabel('donor age'); ax.set_ylabel('pseudotime_age')
axes[-1].axis('off'); plt.tight_layout(); plt.savefig(OUT + 'pt_donor_violins.png', dpi=60); plt.close()


# ---------------- genes, regulons, hub TFs
def donor_rho(Xd, pt, samples, min_cells=10):
    out = {}
    for s in pd.unique(samples):
        m = samples == s
        if m.sum() < min_cells: continue
        r_pt = rankdata(pt[m]); r_pt = r_pt - r_pt.mean()
        Xr = np.apply_along_axis(rankdata, 0, Xd[m]); Xr = Xr - Xr.mean(0)
        with np.errstate(invalid='ignore', divide='ignore'): out[s] = (Xr * r_pt[:, None]).sum(0) / np.sqrt((Xr ** 2).sum(0) * (r_pt ** 2).sum())
    return pd.DataFrame(out)


def summarize(R, healthy_donors, names):
    n = R.notna().sum(1).values; med = R.median(1).values; pos = (R > 0).sum(1).values; neg = (R < 0).sum(1).values
    same = np.where(med >= 0, pos, neg)
    Rh = R[[c for c in R.columns if c in healthy_donors]]; medh = Rh.median(1).values
    d = pd.DataFrame({'median_rho': med, 'n_donors': n, 'n_pos': pos, 'n_neg': neg, 'n_same_sign': same, 'frac_same_sign': same / np.where(n > 0, n, np.nan),
                      'sign_test_p': [binomtest(int(k), int(m), 0.5).pvalue if m > 0 else np.nan for k, m in zip(same, n)],
                      'median_rho_healthy': medh, 'n_healthy_donors': Rh.notna().sum(1).values,
                      'n_same_sign_healthy': np.where(medh >= 0, (Rh > 0).sum(1), (Rh < 0).sum(1))}, index=names)
    d['consistent'] = (d.frac_same_sign >= 0.75) & (d.median_rho.abs() > 0)
    d['direction'] = np.where(d.median_rho > 0, 'up', 'down')
    return d


def add_strong(df):
    out = []
    for ct, d in df.groupby('cell_type', sort=False):
        d = d.copy(); ok = d.sign_test_p.notna(); d['sign_test_padj'] = np.nan
        d.loc[ok, 'sign_test_padj'] = multipletests(d.loc[ok, 'sign_test_p'], method='fdr_bh')[1]
        d['strong'] = d.consistent & (d.sign_test_p < 0.05) & (d.median_rho.abs() >= 0.1); out.append(d)
    return pd.concat(out)


seed1_set = set(pd.read_csv(GRN + 'regulons_heart_fibroblasts_seed1.csv').regulon)
genes_out = []; reg_out = []; hub_out = []; match_out = []
for tg in tags:
    ct = info[tg]['cell_type']; a_ = P[tg]; hv, full = pooled[tg]
    pt = a_.obs.pseudotime_age.values; smp = a_.obs['sample'].values; hd = set(a_.obs.loc[a_.obs.healthy, 'sample'])
    mkc = mk_all[mk_all.cell_type == ct].drop_duplicates('gene').set_index('gene')
    syms = full.var.symbol.values
    sel = np.flatnonzero(np.isin(full.var_names, hv.var_names) | np.isin(syms, mkc.index))
    R = donor_rho(full.X[:, sel].toarray(), pt, smp); names = syms[sel]
    G = summarize(R, hd, names); G.insert(0, 'ensembl', full.var_names[sel].values); G.insert(0, 'gene', names)
    G['in_hvg'] = np.isin(full.var_names[sel], hv.var_names); G['age_marker'] = G.gene.isin(mkc.index)
    G['marker_direction'] = G.gene.map(mkc.direction)
    G['direction_matches_marker'] = np.where(G.age_marker, G.direction == G.marker_direction, np.nan)
    G['marker_matches_and_consistent'] = G.age_marker & (G.direction == G.marker_direction) & G.consistent
    G.insert(0, 'cell_type', ct); G.insert(0, 'tissue', 'heart')
    follow = bool(tests.set_index('cell_type').loc[tg.replace('heart_', ''), 'axis_follows_age']); G['axis_follows_age'] = follow
    genes_out.append(G.reset_index(drop=True))
    au = pd.read_parquet(GRN + f'aucell_{tg}.parquet'); au.index = au.index.str.replace('^Sample_', '', regex=True)
    au = au.loc[au.index.isin(a_.obs_names)]; m = a_.obs.loc[au.index]
    mm = m['sample'].value_counts().rename_axis('sample').reset_index(name='n_cells_matched'); mm.insert(0, 'cell_type', ct); mm.insert(0, 'tissue', 'heart'); match_out.append(mm)
    rg = pd.read_csv(GRN + f'regulons_{tg}.csv'); rg = rg[rg.n_targets >= 10]; rl = [r for r in rg.regulon if r in au.columns]
    Ra = donor_rho(au[rl].values, m['pseudotime_age'].values, m['sample'].values)
    Rg = summarize(Ra, hd, rl); Rg.insert(0, 'regulon', rl); Rg['tf'] = [r.split('(')[0] for r in rl]
    Rg['n_targets'] = rg.set_index('regulon').loc[rl, 'n_targets'].values
    hubs = hub_all[hub_all.cell_types == ct]; Rg['hub_tf'] = Rg.regulon.isin(set(hubs.regulon))
    Rg.insert(0, 'cell_type', ct); Rg.insert(0, 'tissue', 'heart'); Rg['axis_follows_age'] = follow
    reg_out.append(Rg.reset_index(drop=True))
    for _, hr in hubs.iterrows():
        rr = Rg[Rg.regulon == hr.regulon]
        if len(rr) == 0: continue
        rr = rr.iloc[0]; grn_dir = 'up' if hr.direction_activity == 'up_with_age' else 'down'
        hub_out.append(dict(tissue='heart', cell_type=ct, tf=hr.TF, regulon=hr.regulon, pt_direction=rr.direction, median_rho=rr.median_rho,
                            n_donors=rr.n_donors, n_same_sign=rr.n_same_sign, consistent=bool(rr.consistent), direction_activity=hr.direction_activity,
                            activity_change_all=hr.activity_change_all, grn_spearman_rho_all=hr.spearman_rho_all,
                            agrees_with_grn_direction=bool(rr.direction == grn_dir), agrees_and_consistent=bool(rr.direction == grn_dir) and bool(rr.consistent),
                            found_in_seed1=str(hr.regulon in seed1_set) if tg == 'heart_fibroblasts' else 'not_tested', axis_follows_age=follow))
genes = add_strong(pd.concat(genes_out)); regs = add_strong(pd.concat(reg_out)); hubs_df = pd.DataFrame(hub_out)
hubs_df = hubs_df.merge(regs[['cell_type', 'regulon', 'strong']].rename(columns={'strong': 'strong_along_pseudotime'}), on=['cell_type', 'regulon'], how='left')
genes.round(5).to_csv(OUT + 'pseudotime_genes.csv', index=False); regs.round(5).to_csv(OUT + 'pseudotime_regulons.csv', index=False)
hubs_df.round(5).to_csv(OUT + 'pseudotime_hub_tfs.csv', index=False)
pd.concat(match_out).to_csv(OUT + 'pseudotime_regulon_cells_matched.csv', index=False)
print('done')
