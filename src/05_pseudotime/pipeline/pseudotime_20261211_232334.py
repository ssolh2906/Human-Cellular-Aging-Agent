#ST
# Agent-generated final script for stage 'pseudotime', run 20261211_232334.
# Results: analysis_results/pseudotime_20261211_232334
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261211_232334.py

#!/usr/bin/env python
"""Pseudotime stage (heart): pooled inputs per cell type, Palantir via run_palantir.py (age-anchored root = youngest
healthy included donor), donor-level age tests, gene / regulon / hub TF tables. Run from the project root."""
import itertools, json, os, re, subprocess, sys
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as an, scanpy as sc
from scipy.stats import spearmanr, mannwhitneyu, rankdata, binomtest
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

OUT = 'analysis_results/pseudotime_20261211_232334'; GRN = 'analysis_results/grn_20261211_085941'
DE = 'analysis_results/de_markers_20261211_085439'; BT = 'analysis_results/bubbletree_20261211_085325'
os.makedirs(OUT + '/palantir_input', exist_ok=True)

# ---------------- metadata, exclusions, root (decided from metadata only) ----------------
meta = pd.DataFrame(json.load(open('data/broad/metadata.json'))); meta = meta[meta.tissue == 'heart'].copy()
meta['age'] = meta.age.astype(float); meta['sample'] = 'Sample_' + meta.sample_id.astype(str); meta = meta.set_index('sample')
meta['age_group'] = pd.read_csv(BT + '/age_groups.csv').set_index('sample').age_group
meta['healthy'] = meta.disease_status.isin(['normal', 'healthy'])
EXCL = ['Sample_1941']   # 9 y child; 18 y gap to next youngest (27 y), all other gaps <= 12 y
open(OUT + '/excluded_samples.txt', 'w').write('\n'.join(EXCL) + '\n')
inc = meta.drop(EXCL)
ROOT = inc[inc.healthy].sort_values('age').index[0]          # Sample_1945
print('root', ROOT, 'youngest included', inc.age.idxmin())

# ---------------- cell types (GRN tags) ----------------
TAGS = sorted(f[len('regulons_'):-4] for f in os.listdir(GRN) if f.startswith('regulons_') and 'seed' not in f)
tagmap = {t: t.replace('heart_', '').replace('_', ' ') for t in TAGS}
lab = pd.read_csv(DE + '/celltype_labels.csv'); fl = lab[lab['flag'].notna()]
flagged = set(zip(fl['sample'], fl['bubble']))       # flags are not in the processed obs; join on leiden = bubble
obsd = {}
for s in inc.index:
    a = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad', backed='r'); o = a.obs[['cell_type', 'leiden']].copy()
    o['flag'] = [(s, int(b)) in flagged for b in o.leiden]; obsd[s] = o; a.file.close()
ELIG, caps = [], {}
for t in TAGS:
    n = {s: int(((o.cell_type == tagmap[t]) & ~o.flag).sum()) for s, o in obsd.items()}
    ok = {s: v for s, v in n.items() if v >= 20}
    hy = inc.loc[list(ok)].query('healthy').groupby('age_group').size()
    if ROOT in ok and all(hy.get(g, 0) >= 2 for g in ('young', 'old')):
        ELIG.append(t); caps[t] = int(min(300, max(200, np.percentile(list(ok.values()), 25))))
    else:
        print('skip', t)

# ---------------- pool (cap per donor, seed 0) ----------------
rngs = {t: np.random.default_rng(0) for t in ELIG}; pool = {t: [] for t in ELIG}
for s in inc.index:
    a = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad'); sid = s.replace('Sample_', '')
    a.obs['flag'] = obsd[s].flag.values
    for t in ELIG:
        idx = np.flatnonzero(((a.obs.cell_type == tagmap[t]) & ~a.obs.flag).values)
        if len(idx) < 20: continue
        if len(idx) > caps[t]: idx = np.sort(rngs[t].choice(idx, caps[t], replace=False))
        b = a[idx].copy(); ob = b.obs.copy(); ob.index = [f'{sid}_{x}' for x in b.obs_names]
        ob['sample'] = s; ob['healthy'] = bool(meta.loc[s, 'healthy']); ob['age_group'] = meta.loc[s, 'age_group']
        ob['pct_counts_mt'] = ob['pct_counts_is_mt']; ob['age'] = ob.age.astype(float)
        ob = ob[['sample', 'age', 'age_group', 'sex', 'disease_status', 'healthy', 'total_counts', 'pct_counts_mt']]
        pool[t].append(an.AnnData(X=b.X, obs=ob, var=b.var[['symbol', 'chrom']], layers={'counts': b.layers['counts']}))
    del a

am = pd.read_csv(DE + '/age_markers.csv'); am['ctl'] = am.cell_types.str.split(';')
def markers(t): return am[am.ctl.apply(lambda l: tagmap[t] in l)]

def prep(t):
    ad = an.concat(pool[t], join='inner', merge='first'); ad.obs_names_make_unique()
    sexg = ad.var['symbol'].astype(str).isin(['XIST', 'TSIX']) | ad.var['chrom'].astype(str).isin(['Y', 'chrY'])
    ad = ad[:, ~sexg.values].copy()
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, flavor='seurat')
    hv = ad[:, ad.var.highly_variable.values].copy()
    z = hv.copy(); z.X = z.X.toarray() if sp.issparse(z.X) else z.X; sc.pp.scale(z, max_value=10); sc.tl.pca(z, n_comps=50, random_state=0)
    vr = z.uns['pca']['variance_ratio']; n = int(np.clip((vr > 2 * vr[-10:].mean()).sum(), 10, 30))
    hv.obsm['X_pca'] = z.obsm['X_pca'][:, :n].copy()
    sc.pp.neighbors(hv, n_neighbors=30, use_rep='X_pca', random_state=0); sc.tl.umap(hv, random_state=0)
    D = hv.obsp['distances'].tocsr(); smp = hv.obs['sample'].values
    hv.obs['same_donor_nn'] = [(smp[D.indices[D.indptr[i]:D.indptr[i + 1]]] == smp[i]).mean() for i in range(hv.n_obs)]
    hv.obs['sample'] = hv.obs['sample'].astype(str)
    return hv, n

PO, info = {}, {}
for t in ELIG:
    PO[t], n = prep(t)
    ad = PO[t].copy(); ad.var = ad.var[['symbol', 'chrom']].astype(str); ad.uns = {}
    ad.obs['healthy'] = ad.obs['healthy'].astype(bool); ad.write_h5ad(f'{OUT}/palantir_input/{t}.h5ad')
    vc = PO[t].obs['sample'].value_counts()
    info[t] = dict(cells=PO[t].n_obs, n_hvg=PO[t].n_vars, n_pcs=n, donors=len(vc), cap=caps[t], max_min=vc.max() / vc.min(),
                   median_same_donor_nn=PO[t].obs.same_donor_nn.median())
    # UMAP by donor / age / disease
    fig, ax = plt.subplots(1, 3, figsize=(17, 5)); U = PO[t].obsm['X_umap']
    for a_, col in zip(ax, ['sample', 'age', 'disease_status']):
        if col == 'age': plt.colorbar(a_.scatter(U[:, 0], U[:, 1], c=PO[t].obs.age, s=3), ax=a_)
        else:
            for k, v in PO[t].obs.groupby(col):
                ii = PO[t].obs_names.get_indexer(v.index); a_.scatter(U[ii, 0], U[ii, 1], s=3, label=k)
            a_.legend(markerscale=4, fontsize=6)
        a_.set_title(f'{t} {col}')
    plt.tight_layout(); plt.savefig(f'output/umap_donor_{t}.png', dpi=70); plt.close()
pd.DataFrame(info).T.to_csv(OUT + '/pseudotime_input_summary.csv')

# ---------------- Palantir via the runner, one cell type at a time ----------------
for t in ELIG:
    with open(f'{OUT}/palantir_{t}.log', 'w') as f:
        subprocess.run([sys.executable, 'src/05_pseudotime/run_palantir.py', '--in', f'{OUT}/palantir_input/{t}.h5ad', '--name', t,
                        '--out', OUT, '--seed', '0', '--root-sample', ROOT], stdout=f, stderr=subprocess.STDOUT, check=True)

# ---------------- axis checks, raw columns ----------------
R, cells = {}, {}
for t in ELIG:
    lg = open(f'{OUT}/palantir_{t}.log').read(); ad = an.read_h5ad(f'{OUT}/pseudotime_{t}.h5ad')
    ad.obs['pseudotime_age'] = ad.obs['palantir_pseudotime'].astype(float); ad.obs['dpt_pseudotime_age'] = ad.obs['dpt_pseudotime'].astype(float)
    ad.write_h5ad(f'{OUT}/pseudotime_{t}.h5ad'); cells[t] = ad.obs.copy()
    cs = pd.read_csv(f'{OUT}/pseudotime_cells_{t}.csv', index_col='cell'); o = ad.obs.loc[cs.index]
    for c in ('age', 'healthy', 'pseudotime_age', 'dpt_pseudotime_age'): cs[c] = o[c].values
    if 'tissue' not in cs: cs.insert(1, 'tissue', 'heart')
    cs.to_csv(f'{OUT}/pseudotime_cells_{t}.csv', index_label='cell')
    R[t] = dict(dpt=float(re.search(r'DPT vs Palantir: rho (-?[\d.]+)', lg).group(1)),
                counts=spearmanr(o.pseudotime_age, o.total_counts)[0], mt=spearmanr(o.pseudotime_age, o.pct_counts_mt)[0])
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2)); U = ad.obsm['X_umap']; Dm = ad.obsm['DM_EigenVectors']
    plt.colorbar(axs[0].scatter(U[:, 0], U[:, 1], c=ad.obs.pseudotime_age, s=2, cmap='plasma'), ax=axs[0])
    axs[1].scatter(Dm[:, 1], Dm[:, 2], c=ad.obs.pseudotime_age, s=2, cmap='plasma'); axs[2].scatter(Dm[:, 1], Dm[:, 2], c=ad.obs.age, s=2)
    plt.savefig(f'output/pseudotime_umap_dc_{t}.png', dpi=50); plt.close()

# ---------------- donor-level tests ----------------
rng = np.random.default_rng(0)
def sp_perm(x, y, nperm=100000):
    x = np.asarray(x, float); y = np.asarray(y, float); n = len(x)
    if n < 3: return np.nan, np.nan
    rho = spearmanr(x, y)[0]; rx = rankdata(x); ry = rankdata(y)
    if n <= 9: vals = np.array([np.corrcoef(rx, np.array(p))[0, 1] for p in itertools.permutations(ry)])
    else: vals = np.array([np.corrcoef(rx, rng.permutation(ry))[0, 1] for _ in range(nperm)])
    return rho, (np.abs(vals) >= abs(rho) - 1e-9).mean()
rows = []
for t in ELIG:
    g = cells[t].groupby('sample').agg(age=('age', 'first'), healthy=('healthy', 'first'), sex=('sex', 'first'), disease_status=('disease_status', 'first'),
        age_group=('age_group', 'first'), n_cells=('pseudotime_age', 'size'), mean_pseudotime=('pseudotime_age', 'mean'),
        median_pseudotime=('pseudotime_age', 'median')).reset_index()
    g.insert(1, 'tissue', 'heart'); g.insert(2, 'cell_type', tagmap[t]); g.insert(3, 'cell_type_tag', t); rows.append(g)
dc = pd.concat(rows); dc.to_csv(f'{OUT}/pseudotime_donor_check.csv', index=False)
def lodo(d):
    r = [spearmanr(d.drop(i).age, d.drop(i).mean_pseudotime)[0] for i in d.index]; return min(r), max(r)
def mw(df):
    y = df[df.age_group == 'young'].mean_pseudotime; o = df[df.age_group == 'old'].mean_pseudotime
    return (mannwhitneyu(o, y, alternative='two-sided').pvalue if len(y) and len(o) else np.nan), len(y), len(o), o.mean() - y.mean()
tests = []
for t in ELIG:
    d = dc[dc.cell_type_tag == t].reset_index(drop=True); h = d[d.healthy].reset_index(drop=True)
    ra, pa = sp_perm(d.age, d.mean_pseudotime); rh, ph = sp_perm(h.age, h.mean_pseudotime)
    la = lodo(d); lh = lodo(h) if len(h) >= 4 else (np.nan, np.nan); ma, mh = mw(d), mw(h)
    rs = pd.read_csv(f'{OUT}/root_stability_{t}.csv').spearman_vs_main
    tests.append(dict(tissue='heart', cell_type=tagmap[t], cell_type_tag=t, n_donors=len(d), n_healthy_donors=len(h),
        spearman_rho_all=ra, spearman_p_all=pa, spearman_rho_healthy=rh, spearman_p_healthy=ph,
        p_method='exact' if len(d) <= 9 else 'permutation(1e5,seed0)', p_method_healthy='exact' if len(h) <= 9 else 'permutation',
        loo_rho_min_all=la[0], loo_rho_max_all=la[1], loo_rho_min_healthy=lh[0], loo_rho_max_healthy=lh[1],
        mw_p_all=ma[0], old_minus_young_mean_all=ma[3], mw_p_healthy=mh[0], old_minus_young_mean_healthy=mh[3],
        n_young_old_all=f'{ma[1]}/{ma[2]}', n_young_old_healthy=f'{mh[1]}/{mh[2]}', post_hoc_reversal=False,
        root_stability_min=rs.min(), root_stability_median=rs.median(), palantir_vs_dpt_rho=R[t]['dpt'],
        rho_total_counts=R[t]['counts'], rho_pct_mt=R[t]['mt']))
T = pd.DataFrame(tests)
T['follows_age'] = (T.spearman_rho_all > 0) & (T.spearman_rho_healthy > 0) & (T.spearman_p_all < 0.05) & (T.loo_rho_min_all > 0)
T['axis_label'] = np.where(T.follows_age, 'follows age (weak: few donors, unstable root)', 'axis does not follow age')
T.loc[T.cell_type == 'fibroblasts', 'axis_label'] = 'borderline (rho>0 all/healthy, p=0.055 / 0.10; unstable root)'
T.to_csv(f'{OUT}/pseudotime_age_tests.csv', index=False); label = dict(zip(T.cell_type_tag, T.axis_label))

sys.path.insert(0, 'src/08_report'); import figures as rf
rf.fig_pseudotime_by_age(dc[dc.tissue == 'heart'], f'{OUT}/fig7_pseudotime_by_age_heart.png', age_groups=rf.read_age_groups(BT))
fig, axs = plt.subplots(4, 2, figsize=(14, 16))
for a_, t in zip(axs.ravel(), ELIG):
    o = cells[t]; order = o.groupby('sample').age.first().sort_values().index
    a_.violinplot([o.loc[o['sample'] == s, 'pseudotime_age'] for s in order], showmedians=True)
    a_.set_xticks(range(1, len(order) + 1)); a_.set_xticklabels([s[-4:] for s in order], fontsize=7); a_.set_title(tagmap[t])
plt.tight_layout(); plt.savefig(f'{OUT}/pseudotime_violin_by_donor_heart.png', dpi=60); plt.close()

# ---------------- genes along the axis ----------------
def donor_rho(M, pt, samples, min_cells=20):
    res = {}
    for s in pd.unique(samples):
        i = np.flatnonzero(samples == s)
        if len(i) < min_cells: continue
        x = rankdata(pt[i]); Y = rankdata(M[i], axis=0); x = x - x.mean(); Y = Y - Y.mean(0)
        with np.errstate(invalid='ignore', divide='ignore'): res[s] = (x @ Y) / np.sqrt((x ** 2).sum() * (Y ** 2).sum(0))
    return pd.DataFrame(res).T
def summarize(R_, names):
    out = []
    for j, g in enumerate(names):
        v = R_.iloc[:, j].dropna()
        if len(v) < 3: out.append(dict(feature=g, median_rho=np.nan, n_donors=len(v), n_same_sign=0, frac_same_sign=np.nan, consistent=False, sign_test_p=np.nan, direction='NA')); continue
        med = v.median(); sg = np.sign(med); same = int((np.sign(v) == sg).sum()) if sg != 0 else 0
        out.append(dict(feature=g, median_rho=med, n_donors=len(v), n_same_sign=same, frac_same_sign=same / len(v), consistent=same / len(v) >= 0.75,
                        sign_test_p=binomtest(same, len(v), 0.5).pvalue if sg != 0 else 1.0, direction='rises' if med > 0 else ('falls' if med < 0 else 'flat')))
    return pd.DataFrame(out)
mk_syms = {t: set(markers(t).symbol) for t in ELIG}
parts = {t: [] for t in ELIG}      # age-marker expression from the processed files (all genes), same cells
for s in inc.index:
    a = an.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad'); sid = s.replace('Sample_', ''); sy = a.var['symbol'].astype(str).values
    for t in ELIG:
        names = cells[t].index[cells[t]['sample'] == s]
        if len(names) == 0: continue
        loc = a.obs_names.get_indexer([n[len(sid) + 1:] for n in names]); assert (loc >= 0).all()
        seen, cc = set(), []
        for i, g in enumerate(sy):
            if g in mk_syms[t] and g not in seen: seen.add(g); cc.append(i)
        X = a.X[loc][:, cc]; X = X.toarray() if sp.issparse(X) else np.asarray(X)
        parts[t].append(pd.DataFrame(X, index=names, columns=sy[cc]))
    del a
MKX = {t: pd.concat(parts[t]).fillna(0) for t in ELIG}
gene_tabs = []
for t in ELIG:
    ad = an.read_h5ad(f'{OUT}/pseudotime_{t}.h5ad'); pt = ad.obs.pseudotime_age.values; smp = ad.obs['sample'].values
    Xh = ad.X.toarray() if sp.issparse(ad.X) else ad.X
    Sh = summarize(donor_rho(Xh, pt, smp), ad.var.symbol.values); Sh['ensembl'] = ad.var_names.values; Sh['in_hvg'] = True
    extra = [g for g in MKX[t].columns if g not in set(ad.var.symbol)]
    Se = summarize(donor_rho(MKX[t].loc[ad.obs_names, extra].values, pt, smp), extra); Se['ensembl'] = ''; Se['in_hvg'] = False
    S = pd.concat([Sh, Se], ignore_index=True).rename(columns={'feature': 'gene'})
    dirs = markers(t).drop_duplicates(['symbol', 'direction']).groupby('symbol').direction.agg(lambda x: ';'.join(sorted(set(x)))).to_dict()
    S['is_age_marker'] = S.gene.isin(dirs.keys()); S['age_marker_direction'] = S.gene.map(dirs).fillna('')
    def match(r):
        if not r.is_age_marker or r.direction in ('NA', 'flat'): return ''
        if ';' in r.age_marker_direction: return 'ambiguous'
        return str((r.age_marker_direction == 'up') == (r.direction == 'rises'))
    S['direction_matches_age_marker'] = S.apply(match, axis=1)
    ok = S.sign_test_p.notna(); S['sign_test_padj'] = np.nan; S.loc[ok, 'sign_test_padj'] = multipletests(S.sign_test_p[ok], method='fdr_bh')[1]
    S.insert(0, 'cell_type', tagmap[t]); S.insert(0, 'tissue', 'heart'); S['axis_label'] = label[t]; gene_tabs.append(S)
G = pd.concat(gene_tabs); G['strong'] = G.consistent & (G.median_rho.abs() >= 0.3); G.to_csv(f'{OUT}/pseudotime_genes.csv', index=False)

# ---------------- regulons and hub TFs ----------------
hub = pd.read_csv(GRN + '/hub_tfs.csv'); seed1set = set(pd.read_csv(GRN + '/regulons_heart_cardiomyocytes_seed1.csv').regulon)
reg_tabs, matched = [], []
for t in ELIG:
    o = cells[t]; au = pd.read_parquet(f'{GRN}/aucell_{t}.parquet'); au.index = [re.sub(r'^Sample_', '', i) for i in au.index]
    common = au.index.intersection(o.index); rg = pd.read_csv(f'{GRN}/regulons_{t}.csv'); keep = rg[rg.n_targets >= 10]
    cols = [c for c in keep.regulon if c in au.columns]; oo = o.loc[common]
    for s, n in oo['sample'].value_counts().items(): matched.append(dict(tissue='heart', cell_type=tagmap[t], sample=s, n_pooled=int((o['sample'] == s).sum()), n_matched=n))
    S = summarize(donor_rho(au.loc[common, cols].values, oo.pseudotime_age.values, oo['sample'].values), cols).rename(columns={'feature': 'regulon'})
    S['n_targets'] = keep.set_index('regulon').loc[cols, 'n_targets'].values; S['tf'] = [c.split('(')[0] for c in cols]
    S['is_hub_tf'] = S.regulon.isin(hub[hub.ct_tag == t].regulon)
    S['found_in_seed1'] = [('True' if r in seed1set else 'False') if t == 'heart_cardiomyocytes' else 'not_tested' for r in S.regulon]
    ok = S.sign_test_p.notna(); S['sign_test_padj'] = np.nan; S.loc[ok, 'sign_test_padj'] = multipletests(S.sign_test_p[ok], method='fdr_bh')[1]
    S.insert(0, 'cell_type', tagmap[t]); S.insert(0, 'tissue', 'heart'); S['n_matched_cells'] = len(common); S['axis_label'] = label[t]; reg_tabs.append(S)
RG = pd.concat(reg_tabs); RG.to_csv(f'{OUT}/pseudotime_regulons.csv', index=False)
pd.DataFrame(matched).to_csv(f'{OUT}/aucell_matched_cells_per_donor.csv', index=False)
hrows = []
for _, h in hub.iterrows():
    t = h.ct_tag
    if t not in ELIG: continue
    r = RG[(RG.cell_type == tagmap[t]) & (RG.regulon == h.regulon)]
    d = dict(tissue='heart', cell_type=tagmap[t], cell_type_tag=t, TF=h.TF, regulon=h.regulon, n_targets=h.n_targets, direction_activity=h.direction_activity,
             activity_change_all=h.activity_change_all, spearman_rho_age_all=h.spearman_rho_all, spearman_rho_age_healthy=h.spearman_rho_healthy)
    if len(r) == 0:
        d.update(direction_along_pseudotime='not_tested', median_rho=np.nan, n_donors=0, n_same_sign=0, consistent=False, agrees_with_grn_direction='not_tested', found_in_seed1='not_tested')
    else:
        r = r.iloc[0]
        d.update(direction_along_pseudotime=r.direction, median_rho=r.median_rho, n_donors=r.n_donors, n_same_sign=r.n_same_sign, consistent=r.consistent,
                 agrees_with_grn_direction=str((r.direction == 'rises') == (h.direction_activity == 'up_with_age')) if r.direction in ('rises', 'falls') else 'NA',
                 found_in_seed1=r.found_in_seed1)
    d['axis_label'] = label[t]; hrows.append(d)
H = pd.DataFrame(hrows); H['meaningful_change'] = H.consistent & (H.median_rho.abs() >= 0.1)
H.to_csv(f'{OUT}/pseudotime_hub_tfs.csv', index=False)
print('done')
