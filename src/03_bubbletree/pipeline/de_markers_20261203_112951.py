#ST
# Agent-generated final script for stage 'de_markers', run 20261203_112951.
# Results: analysis_results/de_markers_20261203_112951
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261203_112951.py

import os, json, warnings
import numpy as np, pandas as pd, scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests
import bubbletree as bt
warnings.filterwarnings('ignore')

OUT = 'analysis_results/de_markers_20261203_112951'
os.makedirs(OUT, exist_ok=True)
rd = bt.latest_run_dir(); print('run_dir', rd)
trees = bt.load_trees(rd)

meta = pd.DataFrame(json.load(open('data/broad/metadata.json')))
heart = meta[meta.tissue == 'heart'].copy()
heart['sample_id'] = heart.sample_id.astype(str); heart['age'] = heart.age.astype(float)
hm = heart.set_index(heart.sample_id.map(lambda x: 'Sample_' + x))
hm['age_group'] = hm.age.map(lambda a: 'old' if a >= 50 else 'young')
hm['healthy'] = hm.disease_status == 'normal'

markers = {
 'cardiomyocytes': ['TNNT2','MYH7','MYH6','ACTC1','MYL7','RYR2','TTN','MB','MYBPC3','NPPA'],
 'fibroblasts': ['DCN','LUM','COL1A1','COL1A2','PDGFRA','FBLN1'],
 'pericytes': ['PDGFRB','NOTCH3','KCNJ8','ABCC9','RGS5'],
 'smooth muscle cells': ['CNN1','TAGLN','LMOD1','MYH11'],
 'endothelial cells': ['PECAM1','VWF','CDH5','EGFL7','CLDN5','ACKR1'],
 'endocardial cells': ['NPR3','SMOC1','NRG1','TMEM108'],
 'lymphatic cells': ['PROX1','LYVE1','CCL21','MMRN1','TFF3'],
 'macrophages': ['CD68','CD163','C1QA','C1QB','MRC1','F13A1'],
 'monocytes': ['FCN1','S100A8','S100A9','VCAN','CD14'],
 't cells': ['CD3E','CD3D','IL7R','CD247','TRAC'],
 'nk cells': ['NKG7','GNLY','KLRD1','PRF1'],
 'b cells': ['MS4A1','CD79B','CD79A','BANK1'],
 'mast cells': ['KIT','TPSAB1','CPA3','MS4A2'],
 'adipocytes': ['ADIPOQ','PLIN1','LPL','CIDEA','FABP4'],
 'neurons': ['NRXN1','PLP1','S100B','SOX10','NRXN3'],
}
allg = sorted({g for v in markers.values() for g in v})

# ---- Step 1: label bubbles
mats = []
for s in heart.sample_id:
    tr = trees['Sample_' + s]; L = tr.leaves; n = tr.n_leaves
    d = {}
    for g in allg:
        j = tr.find_gene(g); d[g] = np.full(n, np.nan) if j is None else tr.expr[:n, j]
    df = pd.DataFrame(d, index=L.index); df['sample'] = 'Sample_' + s; df['n_cells'] = L.n_cells.values
    df['mean_total_counts'] = L.mean_total_counts.values
    mats.append(df)
M = pd.concat(mats); M['bubble'] = M.index; M = M.reset_index(drop=True)
Z = ((M[allg] - M[allg].mean()) / M[allg].std()).clip(upper=5)
S = pd.DataFrame({ct: Z[[g for g in gs if g in Z]].mean(axis=1) for ct, gs in markers.items()})
M['best'] = S.idxmax(axis=1); M['best_score'] = S.max(axis=1)
M['second'] = S.apply(lambda r: r.sort_values().index[-2], axis=1)
M['margin'] = S.max(axis=1) - S.apply(lambda r: r.sort_values().iloc[-2], axis=1)
M['cell_type'] = np.where((M.best_score >= 0.5) & (M.margin >= 0.3), M.best, 'unknown')
def flag(r):
    f = []
    if r.cell_type == 'unknown': f.append('no_clear_markers')
    if r.n_cells < 20: f.append('small_bubble')
    if r.mean_total_counts < 1100: f.append('low_counts')
    if r.cell_type != 'unknown' and r.best_score < 1.0: f.append('weak_markers')
    if r.cell_type == 'unknown' and r.best in ('macrophages','monocytes') and r.second in ('macrophages','monocytes'):
        f.append('mixed_myeloid')
    return ';'.join(f)
M['flag'] = M.apply(flag, axis=1)
M['markers_used'] = M.cell_type.map(lambda c: ','.join(markers[c]) if c in markers else '')
M[['sample','bubble','cell_type','n_cells','best','best_score','second','margin','flag','markers_used','mean_total_counts']] \
    .to_csv(f'{OUT}/celltype_labels.csv', index=False)

# ---- Step 2: pseudobulk (and write labels into processed files)
pb, ncell, symmap = {}, {}, {}
for s in heart.sample_id:
    sm = 'Sample_' + s
    path = f'output/processed_h5ad/{sm}_processed.h5ad'
    if not os.path.exists(path):
        print('missing', path); continue
    a = sc.read_h5ad(path)
    lm = M[M['sample'] == sm].set_index('bubble')
    a.obs['cell_type'] = a.obs.leiden.astype(str).map(lm.cell_type).astype(str).values
    a.obs['cell_type_flag'] = a.obs.leiden.astype(str).map(lm.flag).astype(str).values
    for ct in a.obs.cell_type.unique():
        m = (a.obs.cell_type == ct).values
        pb[(sm, ct)] = pd.Series(np.asarray(a.layers['counts'][m].sum(0)).ravel(), index=a.var_names)
        ncell[(sm, ct)] = int(m.sum())
    symmap.update(a.var.symbol.to_dict())
    a.write_h5ad(path)
    del a
pbdf = pd.DataFrame(pb).fillna(0).T
nc = pd.Series(ncell)
print('dropped (<20 cells):', int((nc < 20).sum()))
pbk = pbdf.loc[[i for i in pbdf.index if nc[i] >= 20 and i[1] != 'unknown']]
cpm = pbk.div(pbk.sum(1), axis=0) * 1e6
lcpm = np.log2(cpm + 1)
sym = pd.Series(symmap)

# ---- Step 3: DE (PyDESeq2 not installed -> Welch t-test on log2 CPM, BH)
def de(ct, healthy_only):
    idx = [i for i in lcpm.index if i[1] == ct and (not healthy_only or hm.loc[i[0], 'healthy'])]
    smp = [i[0] for i in idx]; ag = hm.loc[smp, 'age_group'].values; age = hm.loc[smp, 'age'].values
    ny, no = (ag == 'young').sum(), (ag == 'old').sum()
    if ny < 2 or no < 2: return None
    X = lcpm.loc[idx]; C = cpm.loc[idx]; R = pbk.loc[idx]
    ok = (R.sum(0) >= 10) & ((C[ag == 'young'].mean(0) >= 1) | (C[ag == 'old'].mean(0) >= 1))
    X = X.loc[:, ok]; Xo = X.values[ag == 'old']; Xy = X.values[ag == 'young']
    t, p = stats.ttest_ind(Xo, Xy, equal_var=False)
    res = pd.DataFrame({'gene_id': X.columns, 'symbol': sym.reindex(X.columns).values,
        'log2FC_old_vs_young': Xo.mean(0) - Xy.mean(0), 'pvalue': p, 't_stat': t,
        'mean_cpm_young': C.loc[:, ok].values[ag == 'young'].mean(0),
        'mean_cpm_old': C.loc[:, ok].values[ag == 'old'].mean(0)})
    res['padj'] = np.nan; m = ~np.isnan(p); res.loc[m, 'padj'] = multipletests(p[m], method='fdr_bh')[1]
    Rk = np.apply_along_axis(stats.rankdata, 0, X.values); ra = stats.rankdata(age)
    Rkc = Rk - Rk.mean(0); rac = ra - ra.mean()
    den = np.sqrt((Rkc ** 2).sum(0) * (rac ** 2).sum())
    rho = np.where(den > 0, (Rkc * rac[:, None]).sum(0) / np.where(den > 0, den, 1), np.nan)
    n = len(age); tt = rho * np.sqrt((n - 2) / np.clip(1 - rho ** 2, 1e-12, None))
    res['spearman_rho_age'] = rho; res['spearman_p'] = 2 * stats.t.sf(np.abs(tt), n - 2)
    res['n_young'] = ny; res['n_old'] = no
    return res.sort_values('pvalue')

cts = sorted(set(i[1] for i in lcpm.index))
D = {}
for ct in cts:
    a_, h_ = de(ct, False), de(ct, True)
    if a_ is None: print('skipped', ct); continue
    a_ = a_.add_prefix('all_').rename(columns={'all_gene_id': 'gene_id', 'all_symbol': 'symbol'})
    if h_ is not None:
        h_ = h_.drop(columns='symbol').add_prefix('healthy_').rename(columns={'healthy_gene_id': 'gene_id'})
        a_ = a_.merge(h_, on='gene_id', how='left')
    D[ct] = a_
    d2 = a_.copy(); d2.insert(2, 'cell_type', ct)
    d2.sort_values('all_pvalue').to_csv(f"{OUT}/de_heart_{ct.replace(' ', '_')}.csv", index=False)

# ---- Step 4: age markers
gm = pd.read_csv('data/broad/gene_map.tsv', sep='\t')
chrom = gm.drop_duplicates('gene_id').set_index('gene_id').chrom
rows = []
for ct, d in D.items():
    d = d.copy(); d['cell_type'] = ct
    s = np.sign(d.all_log2FC_old_vs_young)
    d['cand'] = (d.all_pvalue < 0.05) & (d.all_log2FC_old_vs_young.abs() >= 0.5) & \
                (np.sign(d.all_spearman_rho_age) == s) & (d.all_spearman_p < 0.05)
    if 'healthy_pvalue' in d:
        d['h_dir'] = np.sign(d.healthy_log2FC_old_vs_young) == s
        d['h_sig'] = d.h_dir & (d.healthy_pvalue < 0.05)
    else:
        d['h_dir'] = False; d['h_sig'] = False; d['healthy_log2FC_old_vs_young'] = np.nan
    rows.append(d)
A = pd.concat(rows)
A['chrom'] = A.gene_id.map(chrom)
A['sex_linked'] = A.chrom.isin(['Y']) | A.symbol.isin(['XIST', 'TSIX'])
c = A[A.cand].copy(); c['dirn'] = np.where(c.all_log2FC_old_vs_young > 0, 'up', 'down')
def agg(x):
    hs = x.h_sig.fillna(False).astype(bool)
    return pd.Series({'symbol': x.symbol.iloc[0], 'chrom': x.chrom.iloc[0], 'sex_linked': x.sex_linked.iloc[0],
        'n_celltypes_all': x.cell_type.nunique(), 'celltypes_all': ','.join(x.cell_type),
        'n_celltypes_healthy_sig': int(hs.sum()), 'celltypes_healthy_sig': ','.join(x.cell_type[hs]),
        'n_celltypes_healthy_same_dir': int(x.h_dir.fillna(False).sum()),
        'mean_log2FC_all': x.all_log2FC_old_vs_young.mean(), 'min_p_all': x.all_pvalue.min(),
        'mean_spearman_rho': x.all_spearman_rho_age.mean(),
        'mean_log2FC_healthy': x.healthy_log2FC_old_vs_young.mean()})
AM = c.groupby(['gene_id', 'dirn']).apply(agg).reset_index()
AM['holds_on_healthy'] = AM.n_celltypes_healthy_sig > 0
AM['multi_celltype'] = AM.n_celltypes_all >= 2
AM['robust'] = AM.holds_on_healthy & AM.multi_celltype & ~AM.sex_linked
AM = AM.sort_values(['robust', 'n_celltypes_all', 'n_celltypes_healthy_sig'], ascending=False)

# leave-one-donor-out and zero-expression caveats for robust genes
loo = []
for r in AM[AM.robust].itertuples():
    for ct in r.celltypes_all.split(','):
        idx = [i for i in lcpm.index if i[1] == ct]; smp = [i[0] for i in idx]
        ag = hm.loc[smp, 'age_group'].values; v = lcpm.loc[idx, r.gene_id].values
        fl = np.array([v[(np.arange(len(idx)) != k) & (ag == 'old')].mean() - v[(np.arange(len(idx)) != k) & (ag == 'young')].mean()
                       for k in range(len(idx))])
        sg = np.sign(r.mean_log2FC_all)
        loo.append(dict(symbol=r.symbol, loo_sign_flips=int((fl * sg <= 0).sum()), max_donor_zero=int((v == 0).sum())))
L = pd.DataFrame(loo)
low = L.groupby('symbol').agg(loo_sign_flips=('loo_sign_flips', 'sum'), donors_zero_expr_max=('max_donor_zero', 'max'))
AM2 = AM.merge(low, left_on='symbol', right_index=True, how='left')
AM2['low_expression_caveat'] = AM2.donors_zero_expr_max >= 2
AM2.rename(columns={'dirn': 'direction'}).to_csv(f'{OUT}/age_markers.csv', index=False)

# watchlist (senescence, SASP, stress, metabolism, proteostasis)
watch = {'senescence': ['CDKN1A','CDKN2A','CDKN2B','TP53','GDF15','SERPINE1','MIR34AHG'],
 'inflammation_SASP': ['IL6','CXCL8','B2M','IL1B','CCL2','CXCL1','NFKB1','ICAM1','HLA-A','HLA-B','HLA-C','HLA-E','HLA-DRA','HLA-DRB1','HLA-DPA1'],
 'stress': ['FOS','JUN','JUNB','JUND','ATF3','EGR1','DDIT3','FBXO32','TRIM63','NPPA','NPPB','HMOX1','FKBP5'],
 'oxphos_mito': ['NDUFA4','NDUFB8','NDUFS1','COX4I1','COX6C','ATP5F1A','ATP5F1B','UQCRC1','SDHA','CYCS','MT-CO1','MT-CO2','MT-ND1','MT-ND4','MT-ATP6','MT-CYB'],
 'chaperone': ['HSPA1A','HSPA1B','HSPA8','HSP90AA1','HSP90AB1','HSPB1','HSPB8','DNAJB1','DNAJA1','CRYAB','BAG3'],
 'proteasome_autophagy': ['PSMA1','PSMB5','PSMD1','PSMC1','UBB','UBC','SQSTM1','MAP1LC3B','BECN1','ATG5','CTSD']}
wl = []
for cat, gs in watch.items():
    for g in gs:
        for ct, d in D.items():
            r = d[d.symbol == g]
            if len(r) == 0: continue
            r = r.iloc[0]
            wl.append(dict(category=cat, symbol=g, cell_type=ct, all_log2FC=r.all_log2FC_old_vs_young, all_p=r.all_pvalue,
                           all_padj=r.all_padj, all_rho=r.all_spearman_rho_age,
                           healthy_log2FC=r.get('healthy_log2FC_old_vs_young', np.nan), healthy_p=r.get('healthy_pvalue', np.nan)))
pd.DataFrame(wl).to_csv(f'{OUT}/age_watchlist_genes.csv', index=False)

# donors per group
tab = pd.DataFrame({'n': nc[nc >= 20]}).reset_index(); tab.columns = ['sample', 'ct', 'n']
tab['ag'] = tab['sample'].map(hm.age_group); tab['healthy'] = tab['sample'].map(hm.healthy)
cnt = tab[tab.ct != 'unknown'].groupby(['ct', 'ag']).size().unstack(fill_value=0)
cnt['healthy_young'] = tab[tab.healthy & (tab.ag == 'young')].groupby('ct').size()
cnt['healthy_old'] = tab[tab.healthy & (tab.ag == 'old')].groupby('ct').size()
cnt.fillna(0).astype(int).to_csv(f'{OUT}/donors_per_group.csv')
print('robust genes:', AM2[AM2.robust].symbol.tolist())
# (donor-level plot top_genes_donor_level.png was made separately from lcpm; decision log written by hand)
