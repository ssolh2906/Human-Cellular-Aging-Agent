#ST
# Agent-generated final script for stage 'de_markers', run 20261206_162541.
# Results: analysis_results/de_markers_20261206_162541
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261206_162541.py

"""Heart age-DE stage: label bubbles, pseudobulk per sample x cell type, young-vs-old donor-level tests, age markers.
Run from the project root.  Outputs -> analysis_results/de_markers_20261206_162541/"""
import json, re, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import bubbletree as bt
warnings.filterwarnings('ignore')
OUT = 'analysis_results/de_markers_20261206_162541'

# ---------- inputs ----------
rd = bt.latest_run_dir(); print('run_dir:', rd)
trees = bt.load_trees(rd)
meta = pd.DataFrame(json.load(open('data/broad/metadata.json')))
heart = meta[meta.tissue == 'heart'].copy(); heart['age'] = heart.age.astype(float)      # brain skipped
hs = [f'Sample_{s}' for s in heart.sample_id]
hm = heart.set_index(heart.sample_id.map(lambda x: f'Sample_{x}'))
hm['group'] = np.where(hm.age >= 58, 'old', 'young')   # same split as obs['age_group'] in the processed files
hm['healthy'] = hm.disease_status == 'normal'
htrees = {k: trees[k] for k in hs if k in trees}
print('missing trees:', [k for k in hs if k not in trees])

# ---------- 1. label bubbles ----------
markers = {
 'cardiomyocytes': ['TNNT2','MYH7','MYH6','ACTC1','MYL7','RYR2','TTN','NPPA','MYBPC3'],
 'fibroblasts': ['DCN','LUM','COL1A1','COL1A2','PDGFRA','COL3A1'],
 'endothelial cells': ['PECAM1','VWF','PTPRB','CDH5','EGFL7','CLDN5'],
 'endocardial cells': ['NPR3','SMOC1','NRG3','HAS1'],
 'lymphatic cells': ['PROX1','LYVE1','CCL21','MMRN1','TFF3'],
 'pericytes': ['RGS5','KCNJ8','ABCC9','PDGFRB','NOTCH3'],
 'smooth muscle cells': ['ACTA2','TAGLN','CNN1','MYH11'],
 'macrophages': ['CD68','CD163','C1QA','C1QB','MRC1','F13A1'],
 'monocytes': ['S100A8','S100A9','FCN1','VCAN','CD14'],
 'T cells': ['CD3E','CD3D','CD2','IL7R'],
 'NK cells': ['NKG7','GNLY','KLRD1','PRF1'],
 'mast cells': ['KIT','TPSAB1','CPA3','TPSB2'],
 'neurons': ['NRXN1','PLP1','S100B','NRXN3','CDH19'],
 'adipocytes': ['ADIPOQ','PLIN1','LEP','CIDEA','LPL'],
}   # B cells were scored too but no B-cell marker is detected in any heart bubble, so left out
cts = list(markers); allg = sorted({g for v in markers.values() for g in v})
fam = [{'endothelial cells','endocardial cells'},{'pericytes','smooth muscle cells'},{'macrophages','monocytes'},{'T cells','NK cells'}]
rel = lambda a, b: any(a in f and b in f for f in fam)
rows = []
for k, tr in htrees.items():
    n = tr.n_leaves
    d = {}
    for g in allg:
        try: d[g] = np.array(tr.gene_values(g))[:n]
        except Exception: d[g] = np.full(n, np.nan)       # gene not in this sample -> treated as 0
    df = pd.DataFrame(d); df['sample'] = k; df['bubble'] = tr.leaves.index.astype(str); df['n_cells'] = tr.leaves.n_cells.values
    df['mean_total_counts'] = tr.leaves.mean_total_counts.values; df['mean_pct_counts_is_mt'] = tr.leaves.mean_pct_counts_is_mt.values
    rows.append(df)
M = pd.concat(rows, ignore_index=True); M0 = M.copy(); M0[allg] = M0[allg].fillna(0)
Zc = np.clip((M0[allg] - M0[allg].mean()) / M0[allg].std(), -3, 5)     # z over pooled heart bubbles
S = pd.DataFrame({ct: Zc[markers[ct]].mean(axis=1) for ct in cts})
recs = []
for i, r in M0.iterrows():
    sc_ = S.loc[i, cts].sort_values(ascending=False); best = sc_.index[0]
    other = [c for c in sc_.index if not rel(best, c) and c != best]; margin = sc_[best] - sc_[other[0]]
    if best in ('endothelial cells','endocardial cells'):
        best = 'endocardial cells' if (r.NPR3 >= 0.7 and r.SMOC1 >= 0.5) else 'endothelial cells'
        sb = max(S.loc[i,'endothelial cells'], S.loc[i,'endocardial cells'])
    elif best in ('pericytes','smooth muscle cells'):
        best = 'smooth muscle cells' if (r.ACTA2 >= 1.0 and r.TAGLN >= 0.5 and r.ACTA2 >= r.PDGFRB) else 'pericytes'
        sb = max(S.loc[i,'pericytes'], S.loc[i,'smooth muscle cells'])
    else: sb = sc_[best]
    ms = [g for g in markers[best] if r[g] >= 0.3]; mxm = max(r[g] for g in markers[best])
    ok = (sb >= 1.0) and margin >= 0.3 and (len(ms) >= 2 or mxm >= 1.0)
    recs.append(dict(best=best, second=other[0], score=sb, margin=margin, markers_used=';'.join(ms), ok=ok))
L = pd.concat([M[['sample','bubble','n_cells','mean_total_counts','mean_pct_counts_is_mt']], pd.DataFrame(recs, index=M0.index)], axis=1)
L['cell_type'] = np.where(L.ok, L.best, 'unknown')
fl = []
for _, r in L.iterrows():
    f = []
    if not r.ok: f.append('unknown: no clear markers' + (' (high counts, possible doublet/ambient)' if r.mean_total_counts > 3000 else ' (low-quality/ambient?)') + f'; best guess {r.best}')
    elif r.margin < 0.5: f.append(f'mixed? close second: {r.second}')
    if r.n_cells < 20: f.append('tiny (<20 cells)')
    fl.append('; '.join(f))
L['flag'] = fl
L[['sample','bubble','cell_type','n_cells','markers_used','score','margin','mean_total_counts','mean_pct_counts_is_mt','flag']].to_csv(f'{OUT}/celltype_labels.csv', index=False)
print(L.cell_type.value_counts().to_dict(), 'unknown:', (L.cell_type=='unknown').sum(), 'flagged:', (L.flag!='').sum())
lab = L.set_index(['sample','bubble']).cell_type

# ---------- 2. pseudobulk ----------
pb, ncell, symmap = {}, {}, {}
for sname in hs:
    path = f'output/processed_h5ad/{sname}_processed.h5ad'
    try: a = sc.read_h5ad(path)
    except Exception as e: print('MISSING/unreadable', sname, e); continue
    ct = a.obs['leiden'].astype(str).map(lambda b: lab[(sname, b)])
    if 'cell_type' not in a.obs or not (a.obs['cell_type'].astype(str).values == ct.values).all():
        a.obs['cell_type'] = pd.Categorical(ct.values); a.write_h5ad(path)
    symmap.update(a.var['symbol'].to_dict()); C = a.layers['counts']
    for c in ct.unique():
        idx = np.where(ct.values == c)[0]
        pb[(sname, c)] = pd.Series(np.asarray(C[idx].sum(axis=0)).ravel(), index=a.var_names); ncell[(sname, c)] = len(idx)
    del a, C; gc.collect()
units = pd.DataFrame([dict(donor=s, cell_type=c, n_cells=n) for (s, c), n in ncell.items()])
units['kept'] = units.n_cells >= 20
units = units.merge(hm[['age','group','healthy','disease_status']], left_on='donor', right_index=True)
print('dropped sample x cell_type (<20 cells):', (~units.kept).sum(), 'of', len(units))
P = pd.DataFrame(pb).fillna(0); ages = hm.age
sym2id = {}
for g, s_ in symmap.items(): sym2id.setdefault(s_, g)
tab = units[units.kept & (units.cell_type != 'unknown')].groupby(['cell_type','group']).size().unstack(fill_value=0)
tabh = units[units.kept & (units.cell_type != 'unknown') & units.healthy].groupby(['cell_type','group']).size().unstack(fill_value=0)

# ---------- 3. donor-level DE (log2 CPM+1, pooled-variance t-test, BH) + Spearman vs age ----------
def de(ct, healthy_only):
    u = units[(units.cell_type == ct) & units.kept]
    if healthy_only: u = u[u.healthy]
    ys = u[u.group=='young'].donor.tolist(); os_ = u[u.group=='old'].donor.tolist()
    if min(len(ys), len(os_)) < 2: return None
    cols = [(s, ct) for s in ys + os_]; X = P[cols]; cpm_ = X / X.sum() * 1e6
    det_y = (cpm_[[(s, ct) for s in ys]] >= 1).sum(axis=1); det_o = (cpm_[[(s, ct) for s in os_]] >= 1).sum(axis=1)
    keep = (det_y >= 2) & (det_o >= 2) & ((cpm_ >= 1).sum(axis=1) >= int(np.ceil(0.5 * len(cols))))
    X = X[keep]; lc = np.log2(X / X.sum() * 1e6 + 1)
    y = lc[[(s, ct) for s in ys]].values; o = lc[[(s, ct) for s in os_]].values
    tt = stats.ttest_ind(o, y, axis=1, equal_var=True)
    a = ages.loc[ys + os_].values; rk = np.apply_along_axis(stats.rankdata, 1, lc.values); ra = stats.rankdata(a)
    rkc = rk - rk.mean(1, keepdims=True); rac = ra - ra.mean()
    den = np.sqrt((rkc**2).sum(1) * (rac**2).sum()); rho = np.where(den > 0, (rkc * rac).sum(1) / np.maximum(den, 1e-12), 0)
    n = len(a); ts = rho * np.sqrt((n - 2) / np.maximum(1 - rho**2, 1e-12)); rp = 2 * stats.t.sf(np.abs(ts), n - 2)
    df = pd.DataFrame({'ensembl': X.index, 'symbol': [symmap.get(g, g) for g in X.index], 'log2FC_old_vs_young': o.mean(1) - y.mean(1),
        'mean_log2cpm_young': y.mean(1), 'mean_log2cpm_old': o.mean(1), 't_stat': tt.statistic, 'pvalue': tt.pvalue,
        'spearman_rho_age': rho, 'spearman_p_age': rp, 'n_young': len(ys), 'n_old': len(os_)})
    df['pvalue'] = df.pvalue.fillna(1.0)
    df['padj'] = multipletests(df.pvalue, method='fdr_bh')[1]
    df['padj_age_spearman'] = multipletests(df.spearman_p_age, method='fdr_bh')[1]
    df['donors_young'] = ','.join(s[7:] for s in ys); df['donors_old'] = ','.join(s[7:] for s in os_)
    return df.sort_values('pvalue')
res = {}
for ct in sorted(units.cell_type.unique()):
    if ct == 'unknown': continue
    for h in (False, True):
        r = de(ct, h)
        if r is not None: res[(ct, h)] = r
keepc = ['log2FC_old_vs_young','t_stat','pvalue','padj','spearman_rho_age','spearman_p_age','padj_age_spearman','mean_log2cpm_young','mean_log2cpm_old','n_young','n_old','donors_young','donors_old']
tabs = {}
for ct in sorted({k[0] for k in res}):
    a = res[(ct, False)]; h = res.get((ct, True))
    df = a[['ensembl','symbol'] + keepc].rename(columns={c: c + '_all' for c in keepc})
    if h is not None:
        hx = h[['ensembl','symbol'] + keepc].rename(columns={c: c + '_healthy' for c in keepc})
        df = df.merge(hx, on='ensembl', how='outer', suffixes=('', '_h')); df['symbol'] = df.symbol.fillna(df.symbol_h); df = df.drop(columns='symbol_h')
    tabs[ct] = df.sort_values('pvalue_all'); tabs[ct].to_csv(f"{OUT}/de_heart_{ct.replace(' ','_')}.csv", index=False)
dc = tab.join(tabh, rsuffix='_healthy').fillna(0).astype(int)
dc['all_donors_test'] = [(ct, False) in res for ct in dc.index]; dc['healthy_test'] = [(ct, True) in res for ct in dc.index]
dc.to_csv(f'{OUT}/donor_counts_per_celltype.csv')

# ---------- 4. age markers ----------
def category(s):
    if s in ('CDKN1A','CDKN2A','CDKN2B','TP53','LMNB1','GDF15','SERPINE1','IGFBP7','IGFBP3','IGFBP5','MDM2'): return 'senescence'
    if re.match(r'^(IL\d|CXCL|CCL|HLA-|B2M$|CD74$|ICAM1|VCAM1|TNF|NFKB|IFI|ISG|STAT1|CIITA|TAP|PSMB9|PSMB8|C1Q|C3$|LGALS)', s): return 'inflammation/SASP'
    if re.match(r'^(MT-|NDUF|COX\d|ATP5|UQCR|SDH[ABCD]|CYC1|COA|TOMM|TIMM|PPARGC|CPT1|ACAD|HADH|ETFA|ETFB|CKMT|FABP)', s): return 'metabolism/OXPHOS'
    if re.match(r'^(HSP|DNAJ|PSM[ABCD]|CRYAB|BAG\d|SQSTM1|ATG\d|MAP1LC3|GABARAP|LAMP|UBB|UBC|UBA|UBE2|VCP|CCT\d|TCP1|STIP1|SERPINH1|FKBP|PPID|P4HB|PDI|CALR|HYOU1|HERPUD)', s): return 'proteostasis/chaperone'
    if re.match(r'^(FOS|JUN|EGR1|ATF3|DDIT3|NR4A|KLF[24]|HIF1A|SOD\d|GPX\d|CAT$|NQO1|HMOX1|TXN|MT[123]|DUSP1|IER)', s): return 'stress'
    return ''
long = []
for ct, df in tabs.items():
    hasH = 'pvalue_healthy' in df.columns
    for r in df.itertuples():
        la, pa, ra = r.log2FC_old_vs_young_all, r.pvalue_all, r.spearman_rho_age_all
        ok_all = bool((pa < 0.05) and abs(la) >= 0.5 and np.sign(la) == np.sign(ra)) if pa == pa else False
        ok_h = False; dir_h = 0; ph = np.nan; lh = np.nan
        if hasH and r.pvalue_healthy == r.pvalue_healthy:
            lh, ph, rh = r.log2FC_old_vs_young_healthy, r.pvalue_healthy, r.spearman_rho_age_healthy
            ok_h = bool((ph < 0.05) and abs(lh) >= 0.5 and np.sign(lh) == np.sign(rh)); dir_h = np.sign(lh)
        long.append((ct, r.symbol, np.sign(la) if la == la else 0, ok_all, ok_h, dir_h, la, pa, lh, ph, ra, r.padj_all))
LG = pd.DataFrame(long, columns=['ct','symbol','dir_all','hit_all','hit_h','dir_h','lfc_all','p_all','lfc_h','p_h','rho_all','padj_all'])
LG['robust'] = LG.hit_all & LG.hit_h & (LG.dir_all == LG.dir_h)

# stability checks of the robust hits: leave-one-donor-out, without DCM donors, without diabetic donors
def get_lc(ct):
    u = units[(units.cell_type == ct) & units.kept]; X = P[[(s, ct) for s in u.donor]]
    lc = np.log2(X / X.sum() * 1e6 + 1); lc.columns = u.donor.tolist(); return lc
def sub_test(ct, ids, donors):
    lc = get_lc(ct); donors = [d for d in donors if d in lc.columns]
    ys = [d for d in donors if hm.group[d] == 'young']; os_ = [d for d in donors if hm.group[d] == 'old']
    if min(len(ys), len(os_)) < 2: return None
    x = lc.loc[ids]; t = stats.ttest_ind(x[os_].values, x[ys].values, axis=1, equal_var=True)
    return t.pvalue, (x[os_].mean(1) - x[ys].mean(1)).values
chk = []
for ct, grp in LG[LG.robust].groupby('ct'):
    ids = [sym2id[g] for g in grp.symbol]; donors_all = get_lc(ct).columns.tolist(); healthy = [d for d in donors_all if hm.healthy[d]]
    sg = np.sign(grp.lfc_all.values); loo = np.zeros(len(ids)); nloo = 0; loh = np.zeros(len(ids)); nh = 0
    for dd in donors_all:
        r = sub_test(ct, ids, [d for d in donors_all if d != dd])
        if r is not None: nloo += 1; loo += (r[0] < 0.1) & (np.sign(r[1]) == sg)
    for dd in healthy:
        r = sub_test(ct, ids, [d for d in healthy if d != dd])
        if r is not None: nh += 1; loh += (np.sign(r[1]) == sg)
    r1 = sub_test(ct, ids, [d for d in donors_all if 'dilated' not in hm.disease_status[d]])
    r2 = sub_test(ct, ids, [d for d in donors_all if 'diabetes' not in hm.disease_status[d]])
    g = grp[['ct','symbol']].copy()
    g['loo_all_frac_p<0.1_same_sign'] = loo / nloo; g['loo_healthy_same_sign_frac'] = loh / max(nh, 1)
    g['same_sign_without_DCM'] = np.sign(r1[1]) == sg; g['p_without_DCM'] = r1[0]
    g['same_sign_without_diabetes'] = np.sign(r2[1]) == sg; g['p_without_diabetes'] = r2[0]
    chk.append(g)
CK = pd.concat(chk)
CK['stable'] = (CK['loo_all_frac_p<0.1_same_sign'] >= 0.8) & (CK.loo_healthy_same_sign_frac == 1) & CK.same_sign_without_DCM & CK.same_sign_without_diabetes
CK.to_csv(f'{OUT}/robust_hit_checks.csv', index=False)
recd = {}
ent = lambda g, d: recd.setdefault((g, int(d)), {'all': [], 'h': [], 'rob': []})
for r in LG.itertuples():
    if r.hit_all: ent(r.symbol, r.dir_all)['all'].append(r.ct)
    if r.hit_h: ent(r.symbol, r.dir_h)['h'].append(r.ct)
    if r.robust: ent(r.symbol, r.dir_all)['rob'].append(r.ct)
stab = CK[CK.stable].groupby('symbol').ct.apply(lambda x: ';'.join(sorted(x))).to_dict()
LGi = LG.set_index(['symbol','ct']); rows = []
for (g, d), v in recd.items():
    rows.append(dict(symbol=g, direction='up' if d > 0 else 'down', category=category(g),
        n_cell_types_all_donors=len(v['all']), cell_types_all_donors=';'.join(sorted(v['all'])),
        n_cell_types_healthy_only=len(v['h']), cell_types_healthy_only=';'.join(sorted(v['h'])),
        n_cell_types_robust=len(v['rob']), cell_types_robust=';'.join(sorted(v['rob'])),
        holds_on_healthy=len(v['rob']) > 0, shared_robust=len(v['rob']) >= 2,
        cell_types_stable_LOO_noDCM_noDiabetes=stab.get(g, ''),
        mean_log2FC_all=np.mean([LGi.loc[(g, c), 'lfc_all'] for c in v['all']]) if v['all'] else np.nan,
        min_p_all=min([LGi.loc[(g, c), 'p_all'] for c in v['all']]) if v['all'] else np.nan,
        min_padj_all=min([LGi.loc[(g, c), 'padj_all'] for c in v['all']]) if v['all'] else np.nan))
AM = pd.DataFrame(rows)
AM = AM[(AM.n_cell_types_robust > 0) | (AM.n_cell_types_all_donors >= 2) | (AM.n_cell_types_healthy_only >= 2) |
        ((AM.category != '') & ((AM.n_cell_types_all_donors > 0) | (AM.n_cell_types_healthy_only > 0)))]
AM['symbol_is_ensembl'] = AM.symbol.str.startswith('ENSG')
AM = AM.sort_values(['shared_robust','n_cell_types_robust','n_cell_types_all_donors','n_cell_types_healthy_only'], ascending=False)
AM.to_csv(f'{OUT}/age_markers.csv', index=False)
print('age_markers rows:', len(AM), '| shared robust:', AM.shared_robust.sum())

# ---------- 5. donor-level plot of top robust genes ----------
rob = LG[LG.robust].copy(); rob['pc'] = rob.p_all * rob.p_h
cts_plot = ['cardiomyocytes','endothelial cells','fibroblasts','macrophages','pericytes','endocardial cells','neurons']
dcol = {'normal':'tab:green','diabetes':'tab:orange','dilated cardiomyopathy':'tab:red','dilated cardiomyopathy, diabetes':'tab:purple'}
fig, axs = plt.subplots(len(cts_plot), 3, figsize=(12, 3 * len(cts_plot)))
for i, ct in enumerate(cts_plot):
    lc = get_lc(ct)
    for j, g in enumerate(rob[rob.ct == ct].sort_values('pc').head(3).symbol):
        ax = axs[i, j]; v = lc.loc[sym2id[g]]
        for d in lc.columns: ax.scatter(hm.age[d], v[d], c=dcol[hm.disease_status[d]], s=40, marker='o' if hm.healthy[d] else 's')
        ax.set_title(f'{ct}: {g}', fontsize=9); ax.set_xlabel('age'); ax.set_ylabel('log2 CPM+1')
plt.tight_layout(); plt.savefig(f'{OUT}/top_genes_donor_level.png', dpi=80)
print('done')
