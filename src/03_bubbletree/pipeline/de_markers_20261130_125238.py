#ST
# Agent-generated final script for stage 'de_markers', run 20261130_125238.
# Results: analysis_results/de_markers_20261130_125238
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261130_125238.py

import os, re, json, gc, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests
import bubbletree as bt
warnings.filterwarnings('ignore')

OUT = 'analysis_results/de_markers_20261130_125238'; os.makedirs(OUT, exist_ok=True)
MIN_CELLS = 20
rd = bt.latest_run_dir(); print('run_dir', rd)
trees = bt.load_trees(rd)
meta = {m['sample_id']: m for m in json.load(open('data/broad/metadata.json'))}
trees = {s: t for s, t in trees.items() if meta[int(s.split('_')[1])]['tissue'] == 'heart'}  # heart only

# ---------- 1. bubble labels ----------
markers = {
 'cardiomyocytes': ['TNNT2','MYH7','ACTC1','MYBPC3','TTN','RYR2'],
 'fibroblasts': ['DCN','LUM','COL1A1','COL1A2','PDGFRA'],
 'pericytes': ['PDGFRB','KCNJ8','ABCC9','NOTCH3','STEAP4'],
 'smooth muscle cells': ['MYH11','CNN1','TAGLN','LMOD1','MYLK'],
 'endothelial cells': ['VWF','PECAM1','CDH5','EGFL7','CLDN5'],
 'endocardial cells': ['NPR3','SMOC1','PCDH15','NRG1'],
 'macrophages': ['CD68','CD163','C1QA','C1QB','MRC1','F13A1'],
 'monocytes': ['S100A8','S100A9','FCN1','VCAN'],
 't cells': ['CD3D','CD3E','IL7R','CD2'],
 'nk cells': ['NKG7','GNLY','KLRD1','PRF1'],
 'b cells': ['MS4A1','CD79A','CD79B','BANK1','CD19'],
 'mast cells': ['KIT','TPSAB1','CPA3','MS4A2'],
 'lymphatic cells': ['PROX1','LYVE1','CCL21','MMRN1'],
 'neurons': ['PLP1','S100B','NRXN1','SOX10','CDH19','XKR4'],
 'adipocytes': ['ADIPOQ','PLIN1','CIDEA','LEP'],
}
allg = sorted(set(sum(markers.values(), [])))
rows, cols = [], {g: [] for g in allg}
for s, t in trees.items():
    for i, b in enumerate(t.leaves.index):
        rows.append((s, b, t.leaves.loc[b, 'n_cells'], t.leaves.loc[b, 'mean_total_counts'], t.leaves.loc[b, 'mean_n_genes_by_counts']))
        for g in allg:
            j = t.find_gene(g); cols[g].append(0.0 if j is None else t.expr[i, j])
L = pd.DataFrame(rows, columns=['sample','bubble','n_cells','mean_counts','mean_genes'])
G = pd.DataFrame(cols); big = L.n_cells.values >= 10
Z = (G - G[big].mean()) / G[big].std()
S = pd.DataFrame({ct: Z[gs].mean(axis=1) for ct, gs in markers.items()})
S['macrophages'] = S[['macrophages','monocytes']].max(axis=1)      # sister types merged
S['t/nk cells'] = S[['t cells','nk cells']].max(axis=1)
S = S.drop(columns=['monocytes','t cells','nk cells'])
markers['macrophages'] += markers['monocytes']; markers['t/nk cells'] = markers['t cells'] + markers['nk cells']
L['best'] = S.idxmax(axis=1); L['score'] = S.max(axis=1)
srt = np.sort(S.values, axis=1); L['margin'] = srt[:, -1] - srt[:, -2]
L['cell_type'] = np.where((L.score < 1.0) | (L.margin < 0.2), 'unknown', L.best)
L['flag'] = ''
L.loc[L.cell_type == 'unknown', 'flag'] = 'no clear markers'
L.loc[(L.mean_genes < 850) & (L.score < 2) & (L.cell_type != 'unknown'), 'flag'] = 'low genes, weak markers'
L.loc[(L.score < 1.5) & (L.cell_type != 'unknown') & (L.flag == ''), 'flag'] = 'weak markers'
L['markers'] = L.apply(lambda r: ','.join(markers[r.best]) if r.cell_type != 'unknown' else '', axis=1)
L[['sample','bubble','cell_type','n_cells','markers','best','score','margin','flag','mean_counts','mean_genes']].round(3).to_csv(OUT + '/celltype_labels.csv', index=False)

# ---------- 2. pseudobulk (one sample at a time) ----------
pb, info, symmap, M = {}, {}, {}, {}
for s in trees:
    f = f'output/processed_h5ad/{s}_processed.h5ad'
    if not os.path.exists(f): print('missing', f); continue
    ad = sc.read_h5ad(f)
    m = L[L['sample'] == s].set_index('bubble').cell_type
    ad.obs['cell_type'] = ad.obs['leiden'].astype(str).map(m).astype(str)
    X = ad.layers['counts'].tocsr() if sp.issparse(ad.layers['counts']) else sp.csr_matrix(ad.layers['counts'])
    for ct, idx in ad.obs.groupby('cell_type').indices.items():
        pb[(s, ct)] = pd.Series(np.asarray(X[idx].sum(0)).ravel(), index=ad.var_names); info[(s, ct)] = len(idx)
    symmap.update(ad.var['symbol'].to_dict())
    M[s] = (float(ad.obs.age.iloc[0]), ad.obs.disease_status.iloc[0], ad.obs.age_group.iloc[0])
    ad.write_h5ad(f); del ad, X; gc.collect()
M = pd.DataFrame(M, index=['age','disease','age_group']).T; M['age'] = M.age.astype(float); M['healthy'] = M.disease == 'normal'
samples = list(M.index)
cts = sorted({ct for (s, ct) in pb if ct != 'unknown'})
print('dropped (<20 cells):', [(s, ct, n) for (s, ct), n in info.items() if ct != 'unknown' and n < MIN_CELLS])

# ---------- 3. DE: CPM -> log2(x+1) -> Student t-test across donors, BH; Spearman vs age ----------
def run_de(ct, donors, label):
    P = pd.DataFrame({s: pb[(s, ct)] for s in donors}).fillna(0)
    P = P[(P >= 10).sum(1) >= 3]
    cpm = P / P.sum() * 1e6; lc = np.log2(cpm + 1)
    yg = [s for s in donors if M.loc[s, 'age_group'] == 'young']; og = [s for s in donors if M.loc[s, 'age_group'] == 'old']
    tt = stats.ttest_ind(lc[og], lc[yg], axis=1)
    res = pd.DataFrame({'gene_id': P.index, 'symbol': P.index.map(symmap),
        'log2FC_old_vs_young': (lc[og].mean(1) - lc[yg].mean(1)).values, 'pvalue': tt.pvalue,
        'mean_cpm': cpm.mean(1).values, 'n_young': len(yg), 'n_old': len(og)})
    res['padj'] = np.nan; ok = res.pvalue.notna(); res.loc[ok, 'padj'] = multipletests(res.pvalue[ok], method='fdr_bh')[1]
    ages = M.loc[donors, 'age'].values
    sp_ = [stats.spearmanr(ages, lc.loc[g].values) for g in P.index]
    res['spearman_age'] = [x[0] for x in sp_]; res['p_spearman'] = [x[1] for x in sp_]
    res.columns = [c if c in ('gene_id', 'symbol') else f'{c}_{label}' for c in res.columns]
    return res.set_index(['gene_id', 'symbol'])

DE = {}
for ct in cts:
    ok = [s for s in samples if (s, ct) in pb and info[(s, ct)] >= MIN_CELLS]
    ya = sum(M.loc[s, 'age_group'] == 'young' for s in ok); oa = len(ok) - ya
    if min(ya, oa) < 2: print('skip', ct, ya, oa); continue
    d = run_de(ct, ok, 'all')
    hok = [s for s in ok if M.loc[s, 'healthy']]
    yh = sum(M.loc[s, 'age_group'] == 'young' for s in hok); oh = len(hok) - yh
    if min(yh, oh) >= 2: d = d.join(run_de(ct, hok, 'healthy'), how='left')
    DE[ct] = d.reset_index()
    DE[ct].sort_values('pvalue_all').round(5).to_csv(f"{OUT}/de_heart_{re.sub(r'[^a-z0-9]+', '_', ct)}.csv", index=False)

# ---------- 4. age markers ----------
cand = []
for ct, d in DE.items():
    if 'pvalue_healthy' not in d: continue
    x = d[(d.pvalue_all < .05) & (d.pvalue_healthy < .05) & (np.sign(d.log2FC_old_vs_young_all) == np.sign(d.log2FC_old_vs_young_healthy))
          & (np.sign(d.spearman_age_all) == np.sign(d.log2FC_old_vs_young_all)) & (np.sign(d.spearman_age_healthy) == np.sign(d.log2FC_old_vs_young_all))
          & (d.spearman_age_all.abs() >= .5) & (d.mean_cpm_all >= 5)].copy()
    x['cell_type'] = ct; cand.append(x)
C = pd.concat(cand); C['dir'] = np.where(C.log2FC_old_vs_young_all > 0, 'up', 'down')
gA = C.groupby(['symbol', 'dir']).agg(n_ct=('cell_type', 'nunique'), cts=('cell_type', lambda x: ';'.join(x))).reset_index()
hrows = []
for ct, d in DE.items():
    if 'pvalue_healthy' not in d: continue
    x = d[(d.pvalue_healthy < .05) & (np.sign(d.spearman_age_healthy) == np.sign(d.log2FC_old_vs_young_healthy)) & (d.mean_cpm_all >= 5)
          & (np.sign(d.log2FC_old_vs_young_all) == np.sign(d.log2FC_old_vs_young_healthy))].copy()
    x['cell_type'] = ct; hrows.append(x)
H = pd.concat(hrows); H['dir'] = np.where(H.log2FC_old_vs_young_healthy > 0, 'up', 'down')
Hg = H.groupby(['symbol', 'dir']).cell_type.agg(['nunique', lambda x: ';'.join(x)]).reset_index(); Hg.columns = ['symbol', 'dir', 'n_ct', 'cts']
A = gA[gA.n_ct >= 2].copy(); A['tier'] = 'A: all-donor p<.05 + healthy p<.05 + same sign + |rho|>=.5'
B = Hg[Hg.n_ct >= 3].copy(); B['tier'] = 'B: healthy-only p<.05, same sign in all donors, >=3 cell types'
symid = {v: k for k, v in symmap.items() if isinstance(v, str) and not v.startswith('ENSG')}

def loo(ct, gene, fn, sign):
    ok = [s for s in samples if (s, ct) in pb and info[(s, ct)] >= MIN_CELLS and fn(s)]
    P = pd.DataFrame({s: pb[(s, ct)] for s in ok}).fillna(0)
    if symid[gene] not in P.index: return np.nan
    lc = np.log2(P / P.sum() * 1e6 + 1).loc[symid[gene]]; n = 0
    for s in ok:
        r = [x for x in ok if x != s]
        y = [x for x in r if M.loc[x, 'age_group'] == 'young']; o = [x for x in r if M.loc[x, 'age_group'] == 'old']
        if y and o: n += np.sign(lc[o].mean() - lc[y].mean()) == sign
    return n / len(ok)

cat = {}
for g in ['CDKN1A','CDKN2A','IL6','CXCL8','B2M','HLA-A','HLA-B','HLA-C','HLA-E','HLA-DRA','CCL2','IL1B','SERPINE1','GDF15','FOS','JUN','NPPA','NPPB','TP53','ICAM1']: cat[g] = 'senescence/inflammation/stress panel'
for g in ['HSPA1A','HSPA8','HSP90AA1','HSPB1','DNAJB1']: cat[g] = 'chaperone'
for g in ['PSMA1','PSMB5','PSMD1']: cat[g] = 'proteasome'
for g in ['SQSTM1','BECN1','LAMP2','ATG7']: cat[g] = 'autophagy'
category = lambda g: 'mitochondrial OXPHOS (mtDNA-encoded)' if g.startswith('MT-') else cat.get(g, '')
rows = []
for tab in (A, B):
    for _, r in tab.iterrows():
        if r.symbol.startswith('ENSG'): continue
        cl = r.cts.split(';'); sg = 1 if r['dir'] == 'up' else -1
        xs = [DE[c].set_index('symbol').loc[r.symbol] for c in cl]; xs = [x.iloc[0] if isinstance(x, pd.DataFrame) else x for x in xs]
        rows.append(dict(symbol=r.symbol, direction=r['dir'], tier=r.tier, n_cell_types=len(cl), cell_types=r.cts,
            n_ct_all_donors_p05=int(sum(x.pvalue_all < .05 for x in xs)), n_ct_healthy_p05=int(sum(x.pvalue_healthy < .05 for x in xs)),
            holds_healthy_only=bool(sum(x.pvalue_healthy < .05 for x in xs) >= 1),
            mean_log2FC_all=np.mean([x.log2FC_old_vs_young_all for x in xs]), mean_log2FC_healthy=np.mean([x.log2FC_old_vs_young_healthy for x in xs]),
            loo_sign_consistency_all=np.nanmean([loo(c, r.symbol, lambda s: True, sg) for c in cl]),
            loo_sign_consistency_healthy=np.nanmean([loo(c, r.symbol, lambda s: M.loc[s, 'healthy'], sg) for c in cl]),
            category=category(r.symbol)))
AM = pd.DataFrame(rows)
AM['shared_and_robust'] = (AM.n_cell_types >= 2) & (AM.n_ct_all_donors_p05 >= 1) & (AM.n_ct_healthy_p05 >= 2) & (AM.loo_sign_consistency_healthy >= .8) & (AM.loo_sign_consistency_all >= .8)
AM = AM.sort_values('tier').drop_duplicates(['symbol', 'direction'], keep='first').sort_values(['shared_and_robust', 'n_cell_types'], ascending=False).round(3)
AM.to_csv(OUT + '/age_markers.csv', index=False)
print(AM.shape, 'shared_and_robust:', int(AM.shared_and_robust.sum()))
# Donor-level plots and decision log (de_markers_decision_log.md) were written separately; see the log for settings.
