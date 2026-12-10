#ST
# Agent-generated final script for stage 'de_markers', run 20261209_022513.
# Results: analysis_results/de_markers_20261209_022513
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261209_022513.py

import sys, os, json, re, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy.stats import spearmanr, mannwhitneyu
warnings.filterwarnings('ignore')
sys.path.insert(0, 'src'); sys.path.insert(0, 'src/08_report')
import bubbletree as bt
from gene_map import add_gene_info
import figures as rf
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

OUT = 'analysis_results/de_markers_20261209_022513'
BT = 'analysis_results/bubbletree_20261209_022252'
RUN_DIR = '/app/analysis/bubbletree_20261209_022345'   # tree folder named in the bubbletree decision log
os.makedirs(OUT, exist_ok=True)
trees = bt.load_trees(RUN_DIR); print('run_dir', RUN_DIR, len(trees), 'trees')
meta = pd.DataFrame(json.load(open('data/broad/metadata.json'))).set_index('sample_id')
ag = pd.read_csv(f'{BT}/age_groups.csv').set_index('sample')
age = ag['age']
heart = [s for s in meta.index if meta.loc[s, 'tissue'] == 'heart']   # skip brain

markers = {
 'cardiomyocytes': ['TNNT2','MYH6','MYH7','ACTC1','RYR2','TTN','MYL7','MB','NPPA'],
 'fibroblasts': ['DCN','LUM','COL1A1','COL1A2','PDGFRA','FBLN1','COL3A1'],
 'endothelial cells': ['VWF','PECAM1','CDH5','PTPRB','FLT1','RAMP2','EGFL7'],
 'endocardial cells': ['NPR3','SMOC1','NRG1','PCDH15','TMEM108','LEPR'],
 'pericytes': ['RGS5','PDGFRB','KCNJ8','ABCC9','NOTCH3','STEAP4'],
 'smooth muscle cells': ['MYH11','ACTA2','TAGLN','CNN1','LMOD1','DES'],
 'macrophages': ['CD68','CD163','MRC1','C1QA','C1QB','F13A1','MS4A7'],
 'monocytes': ['FCN1','S100A8','S100A9','VCAN','CD14','LYZ'],
 't cells': ['CD3D','CD3E','IL7R','CD2','CD52'],
 'nk cells': ['NKG7','GNLY','KLRD1','PRF1'],
 'b cells': ['MS4A1','CD79A','CD79B','CD19'],
 'mast cells': ['KIT','TPSAB1','CPA3','HPGDS'],
 'adipocytes': ['ADIPOQ','PLIN1','CIDEA','LPL','CD36'],
 'neurons': ['NRXN1','NRXN3','PLP1','S100B','CADM2'],
 'lymphatic cells': ['PROX1','CCL21','MMRN1','TFF3','LYVE1'],
}
allm = sorted({g for v in markers.values() for g in v})

# ---- load each sample once: bubble marker means / pct, bubble count sums
store = {}
for sid in heart:
    nm = f'Sample_{sid}'
    f = f'output/processed_h5ad/{nm}_processed.h5ad'
    if not os.path.exists(f):
        print('missing', f); continue
    a = sc.read_h5ad(f); add_gene_info(a)
    cl = a.obs.leiden.astype(str).values
    levels = sorted(set(cl), key=int)
    C = a.layers['counts'].tocsr() if sp.issparse(a.layers['counts']) else sp.csr_matrix(a.layers['counts'])
    sym = a.var.symbol.values
    sel = [i for i, s in enumerate(sym) if s in allm]
    X = a.X.tocsc() if sp.issparse(a.X) else sp.csc_matrix(a.X)
    mean = pd.DataFrame({l: np.asarray(X[:, sel][cl == l].mean(0)).ravel() for l in levels}, index=sym[sel]).T
    pct = pd.DataFrame({l: np.asarray((X[:, sel][cl == l] > 0).mean(0)).ravel() for l in levels}, index=sym[sel]).T
    sums = np.vstack([np.asarray(C[cl == l].sum(0)).ravel() for l in levels])
    store[nm] = dict(levels=levels, mean=mean, pct=pct, sums=sums,
                     n=pd.Series(cl).value_counts().reindex(levels).values,
                     qc=a.obs.groupby(cl)[['total_counts']].mean().loc[levels],
                     genes=a.var.gene_ids.values, sym=sym)
    del a, C, X

# ---- step 1: label bubbles (z-scored marker-set mean across bubbles, set must be expressed in >=15% of cells)
def score2(nm):
    s = store[nm]; m = s['mean']; p = s['pct']
    z = ((m - m.mean()) / (m.std() + 1e-6)).clip(-4, 4)
    out, pc = {}, {}
    for ct, g in markers.items():
        g = [x for x in g if x in m.columns]
        out[ct] = z[g].mean(axis=1)
        top = m[g].apply(lambda r: r.nlargest(3).index.tolist(), axis=1)
        pc[ct] = pd.Series({l: p.loc[l, top[l]].mean() for l in m.index})
    return pd.DataFrame(out), pd.DataFrame(pc)

lab = []
for nm in store:
    S, P = score2(nm); n = store[nm]['n']; q = store[nm]['qc']; med = q.total_counts.median()
    for i, l in enumerate(store[nm]['levels']):
        s = S.loc[l].copy(); p = P.loc[l]
        s[p < 0.15] = -9
        s['t/nk cells'] = max(s['t cells'], s['nk cells']); s = s.drop(['t cells', 'nk cells'])
        ct = s.idxmax(); z = s[ct]; srt = s.sort_values(ascending=False)
        flag = []
        if z < 1.0: ct = 'unknown'; flag.append('no marker set fits; high counts, possible doublet/ambient group')
        if n[i] < 30: flag.append('<30 cells')
        if q.loc[l, 'total_counts'] < 0.7 * med and z < 1.5: flag.append('low counts, weak markers')
        if ct != 'unknown' and srt.iloc[1] > 0.8 * z and srt.iloc[1] > 1.5: flag.append(f'mixed with {srt.index[1]}')
        g = []
        if ct != 'unknown':
            g = markers['t cells'] + markers['nk cells'] if ct == 't/nk cells' else markers[ct]
            g = sorted([x for x in g if x in store[nm]['mean'].columns], key=lambda x: -store[nm]['mean'].loc[l, x])[:4]
        lab.append(dict(sample=nm, bubble=l, cell_type=ct, n_cells=int(n[i]), markers=';'.join(g), score=round(z, 2),
                        mean_total_counts=int(q.loc[l, 'total_counts']), flag='; '.join(flag)))
L = pd.DataFrame(lab)
L.to_csv(f'{OUT}/celltype_labels.csv', index=False)

# ---- step 2: pseudobulk (sum of counts over bubbles of the same cell type)
gid = sorted(set().union(*[set(store[n]['genes']) for n in store]))
gidx = {g: i for i, g in enumerate(gid)}
symmap = pd.Series(dict(zip(np.concatenate([store[n]['genes'] for n in store]), np.concatenate([store[n]['sym'] for n in store])))).reindex(gid)
symmap = symmap.fillna(pd.Series(symmap.index, index=symmap.index))
pb, ncell = {}, {}
for nm in store:
    lm = L[L['sample'] == nm].set_index('bubble').cell_type
    for ct in lm.unique():
        ls = [i for i, l in enumerate(store[nm]['levels']) if lm[l] == ct]
        v = np.zeros(len(gid)); v[[gidx[g] for g in store[nm]['genes']]] = store[nm]['sums'][ls].sum(0)
        pb[(nm, ct)] = v; ncell[(nm, ct)] = int(store[nm]['n'][ls].sum())
N = pd.Series(ncell); print('dropped sample x cell type (<20 cells):', (N < 20).sum()); print(N[N < 20])
keep = N[N >= 20].index
dfk = pd.DataFrame(list(keep), columns=['sample', 'ct'])
dfk['age_group'] = dfk['sample'].map(ag.age_group)
dfk['healthy'] = dfk['sample'].map(lambda s: meta.loc[int(s.split('_')[1]), 'disease_status'] == 'normal')

# ---- step 3: PyDESeq2 (design ~age_group, old vs young); healthy-only fitted separately
def tag(ct): return ct.replace('/', '_').replace(' ', '_')
def run_de(ct, healthy):
    ss = list(dfk[(dfk.ct == ct) & (dfk.healthy | (not healthy))]['sample'])
    cnt = pd.DataFrame({s: pb[(s, ct)] for s in ss}, index=gid).T.round().astype(int)
    meta_ = pd.DataFrame({'age_group': [ag.loc[s, 'age_group'] for s in ss]}, index=ss)
    ny = int((meta_.age_group == 'young').sum()); no = int((meta_.age_group == 'old').sum())
    if ny < 2 or no < 2: return None
    cnt = cnt.loc[:, (cnt.sum(0) >= 10) & ((cnt > 0).sum(0) >= 4)]
    dds = DeseqDataSet(counts=cnt, metadata=meta_, design="~age_group", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["age_group", "old", "young"], quiet=True); st.summary()
    r = st.results_df.copy(); r['symbol'] = symmap.reindex(r.index).values; r['n_young'] = ny; r['n_old'] = no
    r.index.name = 'gene_id'
    return r

cts = ['cardiomyocytes','endocardial cells','endothelial cells','fibroblasts','lymphatic cells','macrophages',
       'mast cells','monocytes','neurons','pericytes','smooth muscle cells','t/nk cells']
DE = {}
for ct in cts:
    for h in [False, True]:
        r = run_de(ct, h)
        if r is None: print('skipped', ct, 'healthy' if h else 'all'); continue
        r.to_csv(f'{OUT}/de_heart_{tag(ct)}{"_healthy" if h else ""}.csv'); DE[(ct, h)] = r

# ---- step 4: candidate genes, healthy-only + continuous-age checks, cross-cell-type summary
cpm = {}
for ct in cts:
    ss = list(dfk[dfk.ct == ct]['sample'])
    M = pd.DataFrame({s: pb[(s, ct)] for s in ss}, index=gid).T
    cpm[ct] = M.div(M.sum(1), axis=0) * 1e6
recs = []
for ct in cts:
    a = DE[(ct, False)]; h = DE.get((ct, True)); c = cpm[ct]; ages = age.reindex(c.index)
    hs = [s for s in c.index if meta.loc[int(s.split('_')[1]), 'disease_status'] == 'normal']
    cand = a[(a.pvalue < 0.01) | (a.padj < 0.1)].index
    if h is not None: cand = cand.union(h[h.padj < 0.1].index)
    for g in cand:
        if g not in c.columns: continue
        lc = np.log1p(c[g])
        rec = dict(gene_id=g, symbol=symmap[g], cell_type=ct, lfc_all=a.loc[g, 'log2FoldChange'], p_all=a.loc[g, 'pvalue'],
                   padj_all=a.loc[g, 'padj'], baseMean=a.loc[g, 'baseMean'], rho_age_all=spearmanr(ages, lc)[0],
                   rho_age_healthy=spearmanr(ages[hs], lc[hs])[0] if len(hs) >= 4 else np.nan)
        if h is not None and g in h.index:
            rec.update(lfc_healthy=h.loc[g, 'log2FoldChange'], p_healthy=h.loc[g, 'pvalue'], padj_healthy=h.loc[g, 'padj'])
        recs.append(rec)
C = pd.DataFrame(recs)
C['dir'] = np.sign(C.lfc_all)
C['healthy_holds'] = (np.sign(C.lfc_healthy) == C.dir) & (C.p_healthy < 0.05)
C['continuous_ok'] = (np.sign(C.rho_age_all) == C.dir) & (C.rho_age_all.abs() >= 0.5) & (np.sign(C.rho_age_healthy) == C.dir)
C['strong'] = (C.padj_all < 0.1) | (C.padj_healthy < 0.1)
C['baseMean_ok'] = C.baseMean >= 20
themes = {
 'senescence': lambda s: s in ['CDKN1A','CDKN2A','CDKN1B','TP53','GLB1','LMNB1','SERPINE1','GDF15','MIR34AHG'],
 'inflammation_SASP': lambda s: s in ['IL6','CXCL8','IL1B','CCL2','CXCL1','CXCL2','B2M','TNF','NFKBIA','ICAM1','VCAM1','IL1A','CCL20'] or bool(re.match(r'HLA-', s)),
 'oxphos_mito': lambda s: bool(re.match(r'(MT-|NDUF|COX\d|ATP5|UQCR|SDH[ABCD]$|CYC1)', s)),
 'proteostasis': lambda s: bool(re.match(r'(HSP[ABDE]|HSPA|HSPB|DNAJ|PSM[ABCDEG]|SQSTM1|BAG3|CRYAB|ATG\d|MAP1LC3|UBB|UBC|CCT\d|TCP1|STUB1|LAMP)', s)),
}
G = C[C.baseMean_ok].copy()
G['direction'] = np.where(G.dir > 0, 'up', 'down')
G['robust_ct'] = G.healthy_holds & G.continuous_ok
rows = []
for (sym, d), g in G.groupby(['symbol', 'direction']):
    rb = g[g.robust_ct]
    rows.append(dict(symbol=sym, gene_id=g.gene_id.iloc[0], direction=d, n_cell_types=len(g), cell_types=';'.join(g.cell_type),
        n_cell_types_healthy_holds=int(g.healthy_holds.sum()), cell_types_healthy_holds=';'.join(g[g.healthy_holds].cell_type),
        n_cell_types_robust=len(rb), cell_types_robust=';'.join(rb.cell_type), best_p_all=g.p_all.min(),
        best_padj_all=g.padj_all.min(), best_padj_healthy=g.padj_healthy.min(), mean_lfc_all=g.lfc_all.mean(),
        mean_lfc_healthy=g.lfc_healthy.mean(), min_abs_rho_age=g.rho_age_all.abs().min(),
        any_padj_lt_0_1=bool(g.strong.any()), robust=(len(rb) >= 2)))
AM = pd.DataFrame(rows).sort_values(['robust', 'n_cell_types_robust', 'best_p_all'], ascending=[False, False, True])
AM['direction_conflict'] = AM.symbol.isin(set(AM[AM.duplicated('symbol', keep=False)].symbol))
AM['theme'] = AM.symbol.map(lambda s: ';'.join(t for t, f in themes.items() if f(s)))
AM.to_csv(f'{OUT}/age_markers.csv', index=False)
trows = []
for (ct, h), r in DE.items():
    bg = r.log2FoldChange.dropna()
    for th, f in themes.items():
        sel = r[r.symbol.map(f) & (r.baseMean >= 10)]
        if len(sel) < 3: continue
        trows.append(dict(cell_type=ct, model='healthy' if h else 'all', theme=th, n_genes=len(sel), mean_lfc=sel.log2FoldChange.mean(),
            frac_up=(sel.log2FoldChange > 0).mean(), p_vs_background=mannwhitneyu(sel.log2FoldChange.dropna(), bg).pvalue,
            n_p_lt_0_05=int((sel.pvalue < 0.05).sum()),
            sig_genes=';'.join(f"{s}({l:+.1f})" for s, l in zip(sel[sel.pvalue < 0.05].symbol, sel[sel.pvalue < 0.05].log2FoldChange))[:300]))
pd.DataFrame(trows).to_csv(f'{OUT}/theme_summary.csv', index=False)

# ---- step 5: top genes per main cell type (leave-one-donor-out sign check) and figures
def loo_stable(ct, g):
    c = np.log1p(cpm[ct][g]); grp = ag.age_group.reindex(c.index)
    sgn = np.sign(c[grp == 'old'].mean() - c[grp == 'young'].mean())
    for s in c.index:
        cc = c.drop(s); gg = grp.drop(s)
        if gg.nunique() < 2 or np.sign(cc[gg == 'old'].mean() - cc[gg == 'young'].mean()) != sgn: return False
    return True
main = ['cardiomyocytes', 'fibroblasts', 'endothelial cells', 'endocardial cells', 'macrophages', 'pericytes']
C2 = C[~C.symbol.str.startswith('ENSG')]
vals = []
for ct in main:
    cc = C2[(C2.cell_type == ct) & C2.healthy_holds & C2.continuous_ok & C2.baseMean_ok].sort_values('p_all')
    cc = cc[[loo_stable(ct, g) for g in cc.gene_id]].head(6)
    for _, r in cc.iterrows():
        for s in cpm[ct].index:
            vals.append(dict(sample=s, cell_type=ct, gene=r.symbol, value=cpm[ct].loc[s, r.gene_id]))
V = pd.DataFrame(vals); V.to_csv(f'{OUT}/donor_cpm_top_genes.csv', index=False)
donors = rf.load_donors(age_groups=rf.read_age_groups(BT))
donors = donors[donors.sample.isin(L['sample'].unique())] if False else donors
labels = pd.read_csv(f'{OUT}/celltype_labels.csv')
rf.fig_celltype_composition(labels, donors, f'{OUT}/fig3_celltype_composition.png')
for ct in main:
    rf.fig_volcano(DE[(ct, False)], ct, f'{OUT}/fig4_volcano_{tag(ct)}.png')
    rf.fig_genes_by_age(V[V.cell_type == ct], donors, ct, f'{OUT}/fig5_genes_{tag(ct)}.png')

# ---- copy cell_type labels to processed data
for nm in store:
    f = f'output/processed_h5ad/{nm}_processed.h5ad'
    a = sc.read_h5ad(f)
    a.obs['cell_type'] = pd.Categorical(a.obs.leiden.astype(str).map(L[L['sample'] == nm].set_index('bubble').cell_type))
    a.write_h5ad(f); del a
