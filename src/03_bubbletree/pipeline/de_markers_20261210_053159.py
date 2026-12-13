#ST
# Agent-generated final script for stage 'de_markers', run 20261210_053159.
# Results: analysis_results/de_markers_20261210_053159
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261210_053159.py

import sys, os, json, re, warnings
import numpy as np, pandas as pd, scanpy as sc
from scipy.stats import spearmanr
import bubbletree as bt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')
sys.path.insert(0, "src/08_report"); import figures as rf

OUT = 'analysis_results/de_markers_20261210_053159'; os.makedirs(OUT, exist_ok=True)
BT_RES = 'analysis_results/bubbletree_20261210_053010'
RUN_DIR = '/app/analysis/bubbletree_20261210_053023'   # tree folder named in the bubbletree decision log
MIN_CELLS = 20

trees = bt.load_trees(RUN_DIR); print('run_dir', RUN_DIR)
meta = pd.DataFrame(json.load(open('data/broad/metadata.json')))
hm = meta[meta.tissue == 'heart'].copy(); hm['name'] = 'Sample_' + hm.sample_id.astype(str); hm = hm.set_index('name')
hm['age'] = hm.age.astype(float)
ag = pd.read_csv(f'{BT_RES}/age_groups.csv').set_index('sample')
hm['age_group'] = ag.age_group; hm['healthy'] = hm.disease_status.eq('normal')
hn = [n for n in hm.index if n in trees]
print('missing trees:', [n for n in hm.index if n not in trees])

# ---------- 1. labels ----------
markers = {
 'cardiomyocytes': ['TNNT2','MYH7','MYH6','TTN','RYR2','MYBPC3','ACTC1','MB'],
 'fibroblasts': ['DCN','LUM','COL1A1','COL1A2','PDGFRA','FBLN1'],
 'endocardial cells': ['NPR3','SMOC1','NRG1','PCDH7','CDH11','VWF','PECAM1','PTPRB','EGFL7','FLT1'],
 'pericytes': ['RGS5','PDGFRB','KCNJ8','ABCC9','NOTCH3'],
 'smooth muscle cells': ['MYH11','ACTA2','TAGLN','CNN1','LMOD1'],
 'macrophages': ['CD68','CD163','MRC1','F13A1','MS4A6A','C1QA','C1QB'],
 'monocytes': ['FCN1','S100A8','S100A9','VCAN','CD14'],
 't cells': ['CD3E','CD3D','CD2','IL7R','CD247'],
 'nk cells': ['NKG7','GNLY','KLRD1','PRF1'],
 'b cells': ['MS4A1','CD79A','CD79B','BANK1'],
 'mast cells': ['KIT','CPA3','TPSAB1','TPSB2'],
 'adipocytes': ['ADIPOQ','PLIN1','CIDEA','GPAM','LEP'],
 'neurons': ['PLP1','NRXN1','NRXN3','XKR4','S100B','CADM2'],
 'lymphatic cells': ['PROX1','LYVE1','CCL21','MMRN1','TBX1'],
}
def score_tree(t, floor=0.05):
    nl = t.n_leaves; E = t.expr[:nl]; idx = {s: i for i, s in enumerate(t.var['symbol'].values)}
    Z = (E - E.mean(0)) / (E.std(0) + 1e-6); Z = np.where(E < floor, np.minimum(Z, 0), Z)
    return pd.DataFrame({ct: Z[:, [idx[g] for g in gs if g in idx]].mean(1) for ct, gs in markers.items()}, index=t.leaves.index)
rows = []
for n in hn:
    t = trees[n]; S = score_tree(t); L = t.leaves; med = L.mean_total_counts.median()
    E = t.expr[:t.n_leaves]; idx = {s: i for i, s in enumerate(t.var['symbol'].values)}
    for b in L.index:
        s = S.loc[b].sort_values(ascending=False); top, scr = s.index[0], s.iloc[0]; sec = s.iloc[1]
        thr = 1.5 if top == 'b cells' else 1.0
        flags = []
        ct = top if (scr >= thr and scr - sec >= 0.3) else 'unknown'
        if ct == 'unknown' and scr >= thr:
            pair = {s.index[0], s.index[1]}
            if pair <= {'t cells', 'nk cells'}: ct = 't cells'
            elif pair <= {'macrophages', 'monocytes'}: ct = 'macrophages'
            else: flags.append('mixed:' + s.index[0] + '/' + s.index[1])
        if ct == 'nk cells': ct = 't cells'
        if top in ('t cells', 'nk cells') and ct == 't cells': flags.append('T/NK mixed bubble')
        if ct == 'unknown' and L.loc[b, 'mean_total_counts'] < med: flags.append('low-quality/ambient (low counts, no clear markers)')
        elif ct == 'unknown': flags.append('no clear markers')
        if L.loc[b, 'n_cells'] < 20: flags.append('tiny (<20 cells)')
        mk = [g for g in markers.get(ct if ct != 'unknown' else top, []) if g in idx and E[L.index.get_loc(b), idx[g]] >= 0.05]
        rows.append(dict(sample=n, bubble=b, cell_type=ct, n_cells=int(L.loc[b, 'n_cells']), top_score=round(scr, 2), second=s.index[1],
                         second_score=round(sec, 2), mean_total_counts=round(L.loc[b, 'mean_total_counts']),
                         markers=','.join(mk) if ct != 'unknown' else '', flag='; '.join(flags)))
lab = pd.DataFrame(rows); lab.to_csv(f'{OUT}/celltype_labels.csv', index=False)

# ---------- 2. pseudobulk ----------
pb, ncell = {}, {}; symmap = None
for n in hn:
    p = f'output/processed_h5ad/{n}_processed.h5ad'
    if not os.path.exists(p): print('missing', p); continue
    a = sc.read_h5ad(p)
    m = lab[lab['sample'] == n].set_index('bubble').cell_type
    a.obs['cell_type'] = a.obs['leiden'].astype(str).map(m).fillna('unknown').values
    a.write_h5ad(p)
    if symmap is None: symmap = a.var['symbol']
    C = a.layers['counts']
    for ct in a.obs.cell_type.unique():
        mask = (a.obs.cell_type == ct).values
        pb[(n, ct)] = pd.Series(np.asarray(C[mask].sum(0)).ravel(), index=a.var_names); ncell[(n, ct)] = int(mask.sum())
    del a, C
tab = pd.DataFrame([(n, ct, c) for (n, ct), c in ncell.items()], columns=['sample', 'cell_type', 'n']).query("cell_type!='unknown'")
tab['keep'] = tab.n >= MIN_CELLS
print('dropped sample x cell type:', (~tab.keep).sum())
tab['age_group'] = tab['sample'].map(hm.age_group); tab['healthy'] = tab['sample'].map(hm.healthy)
k = tab[tab.keep]
summ = k.groupby('cell_type').apply(lambda d: pd.Series(dict(young=(d.age_group == 'young').sum(), old=(d.age_group == 'old').sum(),
        hy=((d.age_group == 'young') & d.healthy).sum(), ho=((d.age_group == 'old') & d.healthy).sum())))
cts = [c for c in summ.index if summ.loc[c, 'young'] >= 2 and summ.loc[c, 'old'] >= 2]
tag = lambda ct: ct.replace(' ', '_')

# ---------- 3. PyDESeq2 ----------
def run_de(ct, healthy):
    d = k[k.cell_type == ct]
    if healthy: d = d[d.healthy]
    cnt = pd.DataFrame({r['sample']: pb[(r['sample'], ct)] for _, r in d.iterrows()}).fillna(0).T.astype(int)
    cnt = cnt.loc[:, cnt.sum(0) >= 10]
    md = pd.DataFrame({'age_group': pd.Categorical(d.set_index('sample').age_group.reindex(cnt.index), categories=['young', 'old'])}, index=cnt.index)
    dds = DeseqDataSet(counts=cnt, metadata=md, design="~age_group", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["age_group", "old", "young"], quiet=True); st.summary()
    r = st.results_df.copy(); r.insert(0, 'symbol', symmap.reindex(r.index).values)
    r['n_young'] = (md.age_group == 'young').sum(); r['n_old'] = (md.age_group == 'old').sum()
    return r
DE, DEH = {}, {}
for ct in cts:
    DE[ct] = run_de(ct, False); DE[ct].to_csv(f'{OUT}/de_heart_{tag(ct)}.csv')
    if summ.loc[ct, 'hy'] >= 2 and summ.loc[ct, 'ho'] >= 2:
        DEH[ct] = run_de(ct, True); DEH[ct].to_csv(f'{OUT}/de_heart_{tag(ct)}_healthy.csv')

# ---------- 4. markers ----------
def cat_of(s):
    s = str(s)
    if re.match(r'^(MT-|NDUF|COX\d|ATP5|UQCR|SDH[ABCD]$|CYC1$|COA\d|CYCS$|PPARGC1A|PDK4|CPT1|CPT2|ACADVL|ACADM|ETFA|ETFB|IDH[23]|CKMT2|SLC25A)', s): return 'metabolism/OXPHOS'
    if re.match(r'^(HSP|DNAJ|HSPA|HSPB|CRYAB$|BAG\d|PSM[ABCDEG]\d|UBB$|UBC$|UBE2|STUB1|SQSTM1|ATG\d|MAP1LC3|BECN1|LAMP[12]$|CCT\d|TCP1|VCP$|FKBP|PPIA$|SERPINH1|HYOU1|HERPUD1|CLU$|TRIM63|FBXO32|UCHL|USP\d)', s): return 'proteostasis'
    if re.match(r'^(CDKN|TP53$|GADD45|MDM2$|RB1$|SERPINE1|LMNB1$|IGFBP[3-7]$|TGFB|CCND1)', s): return 'senescence'
    if re.match(r'^(IL\d|CXCL|CCL|TNF|NFKB|B2M$|HLA-|S100A(8|9|12)$|PLA2G2A|CD74$|LCN2|ICAM1|VCAM1|SAA\d|C3$|C1Q|CFB$|IFI|ISG|STAT1|IRF\d|MX1|OAS|LGALS3|MMP\d|PTGS2|TLR|CSF)', s): return 'inflammation/SASP'
    if re.match(r'^(FOS|JUN|HIF1A|NR4A|ATF3|DUSP|TXNIP|SOD\d|GPX\d|NOX|HMOX|NPPA|NPPB|EGR1|IER|KLF[24]|ANKRD1|XIRP|MYC$|CYR61|CCN[12]|THBS1|COL1A|COL3A|COL4A|FN1|ACTA1$|ACTC1$|TNNC1|MB$|TMSB4X|S100A1$)', s): return 'stress/dysfunction'
    return 'other'
over = {'CDKN3':'other','TCP11L2':'other','USP53':'other','UBE2QL1':'other','C1QTNF7':'other','IL1RAPL2':'other','COL4A1':'other','TMSB4X':'other','ACTA1':'other','ACTC1':'other','MB':'other','TNNC1':'other','S100A1':'other','THBS1':'other','DUSP12':'other','NUPR1':'stress/dysfunction','SOCS2':'inflammation/SASP','AREG':'inflammation/SASP','ALDH2':'metabolism/OXPHOS','CRYAB':'proteostasis','NFIL3':'other','FKBP4':'proteostasis','CSF3R':'inflammation/SASP','CCDC85B':'other','ACADVL':'metabolism/OXPHOS'}
category = lambda s: over.get(s, cat_of(s))
CM_AMB = {'ACTC1','MB','TNNC1','S100A1','ACTA1','CRYAB','TNNT2','MYH7','MYH6','TTN','MYBPC3','NPPA'}
cpm = {key: pb[key] / pb[key].sum() * 1e6 for key in pb}
ages = hm.age; hl = hm.healthy
rr = []
for ct in cts:
    for mdl, D in (('all', DE), ('healthy', DEH)):
        if ct in D:
            r = D[ct].copy(); r['cell_type'] = ct; r['model'] = mdl; r['ensg'] = r.index; rr.append(r.reset_index(drop=True))
R = pd.concat(rr)
R['dir'] = np.sign(R.log2FoldChange)
A = R[R.model == 'all'].set_index(['ensg', 'cell_type']); H = R[R.model == 'healthy'].set_index(['ensg', 'cell_type'])
J = A.join(H[['log2FoldChange', 'pvalue', 'padj']], rsuffix='_h', how='inner')
J['nom_both'] = (J.pvalue < 0.05) & (J.pvalue_h < 0.05) & (J.log2FoldChange.abs() >= 0.5) & (np.sign(J.log2FoldChange) == np.sign(J.log2FoldChange_h))
J['sig_any'] = (J.padj < 0.05) | (J.padj_h < 0.05)
Jr = J.reset_index(); Jr['cat'] = Jr.symbol.map(cat_of)
Jr['nom_h'] = (Jr.pvalue_h < 0.05) & (np.sign(Jr.log2FoldChange_h) == np.sign(Jr.log2FoldChange))
Jr['hit'] = Jr.sig_any | Jr.nom_both

def stats_for(ensg, ct):
    ks = list(k[k.cell_type == ct]['sample'])
    x = np.log2(np.array([cpm[(s, ct)].get(ensg, 0) for s in ks]) + 1); a_ = ages.reindex(ks).values
    h = hl.reindex(ks).values.astype(bool); ag_ = hm.age_group.reindex(ks).values
    rho_all = spearmanr(a_, x)[0]; rho_h = spearmanr(a_[h], x[h])[0] if h.sum() >= 4 else np.nan
    def diff(m): return x[m & (ag_ == 'old')].mean() - x[m & (ag_ == 'young')].mean()
    d0 = np.sign(diff(np.ones(len(ks), bool)))
    loo_ok = all(np.sign(diff(np.arange(len(ks)) != i)) == d0 for i in range(len(ks)))
    return rho_all, rho_h, loo_ok
mrows = []
for ens, g in Jr[Jr.hit].groupby('ensg'):
    sym = g.symbol.iloc[0]; c = category(sym) if isinstance(sym, str) else 'other'
    for d, gd in g.groupby(np.sign(g.log2FoldChange)):
        n = len(gd); sigall = gd[gd.padj < 0.05].cell_type.tolist(); sigh = gd[gd.padj_h < 0.05].cell_type.tolist()
        hh = gd[gd.nom_h].cell_type.tolist()
        if not (len(sigall) + len(sigh) > 0 or n >= 2 or c != 'other'): continue
        best = gd.loc[gd.pvalue.idxmin()]
        rho_all, rho_h, loo = stats_for(ens, best.cell_type)
        mrows.append(dict(symbol=sym if isinstance(sym, str) else ens, ensembl=ens, direction='up' if d > 0 else 'down', category=c,
            cell_types=';'.join(gd.cell_type), n_cell_types=n, sig_padj_all=';'.join(sigall), sig_padj_healthy=';'.join(sigh),
            healthy_supported_in=';'.join(hh), holds_healthy=len(hh) > 0, multi_celltype=n >= 2,
            mean_log2FC_all=gd.log2FoldChange.mean(), mean_log2FC_healthy=gd.log2FoldChange_h.mean(),
            min_padj_all=gd.padj.min(), min_padj_healthy=gd.padj_h.min(), best_cell_type=best.cell_type,
            spearman_age_all=rho_all, spearman_age_healthy=rho_h,
            age_trend_agrees=bool((np.sign(rho_all) == d) and (np.isnan(rho_h) or np.sign(rho_h) == d)), loo_stable=loo,
            possible_cm_ambient=(sym in CM_AMB) and any(ct != 'cardiomyocytes' for ct in gd.cell_type)))
M = pd.DataFrame(mrows)
M['robust_for_GRN'] = M.holds_healthy & M.multi_celltype & M.age_trend_agrees & M.loo_stable & ~M.possible_cm_ambient
M['evidence'] = np.where((M.sig_padj_all != '') | (M.sig_padj_healthy != ''), 'padj<0.05 in >=1 model', 'nominal p<0.05 (all & healthy), |log2FC|>=0.5')
M['n_donors_note'] = 'young 5 / old 8 (all); 3 / 3 (healthy)'
M = M.sort_values(['direction', 'robust_for_GRN', 'n_cell_types'], ascending=[True, False, False])
M.to_csv(f'{OUT}/age_markers.csv', index=False)

# ---------- 5. donor CPM + figures ----------
vals = []
for ct in cts:
    r = DE[ct].dropna(subset=['pvalue']); r = r[(r.baseMean >= 20) & r.symbol.notna() & ~r.symbol.astype(str).str.startswith('ENSG')]
    g = r.sort_values('pvalue').head(6)
    for s in k[k.cell_type == ct]['sample']:
        for e, sy in zip(g.index, g.symbol):
            vals.append(dict(sample=s, cell_type=ct, gene=sy, value=float(cpm[(s, ct)].get(e, 0))))
V = pd.DataFrame(vals); V.to_csv(f'{OUT}/donor_cpm_top_genes.csv', index=False)
donors = rf.load_donors(age_groups=rf.read_age_groups(BT_RES))
rf.fig_celltype_composition(lab, donors, f'{OUT}/fig3_celltype_composition.png')
for ct in cts:
    rf.fig_volcano(DE[ct], ct, f'{OUT}/fig4_volcano_{tag(ct)}.png')
    rf.fig_genes_by_age(V[V.cell_type == ct], donors, ct, f'{OUT}/fig5_genes_{tag(ct)}.png')
# decision log (de_markers_decision_log.md) was written by hand from these outputs.
