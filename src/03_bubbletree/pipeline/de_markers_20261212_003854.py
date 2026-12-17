#ST
# Agent-generated final script for stage 'de_markers', run 20261212_003854.
# Results: analysis_results/de_markers_20261212_003854
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261212_003854.py

"""de_markers stage: cell-type labels per bubble, donor pseudobulk, PyDESeq2 young vs old per tissue x cell type,
age-marker table, report figures. Run from the project root."""
import os, re, sys, json, gc, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy.stats import spearmanr
warnings.filterwarnings('ignore')
sys.path.insert(0, 'src'); sys.path.insert(0, '.'); sys.path.insert(0, 'src/08_report')
from gene_map import add_gene_info
import bubbletree as bt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import figures as rf

TREE_DIR = "analysis/bubbletree_20261212_003744"      # tree folder named in the bubbletree decision log
BT_RES = "analysis_results/bubbletree_20261212_003719"
OUT = "analysis_results/de_markers_20261212_003854"
os.makedirs(OUT, exist_ok=True)
TISSUES = ['brain', 'heart']
HEALTHY = {'brain': 'healthy', 'heart': 'normal'}

meta = pd.DataFrame(json.load(open('data/broad/metadata.json')))
meta['sample'] = 'Sample_' + meta.sample_id.astype(str)
meta = meta[meta.tissue.isin(TISSUES)].set_index('sample')
ag = pd.read_csv(f'{BT_RES}/age_groups.csv').set_index('sample')
age = meta.age.astype(float)
print("run_dir (trees):", TREE_DIR)
trees = bt.load_trees(TREE_DIR)

# ---------------- marker sets ----------------
markers = {
 'neurons': ['RBFOX3','SYT1','SNAP25','SLC17A7','GAD1','GAD2','STMN2','CAMK2A','GRIN1','NRGN','SLC17A6'],
 'neurons_heart': ['RBFOX3','SYT1','SNAP25','PLP1','S100B','NRXN1','CADM2'],
 'astrocytes': ['GFAP','AQP4','SLC1A2','SLC1A3','GJA1'],
 'oligodendrocytes': ['PLP1','MBP','MOBP','MOG','MAG'],
 'oligodendrocyte progenitor cells': ['PDGFRA','VCAN','CSPG4','OLIG1'],
 'phagocytes': ['CSF1R','C3','CD14','MRC1','CD68','P2RY12','CX3CR1','APBB1IP','TYROBP','C1QA'],
 'endothelial cells': ['CLDN5','FLT1','PECAM1','VWF'],
 'stromal cells': ['PDGFRB','COL1A1','COL1A2','DCN','LAMA2','RGS5','LUM'],
 't cells': ['CD3E','CD3D','CD2','IL7R','CD3G','TRAC'],
 'b cells': ['MS4A1','CD79A','CD79B','CD19','BANK1'],
 'cardiomyocytes': ['TNNT2','MYH7','MYH6','MYL7','MYL2','MYL3','TNNI3','ACTC1','RYR2','TTN','MYBPC3','NPPA','MB','CKM','ACTN2'],
 'fibroblasts': ['DCN','COL1A1','COL1A2','LUM','PDGFRA','FBLN1'],
 'pericytes': ['RGS5','PDGFRB','KCNJ8','ABCC9','NOTCH3','STEAP4'],
 'smooth muscle cells': ['MYH11','ACTA2','TAGLN','CNN1','MYLK','DES','LMOD1'],
 'endocardial cells': ['NPR3','CDH5','PECAM1','VWF','CLDN5','EMCN','EGFL7','FLT1'],
 'lymphatic cells': ['PROX1','LYVE1','CCL21','MMRN1','TFF3'],
 'macrophages': ['CD68','CD163','MRC1','CSF1R','C1QA','C1QB','F13A1','MS4A7'],
 'monocytes': ['S100A8','S100A9','FCN1','VCAN','LYZ','CSF3R'],
 'adipocytes': ['ADIPOQ','PLIN1','LEP','CIDEA'],
 'mast cells': ['KIT','TPSAB1','CPA3','MS4A2'],
 'nk cells': ['NKG7','GNLY','KLRD1','KLRF1','PRF1','NCAM1'],
}
tissue_types = {
 'brain': ['neurons','astrocytes','oligodendrocytes','oligodendrocyte progenitor cells','phagocytes','endothelial cells','stromal cells','t cells','b cells'],
 'heart': ['cardiomyocytes','fibroblasts','pericytes','smooth muscle cells','endocardial cells','lymphatic cells','macrophages','monocytes','adipocytes','mast cells','t cells','nk cells','b cells','neurons'],
}
allg = sorted({g for v in markers.values() for g in v})

# ---------------- pass 1: per-cluster marker means and count sums ----------------
S = {}
for s in meta.index:
    a = sc.read_h5ad(f'output/processed_h5ad/{s}_processed.h5ad')
    add_gene_info(a)
    cl = a.obs['leiden'].astype(str).values
    levels = sorted(set(cl), key=int)
    C = a.layers['counts'].tocsr() if sp.issparse(a.layers['counts']) else sp.csr_matrix(a.layers['counts'])
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    symv = a.var['symbol'].astype(str).values
    idx = [np.where(symv == g)[0] for g in allg]
    sums, means, n, qc = {}, {}, {}, {}
    for l in levels:
        m = np.where(cl == l)[0]
        sums[l] = np.asarray(C[m].sum(0)).ravel()
        mu = np.asarray(X[m].mean(0)).ravel()
        means[l] = {g: (mu[i].mean() if len(i) else np.nan) for g, i in zip(allg, idx)}
        n[l] = len(m)
        qc[l] = (a.obs.total_counts.values[m].mean(), a.obs.pct_counts_is_mt.values[m].mean())
    S[s] = dict(sums=pd.DataFrame(sums, index=a.var_names), means=pd.DataFrame(means).T, n=n, qc=qc, symbol=a.var['symbol'])
    del a, C, X; gc.collect()

# ---------------- step 1: label bubbles ----------------
def score_tissue(tissue):
    ss = list(meta.index[meta.tissue == tissue])
    M = pd.concat([S[s]['means'].assign(sample=s, bubble=S[s]['means'].index) for s in ss], ignore_index=True)
    M['n_cells'] = [S[r.sample]['n'][r.bubble] for r in M.itertuples()]
    M['mean_total_counts'] = [S[r.sample]['qc'][r.bubble][0] for r in M.itertuples()]
    M['pct_mt'] = [S[r.sample]['qc'][r.bubble][1] for r in M.itertuples()]
    Z = (M[allg] - M[allg].mean()) / M[allg].std().replace(0, 1)
    d = {}
    for ct in tissue_types[tissue]:
        key = 'neurons_heart' if (tissue == 'heart' and ct == 'neurons') else ct
        g = [x for x in markers[key] if M[x].notna().any()]
        d[ct] = Z[g].mean(axis=1)
    return M, pd.DataFrame(d)

def finalize(tissue, M, SC):
    out = []
    for i, r in SC.iterrows():
        r = r.dropna().sort_values(ascending=False)
        out.append((r.index[0], r.iloc[0], r.index[1], r.iloc[1]))
    L = pd.DataFrame(out, columns=['top', 's1', 'second', 's2'], index=SC.index)
    L = pd.concat([M[['sample', 'bubble', 'n_cells', 'mean_total_counts', 'pct_mt']], L], axis=1)
    labs, flags = [], []
    for i, r in L.iterrows():
        ct = r.top; pair = {r.top, r.second}; f = []; mg = r.s1 - r.s2
        if tissue == 'brain' and M.loc[i, 'SYT1'] >= 1.2:
            ct, ok = 'neurons', True
        else:
            thr = 2.0 if ct == 'b cells' else 0.9
            ok = r.s1 >= thr
            if tissue == 'brain' and ct == 'neurons': ok = False
            if ok and pair == {'t cells', 'nk cells'}:
                if mg < 0.5: f.append('ambiguous_t_nk')
            elif ok and pair == {'macrophages', 'monocytes'}:
                if ct == 'monocytes' and mg < 0.5: ct = 'macrophages'; f.append('mono_mac_mixed_called_macrophage')
                elif mg < 0.5: f.append('mono_mac_mixed')
            elif ok and pair == {'cardiomyocytes', 'smooth muscle cells'} and ct == 'cardiomyocytes':
                f.append('cm_smc_overlap_called_cardiomyocyte')
            elif ok and mg < 0.3:
                ok = False; f.append('mixed_' + '_'.join(sorted(pair)).replace(' ', '_'))
            elif ok and mg < 0.5: f.append('weak_margin_' + r.second.replace(' ', '_'))
        if not ok: ct = 'unknown'; f.insert(0, 'no_marker_fit')
        if r.pct_mt > 5: f.append('high_mt')
        if r.mean_total_counts < 500: f.append('low_counts')
        labs.append(ct); flags.append(';'.join(f))
    L['cell_type'] = labs; L['flag'] = flags
    return L

rows = []
for tissue in TISSUES:
    M, SC = score_tissue(tissue)
    F = finalize(tissue, M, SC)
    for r in F.itertuples():
        key = 'neurons_heart' if (tissue == 'heart' and r.cell_type == 'neurons') else r.cell_type
        rows.append(dict(sample=r.sample, tissue=tissue, bubble=str(r.bubble), cell_type=r.cell_type, n_cells=r.n_cells,
                         markers='' if r.cell_type == 'unknown' else ','.join(markers[key]),
                         top_score=round(r.s1, 2), second_type=r.second, second_score=round(r.s2, 2),
                         mean_total_counts=round(r.mean_total_counts, 1), pct_mt=round(r.pct_mt, 2), flag=r.flag))
labels = pd.DataFrame(rows)
labels.to_csv(f'{OUT}/celltype_labels.csv', index=False)

# write cell_type into processed data
for s in meta.index:
    p = f'output/processed_h5ad/{s}_processed.h5ad'
    m = labels[labels['sample'] == s].set_index('bubble').cell_type
    a = sc.read_h5ad(p)
    a.obs['cell_type'] = pd.Categorical(a.obs['leiden'].astype(str).map(m).values)
    a.write_h5ad(p); del a; gc.collect()

# ---------------- step 2: pseudobulk ----------------
pb, ncell, dropped = {}, {}, []
for tissue in TISSUES:
    for s in meta.index[meta.tissue == tissue]:
        L = labels[labels['sample'] == s]
        for ct, g in L[~L.cell_type.eq('unknown') & ~L.flag.str.contains('high_mt')].groupby('cell_type'):
            n = g.n_cells.sum()
            if n < 20: dropped.append((tissue, s, ct, n)); continue
            pb[(tissue, s, ct)] = S[s]['sums'][g.bubble.tolist()].sum(axis=1); ncell[(tissue, s, ct)] = n
print(len(pb), 'pseudobulks kept; dropped (<20 cells):', dropped)
sym = pd.concat([S[s]['symbol'] for s in S]); sym = sym[~sym.index.duplicated()]
D = pd.DataFrame([dict(tissue=t, sample=s, cell_type=ct, n=n, age_group=ag.loc[s, 'age_group'],
                       healthy=meta.loc[s, 'disease_status'] == HEALTHY[t]) for (t, s, ct), n in ncell.items()])
cpm = {k: pb[k] / S[k[1]]['sums'].sum().sum() * 1e6 for k in pb}
tag = lambda ct: ct.replace(' ', '_')

# ---------------- step 3: PyDESeq2 ----------------
def run_de(tissue, ct, healthy_only):
    d = D[(D.tissue == tissue) & (D.cell_type == ct)]
    if healthy_only: d = d[d.healthy]
    ny = int((d.age_group == 'young').sum()); no = int((d.age_group == 'old').sum())
    if ny < 2 or no < 2: return None, (ny, no)
    cnt = pd.concat([pb[(tissue, s, ct)].rename(s) for s in d['sample']], axis=1, join='inner').T
    cnt = cnt.loc[:, cnt.sum() >= 10].round().astype(int)
    md = pd.DataFrame({'age_group': pd.Categorical(d.set_index('sample').loc[cnt.index, 'age_group'], categories=['young', 'old'])}, index=cnt.index)
    dds = DeseqDataSet(counts=cnt, metadata=md, design='~age_group', quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=['age_group', 'old', 'young'], quiet=True); st.summary()
    r = st.results_df.copy()
    r.insert(0, 'symbol', [sym.get(g, g) if isinstance(sym.get(g, g), str) and sym.get(g, g) != 'nan' else g for g in r.index])
    r['n_young'] = ny; r['n_old'] = no; r.index.name = 'gene_id'
    return r, (ny, no)

DE, skipped = {}, []
for tissue in TISSUES:
    for ct in sorted(D[D.tissue == tissue].cell_type.unique()):
        for h in [False, True]:
            r, n = run_de(tissue, ct, h)
            if r is None: skipped.append(((tissue, ct, h), n)); continue
            DE[(tissue, ct, h)] = r
            r.to_csv(f"{OUT}/de_{tissue}_{tag(ct)}{'_healthy' if h else ''}.csv")
print('skipped (<2 donors per group):', skipped)

# ---------------- step 4: age markers ----------------
cat_explicit = {
 'senescence': 'CDKN1A CDKN2A CDKN1B CDKN2B TP53 MDM2 GLB1 SERPINE1 LMNB1 GADD45A GADD45B CCND1 RB1 IGFBP3 IGFBP7 PLAU',
 'inflammation/SASP': 'IL6 CXCL8 IL1B IL1A IL18 CCL2 CCL3 CCL4 CCL5 CXCL1 CXCL2 CXCL10 TNF NFKBIA NFKB1 B2M S100A8 S100A9 S100A12 ICAM1 VCAM1 MMP3 MMP9 TNFAIP3 IL1R1 IL1RAP IL1RAPL2 TLR2 TLR4 STAT1 IRF1 CD74 LYZ',
 'stress/dysfunction': 'FOS FOSB JUN JUNB JUND ATF3 EGR1 IER2 IER3 DDIT3 HMOX1 SOD2 GPX3 GPX1 NPPA NPPB MT1X MT2A MT1E MT1M TXNIP KLF2 KLF4 ZFP36 DUSP1 CP ANKRD1 XIRP2 FHL1 SLC40A1 FTH1 FTL',
 'metabolism/OXPHOS': 'PDK3 PDK4 PPARGC1A PPARGC1B ACADVL ACADM CPT1A HIGD1A HIGD1B HIGD2A COX4I1 CYCS SLC2A4 PDHA1 LDHA GAPDH CKMT2 CKB ATP1A2 ADIPOQ PLIN1 LPL FABP4 FABP5 CD36 IDH2 SDHA SDHB',
 'proteostasis': 'HSPA1A HSPA1B HSPA5 HSPA8 HSPA9 HSP90AA1 HSP90AB1 HSPB1 HSPB6 HSPB8 CRYAB BAG3 DNAJB1 DNAJA1 DNAJB4 UBB UBC UBA52 SQSTM1 FBXO32 TRIM63 CHCHD2 STUB1 VCP LAMP2 MAP1LC3B BECN1 ATG7 ATG5 CALR P4HB PDIA3',
}
catmap = {g: c for c, gs in cat_explicit.items() for g in gs.split()}
def categorize(s_):
    if s_ in catmap: return catmap[s_]
    if re.match(r'^(MT-|NDUF[ABCSV]\d|COX\d|ATP5|UQCR|SDH[A-D]$|CYC1)', s_): return 'metabolism/OXPHOS'
    if re.match(r'^(PSM[ABCDEG]\d|HSP[ABDE]|HSPD1|HSPE1|DNAJ|UBE2|UBE3|BAG\d|CCT\d|TCP1|PFDN|ATG\d|GABARAP|MAP1LC3|SQST|CHORDC|STIP1|FKBP\d)', s_): return 'proteostasis'
    if re.match(r'^HLA-', s_): return 'inflammation/SASP'
    if re.match(r'^(IL\d|CXCL|CCL\d|CXCR|IFI|IFIT|ISG|OAS|TNF)', s_): return 'inflammation/SASP'
    return 'other'

hit_rows = []
for (t_, ct, h), r in DE.items():
    r2 = r.assign(tissue=t_, cell_type=ct, healthy=h, gene_id=r.index)
    r2['category'] = [categorize(x) for x in r2.symbol]
    r2['sig'] = r2.padj < 0.05
    r2['nominal'] = (~h) & (r2.pvalue < 0.01) & (r2.log2FoldChange.abs() > 0.5) & (r2.category != 'other')
    hit_rows.append(r2[r2.sig | r2.nominal])
H = pd.concat(hit_rows, ignore_index=True)
H['direction'] = np.where(H.log2FoldChange > 0, 'up', 'down')

def donor_checks(tissue, ct, gid, direction, healthy_only):
    d = D[(D.tissue == tissue) & (D.cell_type == ct)]
    if healthy_only: d = d[d.healthy]
    if gid not in cpm[(tissue, d['sample'].iloc[0], ct)].index: return np.nan, np.nan
    v = pd.Series({s: np.log2(cpm[(tissue, s, ct)].get(gid, np.nan) + 1) for s in d['sample']})
    if v.isna().any() or len(v) < 4: return np.nan, np.nan
    rho = spearmanr(age[v.index], v)[0]
    g = d.set_index('sample').age_group; ok = True
    for s in v.index:
        vv = v.drop(s); gg = g.drop(s)
        if (gg == 'young').sum() < 1 or (gg == 'old').sum() < 1: continue
        if np.sign(vv[gg == 'old'].mean() - vv[gg == 'young'].mean()) != direction: ok = False
    return rho, ok

recs = []
for (t_, gid, dr), g in H.groupby(['tissue', 'gene_id', 'direction']):
    cts = sorted(set(g.cell_type)); sd = 1 if dr == 'up' else -1
    hs, testable = [], False
    for ct in cts:
        if (t_, ct, True) in DE:
            testable = True; rr = DE[(t_, ct, True)]
            if gid in rr.index and rr.loc[gid, 'pvalue'] < 0.05 and np.sign(rr.loc[gid, 'log2FoldChange']) == sd: hs.append(ct)
    rhos, loos, rhosh = [], [], []
    for ct in cts:
        r_, l_ = donor_checks(t_, ct, gid, sd, False); rhos.append(r_); loos.append(l_)
        if (t_, ct, True) in DE: rhosh.append(donor_checks(t_, ct, gid, sd, True)[0])
    ev = []
    if g.sig.any(): ev.append('padj<0.05')
    if g.nominal.any(): ev.append('nominal p<0.01 & |log2FC|>0.5 (curated gene)')
    best = g.sort_values('pvalue').iloc[0]
    allnan = np.all(np.isnan(rhos))
    recs.append(dict(tissue=t_, gene=g.symbol.iloc[0], gene_id=gid, direction=dr, category=g.category.iloc[0],
        cell_types=';'.join(cts), n_cell_types=len(cts),
        cell_types_padj_sig_all=';'.join(sorted(set(g[g.sig & ~g.healthy].cell_type))),
        cell_types_padj_sig_healthy=';'.join(sorted(set(g[g.sig & g.healthy].cell_type))),
        evidence=' + '.join(ev),
        holds_healthy_only=('not_testable' if not testable else ('yes' if hs else 'no')), healthy_cell_types=';'.join(hs),
        best_log2FC=round(best.log2FoldChange, 3), best_pvalue=best.pvalue, best_padj=best.padj,
        best_model=('healthy' if best.healthy else 'all') + ':' + best.cell_type,
        age_spearman_all_median=np.nan if allnan else np.nanmedian(rhos),
        age_spearman_healthy_median=np.nanmedian(rhosh) if len(rhosh) and not np.all(np.isnan(rhosh)) else np.nan,
        continuous_age_agrees=np.nan if allnan else bool(np.nanmedian(rhos) * sd > 0),
        leave_one_donor_out_stable=all(x is True for x in loos if x == x) if any(x == x for x in loos) else np.nan))
AM = pd.DataFrame(recs)
AM['multi_cell_type'] = AM.n_cell_types > 1
AM['robust'] = (AM.holds_healthy_only == 'yes') & AM.multi_cell_type & (AM.continuous_age_agrees == True) & (AM.leave_one_donor_out_stable == True)
AM = AM.sort_values(['tissue', 'direction', 'robust', 'n_cell_types', 'best_pvalue'], ascending=[True, True, False, False, True])
AM.to_csv(f'{OUT}/age_markers.csv', index=False)

# ---------------- step 5: figures ----------------
vals, top_by_ct = [], {}
for (t_, ct, h), r in DE.items():
    if h: continue
    top = r[r.baseMean >= 10].sort_values('pvalue').head(6); top_by_ct[(t_, ct)] = top
    for gid, row in top.iterrows():
        for s in D[(D.tissue == t_) & (D.cell_type == ct)]['sample']:
            vals.append(dict(sample=s, tissue=t_, cell_type=ct, gene=row.symbol, value=float(cpm[(t_, s, ct)].get(gid, np.nan))))
V = pd.DataFrame(vals); V.to_csv(f'{OUT}/donor_cpm_top_genes.csv', index=False)
ags = rf.read_age_groups(BT_RES)
for t_ in TISSUES:
    donors = rf.load_donors(tissue=t_, age_groups=ags)
    rf.fig_celltype_composition(labels[labels.tissue == t_], donors, f'{OUT}/fig3_celltype_composition_{t_}.png')
    for (tt, ct), top in top_by_ct.items():
        if tt != t_: continue
        rf.fig_volcano(DE[(tt, ct, False)], f'{t_} {ct}', f'{OUT}/fig4_volcano_{t_}_{tag(ct)}.png')
        rf.fig_genes_by_age(V[(V.tissue == tt) & (V.cell_type == ct)], donors, f'{t_} {ct}', f'{OUT}/fig5_genes_{t_}_{tag(ct)}.png')
print('done')
