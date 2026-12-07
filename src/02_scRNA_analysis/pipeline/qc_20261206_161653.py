#ST
# Agent-generated final script for stage 'qc', run 20261206_161653.
# Results: analysis_results/qc_20261206_161653
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261206_161653.py

import gc, json, os, warnings
import numpy as np, pandas as pd, scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from gene_map import add_gene_info
warnings.filterwarnings('ignore')

meta = json.load(open('data/broad/metadata.json'))
tissue_of = {m['sample_id']: m for m in meta}
os.makedirs('output/processed_h5ad', exist_ok=True)
os.makedirs('output/qc_plots', exist_ok=True)
BRAIN = dict(min_genes=450, min_counts=500, max_genes=8000, max_mt=10.0)


def choose_pcs(vr):
    n = int((vr > 1.5 * vr[30:50].mean() + vr[30:50].std()).sum())
    return int(min(max(n, 10), 40))


def process(sid):
    m = tissue_of[sid]; t = m['tissue']
    path = f'data/converted_h5ad_data/Sample_{sid}.h5ad'
    if not os.path.exists(path):
        print('missing', sid); return None
    a = sc.read_h5ad(path)
    assert np.allclose(a.X.data, a.X.data.round()) and a.X.data.min() >= 0  # raw counts
    add_gene_info(a)
    sy = a.var['symbol'].astype(str)
    a.var['symbol'] = np.where(a.var['symbol'].isna() | (sy == 'nan') | (sy == ''), a.var_names, sy)
    sy = a.var['symbol']
    a.var['ribo'] = sy.str.match(r'^RP[SL]\d').values
    a.var['hb'] = sy.str.match(r'^HB[AB]\d?$').values
    sc.pp.calculate_qc_metrics(a, qc_vars=['is_mt', 'ribo', 'hb'], inplace=True, percent_top=None)
    n0 = a.n_obs
    if t == 'brain':
        p = BRAIN
        keep = ((a.obs.n_genes_by_counts >= p['min_genes']) & (a.obs.n_genes_by_counts <= p['max_genes'])
                & (a.obs.total_counts >= p['min_counts']) & (a.obs.pct_counts_is_mt < p['max_mt']))
    else:  # heart files are already filtered (counts 900-9500, mito <5.5%): no cell filtering
        p = dict(min_genes=0, min_counts=0, max_genes=1e9, max_mt=100)
        keep = pd.Series(True, index=a.obs_names)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4)); o = a.obs
    ax[0].hist(o.n_genes_by_counts, 150, log=True); ax[0].set_title(f'{sid} {t} genes')
    ax[1].hist(np.log10(o.total_counts), 150); ax[1].set_title('log10 counts')
    ax[2].scatter(o.n_genes_by_counts, o.pct_counts_is_mt, s=1, alpha=.3, c=np.where(keep, 'b', 'gray'))
    ax[2].set_xscale('log'); ax[2].set_title('mt% vs genes (gray=removed)')
    if t == 'brain':
        for x in (p['min_genes'], p['max_genes']): ax[0].axvline(x, c='r')
        ax[1].axvline(np.log10(p['min_counts']), c='r')
        ax[2].axhline(p['max_mt'], c='r'); ax[2].axvline(p['min_genes'], c='r')
    plt.tight_layout(); plt.savefig(f'output/qc_plots/Sample_{sid}_qc.png', dpi=60); plt.close()
    a = a[keep.values].copy()
    sc.pp.filter_genes(a, min_cells=3)
    a.layers['counts'] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    b = a[:, a.var.highly_variable].copy(); sc.pp.scale(b, max_value=10)  # scaled copy only; X untouched
    sc.pp.pca(b, n_comps=50, random_state=0)
    a.obsm['X_pca'] = b.obsm['X_pca']; a.uns['pca'] = b.uns['pca']
    npc = choose_pcs(b.uns['pca']['variance_ratio'])
    nn = 15 if a.n_obs < 5000 else 20 if a.n_obs < 15000 else 30
    sc.pp.neighbors(a, n_neighbors=nn, n_pcs=npc, use_rep='X_pca', random_state=0)
    sc.tl.umap(a, random_state=0)
    a.uns['qc_params'] = {k: float(v) for k, v in p.items()} | {'n_pcs': npc, 'n_neighbors': nn}
    a.write_h5ad(f'output/processed_h5ad/Sample_{sid}_processed.h5ad', compression='gzip')
    print(sid, n0, a.n_obs, a.n_vars, npc, nn)
    del a, b; gc.collect()


for m in meta:
    try:
        process(m['sample_id'])
    except Exception as e:
        print(m['sample_id'], 'FAILED', e)
