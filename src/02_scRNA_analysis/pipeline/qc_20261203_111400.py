#ST
# Agent-generated final script for stage 'qc', run 20261203_111400.
# Results: analysis_results/qc_20261203_111400
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261203_111400.py

import os, sys, json, gc, warnings
import numpy as np, scipy.sparse as sp, scanpy as sc
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
sys.path.insert(0, '.')
from gene_map import add_gene_info

os.makedirs('output/processed_h5ad', exist_ok=True); os.makedirs('output/qc_plots', exist_ok=True)
ids = [m['sample_id'] for m in json.load(open('data/broad/metadata.json'))]
TH = {'heart': dict(min_genes=200, min_counts=500, max_mt=5.0),
      'brain': dict(min_genes=400, min_counts=500, max_mt=10.0)}

def pick_pcs(vr):
    y = np.log(vr); x = np.arange(len(y))
    p1 = np.array([0, y[0]]); p2 = np.array([len(y) - 1, y[-1]]); d = p2 - p1; d /= np.linalg.norm(d)
    v = np.c_[x, y] - p1; dist = np.abs(v[:, 0] * d[1] - v[:, 1] * d[0])
    return int(np.clip(dist.argmax() + 1, 15, 40))

def process(i):
    path = f'data/converted_h5ad_data/Sample_{i}.h5ad'
    if not os.path.exists(path):
        print('MISSING', i); return
    a = sc.read_h5ad(path); add_gene_info(a)
    a.var['symbol'] = a.var['symbol'].astype(str); a.var['chrom'] = a.var['chrom'].astype(str)
    sym = a.var.symbol
    a.var['ribo'] = sym.str.match(r'^RP[SL]\d').values; a.var['hb'] = sym.str.match(r'^HB[AB]\d?$').values
    sc.pp.calculate_qc_metrics(a, qc_vars=['is_mt', 'ribo', 'hb'], percent_top=None, inplace=True)
    tis = a.obs.tissue.iloc[0]; th = TH[tis]; n0 = a.n_obs
    keep = ((a.obs.n_genes_by_counts >= th['min_genes']) & (a.obs.total_counts >= th['min_counts'])
            & (a.obs.pct_counts_is_mt <= th['max_mt']))
    fig, ax = plt.subplots(1, 4, figsize=(18, 4))
    ax[0].hist(np.log10(a.obs.total_counts), 100); ax[0].axvline(np.log10(th['min_counts']), c='r'); ax[0].set_title(f'{i} {tis} log10 counts')
    ax[1].hist(np.log10(a.obs.n_genes_by_counts), 100); ax[1].axvline(np.log10(th['min_genes']), c='r'); ax[1].set_title('log10 genes')
    ax[2].hist(a.obs.pct_counts_is_mt.clip(upper=30), 100); ax[2].axvline(th['max_mt'], c='r'); ax[2].set_title('pct mt')
    ax[3].scatter(a.obs.total_counts, a.obs.n_genes_by_counts, s=1, c=keep.map({True: 'k', False: 'r'})); ax[3].set_xscale('log'); ax[3].set_yscale('log')
    plt.tight_layout(); plt.savefig(f'output/qc_plots/Sample_{i}_qc.png', dpi=60); plt.close()
    a = a[keep].copy()
    sc.pp.filter_genes(a, min_cells=3)
    a.layers['counts'] = sp.csr_matrix(a.X).astype(np.int32)
    a.X = sp.csr_matrix(a.X).astype(np.float32)
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    b = a[:, a.var.highly_variable].copy(); sc.pp.scale(b, max_value=10)   # scaled copy only; X untouched
    sc.tl.pca(b, n_comps=50, random_state=0)
    vr = b.uns['pca']['variance_ratio']; npc = pick_pcs(vr)
    nn = 15 if a.n_obs < 3000 else (20 if a.n_obs < 10000 else 30)
    a.obsm['X_pca'] = b.obsm['X_pca'][:, :npc].copy()
    a.uns['pca'] = {'variance_ratio': vr, 'variance': b.uns['pca']['variance'],
                    'params': {'n_pcs_used': npc, 'hvg': 2000, 'random_state': 0}}
    sc.pp.neighbors(a, n_neighbors=nn, n_pcs=npc, use_rep='X_pca', random_state=0)
    sc.tl.umap(a, random_state=0)
    a.uns['qc'] = {'min_genes': th['min_genes'], 'min_counts': th['min_counts'], 'max_pct_mt': th['max_mt'],
                   'cells_before': n0, 'n_pcs': npc, 'n_neighbors': nn}
    a.write_h5ad(f'output/processed_h5ad/Sample_{i}_processed.h5ad', compression='gzip')
    print(i, tis, n0, '->', a.n_obs, 'genes', a.n_vars, 'PCs', npc, 'nn', nn, flush=True)
    del a, b; gc.collect()

for i in ids:
    try: process(i)
    except Exception as e: print('FAIL', i, e)
