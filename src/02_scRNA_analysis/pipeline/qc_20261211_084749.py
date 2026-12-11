#ST
# Agent-generated final script for stage 'qc', run 20261211_084749.
# Results: analysis_results/qc_20261211_084749
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261211_084749.py

import os, sys, json, gc, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
warnings.filterwarnings('ignore')
sys.path.insert(0, 'src')
from gene_map import add_gene_info

TISSUES = ['heart']
OUT = 'analysis_results/qc_20261211_084749'
MIN_GENES, MIN_COUNTS, MAX_MT = 500, 800, 0.05
os.makedirs('output/processed_h5ad', exist_ok=True); os.makedirs(OUT, exist_ok=True)
meta = [m for m in json.load(open('data/broad/metadata.json')) if m['tissue'] in TISSUES]

def process(m):
    i = m['sample_id']
    p = f'data/converted_h5ad_data/Sample_{i}.h5ad'
    a = sc.read_h5ad(p); add_gene_info(a)
    a.X = sp.csr_matrix(a.X)
    n0 = a.n_obs
    sym = a.var.symbol.astype(str)
    a.var['ribo'] = sym.str.match(r'^RP[SL]\d').values
    a.var['hb'] = sym.str.match(r'^HB[AB]\d?$').values
    sc.pp.calculate_qc_metrics(a, qc_vars=['is_mt', 'ribo', 'hb'], inplace=True, percent_top=None)
    mx = int(np.ceil(np.percentile(a.obs.n_genes_by_counts, 99.9) * 1.2))
    keep = ((a.obs.n_genes_by_counts >= MIN_GENES) & (a.obs.total_counts >= MIN_COUNTS) &
            (a.obs.n_genes_by_counts <= mx) & (a.obs.pct_counts_is_mt < MAX_MT * 100))
    a = a[keep.values].copy()
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.scrublet(a, random_state=0)
    nd = int(a.obs.predicted_doublet.sum())
    a = a[~a.obs.predicted_doublet.values].copy()
    a.layers['counts'] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    sc.pp.pca(a, n_comps=50, mask_var='highly_variable', random_state=0)
    vr = a.uns['pca']['variance_ratio']
    npc = int(np.clip((vr > 1.5 * np.median(vr[30:50])).sum(), 15, 40))
    nn = 15 if a.n_obs < 3000 else (20 if a.n_obs < 8000 else 30)
    sc.pp.neighbors(a, n_neighbors=nn, n_pcs=npc, random_state=0)
    sc.tl.umap(a, random_state=0)
    a.uns['qc_params'] = {'min_genes': MIN_GENES, 'max_genes': mx, 'min_counts': MIN_COUNTS,
                          'max_mt_pct': MAX_MT * 100, 'n_pcs': npc, 'n_neighbors': nn}
    a.write_h5ad(f'output/processed_h5ad/Sample_{i}_processed.h5ad', compression='gzip')
    res = dict(sample=f'Sample_{i}', age=float(m['age']), tissue=m['tissue'], format=m['format'],
               cells_before=n0, doublets_removed=nd, cells_after=a.n_obs, genes_kept=a.n_vars, status='ok')
    del a; gc.collect()
    return res

results = []
for m in meta:
    if not os.path.exists(f"data/converted_h5ad_data/Sample_{m['sample_id']}.h5ad"):
        print('missing', m['sample_id']); continue
    results.append(process(m)); print(results[-1])
df = pd.DataFrame(results)
df.to_csv(f'{OUT}/qc_summary.csv', index=False)

sys.path.insert(0, 'src/08_report'); import figures as rf
donors = rf.load_donors(tissue=TISSUES)
rf.fig_qc_cells(pd.read_csv(f'{OUT}/qc_summary.csv'), donors, f'{OUT}/fig2_qc_cells.png')
