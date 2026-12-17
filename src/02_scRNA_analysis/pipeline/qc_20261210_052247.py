#ST
# Agent-generated final script for stage 'qc', run 20261210_052247.
# Results: analysis_results/qc_20261210_052247
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261210_052247.py

import sys, os, json, gc
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
from gene_map import add_gene_info

OUT = 'output/processed_h5ad'; os.makedirs(OUT, exist_ok=True)
RES = 'analysis_results/qc_20261210_052247'; os.makedirs(RES, exist_ok=True)
TH = {'heart': dict(min_genes=500, min_counts=500, max_mt=5.0),
      'brain': dict(min_genes=400, min_counts=500, max_mt=10.0)}
meta = json.load(open('data/broad/metadata.json'))
M = {m['sample_id']: m for m in meta}
OBS = ['barcode', 'sample', 'age', 'sex', 'tissue', 'disease_status', 'study_id', 'format']


def load(sid):
    a = sc.read_h5ad(f'data/converted_h5ad_data/Sample_{sid}.h5ad'); a.var_names_make_unique(); add_gene_info(a)
    s = a.var.symbol.astype(str)
    a.var['ribo'] = s.str.match(r'^RP[SL]\d').values
    a.var['hb'] = s.str.match(r'^HB[AB]\d?$').values
    sc.pp.calculate_qc_metrics(a, qc_vars=['is_mt', 'ribo', 'hb'], percent_top=None, log1p=False, inplace=True)
    return a


def choose_pcs(vr):
    tail = np.median(vr[-10:]); n = int((vr > 1.5 * tail).sum())
    return int(np.clip(n, 15, 40))


def process(sid):
    m = M[sid]; t = TH[m['tissue']]
    a = load(sid); n0 = a.n_obs
    keep = (a.obs.n_genes_by_counts >= t['min_genes']) & (a.obs.total_counts >= t['min_counts']) & (a.obs.pct_counts_is_mt < t['max_mt'])
    a = a[keep.values].copy(); sc.pp.filter_genes(a, min_cells=3); n1 = a.n_obs
    a.X = sp.csr_matrix(a.X)
    sc.pp.scrublet(a, random_state=0)
    nd = int(a.obs.predicted_doublet.sum())
    a = a[~a.obs.predicted_doublet.values].copy(); sc.pp.filter_genes(a, min_cells=3)
    a.layers['counts'] = a.X.astype(np.int32).copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=3000, flavor='seurat')
    b = a[:, a.var.highly_variable].copy(); sc.pp.scale(b, max_value=10)
    sc.tl.pca(b, n_comps=50, random_state=0)
    npc = choose_pcs(b.uns['pca']['variance_ratio'])
    a.obsm['X_pca'] = b.obsm['X_pca']; a.uns['pca'] = b.uns['pca']
    nn = 15 if a.n_obs < 5000 else 20
    sc.pp.neighbors(a, n_neighbors=nn, n_pcs=npc, random_state=0)
    sc.tl.umap(a, random_state=0)
    a.uns['qc'] = dict(min_genes=t['min_genes'], min_counts=t['min_counts'], max_pct_mt=t['max_mt'], n_pcs=npc, n_neighbors=nn, min_cells=3)
    a.write_h5ad(f'{OUT}/Sample_{sid}_processed.h5ad', compression='gzip')
    r = dict(sample=sid, age=float(m['age']), tissue=m['tissue'], format=m['format'], cells_before=n0,
             doublets_removed=nd, cells_after=a.n_obs, genes_kept=a.n_vars, status='ok')
    del a, b; gc.collect(); return r


rows = []
for sid in M:
    if not os.path.exists(f'data/converted_h5ad_data/Sample_{sid}.h5ad'):
        print('missing', sid); continue
    try:
        rows.append(process(sid)); print(rows[-1])
    except Exception as e:
        rows.append(dict(sample=sid, age=float(M[sid]['age']), tissue=M[sid]['tissue'], format=M[sid]['format'], status=f'failed: {e}'))
df = pd.DataFrame(rows)
df.to_csv(f'{RES}/qc_summary.csv', index=False)

sys.path.insert(0, "src/08_report"); import figures as rf
donors = rf.load_donors()
rf.fig_qc_cells(pd.read_csv(f"{RES}/qc_summary.csv"), donors, f"{RES}/fig2_qc_cells.png")
