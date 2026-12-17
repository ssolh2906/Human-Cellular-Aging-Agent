#ST
# Agent-generated final script for stage 'qc', run 20261212_003019.
# Results: analysis_results/qc_20261212_003019
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261212_003019.py

import sys, json, os, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
warnings.filterwarnings('ignore')
sys.path.insert(0,'src'); sys.path.insert(0,'src/08_report')
from gene_map import add_gene_info
import figures as rf

OUT='analysis_results/qc_20261212_003019'
os.makedirs(OUT,exist_ok=True); os.makedirs('output/processed_h5ad',exist_ok=True)
meta=pd.DataFrame(json.load(open('data/broad/metadata.json')))
meta=meta[meta.tissue.isin(['brain','heart'])]
meta_d={int(r.sample_id):r for _,r in meta.iterrows()}
# heart came already filtered: cutoffs are no-ops; brain is raw droplets
PARAMS={'heart':dict(min_genes=200,min_counts=0,max_mito=20),'brain':dict(min_genes=300,min_counts=0,max_mito=10)}
OVERRIDE={3447:dict(min_genes=400)}

def load(sid):
    a=sc.read_h5ad(f"data/converted_h5ad_data/Sample_{sid}.h5ad"); add_gene_info(a)
    a.var['ribo']=a.var.symbol.fillna('').str.match(r'^RP[SL]\d')
    a.var['hb']=a.var.symbol.fillna('').str.match(r'^HB[AB]\d?$')
    sc.pp.calculate_qc_metrics(a,qc_vars=['is_mt','ribo','hb'],percent_top=None,inplace=True)
    return a

def choose_pcs(vr):
    return int(np.clip(int((vr>2*vr[35:50].mean()).sum()),10,40))

def process(sid):
    r=meta_d[sid]; p={**PARAMS[r.tissue],**OVERRIDE.get(sid,{})}
    a=load(sid); n0=a.n_obs
    a.var['symbol']=a.var['symbol'].fillna('').astype(str)
    keep=(a.obs.n_genes_by_counts>=p['min_genes'])&(a.obs.total_counts>=p['min_counts'])&(a.obs.pct_counts_is_mt<p['max_mito'])
    a=a[keep].copy(); sc.pp.filter_genes(a,min_cells=3); n_f=a.n_obs
    sc.pp.scrublet(a,random_state=0)
    nd=int(a.obs.predicted_doublet.sum())
    if nd/n_f>0.2: print('WARNING high doublet rate',sid,nd/n_f)
    a=a[~a.obs.predicted_doublet.values].copy()
    a.layers['counts']=a.X.copy()
    sc.pp.normalize_total(a,target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a,n_top_genes=2000,flavor='seurat')
    sc.pp.pca(a,n_comps=50,mask_var='highly_variable',random_state=0)
    npc=choose_pcs(a.uns['pca']['variance_ratio'])
    k=15 if a.n_obs<5000 else 20
    sc.pp.neighbors(a,n_neighbors=k,n_pcs=npc,random_state=0)
    sc.tl.umap(a,random_state=0)
    a.uns['qc']={**p,'n_pcs':npc,'n_neighbors':k}
    a.write_h5ad(f'output/processed_h5ad/Sample_{sid}_processed.h5ad',compression='gzip')
    res=dict(sample=f'Sample_{sid}',age=float(r.age),tissue=r.tissue,format=r.format,cells_before=n0,doublets_removed=nd,cells_after=a.n_obs,genes_kept=a.n_vars,status='ok')
    del a; gc.collect(); return res

rows=[]
for sid in meta_d:
    if not os.path.exists(f"data/converted_h5ad_data/Sample_{sid}.h5ad"):
        print('missing',sid); continue
    rows.append(process(sid))
df=pd.DataFrame(rows); df.to_csv(f'{OUT}/qc_summary.csv',index=False)
donors=rf.load_donors(tissue=['brain','heart'])
rf.fig_qc_cells(pd.read_csv(f'{OUT}/qc_summary.csv'),donors,f'{OUT}/fig2_qc_cells.png')
