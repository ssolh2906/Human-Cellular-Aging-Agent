#ST
# Agent-generated final script for stage 'qc', run 20261209_021504.
# Results: analysis_results/qc_20261209_021504
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261209_021504.py

import os, sys, gc, json, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
sys.path.insert(0, "src/01_preprocess")
from gene_map import add_gene_info

meta = json.load(open("data/broad/metadata.json"))
OUT = "analysis_results/qc_20261209_021504"
os.makedirs(OUT, exist_ok=True); os.makedirs("output/processed_h5ad", exist_ok=True)
BRAIN_T = {3447: dict(min_genes=400)}   # default brain min_genes = 300


def process(sid, plot=False):
    m = [x for x in meta if x['sample_id'] == sid][0]
    a = sc.read_h5ad(f"data/converted_h5ad_data/Sample_{sid}.h5ad")
    X = a.X
    assert np.all(X.data == np.round(X.data)) and X.data.min() >= 0   # raw integer counts
    a.X = sp.csr_matrix(X).astype(np.float32)
    add_gene_info(a)
    sym = a.var['symbol'].astype(str)
    a.var['ribo'] = sym.str.match(r'^RP[SL]\d').values
    a.var['hb'] = sym.str.match(r'^HB[AB]\d?$').values
    sc.pp.calculate_qc_metrics(a, qc_vars=['is_mt', 'ribo', 'hb'], percent_top=None, inplace=True)
    before = a.n_obs; tissue = m['tissue']
    if tissue == 'heart':
        # already filtered upstream (counts>=~900, genes>=~400, mito<~5%): no cell filter
        th = dict(min_genes=0, max_mt=100, note='cells pre-filtered; no cell filter')
        keep = np.ones(a.n_obs, bool)
    else:
        # brain: unfiltered, empty-droplet peak; cut at the valley after it
        mg = BRAIN_T.get(sid, dict(min_genes=300))['min_genes']
        th = dict(min_genes=mg, max_mt=10, note='')
        keep = ((a.obs.n_genes_by_counts >= mg) & (a.obs.pct_counts_is_mt < 10)).values
    a = a[keep].copy()
    sc.pp.filter_genes(a, min_cells=3)
    n_after_filter = a.n_obs
    sc.pp.scrublet(a, random_state=0)
    ndbl = int(a.obs.predicted_doublet.sum()); rate = ndbl / n_after_filter
    hist = a.obs.doublet_score.values.copy()
    a = a[~a.obs.predicted_doublet.values].copy()
    a.layers['counts'] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    sc.pp.pca(a, n_comps=50, mask_var='highly_variable', random_state=0)   # X untouched
    vr = a.uns['pca']['variance_ratio']; lv = np.log(vr); x = np.arange(50)
    # elbow: point furthest from chord between PC1 and PC50 on log variance; clamp 15..40
    p1 = np.array([0, lv[0]]); p2 = np.array([49, lv[-1]]); d = p2 - p1; d /= np.linalg.norm(d)
    pts = np.c_[x, lv] - p1; dist = np.abs(pts[:, 0] * d[1] - pts[:, 1] * d[0])
    npc = int(np.clip(dist.argmax() + 1, 15, 40))
    nn = 15 if a.n_obs < 5000 else 30
    sc.pp.neighbors(a, n_neighbors=nn, n_pcs=npc, random_state=0)
    sc.tl.umap(a, random_state=0)
    a.uns['qc'] = dict(n_pcs=npc, n_neighbors=nn, min_genes=th['min_genes'], max_pct_mt=th['max_mt'])
    a.write_h5ad(f"output/processed_h5ad/Sample_{sid}_processed.h5ad", compression="gzip")
    if plot:
        fig, ax = plt.subplots(1, 2, figsize=(9, 3))
        ax[0].plot(vr, 'o-'); ax[0].axvline(npc, c='r'); ax[0].set_title(f"{sid} var ratio")
        ax[1].hist(hist, 50); ax[1].set_title(f"doublet score {rate:.1%}")
        plt.savefig(f"output/pca_{sid}.png", dpi=60); plt.close()
    row = dict(sample=sid, age=float(m['age']), tissue=tissue, format=m['format'], cells_before=before,
               cells_after_cellfilter=n_after_filter, doublets_removed=ndbl, cells_after=a.n_obs,
               genes_kept=a.n_vars, status='ok',
               thresholds=f"min_genes={th['min_genes']};max_mt={th['max_mt']}%;min_cells_gene=3" + (";" + th['note'] if th['note'] else ''),
               n_pcs=npc, n_neighbors=nn, doublet_rate=round(rate, 3))
    del a; gc.collect()
    return row


res = []
for m in meta:
    sid = m["sample_id"]
    if not os.path.exists(f"data/converted_h5ad_data/Sample_{sid}.h5ad"):
        print("missing", sid); continue
    try:
        res.append(process(sid, True))
    except Exception as e:
        print("FAIL", sid, e)
df = pd.DataFrame(res).sort_values("sample")
df.to_csv(f"{OUT}/qc_summary_full.csv", index=False)
df[["sample", "age", "tissue", "format", "cells_before", "doublets_removed", "cells_after", "genes_kept", "status"]].to_csv(f"{OUT}/qc_summary.csv", index=False)

sys.path.insert(0, "src/08_report"); import figures as rf
donors = rf.load_donors()
# fig_qc_cells merges age from donors, so pass the summary without its own age column
rf.fig_qc_cells(pd.read_csv(f"{OUT}/qc_summary.csv").drop(columns=["age"]), donors, f"{OUT}/fig2_qc_cells.png")
