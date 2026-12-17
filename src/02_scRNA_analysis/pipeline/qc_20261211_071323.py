#ST
# Agent-generated final script for stage 'qc', run 20261211_071323.
# Results: analysis_results/qc_20261211_071323
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261211_071323.py

import sys, os, json, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
import matplotlib; matplotlib.use("Agg")
warnings.filterwarnings("ignore")
sys.path.insert(0, ".")
from gene_map import add_gene_info

RUN = "analysis_results/qc_20261211_071323"
os.makedirs("output/processed_h5ad", exist_ok=True); os.makedirs(RUN, exist_ok=True)
meta = {m["sample_id"]: m for m in json.load(open("data/broad/metadata.json"))}
ids = [i for i, m in meta.items() if m["tissue"] == "brain"]
CUT = {3443: 400, 3444: 350, 3447: 400, 3450: 300, 3455: 400, 3458: 400, 3460: 300}  # min genes/cell (from histogram valleys)
MT = 10  # max % mito
NPC = {3443: 12, 3444: 15, 3447: 12, 3450: 15, 3455: 15, 3458: 12, 3460: 15}  # from PCA elbow
NN = {i: (20 if i == 3447 else 15) for i in ids}

rows = []
for i in ids:
    path = f"data/converted_h5ad_data/Sample_{i}.h5ad"
    if not os.path.exists(path):
        print("missing", path); rows.append(dict(sample=f"Sample_{i}", status="missing")); continue
    a = sc.read_h5ad(path); add_gene_info(a)
    a.X = sp.csr_matrix(a.X); n0 = a.n_obs
    sym = a.var["symbol"].astype(str)
    a.var["ribo"] = sym.str.match(r"^RP[SL]\d").values
    a.var["hb"] = sym.str.match(r"^HB[AB]\d?$").values
    sc.pp.calculate_qc_metrics(a, qc_vars=["is_mt", "ribo", "hb"], percent_top=None, inplace=True)
    keep = (a.obs.n_genes_by_counts >= CUT[i]) & (a.obs.pct_counts_is_mt < MT)
    a = a[keep].copy()
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.scrublet(a, random_state=0)
    dbl = int(a.obs.predicted_doublet.sum())
    a = a[~a.obs.predicted_doublet.values].copy()
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat")
    sc.pp.pca(a, n_comps=50, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(a, n_neighbors=NN[i], n_pcs=NPC[i], random_state=0)
    sc.tl.umap(a, random_state=0)
    a.uns["qc_params"] = dict(min_genes=CUT[i], max_pct_mt=MT, min_cells_per_gene=3, n_pcs=NPC[i], n_neighbors=NN[i], n_hvg=2000)
    a.write_h5ad(f"output/processed_h5ad/Sample_{i}_processed.h5ad", compression="gzip")
    m = meta[i]
    rows.append(dict(sample=f"Sample_{i}", age=float(m["age"]), tissue=m["tissue"], format=m["format"], cells_before=n0,
                     doublets_removed=dbl, cells_after=a.n_obs, genes_kept=a.n_vars, status="ok"))
    del a
S = pd.DataFrame(rows); S.to_csv(f"{RUN}/qc_summary.csv", index=False)

sys.path.insert(0, "src/08_report"); import figures as rf
donors = rf.load_donors(tissue=["brain"])
rf.fig_qc_cells(pd.read_csv(f"{RUN}/qc_summary.csv"), donors, f"{RUN}/fig2_qc_cells.png")
