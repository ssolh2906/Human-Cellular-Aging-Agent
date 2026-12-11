#ST
# Agent-generated final script for stage 'qc', run 20261211_004818.
# Results: analysis_results/qc_20261211_004818
# Run from the project root: python src/02_scRNA_analysis/pipeline/qc_20261211_004818.py

import sys, os, json, gc, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "src"); sys.path.insert(0, ".")
from gene_map import add_gene_info

RUN = "analysis_results/qc_20261211_004818"
OUT = "output/processed_h5ad"; QCF = "output/qc"
for d in (RUN, OUT, QCF): os.makedirs(d, exist_ok=True)

# thresholds chosen from QC distributions (see decision log)
def thresholds(tissue, sid):
    if tissue == "heart":   # already filtered upstream (>=~900 counts/cell, mito <5%): only a light safety filter
        return dict(min_genes=300, min_counts=500, max_mito=10.0)
    t = dict(min_genes=300, min_counts=0, max_mito=10.0)   # brain nuclei: remove empty/ambient droplets
    if sid == 3447: t["min_genes"] = 500                    # ambient peak sits higher in this sample
    return t

def choose_npcs(vr, lo=15, hi=40):
    """elbow: PC with max distance from chord joining first and last of the 50 variance ratios (log scale)"""
    y = np.log(vr); x = np.arange(len(y))
    p1 = np.array([0, y[0]]); p2 = np.array([x[-1], y[-1]])
    v = p2 - p1; w = np.c_[x, y] - p1; d = np.abs(v[0]*w[:,1] - v[1]*w[:,0]) / np.linalg.norm(v)
    return int(np.clip(np.argmax(d) + 1, lo, hi))

def process(m, make_plot=False):
    sid = m["sample_id"]; tissue = m["tissue"]
    a = sc.read_h5ad(f"data/converted_h5ad_data/Sample_{sid}.h5ad")
    cells_before = a.n_obs
    add_gene_info(a)
    sym = a.var["symbol"].astype(str)
    a.var["ribo"] = sym.str.match(r"^RP[SL]\d").values
    a.var["hb"] = sym.str.match(r"^HB[AB]\d?$").values
    sc.pp.calculate_qc_metrics(a, qc_vars=["is_mt", "ribo", "hb"], inplace=True, percent_top=None)
    th = thresholds(tissue, sid)
    if make_plot:
        fig, ax = plt.subplots(1, 3, figsize=(15, 4))
        ax[0].hist(np.log10(a.obs.total_counts), 100); ax[0].axvline(np.log10(max(th["min_counts"], 1)), c="r"); ax[0].set_title(f"{sid} {tissue} log10 counts")
        ax[1].hist(np.log10(a.obs.n_genes_by_counts), 100); ax[1].axvline(np.log10(th["min_genes"]), c="r"); ax[1].set_title("log10 genes")
        ax[2].hist(a.obs.pct_counts_is_mt, 100); ax[2].axvline(th["max_mito"], c="r"); ax[2].set_yscale("log"); ax[2].set_title("% mito")
        plt.tight_layout(); plt.savefig(f"{QCF}/qc_thresholds_{sid}.png", dpi=60); plt.close()
    keep = ((a.obs.n_genes_by_counts >= th["min_genes"]) & (a.obs.total_counts >= th["min_counts"])
            & (a.obs.pct_counts_is_mt < th["max_mito"])).values
    a = a[keep].copy()
    sc.pp.filter_genes(a, min_cells=3)
    a.X = sp.csr_matrix(a.X)
    # doublets on raw integer counts
    sc.pp.scrublet(a, random_state=0)
    ndbl = int(a.obs["predicted_doublet"].sum())
    rate = ndbl / a.n_obs
    if rate > 0.2: print(f"WARNING {sid}: doublet rate {rate:.2%}")
    a = a[~a.obs["predicted_doublet"].values].copy()
    # normalize
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    # reduce (X stays log-normalized, all genes)
    sc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="seurat")
    sc.pp.pca(a, n_comps=50, mask_var="highly_variable", random_state=0)
    vr = a.uns["pca"]["variance_ratio"]; npcs = choose_npcs(vr)
    k = 15 if a.n_obs < 5000 else (20 if a.n_obs < 20000 else 30)
    sc.pp.neighbors(a, n_neighbors=k, n_pcs=npcs, random_state=0)
    sc.tl.umap(a, random_state=0)
    if make_plot:
        plt.figure(figsize=(5, 3.5)); plt.plot(np.log10(vr), "o-", ms=3); plt.axvline(npcs - 0.5, c="r"); plt.title(f"{sid} PCA var ratio, n_pcs={npcs}")
        plt.savefig(f"{QCF}/pca_{sid}.png", dpi=60); plt.close()
    a.uns["qc"] = dict(**th, n_pcs=npcs, n_neighbors=k, doublets_removed=ndbl)
    a.write_h5ad(f"{OUT}/Sample_{sid}_processed.h5ad", compression="gzip")
    row = dict(sample=f"Sample_{sid}", age=float(m["age"]), tissue=tissue, format=m["format"], cells_before=cells_before,
               doublets_removed=ndbl, cells_after=a.n_obs, genes_kept=a.n_vars, status="ok",
               min_genes=th["min_genes"], min_counts=th["min_counts"], max_mito=th["max_mito"], n_pcs=npcs, n_neighbors=k,
               doublet_rate=round(rate, 4))
    del a; gc.collect()
    return row

def run(sids, make_plot=False):
    meta = [x for x in json.load(open("data/broad/metadata.json")) if x["tissue"] in ("brain", "heart")]
    rows = []
    for m in meta:
        if m["sample_id"] not in sids: continue
        if not os.path.exists(f"data/converted_h5ad_data/Sample_{m['sample_id']}.h5ad"):
            print("missing", m["sample_id"]); continue
        r = process(m, make_plot); print(r, flush=True); rows.append(r)
    return rows

if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    allr = run([1931,1932,1933,1934,1935,1936,1939,1940,1941,1943,1945,1946,1950,3443,3444,3447,3450,3455,3458,3460], make_plot=True)
    s = pd.DataFrame(allr)
    s[["sample","age","tissue","format","cells_before","doublets_removed","cells_after","genes_kept","status"]].to_csv(f"{RUN}/qc_summary.csv", index=False)
    s.to_csv(f"{RUN}/qc_parameters.csv", index=False)
    sys.path.insert(0, "src/08_report"); import figures as rf
    donors = rf.load_donors(tissue=["brain", "heart"])
    rf.fig_qc_cells(pd.read_csv(f"{RUN}/qc_summary.csv"), donors, f"{RUN}/fig2_qc_cells.png")
