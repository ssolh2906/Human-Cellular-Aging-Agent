#ST
"""
A small made-up heart-like dataset with known answers, so tool tests can check results, not just that code runs.
  6 donors (3 young, 3 old; one diseased in each group), 100 cells each, 400 genes.
  Two cell states (30 marker genes) -> clustering should find them.
  8 TFs, each driving its own 10 target genes through a per-cell activity. FOXO3 activity is higher in old
  donors, so FOXO3 and its targets go up with age -> DE, GRNBoost2 and CellOracle should all see it.
Main env only (scanpy/anndata); other envs read the files it writes, as in the pipeline.
"""

import numpy as np
import pandas as pd
from scipy import sparse

TFS = ["FOXO3", "KLF12", "TCF4", "ETS1", "SMAD3", "STAT1", "NFIA", "SOX6"]
OTHER = [f"G{i:03d}" for i in range(392)]
GENES = TFS + OTHER
# No shared targets, so each target has one true TF. The aging TF drives more genes: FOXO3 G000-G019, others to G089
TARGETS = {"FOXO3": OTHER[:20], **{tf: OTHER[20 + 10 * k:30 + 10 * k] for k, tf in enumerate(TFS[1:])}}
MARKERS = OTHER[100:130]
DONORS = pd.DataFrame({"sample": [f"Sample_{i}" for i in range(1, 7)], "age": [25, 30, 35, 60, 65, 70],
                       "age_group": ["young"] * 3 + ["old"] * 3, "healthy": [True, True, False, True, True, False]})
N_CELLS = 100


def make_counts(seed=0):
    """Raw counts AnnData: X and layers['counts'] are counts; obs sample/age/age_group/healthy/state;
    var['symbol']. Cell names '<sample id>_<barcode>', as in the pipeline's pooled files."""
    import anndata as ad

    rng = np.random.default_rng(seed)
    pos = {g: i for i, g in enumerate(GENES)}
    base = rng.lognormal(0.0, 0.8, len(GENES)) * 0.6
    blocks, obs = [], []
    for d in DONORS.itertuples():
        state = rng.integers(0, 2, N_CELLS)
        rate = np.tile(base, (N_CELLS, 1))
        for tf in TFS:
            shift = 0.9 if (tf == "FOXO3" and d.age_group == "old") else 0.0
            activity = rng.lognormal(shift, 0.5, N_CELLS)
            rate[:, pos[tf]] *= 3 * activity
            rate[:, [pos[g] for g in TARGETS[tf]]] *= activity[:, None]
        rate[:, [pos[g] for g in MARKERS]] *= np.where(state == 1, 6.0, 0.3)[:, None]
        counts = rng.poisson(rate * rng.lognormal(0, 0.3, N_CELLS)[:, None] * 4)
        blocks.append(sparse.csr_matrix(counts.astype(np.float32)))
        sid = d.sample.removeprefix("Sample_")
        obs += [{"cell": f"{sid}_AAAC{j:06d}-1", "sample": d.sample, "age": float(d.age), "age_group": d.age_group,
                 "healthy": d.healthy, "state": str(s)} for j, s in enumerate(state)]
    obs = pd.DataFrame(obs).set_index("cell")
    X = sparse.vstack(blocks).tocsr()
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame({"symbol": GENES}, index=GENES))
    adata.layers["counts"] = X.copy()
    return adata


def lognorm(adata):
    """Pipeline-style X: total-count normalized to 1e4 and log1p; raw counts stay in layers['counts']."""
    import scanpy as sc

    out = adata.copy()
    sc.pp.normalize_total(out, target_sum=1e4)
    sc.pp.log1p(out)
    return out


def base_grn(seed=0):
    """CellOracle-format base GRN (peak_id, gene_short_name, one 0/1 column per TF): each TF's true targets
    plus 10% random genes, so the network has something to fit and something to drop."""
    rng = np.random.default_rng(seed)
    table = pd.DataFrame({"peak_id": [f"chr1_{1000 * i}_{1000 * i + 500}" for i in range(len(GENES))],
                          "gene_short_name": GENES})
    for tf in TFS:
        table[tf] = (rng.random(len(GENES)) < 0.10).astype(int)
        table.loc[table["gene_short_name"].isin(TARGETS[tf]), tf] = 1
    return table
