#ST
"""The downloaded data and resources are in place and readable, and the two tools that depend on downloads
(SCENIC cisTarget, scGPT) run on a few hundred real cells. Each test skips, with the reason, when what it
needs is missing; output/processed_h5ad comes from the qc stage."""

import json

import h5py
import numpy as np
import pandas as pd
import pytest

from conftest import ROOT, need

pytestmark = pytest.mark.data


def heart_samples():
    rows = json.loads(need("data/broad/metadata.json", "sample metadata (download stage)").read_text())
    return pd.DataFrame([r for r in rows if r.get("tissue") == "heart"])


def test_metadata_and_archives():
    heart = heart_samples()
    assert len(heart) and heart["age"].astype(float).notna().all()
    missing = [s for s in heart["sample_id"] if not (ROOT / f"data/broad/Sample_{s}.tar.gz").is_file()]
    assert not missing, f"heart archives missing from data/broad: {missing}"


def test_gene_map():
    genes = pd.read_csv(need("data/broad/gene_map.tsv", "gene map (qc pre-check)"), sep="\t")
    assert {"gene_id", "symbol"} <= set(genes.columns) and len(genes) > 30_000


def test_converted_h5ad_readable():
    folder = need("data/converted_h5ad_data", "converted h5ad (preprocess stage)")
    for path in sorted(folder.glob("*.h5ad")):
        with h5py.File(path, "r") as f:
            assert "X" in f and "obs" in f and "var" in f, path.name


def test_processed_h5ad_layout():
    """What later stages rely on: raw counts in layers['counts'] next to log-normalized X, gene symbols."""
    folder = need("output/processed_h5ad", "processed h5ad (qc stage)")
    for path in sorted(folder.glob("*_processed.h5ad")):
        with h5py.File(path, "r") as f:
            assert "counts" in f.get("layers", {}), f"{path.name}: no layers['counts']"
            assert "symbol" in f["var"], f"{path.name}: no var['symbol']"


def test_scenic_resources():
    folder = need("data/scenic", "SCENIC resources (grn pre-check)")
    tfs = (folder / "allTFs_hg38.txt").read_text().split()
    assert len(tfs) > 1500 and "FOXO3" in tfs
    rankings = list(folder.glob("*.genes_vs_motifs.rankings.feather"))
    assert len(rankings) == 2 and all(p.stat().st_size > 100e6 for p in rankings), rankings
    assert (folder / "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl").stat().st_size > 50e6


def _processed_cells(sample, n_cells, seed=0):
    """n_cells random cells of one processed sample, as AnnData (log-normalized X, layers['counts'])."""
    import anndata as ad

    path = need(f"output/processed_h5ad/{sample}_processed.h5ad", "processed h5ad (qc stage)")
    a = ad.read_h5ad(path)
    pick = np.sort(np.random.default_rng(seed).choice(a.n_obs, size=min(n_cells, a.n_obs), replace=False))
    return a[pick].copy()


def test_scenic_on_real_cells(tmp_path, run_in):
    """grn stage's run_scenic.py (GRNBoost2 -> cisTarget with the real databases -> AUCell), small input."""
    need("data/scenic", "SCENIC resources (grn pre-check)")
    sample = f"Sample_{heart_samples()['sample_id'].iloc[0]}"
    a = _processed_cells(sample, 300)
    symbols = a.var["symbol"].astype(str).to_numpy()
    X = pd.DataFrame(a.X.toarray() if hasattr(a.X, "toarray") else a.X, index=a.obs_names, columns=symbols)
    X = X.loc[:, [bool(s) and s != "nan" and not s.startswith("ENSG") for s in X.columns]]
    X = X.loc[:, ~X.columns.duplicated()]
    tfs = set((ROOT / "data/scenic/allTFs_hg38.txt").read_text().split())
    variable = X.var().sort_values(ascending=False)
    keep = list(variable.index[:600]) + [g for g in variable.index[:3000] if g in tfs]
    X[list(dict.fromkeys(keep))].to_parquet(tmp_path / "expr.parquet")
    out = tmp_path / "scenic"
    log = run_in("scenic", ROOT / "src/04_grn/run_scenic.py",
                 args=["--expr", tmp_path / "expr.parquet", "--name", "test", "--out", out, "--workers", 4])
    assert len(pd.read_csv(out / "grn_adjacencies_test.csv")) > 0
    assert (out / "regulons_test.csv").is_file(), log


def test_scgpt_on_real_cells(tmp_path, run_in):
    """scgpt stage's run_scgpt.py on 4 real donors x 20 cells (CPU unless SCGPT_DEVICE asks for the GPU).
    Young/old here is a made-up split of real donors: this checks the tool, not biology."""
    need("data/scgpt/whole_human/best_model.pt", "scGPT model (scgpt pre-check)")
    import anndata as ad

    heart = heart_samples().assign(age=lambda d: d["age"].astype(float)).sort_values("age")
    donors = [s for s in heart["sample_id"] if (ROOT / f"output/processed_h5ad/Sample_{s}_processed.h5ad").is_file()]
    if len(donors) < 4:
        pytest.skip("fewer than 4 processed heart samples (qc stage)")
    donors = donors[:2] + donors[-2:]
    obs = []
    for k, sid in enumerate(donors):
        cells = _processed_cells(f"Sample_{sid}", 20).obs_names
        obs += [{"cell": f"{sid}_{c}", "sample": f"Sample_{sid}", "age": 30.0 + k * 10,
                 "age_group": "young" if k < 2 else "old", "healthy": True} for c in cells]
    obs = pd.DataFrame(obs).set_index("cell")
    ad.AnnData(X=np.zeros((len(obs), 1), np.float32), obs=obs).write_h5ad(tmp_path / "pseudotime_test_cells.h5ad")
    grn = tmp_path / "grn"
    grn.mkdir()
    pd.DataFrame({"TF": ["FOS", "JUNB"], "cell_types": "test cells", "direction_activity": "up_with_age",
                  "holds_healthy_only": True}).to_csv(grn / "hub_tfs.csv", index=False)
    out = tmp_path / "scgpt"
    run_in("scgpt", ROOT / "src/06_perturbation/run_scgpt.py",
           args=["--input", tmp_path / "pseudotime_test_cells.h5ad", "--cell-type", "test_cells",
                 "--grn-dir", grn, "--output", out, "--max-cells-per-donor", 20, "--n-null", 3,
                 "--max-genes", 600, "--batch-size", 16])
    summary = pd.read_csv(out / "scgpt_run_summary_test_cells.csv").iloc[0]
    scores = pd.read_csv(out / "scgpt_scores_test_cells.csv")
    assert summary["n_cells"] == 80 and summary["n_hubs_simulated"] >= 1, summary
    assert summary["n_null_tfs"] >= 1
    assert np.isfinite(scores["all_donor_reversal_cosine"]).all()
    print(f"scGPT device: {summary['device']}, {summary['seconds']}s")
