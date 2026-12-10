#ST
"""Each tool runs end to end on the made-up dataset (tests/synthetic.py) and finds the planted answer.
No downloads. The CellOracle test runs the pipeline's own run_celloracle.py and summarize_perturbation.py."""

import numpy as np
import pandas as pd
import pytest

import synthetic
from conftest import ROOT, import_src

pytestmark = pytest.mark.tools


@pytest.fixture(scope="module")
def counts():
    return synthetic.make_counts()


@pytest.fixture(scope="module")
def lognorm(counts):
    import scanpy as sc

    a = synthetic.lognorm(counts)
    sc.pp.pca(a, n_comps=20, random_state=0)
    return a


def test_scanpy_qc_doublets_clusters(counts):
    """qc/bubbletree calls: QC metrics, Scrublet, normalization, HVG, PCA, neighbors, Leiden."""
    import scanpy as sc

    a = counts.copy()
    sc.pp.calculate_qc_metrics(a, percent_top=None, inplace=True)
    sc.pp.scrublet(a, random_state=0)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=150, flavor="seurat")
    sc.pp.pca(a, n_comps=20, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(a, n_neighbors=15, random_state=0)
    sc.tl.leiden(a, resolution=0.3, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    assert {"doublet_score", "predicted_doublet"} <= set(a.obs.columns)
    assert a.obs["leiden"].nunique() >= 2
    # Each cluster is (almost) one planted cell state
    purity = pd.crosstab(a.obs["leiden"], a.obs["state"]).pipe(lambda t: t.max(axis=1).sum() / t.values.sum())
    assert purity > 0.9, purity


def test_pseudobulk_deseq2(counts):
    """de_markers call: donor pseudobulk, PyDESeq2 old vs young. FOXO3's targets go up with age."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    bulk = (pd.DataFrame(counts.layers["counts"].toarray(), columns=counts.var_names)
            .groupby(counts.obs["sample"].to_numpy()).sum().astype(int))
    meta = synthetic.DONORS.set_index("sample").loc[bulk.index, ["age_group"]]
    dds = DeseqDataSet(counts=bulk, metadata=meta, design="~age_group", quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["age_group", "old", "young"], quiet=True)
    stats.summary()
    planted = stats.results_df.loc[synthetic.TARGETS["FOXO3"]]
    assert (planted["log2FoldChange"] > 0).mean() > 0.9
    assert (planted["padj"] < 0.05).mean() > 0.5, planted[["log2FoldChange", "padj"]]


def test_palantir_runner(lognorm, tmp_path, run_in):
    """pseudotime stage's run_palantir.py: diffusion maps, Palantir, alternative roots, DPT."""
    lognorm.write_h5ad(tmp_path / "palantir_in.h5ad")
    out = tmp_path / "palantir"
    run_in("main", ROOT / "src/05_pseudotime/run_palantir.py",
           args=["--in", tmp_path / "palantir_in.h5ad", "--name", "test", "--out", out,
                 "--waypoints", 100, "--n-roots", 2, "--knn", 15, "--n-dc", 5])
    cells = pd.read_csv(out / "pseudotime_cells_test.csv")
    assert (out / "pseudotime_test.h5ad").is_file() and len(cells) == lognorm.n_obs
    assert cells["palantir_pseudotime"].between(0, 1).all() and cells["palantir_pseudotime"].std() > 0
    assert cells["is_root"].sum() == 1


def test_grnboost2_finds_planted_tf(lognorm, tmp_path, run_in):
    """grn stage's GRNBoost2 call (as in run_scenic.py, dask workers in separate processes)."""
    pd.DataFrame(lognorm.X.toarray(), index=lognorm.obs_names, columns=lognorm.var_names).to_parquet(
        tmp_path / "expr.parquet")
    run_in("scenic", """
        import sys
        import pandas as pd
        from arboreto.algo import grnboost2
        from distributed import Client, LocalCluster

        if __name__ == "__main__":
            ex = pd.read_parquet(sys.argv[1])
            with LocalCluster(n_workers=2, threads_per_worker=1, processes=True, dashboard_address=None) as c, \\
                    Client(c) as client:
                adj = grnboost2(ex, tf_names=sys.argv[3].split(","), seed=0, client_or_address=client)
            adj.to_csv(sys.argv[2], index=False)
    """, args=[tmp_path / "expr.parquet", tmp_path / "adj.csv", ",".join(synthetic.TFS)])
    adj = pd.read_csv(tmp_path / "adj.csv")
    best = adj.sort_values("importance", ascending=False).drop_duplicates("target").set_index("target")["TF"]
    for tf in ("FOXO3", "STAT1"):
        hit = (best.reindex(synthetic.TARGETS[tf]) == tf).mean()
        assert hit > 0.8, f"{tf} is the top TF for only {hit:.0%} of its planted targets"


def test_celloracle_runner_and_summary(lognorm, tmp_path, run_in):
    """perturbation stage end to end: run_celloracle.py (toy base GRN instead of the download), then
    summarize_perturbation.py, then the validation stage's candidate table. FOXO3 rises with age, so its
    knockout should move old cells toward young (positive reversal cosine)."""
    a = lognorm.copy()
    a.obsm["X_umap"] = a.obsm["X_pca"][:, :2].copy()
    # The CellOracle env's older anndata cannot read None values the main env writes in uns (uns['log1p'],
    # uns['pca']['params'] of a PCA without a mask); run_celloracle.py does not need uns
    a.uns = {}
    a.write_h5ad(tmp_path / "pseudotime_test_cells.h5ad")
    grn = tmp_path / "grn"
    grn.mkdir()
    pd.DataFrame([
        {"TF": "FOXO3", "cell_types": "test cells", "activity_change_all": 0.5,
         "direction_activity": "up_with_age", "holds_healthy_only": True},
        {"TF": "KLF12", "cell_types": "test cells", "activity_change_all": -0.1,
         "direction_activity": "down_with_age", "holds_healthy_only": False},
    ]).to_csv(grn / "hub_tfs.csv", index=False)
    synthetic.base_grn().to_parquet(tmp_path / "base_grn.parquet")
    out = tmp_path / "perturbation"
    run_in("celloracle", """
        import sys
        import pandas as pd
        sys.path.insert(0, "src/06_perturbation")
        import celloracle as co
        import run_celloracle

        if __name__ == "__main__":
            base_grn, rest = sys.argv[1], sys.argv[2:]
            co.data.load_human_promoter_base_GRN = lambda *a, **k: pd.read_parquet(base_grn)   # no download
            sys.argv = ["run_celloracle.py", *rest]
            run_celloracle.main()
    """, args=[tmp_path / "base_grn.parquet", "--input", tmp_path / "pseudotime_test_cells.h5ad",
               "--cell-type", "test_cells", "--grn-dir", grn, "--output", out, "--gene-set", "hvg",
               "--n-null", 3, "--n-jobs", 2])
    run_in("main", ROOT / "src/06_perturbation/summarize_perturbation.py", args=["--results-dir", out])

    summary = pd.read_csv(out / "perturbation_summary.csv")
    import_src("07_validation")
    import prioritize_candidates as pc
    table = pc.build_table(summary)
    assert set(table["TF"]) == {"FOXO3", "KLF12"}
    assert table["all_n_null"].min() >= 1                  # the random-TF null ran
    foxo3 = summary.set_index("TF").loc["FOXO3"]
    assert foxo3["expected_mode"] == "knockout" and foxo3["all_expected_cosine"] > 0, foxo3
