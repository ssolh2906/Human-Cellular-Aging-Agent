#ST
"""
pySCENIC for one expression matrix: GRNBoost2 -> cisTarget pruning -> AUCell.

Runs ONLY with the SCENIC env (.venv-scenic, requirements-scenic.txt), not the main env. The main env prepares the
matrix (cells x genes parquet, log-normalized) and analyses the outputs, so this script stays fixed and tested:
  .venv-scenic/bin/python src/04_grn/run_scenic.py --expr   # Windows: .venv-scenic/Scripts/python.exe <cells_x_genes.parquet> --name fibroblasts --out <dir>

Writes to --out: grn_adjacencies_<name>.csv, regulons_<name>.csv, aucell_<name>.parquet.
An existing adjacency file is reused (GRNBoost2 is the slow step), so a crash in pruning does not cost a re-run.
"""

# IMPORTS
import argparse
import glob
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SCENIC_DIR = ROOT / "data" / "scenic"


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)   # flush: the caller follows this in a log file


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--expr", required=True, help="parquet, rows = cells, columns = gene symbols")
    p.add_argument("--name", required=True, help="tag for output files, e.g. the cell type")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args()

    # Heavy imports here, after argparse, so --help works fast
    from arboreto.algo import grnboost2
    from ctxcore.rnkdb import FeatherRankingDatabase
    from distributed import Client, LocalCluster
    from pyscenic.aucell import aucell
    from pyscenic.prune import df2regulons, prune2df
    from pyscenic.utils import modules_from_adjacencies

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    ex = pd.read_parquet(args.expr)
    tfs = [l.strip() for l in open(SCENIC_DIR / "allTFs_hg38.txt") if l.strip()]
    tfs_in = [t for t in tfs if t in ex.columns]
    log(f"{args.name}: {ex.shape[0]} cells x {ex.shape[1]} genes, {len(tfs_in)} TFs in the matrix, seed {args.seed}")
    # The TF list and ranking databases use gene symbols; Ensembl IDs would match nothing
    if not tfs_in:
        raise SystemExit("no TF from allTFs_hg38.txt is a column: columns must be gene symbols (var['symbol'])")
    if not ex.columns.is_unique:
        raise SystemExit("duplicate gene columns: collapse genes that share a symbol first")

    adj_path = out / f"grn_adjacencies_{args.name}.csv"
    if adj_path.exists():
        adj = pd.read_csv(adj_path)
        log(f"reusing {adj_path.name} ({len(adj)} edges)")
    else:
        t = time.time()
        with LocalCluster(n_workers=args.workers, threads_per_worker=1, processes=True) as c, Client(c) as client:
            adj = grnboost2(ex, tf_names=tfs_in, seed=args.seed, client_or_address=client)
        adj.to_csv(adj_path, index=False)
        log(f"GRNBoost2: {len(adj)} edges in {time.time() - t:.0f}s")

    t = time.time()
    modules = list(modules_from_adjacencies(adj, ex))
    dbs = [FeatherRankingDatabase(f, name=Path(f).name.split(".")[0])
           for f in sorted(glob.glob(str(SCENIC_DIR / "*.genes_vs_motifs.rankings.feather")))]
    motifs = SCENIC_DIR / "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
    df = prune2df(dbs, modules, str(motifs), num_workers=args.workers)
    regulons = df2regulons(df)
    log(f"cisTarget: {len(modules)} modules -> {len(regulons)} regulons in {time.time() - t:.0f}s")

    pd.DataFrame([{
        "regulon": r.name,
        "tf": r.transcription_factor,
        "n_targets": len(r.genes),
        "targets": ";".join(sorted(r.genes)),
        "motif_support": ";".join(sorted(r.context)),
    } for r in regulons]).sort_values("n_targets", ascending=False).to_csv(out / f"regulons_{args.name}.csv", index=False)

    if regulons:
        t = time.time()
        auc = aucell(ex, regulons, num_workers=args.workers, seed=args.seed)
        auc.to_parquet(out / f"aucell_{args.name}.parquet")
        log(f"AUCell: {auc.shape} in {time.time() - t:.0f}s")
    log("done")


# Windows starts dask/multiprocessing workers by re-importing this file, so the work must stay under this guard
if __name__ == "__main__":
    main()
