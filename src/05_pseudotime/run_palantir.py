# HH
"""
Palantir pseudotime for ONE cell type.

Steps: load -> check -> diffusion maps -> pick a root cell -> Palantir -> try other roots -> DPT cross-check -> save.

Runs in the main env (.venv). The agent makes the input file (all donors' cells of one cell type, highly variable
genes, a new PCA in obsm['X_pca']) and analyses the outputs. Example, from the project root:
  .venv/Scripts/python.exe src/05_pseudotime/run_palantir.py --in <file>.h5ad --name fibroblasts --out <folder>
  (macOS/Linux: .venv/bin/python)

Writes to --out:
  pseudotime_<name>.h5ad        the input plus all results
  pseudotime_cells_<name>.csv   one row per cell: sample, palantir_pseudotime, palantir_entropy, dpt_pseudotime, is_root
  root_stability_<name>.csv     how much the order changes when Palantir starts from a different cell

By default, the root is selected without donor metadata. Optionally, --root-sample selects the
diffusion-space medoid from one specified donor; this is appropriate for an explicitly age-anchored axis.
"""

# IMPORTS
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

# Name under which Palantir stores the multiscale diffusion components in ad.obsm
MS_KEY = "DM_EigenVectors_multiscaled"


def log(msg):
    """Print one line with the time in front. flush=True writes it at once, so the agent can follow the log file."""
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def pick_roots(ad, n_roots, seed, root_sample=None):
    """Choose a root and alternative starts from the same donor or diffusion-space end."""
    coordinates = np.asarray(ad.obsm[MS_KEY])
    if root_sample is not None:
        if "sample" not in ad.obs:
            raise SystemExit("--root-sample requires obs['sample']")
        candidates = np.flatnonzero(ad.obs["sample"].astype(str).to_numpy() == root_sample)
        if len(candidates) == 0:
            raise SystemExit(f"--root-sample {root_sample!r} has no cells in the input")
        center = coordinates[candidates].mean(axis=0)
        distances = np.sum((coordinates[candidates] - center) ** 2, axis=1)
        root_position = candidates[np.argmin(distances)]
        end_cells = candidates[candidates != root_position]
    else:
        order = np.argsort(coordinates[:, 0])
        root_position = order[0]
        n_end = max(int(0.02 * ad.n_obs), n_roots + 1)
        end_cells = order[1:n_end]

    main_root = ad.obs_names[root_position]
    rng = np.random.default_rng(seed)                   # fixed seed: the same alternatives on every run
    picked = rng.choice(end_cells, size=min(n_roots - 1, len(end_cells)), replace=False)
    return main_root, list(ad.obs_names[picked])


def main():
    # ---- Step 1: read the command-line options ------------------------------------------------------------------
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--in", dest="inp", required=True,
                   help="h5ad of one cell type: log-normalized X, obsm['X_pca'], obs['sample']")
    p.add_argument("--name", required=True, help="tag for output files, e.g. the cell type")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--seed", type=int, default=0, help="random seed, for repeatable results")
    p.add_argument("--n-dc", type=int, default=10, help="number of diffusion components to compute")
    p.add_argument("--knn", type=int, default=30, help="number of nearest neighbours per cell")
    p.add_argument("--waypoints", type=int, default=500, help="number of waypoint cells Palantir uses")
    p.add_argument("--n-roots", type=int, default=5, help="main root plus (this number - 1) alternative roots")
    p.add_argument("--root-sample", help="choose the diffusion-space medoid among cells from this sample")
    args = p.parse_args()

    # Slow imports come after argparse, so that --help answers quickly
    import anndata as an
    import palantir
    import scanpy as sc
    from scipy.stats import spearmanr

    # ---- Step 2: load the input and check it --------------------------------------------------------------------
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    ad = an.read_h5ad(args.inp)
    if "X_pca" not in ad.obsm:
        # The PCA saved by the qc stage was made per sample, so it cannot compare cells of different donors
        raise SystemExit("no obsm['X_pca']: run a PCA on the pooled cells first")
    if "sample" not in ad.obs:
        raise SystemExit("no obs['sample']: the donor of each cell is needed for the outputs")
    log(f"{args.name}: {ad.n_obs} cells x {ad.n_vars} genes, {ad.obs['sample'].nunique()} donors, seed {args.seed}")
    # X is already log-normalized by the qc stage, so there is NO normalization or log transform here

    # ---- Step 3: diffusion maps and multiscale space ------------------------------------------------------------
    t = time.time()
    palantir.utils.run_diffusion_maps(ad, n_components=args.n_dc, knn=args.knn, seed=args.seed)
    palantir.utils.determine_multiscale_space(ad)       # keeps the strong components (before the "eigengap")
    log(f"diffusion maps: {ad.obsm[MS_KEY].shape[1]} multiscale components in {time.time() - t:.0f}s")

    # ---- Step 4: choose the root cell ---------------------------------------------------------------------------
    root, alt_roots = pick_roots(ad, args.n_roots, args.seed, args.root_sample)
    root_details = [f"donor {ad.obs.loc[root, 'sample']}"]
    for column in ("age", "disease_status"):
        if column in ad.obs:
            root_details.append(f"{column} {ad.obs.loc[root, column]}")
    strategy = f"medoid from {args.root_sample}" if args.root_sample else "lowest first diffusion component"
    log(f"root {root} ({', '.join(root_details)}; {strategy}); {len(alt_roots)} alternative roots")

    # ---- Step 5: run Palantir from the root ---------------------------------------------------------------------
    # No terminal_states: unlike the tutorial, aging has no known end states
    t = time.time()
    palantir.core.run_palantir(ad, root, num_waypoints=args.waypoints, knn=args.knn, seed=args.seed)
    pseudotime = ad.obs["palantir_pseudotime"].copy()
    log(f"Palantir: pseudotime in {time.time() - t:.0f}s")

    # ---- Step 6: root stability: does starting from a nearby cell give the same order? ---------------------------
    rows = []
    for cell in alt_roots:
        # save_as_df=True returns the results instead of overwriting the ones in ad
        res = palantir.core.run_palantir(ad.copy(), cell, num_waypoints=args.waypoints, knn=args.knn,
                                         seed=args.seed, save_as_df=True)
        rho = spearmanr(pseudotime, res.pseudotime.loc[ad.obs_names])[0]
        rows.append({"root": cell, "donor": ad.obs.loc[cell, "sample"], "spearman_vs_main": rho})
        log(f"alternative root {cell}: rho {rho:.3f}")
    pd.DataFrame(rows).to_csv(out / f"root_stability_{args.name}.csv", index=False)

    # ---- Step 7: second method as a cross-check: scanpy diffusion pseudotime (DPT) from the same root ------------
    sc.pp.neighbors(ad, n_neighbors=args.knn, use_rep="X_pca", random_state=args.seed)
    sc.tl.diffmap(ad)
    ad.uns["iroot"] = int(np.flatnonzero(ad.obs_names == root)[0])   # DPT wants the root's position, not its name
    sc.tl.dpt(ad)
    log(f"DPT vs Palantir: rho {spearmanr(pseudotime, ad.obs['dpt_pseudotime'])[0]:.3f}")

    # ---- Step 8: save ------------------------------------------------------------------------------------------
    ad.obs["is_root"] = ad.obs_names == root
    cols = ["sample", "palantir_pseudotime", "palantir_entropy", "dpt_pseudotime", "is_root"]
    ad.obs[cols].to_csv(out / f"pseudotime_cells_{args.name}.csv", index_label="cell")
    # Palantir stores some results as pandas tables in obsm; the h5ad format needs plain arrays there
    for key in list(ad.obsm):
        if isinstance(ad.obsm[key], pd.DataFrame):
            ad.obsm[key] = ad.obsm[key].to_numpy()
    # Keep only the uns entries that h5ad can store; Palantir adds some it cannot
    ad.uns = {k: v for k, v in ad.uns.items() if k in ("iroot", "neighbors", "diffmap_evals", "pca")}
    ad.write_h5ad(out / f"pseudotime_{args.name}.h5ad")
    log("done")   # the agent waits for this exact last line


# On Windows, worker processes re-import this file, so the work must stay under this guard
if __name__ == "__main__":
    main()
