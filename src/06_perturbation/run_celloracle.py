# HH
"""Fit CellOracle networks and simulate hub-TF perturbations for one cell type, scored against a random-TF null.

Gene space: the age-anchored pseudotime h5ad holds only ~2,000 HVGs, which drops most hub TFs. By default the
runner rebuilds the same cells from the per-sample processed h5ad files (all genes) and fits CellOracle on
HVGs + this cell type's hub TFs + their SCENIC regulon targets (--gene-set hubs_targets).

Null: after fitting, it simulates knockout and over-expression for --n-null random TFs (present in the base GRN,
the gene space and the old-group model, not a hub) with the same fitted network, and reports each hub's empirical
percentile and p-value against that null for the all-donor and healthy-only reversal cosines.

KO and OE are two readouts of the same linear network, not independent evidence. Each hub gets one pre-specified
test (KO if its regulon activity goes up with age, OE if it goes down) plus a best-of-both test whose null also
takes the better of KO/OE, so choosing the direction afterwards is paid for.
"""

import argparse
import importlib.metadata
from pathlib import Path

import anndata
import celloracle as co
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr


EXPECTED_MODE = {"up_with_age": "knockout", "down_with_age": "overexpression"}
SCORE_KEYS = ["all_donor_reversal_cosine", "healthy_donor_reversal_cosine"]
OUTPUT_SCORE_COLUMNS = [
    "cell_type", "TF", "perturbation", "target_expression",
    "activity_change_all", "direction_activity", "holds_healthy_only",
    "n_old_donors", "n_healthy_old_donors", "all_donor_reversal_cosine", "all_donor_reversal_spearman",
    "healthy_donor_reversal_cosine", "healthy_donor_reversal_spearman",
    "n_genes_scored", "tf_in_hvg_input", "tf_mean_old_expression", "tf_n_old_links",
]
OUTPUT_NULL_COLUMNS = [
    "cell_type", "TF", "perturbation", "target_expression",
    "all_donor_reversal_cosine", "all_donor_reversal_spearman",
    "healthy_donor_reversal_cosine", "healthy_donor_reversal_spearman",
    "n_genes_scored", "tf_in_hvg_input", "tf_mean_old_expression", "tf_n_old_links",
]
OUTPUT_EFFECT_COLUMNS = ["cell_type", "TF", "perturbation", "signature_set", "gene", "mean_shift_old"]


def tag_to_label(tag):
    """GRN file tag -> obs['cell_type'] label (smooth_muscle_cells -> smooth muscle cells)."""
    return tag.replace("_", " ")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", type=Path, required=True, help="Age-anchored pseudotime .h5ad for one cell type")
    parser.add_argument("--cell-type", required=True, help="GRN cell-type tag, e.g. smooth_muscle_cells")
    parser.add_argument("--grn-dir", type=Path, required=True,
                        help="Folder containing hub_tfs.csv and regulons_<tag>.csv")
    parser.add_argument("--output", type=Path, required=True, help="Output folder for this cell type")
    parser.add_argument("--n-jobs", type=int, default=8, help="CellOracle worker processes (default: 8)")
    parser.add_argument("--processed-dir", type=Path, default=Path("output/processed_h5ad"),
                        help="Per-sample Sample_<id>_processed.h5ad files with all genes (default: output/processed_h5ad)")
    parser.add_argument("--gene-set", choices=["hvg", "hubs", "hubs_targets"], default="hubs_targets",
                        help="Genes for the model: input HVGs only (old behaviour), + hub TFs, or + hub TFs and "
                             "their regulon targets (default)")
    parser.add_argument("--max-targets-per-tf", type=int, default=0,
                        help="Cap on regulon targets added per hub TF, keeping the most-expressed (0 = no cap)")
    parser.add_argument("--n-null", type=int, default=100, help="Random non-hub TFs to simulate as the null (default 100)")
    parser.add_argument("--null-seed", type=int, default=0, help="Seed for choosing null TFs")
    parser.add_argument("--exclude-samples", nargs="*", default=[],
                        help="Sample_<id> donors the pseudotime stage excluded; the run stops if any is in the input")
    return parser.parse_args()


def _dense(matrix):
    return matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)


def _healthy_values(values):
    if pd.api.types.is_bool_dtype(values.dtype):
        return values.fillna(False).to_numpy(dtype=bool)
    if pd.api.types.is_numeric_dtype(values.dtype):
        return values.fillna(0).to_numpy() == 1
    return values.astype(str).str.strip().str.lower().isin(
        {"true", "1", "yes", "healthy", "normal"}
    ).to_numpy()


def _clean_symbols(var):
    symbols = var["symbol"].fillna("").astype(str).str.strip().to_numpy()
    valid = np.array([bool(s) and s.lower() != "nan" and not s.upper().startswith("ENSG") for s in symbols])
    return symbols, valid


def _collapse(matrix, symbols, genes):
    """Sum columns that share a symbol and place them in the order of `genes` (missing genes stay zero)."""
    position = {gene: idx for idx, gene in enumerate(genes)}
    keep = np.array([s in position for s in symbols])
    cols = np.array([position[s] for s in symbols[keep]], dtype=int)
    collapse = sparse.csr_matrix(
        (np.ones(len(cols), dtype=np.float32), (np.arange(len(cols)), cols)),
        shape=(len(cols), len(genes)),
    )
    return sparse.csr_matrix(sparse.csr_matrix(matrix)[:, np.flatnonzero(keep)] @ collapse)


def _check_source(source, path, exclude_samples=()):
    required_obs = {"sample", "age", "age_group", "healthy"}
    missing_obs = required_obs - set(source.obs.columns)
    if missing_obs:
        raise ValueError(f"{path} is missing required obs columns: {sorted(missing_obs)}")
    if "counts" not in source.layers:
        raise ValueError(f"{path} has no layers['counts']; refusing to use normalized values as raw counts")
    if "symbol" not in source.var:
        raise ValueError(f"{path} has no var['symbol'] gene-symbol column")
    if "X_umap" not in source.obsm:
        raise ValueError(f"{path} has no obsm['X_umap'] embedding for CellOracle")
    # Guards against a pseudotime input built before a donor was excluded
    excluded = set(source.obs["sample"].astype(str)) & set(exclude_samples)
    if excluded:
        raise ValueError(f"Input includes excluded donor(s): {sorted(excluded)}")


def _read_processed(path):
    """Read only obs, var, X and layers['counts'] from a processed h5ad.

    The files were written by the main environment's newer anndata, whose uns (e.g. uns['log1p']['base'] = None,
    stored as encoding 'null') the older anndata in .venv-celloracle cannot read. uns, obsm and obsp are not needed
    here, so they are skipped. The file is opened read-only and never modified.
    """
    import h5py
    try:
        from anndata.io import read_elem
    except ImportError:
        from anndata.experimental import read_elem
    with h5py.File(path, "r") as handle:
        if "layers" not in handle or "counts" not in handle["layers"]:
            raise ValueError(f"{path} has no layers['counts']")
        obs = read_elem(handle["obs"])
        var = read_elem(handle["var"])
        X = read_elem(handle["X"])
        counts = read_elem(handle["layers"]["counts"])
    ad = anndata.AnnData(X=X, obs=obs, var=var)
    ad.layers["counts"] = counts
    return ad


def processed_expression(source, processed_dir, extra_symbols):
    """Rebuild counts and log-normalized values for the input cells from the all-gene processed files.

    Pseudotime cell names are '<sample id>_<barcode>' and the sample column is 'Sample_<id>'.
    Returns (genes, raw, normalized, n_requested_found).
    """
    obs_names = source.obs_names.astype(str).to_numpy()
    samples = source.obs["sample"].astype(str).to_numpy()
    hvg_symbols, hvg_valid = _clean_symbols(source.var)
    wanted = set(hvg_symbols[hvg_valid]) | set(extra_symbols)

    per_sample = {}
    found = set()
    for sample in pd.unique(samples):
        sid = sample.replace("Sample_", "")
        path = processed_dir / f"{sample}_processed.h5ad"
        if not path.is_file():
            raise FileNotFoundError(f"Missing processed file for {sample}: {path} (needed for --gene-set != hvg)")
        rows = np.flatnonzero(samples == sample)
        prefix = f"{sid}_"
        barcodes = [name[len(prefix):] if name.startswith(prefix) else name for name in obs_names[rows]]
        ad = _read_processed(path)
        index = pd.Index(ad.obs_names.astype(str))
        loc = index.get_indexer(barcodes)
        if (loc < 0).any():
            raise ValueError(f"{(loc < 0).sum()} input cells of {sample} not found in {path} "
                             f"(example: {np.array(barcodes)[loc < 0][:3].tolist()})")
        if "counts" not in ad.layers or "symbol" not in ad.var:
            raise ValueError(f"{path} lacks layers['counts'] or var['symbol']")
        symbols, valid = _clean_symbols(ad.var)
        keep = valid & np.isin(symbols, list(wanted))
        found |= set(symbols[keep])
        per_sample[sample] = (rows, ad.layers["counts"][loc][:, keep], ad.X[loc][:, keep], symbols[keep])
        del ad

    genes = np.array(sorted(found))
    n_cells = len(obs_names)
    raw_blocks, norm_blocks, order = [], [], []
    for sample, (rows, counts, norm, symbols) in per_sample.items():
        raw_blocks.append(_collapse(counts, symbols, genes))
        norm_blocks.append(_collapse(norm, symbols, genes))
        order.append(rows)
    order = np.concatenate(order)
    inverse = np.empty(n_cells, dtype=int)
    inverse[order] = np.arange(n_cells)
    raw = sparse.vstack(raw_blocks).tocsr()[inverse]
    normalized = sparse.vstack(norm_blocks).tocsr()[inverse]

    # Sanity check: the rebuilt HVG counts must match the pseudotime input for the same cells.
    src_genes = np.unique(hvg_symbols[hvg_valid])
    src_raw = _collapse(source.layers["counts"][:, hvg_valid], hvg_symbols[hvg_valid], src_genes)
    shared = np.intersect1d(src_genes, genes)
    a = np.asarray(src_raw[:, np.searchsorted(src_genes, shared)].sum(axis=1)).ravel()
    b = np.asarray(raw[:, np.searchsorted(genes, shared)].sum(axis=1)).ravel()
    agreement = np.corrcoef(a, b)[0, 1] if a.std() > 0 and b.std() > 0 else np.nan
    print(f"[genes] rebuilt from {processed_dir}: per-cell HVG count totals vs input r={agreement:.4f}")
    if not np.isfinite(agreement) or agreement < 0.99:
        raise ValueError("Rebuilt counts do not match the pseudotime input; cell matching is likely wrong")
    return genes, raw, normalized, len(set(extra_symbols) & found)


def load_input(path, processed_dir=None, extra_symbols=(), exclude_samples=()):
    source = anndata.read_h5ad(path)
    _check_source(source, path, exclude_samples)

    obs = source.obs.copy()
    obs["sample"] = source.obs["sample"].astype(str).to_numpy()
    obs["age_group"] = obs["age_group"].astype(str).str.lower()
    if set(obs["age_group"].dropna().unique()) != {"young", "old"}:
        raise ValueError("age_group must contain exactly the 'young' and 'old' groups")
    obs["healthy_for_signature"] = _healthy_values(obs["healthy"])

    symbols, valid = _clean_symbols(source.var)
    if not valid.any():
        raise ValueError("No usable gene symbols remain after excluding missing/Ensembl symbols")
    hvg_genes = set(symbols[valid])
    extra = sorted(set(extra_symbols) - hvg_genes)
    if extra and processed_dir is not None:
        genes, raw, normalized, n_found = processed_expression(source, processed_dir, extra)
        print(f"[genes] {len(hvg_genes)} input HVG symbols + {n_found}/{len(extra)} requested extra genes found")
    else:
        genes = np.unique(symbols[valid])
        raw = _collapse(source.layers["counts"][:, valid], symbols[valid], genes)
        normalized = _collapse(source.X[:, valid], symbols[valid], genes)

    nonzero = np.asarray(raw.sum(axis=0)).ravel() > 0
    genes = genes[nonzero]
    raw = raw[:, nonzero].tocsr()
    normalized = normalized[:, nonzero].tocsr()

    adata = anndata.AnnData(
        X=raw.copy(),
        obs=obs,
        var=pd.DataFrame(index=pd.Index(genes, name="gene_symbol")),
    )
    adata.layers["counts"] = raw.copy()
    adata.obsm["X_umap"] = source.obsm["X_umap"].copy()

    donor_metadata = obs.groupby("sample")[["age", "age_group", "healthy_for_signature"]].nunique(dropna=False)
    if (donor_metadata > 1).any().any():
        raise ValueError("A donor has inconsistent age/group metadata within the input")
    donor_rows = obs[["sample", "age", "age_group", "healthy_for_signature"]].drop_duplicates("sample")
    donor_rows = donor_rows.set_index("sample").sort_index()
    donor_expression = {}
    for sample in donor_rows.index:
        mask = obs["sample"].to_numpy() == sample
        donor_expression[sample] = np.asarray(normalized[mask].mean(axis=0)).ravel()

    return adata, donor_rows, donor_expression, hvg_genes


def hub_gene_request(candidates, grn_dir, tag, gene_set, max_targets):
    """Return (extra symbols, per-TF number of regulon targets requested)."""
    tfs = sorted({str(tf).strip() for tf in candidates["TF"]})
    if gene_set == "hvg":
        return [], {}
    extra = set(tfs)
    n_targets = {}
    if gene_set == "hubs_targets":
        regulon_path = grn_dir / f"regulons_{tag}.csv"
        if not regulon_path.is_file():
            raise FileNotFoundError(f"Missing regulon table for target genes: {regulon_path}")
        regulons = pd.read_csv(regulon_path)
        for tf in tfs:
            targets = []
            for value in regulons.loc[regulons["tf"].astype(str) == tf, "targets"].dropna():
                targets += [t.strip() for t in str(value).split(";") if t.strip()]
            targets = list(dict.fromkeys(targets))
            if max_targets > 0:
                targets = targets[:max_targets]
            n_targets[tf] = len(targets)
            extra |= set(targets)
    return sorted(extra), n_targets


def donor_signatures(donors, donor_expression):
    groups = donors["age_group"].astype(str).str.lower()
    young = groups[groups == "young"].index.tolist()
    old = groups[groups == "old"].index.tolist()
    if not young or not old:
        raise ValueError(f"Need donors in both age groups; found young={len(young)}, old={len(old)}")
    all_signature = (
        np.mean([donor_expression[sample] for sample in young], axis=0)
        - np.mean([donor_expression[sample] for sample in old], axis=0)
    )

    healthy_donors = donors["healthy_for_signature"].astype(bool)
    healthy_young = [sample for sample in young if healthy_donors.loc[sample]]
    healthy_old = [sample for sample in old if healthy_donors.loc[sample]]
    healthy_signature = None
    if healthy_young and healthy_old:
        healthy_signature = (
            np.mean([donor_expression[sample] for sample in healthy_young], axis=0)
            - np.mean([donor_expression[sample] for sample in healthy_old], axis=0)
        )
    return young, old, all_signature, healthy_young, healthy_old, healthy_signature


def correlation_scores(effect, signature):
    valid = np.isfinite(effect) & np.isfinite(signature)
    effect = effect[valid]
    signature = signature[valid]
    cosine = np.nan
    rho = np.nan
    if len(effect) >= 3:
        denominator = np.linalg.norm(effect) * np.linalg.norm(signature)
        if denominator > 0:
            cosine = float(np.dot(effect, signature) / denominator)
        if np.ptp(effect) > 0 and np.ptp(signature) > 0:
            rho = float(spearmanr(effect, signature).statistic)
    return cosine, rho, len(effect)


def empirical(observed, null):
    """Upper-tail empirical p-value (+1 smoothing) and percentile of `observed` within `null`."""
    null = np.asarray(null, dtype=float)
    null = null[np.isfinite(null)]
    if not np.isfinite(observed) or null.size == 0:
        return np.nan, np.nan, 0
    p = (1 + np.sum(null >= observed)) / (null.size + 1)
    percentile = 100.0 * np.mean(null < observed)
    return float(p), float(percentile), int(null.size)


def bh(pvalues):
    p = np.asarray(pvalues, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q = p[ok]
        order = np.argsort(q)
        ranked = q[order] * len(q) / np.arange(1, len(q) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        adjusted = np.empty_like(q)
        adjusted[order] = np.minimum(ranked, 1.0)
        out[ok] = adjusted
    return out


def candidate_vs_null(scores, null_scores, cell_type, ko_oe_corr):
    """One row per hub TF: pre-specified-mode and best-of-both tests against the random-TF null."""
    rows = []
    for tf, group in scores.groupby("TF", sort=False):
        first = group.iloc[0]
        by_mode = group.set_index("perturbation")
        expected = EXPECTED_MODE.get(str(first["direction_activity"]))
        row = {
            "cell_type": cell_type, "TF": tf,
            "direction_activity": first["direction_activity"],
            "holds_healthy_only": first["holds_healthy_only"],
            "expected_mode": expected,
            "modes_simulated": ";".join(by_mode.index),
            "ko_oe_effect_correlation": ko_oe_corr.get(tf, np.nan),
            "tf_in_hvg_input": first["tf_in_hvg_input"],
        }
        for key in SCORE_KEYS:
            short = "all" if key.startswith("all") else "healthy"
            # Pre-specified direction from the GRN activity change
            if expected in by_mode.index:
                observed = float(by_mode.loc[expected, key])
                null = null_scores.loc[null_scores["perturbation"] == expected, key]
                p, pct, n = empirical(observed, null)
            else:
                observed, p, pct, n = np.nan, np.nan, np.nan, 0
            row.update({f"{short}_expected_cosine": observed, f"{short}_expected_null_percentile": pct,
                        f"{short}_expected_empirical_p": p, f"{short}_n_null": n})
            # Best of KO/OE, against a null that also takes the best of KO/OE per random TF
            best_mode = by_mode[key].idxmax() if by_mode[key].notna().any() else None
            best = float(by_mode[key].max()) if best_mode is not None else np.nan
            null_best = null_scores.pivot_table(index="TF", columns="perturbation", values=key).max(axis=1)
            p, pct, _ = empirical(best, null_best)
            row.update({f"{short}_best_mode": best_mode, f"{short}_best_cosine": best,
                        f"{short}_best_null_percentile": pct, f"{short}_best_empirical_p": p})
        rows.append(row)
    table = pd.DataFrame(rows)
    if not table.empty:
        for short in ("all", "healthy"):
            table[f"{short}_expected_bh_within_type"] = bh(table[f"{short}_expected_empirical_p"])
    return table


def plot_null(scores, null_scores, cell_type, path):
    modes = ["knockout", "overexpression"]
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharey="row")
    for i, key in enumerate(SCORE_KEYS):
        for j, mode in enumerate(modes):
            ax = axes[i, j]
            null = null_scores.loc[null_scores["perturbation"] == mode, key].dropna()
            if len(null):
                ax.hist(null, bins=25, color="#c9ccd1", edgecolor="white", label=f"random TFs (n={len(null)})")
            cand = scores[scores["perturbation"] == mode].dropna(subset=[key])
            for k, (_, r) in enumerate(cand.iterrows()):
                expected = EXPECTED_MODE.get(str(r["direction_activity"])) == mode
                ax.axvline(r[key], color="#d1495b" if expected else "#2e86ab", lw=1.6,
                           ls="-" if expected else "--")
                ax.text(r[key], ax.get_ylim()[1] * (0.92 - 0.07 * (k % 6)), f" {r['TF']}", fontsize=7,
                        color="#d1495b" if expected else "#2e86ab")
            ax.axvline(0, color="black", lw=0.6)
            ax.set_title(f"{mode} | {'all donors' if i == 0 else 'healthy donors'}", fontsize=9)
            ax.set_xlabel("reversal cosine (predicted shift vs young - old)")
            if j == 0:
                ax.set_ylabel("random TFs")
            if len(null):
                ax.legend(fontsize=7, loc="upper left")
    fig.suptitle(f"{cell_type}: hub TFs vs random-TF null (solid red = pre-specified mode)\n"
                 "Exploratory CellOracle predictions, not significance of a biological effect", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def write_empty(args, tag, cell_type, skipped, summary):
    pd.DataFrame(columns=OUTPUT_SCORE_COLUMNS).to_csv(args.output / f"perturbation_scores_{tag}.csv", index=False)
    pd.DataFrame(columns=OUTPUT_NULL_COLUMNS).to_csv(args.output / f"perturbation_null_scores_{tag}.csv", index=False)
    pd.DataFrame(columns=OUTPUT_EFFECT_COLUMNS).to_csv(args.output / f"perturbation_gene_effects_{tag}.csv", index=False)
    pd.DataFrame(columns=["cell_type", "TF"]).to_csv(args.output / f"perturbation_vs_null_{tag}.csv", index=False)
    pd.DataFrame(skipped, columns=["TF", "reason"]).to_csv(
        args.output / f"perturbation_skipped_candidates_{tag}.csv", index=False)
    pd.DataFrame([summary]).to_csv(args.output / f"celloracle_fit_summary_{tag}.csv", index=False)
    print(f"[skip] no usable hub TF candidates for {cell_type}")


def main():
    args = parse_args()
    if args.n_jobs < 1:
        raise ValueError("--n-jobs must be at least 1")
    args.output.mkdir(parents=True, exist_ok=True)
    tag = args.cell_type
    cell_type = tag_to_label(tag)
    if args.input.name != f"pseudotime_{tag}.h5ad":
        print(f"[input] using {args.input} for requested tag {tag}")

    hubs_path = args.grn_dir / "hub_tfs.csv"
    if not hubs_path.is_file():
        raise FileNotFoundError(f"Missing GRN hub table: {hubs_path}")
    hubs = pd.read_csv(hubs_path)
    required_hub_columns = {"TF", "cell_types", "activity_change_all", "direction_activity", "holds_healthy_only"}
    missing_hub_columns = required_hub_columns - set(hubs.columns)
    if missing_hub_columns:
        raise ValueError(f"{hubs_path} is missing required columns: {sorted(missing_hub_columns)}")
    candidates = hubs[hubs["cell_types"].astype(str).str.strip() == cell_type].drop_duplicates("TF")
    if candidates.empty:
        raise ValueError(f"No hub TF candidates in {hubs_path} for cell type '{cell_type}'")

    extra, n_targets_requested = hub_gene_request(
        candidates, args.grn_dir, tag, args.gene_set, args.max_targets_per_tf)
    adata, donors, donor_expression, hvg_genes = load_input(
        args.input, None if args.gene_set == "hvg" else args.processed_dir, extra, args.exclude_samples)
    young, old, all_signature, healthy_young, healthy_old, healthy_signature = donor_signatures(
        donors, donor_expression)
    genes = adata.var_names.astype(str).to_numpy()
    gene_index = {gene: idx for idx, gene in enumerate(genes)}

    print(f"[input] {args.input}: {adata.n_obs} cells x {adata.n_vars} symbol genes (gene set: {args.gene_set})")
    print(f"[donors] young={len(young)} {young}; old={len(old)} {old}; "
          f"healthy young/old={len(healthy_young)}/{len(healthy_old)}")
    print(f"[GRN] {hubs_path}: {len(candidates)} candidate(s) for {cell_type}")

    base_grn = co.data.load_human_promoter_base_GRN()
    base_tf_columns = {str(column) for column in base_grn.columns}
    skipped = []
    usable = []
    for _, row in candidates.iterrows():
        tf = str(row["TF"]).strip()
        if tf not in gene_index:
            skipped.append({"TF": tf, "reason": "TF symbol absent from expression matrix (also after adding all-gene data)"})
        elif tf not in base_tf_columns:
            skipped.append({"TF": tf, "reason": "TF absent from CellOracle human promoter base GRN"})
        else:
            usable.append(row)

    summary = {
        "cell_type": cell_type,
        "input": str(args.input),
        "gene_set": args.gene_set,
        "processed_dir": "" if args.gene_set == "hvg" else str(args.processed_dir),
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "n_input_hvg_symbols": len(hvg_genes),
        "n_extra_genes_requested": len(extra),
        "n_extra_genes_added": int(len(set(genes) - hvg_genes)),
        "regulon_targets_requested_per_tf": ";".join(f"{k}:{v}" for k, v in n_targets_requested.items()),
        "n_young_donors": len(young),
        "n_old_donors": len(old),
        "n_healthy_young_donors": len(healthy_young),
        "n_healthy_old_donors": len(healthy_old),
        "n_hub_candidates": len(candidates),
        "n_simulated_candidates": 0,
        "n_perturbations": 0,
        "n_skipped_candidates": len(skipped),
        "n_null_requested": args.n_null,
        "n_null_tfs": 0,
        "null_seed": args.null_seed,
        "n_pcs": None, "knn_k": None, "knn_b_sight": None, "knn_b_maxl": None,
        "n_jobs": args.n_jobs,
        "grn_alpha": 10,
        "bagging_number": 20,
        "n_propagation": 3,
        "base_grn": "hg19_gimmemotifsv5_fpr2 human promoter GRN",
        "celloracle_version": importlib.metadata.version("celloracle"),
        "network_fitted": False,
    }
    if not usable:
        write_empty(args, tag, cell_type, skipped, summary)
        return

    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(adata=adata, cluster_column_name="age_group", embedding_name="X_umap")
    oracle.import_TF_data(TF_info_matrix=base_grn)
    n_pcs = min(50, adata.n_obs - 1, adata.n_vars - 1)
    oracle.perform_PCA(n_components=n_pcs)
    k = min(30, adata.n_obs - 1)
    b_sight = min(200, adata.n_obs - 1)
    b_maxl = min(150, b_sight - 1)
    oracle.knn_imputation(n_pca_dims=n_pcs, k=k, balanced=True, b_sight=b_sight, b_maxl=b_maxl, n_jobs=args.n_jobs)
    links = oracle.get_links(cluster_name_for_GRN_unit="age_group", alpha=10, bagging_number=20, n_jobs=args.n_jobs)
    links.filter_links()
    oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
    oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=True)
    summary.update({"n_pcs": n_pcs, "knn_k": k, "knn_b_sight": b_sight, "knn_b_maxl": b_maxl, "network_fitted": True})

    old_filtered = links.filtered_links.get("old")
    old_links = pd.Series(dtype=int)
    if old_filtered is not None and "source" in old_filtered.columns:
        old_links = old_filtered["source"].astype(str).value_counts()
    old_model_tfs = set(old_links.index)

    imputed = _dense(oracle.adata.layers["imputed_count"])
    obs = oracle.adata.obs
    sample_values = obs["sample"].astype(str).to_numpy()
    group_values = obs["age_group"].astype(str).str.lower().to_numpy()
    old_cells = group_values == "old"
    old_masks = {sample: (sample_values == sample) & old_cells for sample in old}

    def perturbation_plan(tf):
        old_tf_values = imputed[old_cells, gene_index[tf]]
        positive_values = old_tf_values[old_tf_values > 0]
        plan = [("knockout", 0.0)]
        if positive_values.size:
            max_value = float(np.max(old_tf_values))
            oe_value = min(max(1.5 * float(np.quantile(positive_values, 0.95)), 1.1 * max_value), 2.0 * max_value)
            plan.append(("overexpression", oe_value))
        return plan, float(np.mean(old_tf_values))

    def simulate(tf, perturbation, target_expression):
        oracle.simulate_shift(perturb_condition={tf: target_expression}, n_propagation=3, ignore_warning=True)
        simulated = _dense(oracle.adata.layers["simulated_count"])
        donor_effects = {s: np.mean(simulated[m] - imputed[m], axis=0) for s, m in old_masks.items() if m.any()}
        effect = np.mean(list(donor_effects.values()), axis=0)
        all_cos, all_rho, n_scored = correlation_scores(effect, all_signature)
        h_cos = h_rho = np.nan
        healthy_effect = None
        healthy_effects = []
        if healthy_signature is not None:
            healthy_effects = [donor_effects[s] for s in healthy_old if s in donor_effects]
            if healthy_effects:
                healthy_effect = np.mean(healthy_effects, axis=0)
                h_cos, h_rho, _ = correlation_scores(healthy_effect, healthy_signature)
        result = {
            "target_expression": target_expression,
            "n_old_donors": len(donor_effects), "n_healthy_old_donors": len(healthy_effects),
            "all_donor_reversal_cosine": all_cos, "all_donor_reversal_spearman": all_rho,
            "healthy_donor_reversal_cosine": h_cos, "healthy_donor_reversal_spearman": h_rho,
            "n_genes_scored": n_scored,
        }
        return result, effect, healthy_effect

    scores_path = args.output / f"perturbation_scores_{tag}.csv"
    null_path = args.output / f"perturbation_null_scores_{tag}.csv"
    effects_path = args.output / f"perturbation_gene_effects_{tag}.csv"
    skipped_path = args.output / f"perturbation_skipped_candidates_{tag}.csv"
    pd.DataFrame(columns=OUTPUT_SCORE_COLUMNS).to_csv(scores_path, index=False)
    pd.DataFrame(columns=OUTPUT_EFFECT_COLUMNS).to_csv(effects_path, index=False)

    # ---- hub candidates
    score_rows = []
    ko_oe_corr = {}
    for row in usable:
        tf = str(row["TF"]).strip()
        if tf not in old_model_tfs:
            skipped.append({"TF": tf, "reason": "no filtered TF links in the old age-group model"})
            continue
        plan, mean_old = perturbation_plan(tf)
        if len(plan) == 1:
            skipped.append({"TF": tf, "reason": "no positive imputed expression in old cells; overexpression omitted"})
        effects_by_mode = {}
        for perturbation, target_expression in plan:
            result, effect, healthy_effect = simulate(tf, perturbation, target_expression)
            effects_by_mode[perturbation] = effect
            score_rows.append({
                "cell_type": cell_type, "TF": tf, "perturbation": perturbation,
                "activity_change_all": row["activity_change_all"],
                "direction_activity": row["direction_activity"],
                "holds_healthy_only": row["holds_healthy_only"],
                "tf_in_hvg_input": tf in hvg_genes,
                "tf_mean_old_expression": mean_old,
                "tf_n_old_links": int(old_links.get(tf, 0)),
                **result,
            })
            pd.DataFrame(score_rows, columns=OUTPUT_SCORE_COLUMNS).to_csv(scores_path, index=False)
            frames = [pd.DataFrame({"cell_type": cell_type, "TF": tf, "perturbation": perturbation,
                                    "signature_set": "all_donors", "gene": genes, "mean_shift_old": effect})]
            if healthy_effect is not None:
                frames.append(pd.DataFrame({"cell_type": cell_type, "TF": tf, "perturbation": perturbation,
                                            "signature_set": "healthy_donors", "gene": genes,
                                            "mean_shift_old": healthy_effect}))
            pd.concat(frames, ignore_index=True)[OUTPUT_EFFECT_COLUMNS].to_csv(
                effects_path, mode="a", header=False, index=False)
            print(f"[simulation] {tf} {perturbation}: cosine={result['all_donor_reversal_cosine']:.4f}, "
                  f"Spearman={result['all_donor_reversal_spearman']:.4f}")
        if {"knockout", "overexpression"} <= set(effects_by_mode):
            ko, oe = effects_by_mode["knockout"], effects_by_mode["overexpression"]
            if np.std(ko) > 0 and np.std(oe) > 0:
                ko_oe_corr[tf] = float(np.corrcoef(ko, oe)[0, 1])

    # ---- random-TF null with the same fitted network
    candidate_tfs = {str(tf).strip() for tf in candidates["TF"]}
    pool = sorted(tf for tf in old_model_tfs
                  if tf in gene_index and tf in base_tf_columns and tf not in candidate_tfs)
    rng = np.random.default_rng(args.null_seed)
    null_tfs = list(rng.choice(pool, size=min(args.n_null, len(pool)), replace=False)) if pool else []
    print(f"[null] {len(null_tfs)} random TFs from a pool of {len(pool)} non-hub TFs with old-model links")
    if len(null_tfs) < args.n_null:
        print(f"[null] WARNING: requested {args.n_null} but only {len(pool)} eligible TFs")
    null_rows = []
    for idx, tf in enumerate(null_tfs, 1):
        plan, mean_old = perturbation_plan(tf)
        for perturbation, target_expression in plan:
            result, _, _ = simulate(tf, perturbation, target_expression)
            null_rows.append({"cell_type": cell_type, "TF": tf, "perturbation": perturbation,
                              "tf_in_hvg_input": tf in hvg_genes, "tf_mean_old_expression": mean_old,
                              "tf_n_old_links": int(old_links.get(tf, 0)), **result})
        if idx % 10 == 0 or idx == len(null_tfs):
            pd.DataFrame(null_rows, columns=OUTPUT_NULL_COLUMNS).to_csv(null_path, index=False)
            print(f"[null] {idx}/{len(null_tfs)} done")
    null_scores = pd.DataFrame(null_rows, columns=OUTPUT_NULL_COLUMNS)
    null_scores.to_csv(null_path, index=False)

    scores = pd.DataFrame(score_rows, columns=OUTPUT_SCORE_COLUMNS)
    vs_null = candidate_vs_null(scores, null_scores, cell_type, ko_oe_corr)
    vs_null.to_csv(args.output / f"perturbation_vs_null_{tag}.csv", index=False)
    if not scores.empty:
        plot_null(scores, null_scores, cell_type, args.output / f"perturbation_null_{tag}.png")

    pd.DataFrame(skipped, columns=["TF", "reason"]).to_csv(skipped_path, index=False)
    summary.update({
        "n_simulated_candidates": int(scores["TF"].nunique()),
        "n_perturbations": len(scores),
        "n_skipped_candidates": len(skipped),
        "n_null_tfs": len(null_tfs),
        "n_null_pool": len(pool),
    })
    pd.DataFrame([summary]).to_csv(args.output / f"celloracle_fit_summary_{tag}.csv", index=False)
    print(f"[done] scores: {scores_path}")
    print(f"[done] null scores: {null_path}")
    print(f"[done] hub vs null: {args.output / f'perturbation_vs_null_{tag}.csv'}")
    print(f"[done] gene shifts: {effects_path}")
    print(f"[done] skipped candidates: {skipped_path}")


if __name__ == "__main__":
    main()
