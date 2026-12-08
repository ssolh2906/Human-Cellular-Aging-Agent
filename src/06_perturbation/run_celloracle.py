# HH
"""Fit CellOracle networks and simulate hub-TF perturbations for one cell type."""

import argparse
import importlib.metadata
from pathlib import Path

import anndata
import celloracle as co
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr


CELL_TYPES = {
    "cardiomyocytes": "cardiomyocytes",
    "endocardial_cells": "endocardial cells",
    "endothelial_cells": "endothelial cells",
    "fibroblasts": "fibroblasts",
    "macrophages": "macrophages",
    "pericytes": "pericytes",
}
EXCLUDED_SAMPLES = {"Sample_1941"}
OUTPUT_SCORE_COLUMNS = [
    "cell_type", "TF", "perturbation", "target_expression",
    "activity_change_all", "direction_activity", "holds_healthy_only",
    "n_old_donors", "n_healthy_old_donors", "all_donor_reversal_cosine", "all_donor_reversal_spearman",
    "healthy_donor_reversal_cosine", "healthy_donor_reversal_spearman",
    "n_genes_scored",
]
OUTPUT_EFFECT_COLUMNS = ["cell_type", "TF", "perturbation", "signature_set", "gene", "mean_shift_old"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Age-anchored pseudotime .h5ad for one cell type")
    parser.add_argument("--cell-type", choices=CELL_TYPES, required=True, help="GRN cell-type tag")
    parser.add_argument("--grn-dir", type=Path, required=True, help="Folder containing hub_tfs.csv")
    parser.add_argument("--output", type=Path, required=True, help="Output folder for this cell type")
    parser.add_argument("--n-jobs", type=int, default=8, help="CellOracle worker processes (default: 8)")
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


def load_input(path):
    source = anndata.read_h5ad(path)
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

    sample_names = source.obs["sample"].astype(str)
    excluded = set(sample_names) & EXCLUDED_SAMPLES
    if excluded:
        raise ValueError(f"Input includes excluded 9-year-old donor(s): {sorted(excluded)}")

    obs = source.obs.copy()
    obs["sample"] = sample_names.to_numpy()
    obs["age_group"] = obs["age_group"].astype(str).str.lower()
    if set(obs["age_group"].dropna().unique()) != {"young", "old"}:
        raise ValueError("age_group must contain exactly the 'young' and 'old' groups")
    obs["healthy_for_signature"] = _healthy_values(obs["healthy"])

    symbols = source.var["symbol"].fillna("").astype(str).str.strip().to_numpy()
    valid = np.array([bool(symbol) and not symbol.upper().startswith("ENSG") for symbol in symbols])
    if not valid.any():
        raise ValueError("No usable gene symbols remain after excluding missing/Ensembl symbols")
    raw = sparse.csr_matrix(source.layers["counts"][:, valid])
    normalized = sparse.csr_matrix(source.X[:, valid])
    symbols = symbols[valid]
    genes, inverse = np.unique(symbols, return_inverse=True)
    collapse = sparse.csr_matrix(
        (np.ones(len(inverse), dtype=np.float32), (np.arange(len(inverse)), inverse)),
        shape=(len(inverse), len(genes)),
    )
    raw = raw @ collapse
    normalized = normalized @ collapse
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

    return adata, donor_rows, donor_expression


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


def main():
    args = parse_args()
    if args.n_jobs < 1:
        raise ValueError("--n-jobs must be at least 1")
    args.output.mkdir(parents=True, exist_ok=True)

    adata, donors, donor_expression = load_input(args.input)
    tag = args.cell_type
    cell_type = CELL_TYPES[tag]
    if args.input.name != f"pseudotime_{tag}.h5ad":
        print(f"[input] using {args.input} for requested tag {tag}")
    young, old, all_signature, healthy_young, healthy_old, healthy_signature = donor_signatures(
        donors, donor_expression
    )
    genes = adata.var_names.astype(str).to_numpy()
    gene_index = {gene: idx for idx, gene in enumerate(genes)}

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

    print(f"[input] {args.input}: {adata.n_obs} cells x {adata.n_vars} symbol genes")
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
            skipped.append({"TF": tf, "reason": "TF symbol absent from input expression matrix"})
        elif tf not in base_tf_columns:
            skipped.append({"TF": tf, "reason": "TF absent from CellOracle human promoter base GRN"})
        else:
            usable.append(row)

    if not usable:
        pd.DataFrame(columns=OUTPUT_SCORE_COLUMNS).to_csv(
            args.output / f"perturbation_scores_{tag}.csv", index=False
        )
        pd.DataFrame(columns=OUTPUT_EFFECT_COLUMNS).to_csv(
            args.output / f"perturbation_gene_effects_{tag}.csv", index=False
        )
        pd.DataFrame(skipped, columns=["TF", "reason"]).to_csv(
            args.output / f"perturbation_skipped_candidates_{tag}.csv", index=False
        )
        summary = pd.DataFrame([{
            "cell_type": cell_type,
            "input": str(args.input),
            "n_cells": adata.n_obs,
            "n_genes": adata.n_vars,
            "n_young_donors": len(young),
            "n_old_donors": len(old),
            "n_healthy_young_donors": len(healthy_young),
            "n_healthy_old_donors": len(healthy_old),
            "n_hub_candidates": len(candidates),
            "n_simulated_candidates": 0,
            "n_perturbations": 0,
            "n_skipped_candidates": len(skipped),
            "n_pcs": None,
            "knn_k": None,
            "knn_b_sight": None,
            "knn_b_maxl": None,
            "n_jobs": args.n_jobs,
            "grn_alpha": 10,
            "bagging_number": 20,
            "n_propagation": 3,
            "base_grn": "hg19_gimmemotifsv5_fpr2 human promoter GRN",
            "celloracle_version": importlib.metadata.version("celloracle"),
            "network_fitted": False,
        }])
        summary.to_csv(args.output / f"celloracle_fit_summary_{tag}.csv", index=False)
        print(f"[skip] no usable hub TF candidates for {cell_type}; reasons saved to "
              f"{args.output / f'perturbation_skipped_candidates_{tag}.csv'}")
        return

    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(
        adata=adata,
        cluster_column_name="age_group",
        embedding_name="X_umap",
    )
    oracle.import_TF_data(TF_info_matrix=base_grn)
    n_pcs = min(50, adata.n_obs - 1, adata.n_vars - 1)
    oracle.perform_PCA(n_components=n_pcs)
    k = min(30, adata.n_obs - 1)
    b_sight = min(200, adata.n_obs - 1)
    b_maxl = min(150, b_sight - 1)
    oracle.knn_imputation(
        n_pca_dims=n_pcs,
        k=k,
        balanced=True,
        b_sight=b_sight,
        b_maxl=b_maxl,
        n_jobs=args.n_jobs,
    )
    links = oracle.get_links(
        cluster_name_for_GRN_unit="age_group",
        alpha=10,
        bagging_number=20,
        n_jobs=args.n_jobs,
    )
    links.filter_links()
    oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
    oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=True)

    old_filtered = links.filtered_links.get("old")
    old_model_tfs = set()
    if old_filtered is not None and "source" in old_filtered.columns:
        old_model_tfs = set(old_filtered["source"].astype(str))

    imputed = _dense(oracle.adata.layers["imputed_count"])
    obs = oracle.adata.obs
    sample_values = obs["sample"].astype(str).to_numpy()
    group_values = obs["age_group"].astype(str).str.lower().to_numpy()
    old_masks = {
        sample: (sample_values == sample) & (group_values == "old")
        for sample in old
    }

    scores_path = args.output / f"perturbation_scores_{tag}.csv"
    effects_path = args.output / f"perturbation_gene_effects_{tag}.csv"
    skipped_path = args.output / f"perturbation_skipped_candidates_{tag}.csv"
    pd.DataFrame(columns=OUTPUT_SCORE_COLUMNS).to_csv(scores_path, index=False)
    pd.DataFrame(columns=OUTPUT_EFFECT_COLUMNS).to_csv(effects_path, index=False)
    score_rows = []
    for row in usable:
        tf = str(row["TF"]).strip()
        if tf not in old_model_tfs:
            skipped.append({"TF": tf, "reason": "no filtered TF links in the old age-group model"})
            continue

        tf_values = imputed[:, gene_index[tf]]
        old_tf_values = tf_values[group_values == "old"]
        positive_values = old_tf_values[old_tf_values > 0]
        perturbations = [("knockout", 0.0)]
        if positive_values.size:
            max_value = float(np.max(old_tf_values))
            oe_value = min(
                max(1.5 * float(np.quantile(positive_values, 0.95)), 1.1 * max_value),
                2.0 * max_value,
            )
            perturbations.append(("overexpression", oe_value))
        else:
            skipped.append({"TF": tf, "reason": "no positive imputed expression in old cells; overexpression omitted"})

        for perturbation, target_expression in perturbations:
            oracle.simulate_shift(
                perturb_condition={tf: target_expression},
                n_propagation=3,
                ignore_warning=True,
            )
            simulated = _dense(oracle.adata.layers["simulated_count"])
            donor_effects = {}
            for sample, mask in old_masks.items():
                if mask.any():
                    donor_effects[sample] = np.mean(simulated[mask] - imputed[mask], axis=0)
            effect = np.mean(list(donor_effects.values()), axis=0)
            all_cosine, all_rho, n_scored = correlation_scores(effect, all_signature)
            healthy_cosine = healthy_rho = np.nan
            healthy_effect = None
            healthy_effects = []
            if healthy_signature is not None:
                healthy_effects = [donor_effects[sample] for sample in healthy_old if sample in donor_effects]
                if healthy_effects:
                    healthy_effect = np.mean(healthy_effects, axis=0)
                    healthy_cosine, healthy_rho, _ = correlation_scores(healthy_effect, healthy_signature)

            score_rows.append({
                "cell_type": cell_type,
                "TF": tf,
                "perturbation": perturbation,
                "target_expression": target_expression,
                "activity_change_all": row["activity_change_all"],
                "direction_activity": row["direction_activity"],
                "holds_healthy_only": row["holds_healthy_only"],
                "n_old_donors": len(donor_effects),
                "n_healthy_old_donors": len(healthy_effects),
                "all_donor_reversal_cosine": all_cosine,
                "all_donor_reversal_spearman": all_rho,
                "healthy_donor_reversal_cosine": healthy_cosine,
                "healthy_donor_reversal_spearman": healthy_rho,
                "n_genes_scored": n_scored,
            })
            pd.DataFrame(score_rows, columns=OUTPUT_SCORE_COLUMNS).to_csv(scores_path, index=False)
            effects_to_save = pd.DataFrame({
                "cell_type": cell_type,
                "TF": tf,
                "perturbation": perturbation,
                "signature_set": "all_donors",
                "gene": genes,
                "mean_shift_old": effect,
            }, columns=OUTPUT_EFFECT_COLUMNS)
            if healthy_effect is not None:
                effects_to_save = pd.concat([effects_to_save, pd.DataFrame({
                    "cell_type": cell_type,
                    "TF": tf,
                    "perturbation": perturbation,
                    "signature_set": "healthy_donors",
                    "gene": genes,
                    "mean_shift_old": healthy_effect,
                }, columns=OUTPUT_EFFECT_COLUMNS)], ignore_index=True)
            effects_to_save.to_csv(effects_path, mode="a", header=False, index=False)
            print(f"[simulation] {tf} {perturbation}: cosine={all_cosine:.4f}, Spearman={all_rho:.4f}")

    pd.DataFrame(skipped, columns=["TF", "reason"]).to_csv(skipped_path, index=False)
    summary = pd.DataFrame([{
        "cell_type": cell_type,
        "input": str(args.input),
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "n_young_donors": len(young),
        "n_old_donors": len(old),
        "n_healthy_young_donors": len(healthy_young),
        "n_healthy_old_donors": len(healthy_old),
        "n_hub_candidates": len(candidates),
        "n_simulated_candidates": len({row["TF"] for row in score_rows}),
        "n_perturbations": len(score_rows),
        "n_skipped_candidates": len(skipped),
        "n_pcs": n_pcs,
        "knn_k": k,
        "knn_b_sight": b_sight,
        "knn_b_maxl": b_maxl,
        "n_jobs": args.n_jobs,
        "grn_alpha": 10,
        "bagging_number": 20,
        "n_propagation": 3,
        "base_grn": "hg19_gimmemotifsv5_fpr2 human promoter GRN",
        "celloracle_version": importlib.metadata.version("celloracle"),
        "network_fitted": True,
    }])
    summary.to_csv(args.output / f"celloracle_fit_summary_{tag}.csv", index=False)
    print(f"[done] scores: {scores_path}")
    print(f"[done] gene shifts: {effects_path}")
    print(f"[done] skipped candidates: {skipped_path}")


if __name__ == "__main__":
    main()
