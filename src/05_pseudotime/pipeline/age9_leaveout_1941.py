#HH
"""Leave-one-out sensitivity analysis for the 9-year-old heart donor (Sample_1941).

Run from the repository root with .venv/bin/python. Existing full-cohort outputs are
read-only; all sensitivity outputs go to a new analysis_results directory.
"""
import itertools
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import anndata as an
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

EXCLUDED = 1941
OUT = Path(os.environ.get(
    "AGE9_OUT", "analysis_results/age9_leaveout_1941_20261207"
))
DE = Path("analysis_results/de_markers_20261206_162541")
GRN = Path("analysis_results/grn_20261206_163454")
PT_FULL = Path("analysis_results/pseudotime_20261207_113513")
PALANTIR = Path("src/05_pseudotime/run_palantir.py")
CT = {
    "cardiomyocytes": "cardiomyocytes",
    "endocardial_cells": "endocardial cells",
    "endothelial_cells": "endothelial cells",
    "fibroblasts": "fibroblasts",
    "macrophages": "macrophages",
    "pericytes": "pericytes",
}
SEED = 0
MIN_CAP = 200
N_HVG = 2000


def bh(values):
    values = np.asarray(values, dtype=float)
    adjusted = np.full(values.shape, np.nan)
    valid = np.isfinite(values)
    if valid.any():
        adjusted[valid] = multipletests(values[valid], method="fdr_bh")[1]
    return adjusted


def perm_spearman(x, y, rng, nperm=100_000):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    rho = float(stats.spearmanr(x, y).statistic)
    if len(x) <= 8:
        permuted = np.fromiter(
            (stats.spearmanr(x, p).statistic for p in itertools.permutations(y)),
            dtype=float,
        )
        return rho, float((np.abs(permuted) >= abs(rho) - 1e-12).mean()), "exact"
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    permutations = np.array([rng.permutation(ry) for _ in range(nperm)])
    pc = permutations - permutations.mean(axis=1, keepdims=True)
    xc = rx - rx.mean()
    denom = np.sqrt((pc**2).sum(axis=1) * (xc**2).sum())
    values = (pc @ xc) / denom
    p = ((np.abs(values) >= abs(rho) - 1e-12).sum() + 1) / (nperm + 1)
    return rho, float(p), f"permutation_{nperm}"


def load_metadata():
    meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
    meta = meta[meta.tissue == "heart"].copy()
    meta["sid"] = meta.sample_id.astype(int)
    meta["age"] = meta.age.astype(float)
    return meta, meta.set_index("sid")


def load_celltype_flags():
    labels = pd.read_csv(DE / "celltype_labels.csv")
    labels["sid"] = labels["sample"].str.replace("Sample_", "", regex=False).astype(int)
    return labels.set_index(["sid", "bubble"])["flag"]


def build_inputs(meta, meta_by_sid, flags):
    counts_by_type = {name: [] for name in set(CT.values())}
    sizes = {name: {} for name in set(CT.values())}
    age_groups = {}

    for sid in meta.sid:
        a = sc.read_h5ad(f"output/processed_h5ad/Sample_{sid}_processed.h5ad")
        age_groups[sid] = str(a.obs["age_group"].iloc[0])
        for cell_type in counts_by_type:
            mask = a.obs["cell_type"].astype(str).eq(cell_type).to_numpy()
            sizes[cell_type][sid] = int(mask.sum())
            if mask.sum() < 20:
                continue
            counts_by_type[cell_type].append(pd.Series(
                np.asarray(a.layers["counts"][mask].sum(axis=0)).ravel(),
                index=a.var_names,
                name=sid,
            ))
        del a

    for sid, group in age_groups.items():
        meta_by_sid.loc[sid, "age_group"] = group

    out_dir = OUT / "palantir_input"
    out_dir.mkdir(parents=True, exist_ok=True)
    cell_counts = pd.DataFrame.from_dict(sizes, orient="index").fillna(0)
    caps = {}
    rngs = {}
    for tag, cell_type in CT.items():
        n = cell_counts.loc[cell_type]
        n = n[n > 0]
        caps[tag] = int(max(MIN_CAP, np.percentile(n.values, 25)))
        rngs[tag] = np.random.default_rng(SEED)

    labels_by_bubble = flags
    pooled = {tag: [] for tag in CT}
    for sid in meta.sid:
        a = sc.read_h5ad(f"output/processed_h5ad/Sample_{sid}_processed.h5ad")
        a.obs["cell_type_flag"] = [
            labels_by_bubble.get((sid, int(leiden)), np.nan)
            for leiden in a.obs.leiden.astype(str)
        ]
        a.obs["cell_type_flag"] = a.obs.cell_type_flag.fillna("").astype(str).values
        donor = meta_by_sid.loc[sid]
        for tag, cell_type in CT.items():
            sub = a[a.obs.cell_type == cell_type]
            if sub.n_obs == 0:
                continue
            pick = np.sort(rngs[tag].choice(
                sub.n_obs, min(caps[tag], sub.n_obs), replace=False
            ))
            sampled = sub[pick].copy()
            sampled = sampled[sampled.obs.cell_type_flag == ""].copy()
            sampled.obs_names = [f"{sid}_{barcode}" for barcode in sampled.obs_names]
            if sid == EXCLUDED:
                continue
            sampled.obs["sample"] = f"Sample_{sid}"
            sampled.obs["age"] = donor.age
            sampled.obs["sex"] = donor.sex
            sampled.obs["disease_status"] = donor.disease_status
            sampled.obs["healthy"] = donor.disease_status == "normal"
            pooled[tag].append(sampled)
        del a

    summary = []
    for tag, cell_type in CT.items():
        adata = an.concat(pooled[tag], join="inner", merge="first")
        adata.obs = pd.concat([part.obs for part in pooled[tag]])
        adata.var = pooled[tag][0].var.loc[adata.var_names]
        sex_linked = pd.Series((
            adata.var.symbol.astype(str).isin(["XIST", "TSIX"])
            | adata.var.chrom.astype(str).isin(["Y", "chrY"])
        ).to_numpy(), index=adata.var_names)
        sc.pp.filter_genes(adata, min_cells=10)
        sex_linked = sex_linked.reindex(
            adata.var_names, fill_value=False
        ).to_numpy()
        non_sex = adata[:, ~sex_linked].copy()
        sc.pp.highly_variable_genes(non_sex, flavor="seurat", n_top_genes=N_HVG)
        hvg = non_sex[:, non_sex.var.highly_variable].copy()
        hvg.obs = hvg.obs.rename(
            columns={"pct_counts_is_mt": "pct_counts_mt"}
        )[[
            "sample", "age", "sex", "disease_status", "healthy", "age_group",
            "total_counts", "pct_counts_mt",
        ]].copy()
        scaled = hvg.copy()
        sc.pp.scale(scaled, max_value=10)
        sc.tl.pca(scaled, n_comps=50, random_state=SEED)
        variance = scaled.uns["pca"]["variance_ratio"]
        n_pcs = int(np.clip((variance > 2 * variance[30:].mean()).sum(), 10, 40))
        hvg.obsm["X_pca"] = scaled.obsm["X_pca"][:, :n_pcs].copy()
        hvg.uns["pca_variance_ratio"] = variance
        sc.pp.neighbors(hvg, n_neighbors=30, use_rep="X_pca", random_state=SEED)
        sc.tl.umap(hvg, random_state=SEED)
        hvg.write_h5ad(out_dir / f"{tag}_without_1941.h5ad")
        summary.append({
            "cell_type": tag,
            "n_cells": hvg.n_obs,
            "n_donors": hvg.obs["sample"].nunique(),
            "n_hvg": hvg.n_vars,
            "n_pcs": n_pcs,
            "fixed_cell_cap": caps[tag],
        })
        del adata, non_sex, hvg, scaled
    pd.DataFrame(summary).to_csv(OUT / "pseudotime_input_summary.csv", index=False)
    return cell_counts, age_groups


def run_palantir():
    for tag in CT:
        name = f"{tag}_without_1941"
        log_path = OUT / f"palantir_{name}.log"
        result_path = OUT / f"pseudotime_{name}.h5ad"
        stability_path = OUT / f"root_stability_{name}.csv"
        if result_path.exists() and stability_path.exists() and log_path.exists():
            if log_path.read_text().rstrip().endswith("done"):
                continue
        with log_path.open("w") as log:
            subprocess.run(
                [
                    sys.executable, str(PALANTIR),
                    "--in", str(OUT / "palantir_input" / f"{name}.h5ad"),
                    "--name", name,
                    "--out", str(OUT),
                    "--seed", str(SEED),
                ],
                stdout=log, stderr=subprocess.STDOUT, check=True,
            )


def donor_pseudotime(path, label):
    adata = sc.read_h5ad(path)
    obs = adata.obs.copy()
    group = obs.groupby("sample", observed=True)
    result = pd.DataFrame({
        "sample": group.size().index,
        "age": group.age.first().values,
        "age_group": group.age_group.first().values,
        "healthy": group.healthy.first().astype(bool).values,
        "disease_status": group.disease_status.first().values,
        "n_cells": group.size().values,
        "palantir_mean": group.palantir_pseudotime.mean().values,
        "dpt_mean": group.dpt_pseudotime.mean().values,
    })
    result.insert(0, "cohort", label)
    return result


def pseudotime_sensitivity(rng):
    donors, tests = [], []
    for tag in CT:
        full = donor_pseudotime(
            PT_FULL / f"pseudotime_{tag}.h5ad", "full_13"
        )
        reduced = donor_pseudotime(
            OUT / f"pseudotime_{tag}_without_1941.h5ad", "without_1941_12"
        )
        donors.extend([full.assign(cell_type=tag), reduced.assign(cell_type=tag)])
        for data in (full, reduced):
            for group_name, subset in (
                ("all", data),
                ("healthy", data[data.healthy]),
            ):
                for method, column in (
                    ("palantir", "palantir_mean"),
                    ("dpt", "dpt_mean"),
                ):
                    rho, p, p_method = perm_spearman(
                        subset[column].to_numpy(),
                        subset.age.to_numpy(),
                        rng,
                    )
                    tests.append({
                        "cell_type": tag,
                        "cohort": data.cohort.iloc[0],
                        "comparison": group_name,
                        "method": method,
                        "n_donors": len(subset),
                        "n_young": int((subset.age_group == "young").sum()),
                        "n_old": int((subset.age_group == "old").sum()),
                        "spearman_rho_raw_axis": rho,
                        "p_permutation": p,
                        "p_method": p_method,
                    })
        both = full.merge(reduced, on="sample", suffixes=("_full", "_no1941"))
        row = {
            "cell_type": tag,
            "donor_rank_rho_full_vs_refit": stats.spearmanr(
                both.palantir_mean_full, both.palantir_mean_no1941
            ).statistic,
            "donor_rank_abs_rho_full_vs_refit": abs(stats.spearmanr(
                both.palantir_mean_full, both.palantir_mean_no1941
            ).statistic),
            "dpt_rank_rho_full_vs_refit": stats.spearmanr(
                both.dpt_mean_full, both.dpt_mean_no1941
            ).statistic,
        }
        pd.DataFrame([row]).to_csv(
            OUT / f"pseudotime_axis_stability_{tag}.csv", index=False
        )
    pd.concat(donors).to_csv(OUT / "pseudotime_donor_means.csv", index=False)
    pd.DataFrame(tests).to_csv(OUT / "pseudotime_age_tests.csv", index=False)


def differential_expression(meta_by_sid):
    counts = {cell_type: [] for cell_type in set(CT.values())}
    sizes = {cell_type: {} for cell_type in set(CT.values())}
    symbols = {}
    for sid in meta_by_sid.index:
        a = sc.read_h5ad(f"output/processed_h5ad/Sample_{sid}_processed.h5ad")
        symbols.update(a.var["symbol"].astype(str).to_dict())
        for cell_type in counts:
            mask = a.obs["cell_type"].astype(str).eq(cell_type).to_numpy()
            sizes[cell_type][sid] = int(mask.sum())
            if mask.sum() < 20:
                continue
            counts[cell_type].append(pd.Series(
                np.asarray(a.layers["counts"][mask].sum(axis=0)).ravel(),
                index=a.var_names,
                name=sid,
            ))
        del a

    all_results, summaries, validations = [], [], []
    for tag, cell_type in CT.items():
        raw = pd.DataFrame(counts[cell_type]).fillna(0)
        min_cells = pd.Series(sizes[cell_type])
        donor_rows = []
        for cohort, excluded in (("full_13", False), ("without_1941_12", True)):
            usable = raw.index[min_cells.loc[raw.index] >= 20]
            if excluded:
                usable = usable[usable != EXCLUDED]
            for comparison in ("all", "healthy"):
                samples = [
                    sid for sid in usable
                    if comparison == "all" or meta_by_sid.loc[sid, "disease_status"] == "normal"
                ]
                groups = np.array([meta_by_sid.loc[sid, "age_group"] for sid in samples])
                if (groups == "young").sum() < 2 or (groups == "old").sum() < 2:
                    continue
                matrix = raw.loc[samples]
                cpm = matrix.div(matrix.sum(axis=1), axis=0) * 1_000_000
                logcpm = np.log2(cpm + 1)
                young, old = groups == "young", groups == "old"
                keep = (
                    (matrix.sum(axis=0) >= 10)
                    & ((cpm.loc[np.array(samples)[young]].mean(axis=0) >= 1)
                       | (cpm.loc[np.array(samples)[old]].mean(axis=0) >= 1))
                )
                tested = matrix.columns[keep]
                x = logcpm.loc[np.array(samples)[old], tested].to_numpy()
                y = logcpm.loc[np.array(samples)[young], tested].to_numpy()
                tstat, pvalue = stats.ttest_ind(
                    x, y, equal_var=False, axis=0, nan_policy="omit"
                )
                logfc = x.mean(axis=0) - y.mean(axis=0)
                ages = meta_by_sid.loc[samples, "age"].to_numpy(dtype=float)
                rho, spearman_p = [], []
                values = logcpm.loc[samples, tested].to_numpy()
                for j in range(values.shape[1]):
                    r = stats.spearmanr(values[:, j], ages)
                    rho.append(r.statistic)
                    spearman_p.append(r.pvalue)
                frame = pd.DataFrame({
                    "cell_type": tag,
                    "cohort": cohort,
                    "comparison": comparison,
                    "ensembl": tested,
                    "symbol": [symbols.get(g, "") for g in tested],
                    "n_young": int(young.sum()),
                    "n_old": int(old.sum()),
                    "log2fc_old_minus_young": logfc,
                    "welch_p": pvalue,
                    "welch_padj": bh(pvalue),
                    "spearman_rho_age": rho,
                    "spearman_p_age": spearman_p,
                    "spearman_padj_age": bh(spearman_p),
                })
                all_results.append(frame)
                donor_rows.append((cohort, comparison, frame))
                summaries.append({
                    "cell_type": tag,
                    "cohort": cohort,
                    "comparison": comparison,
                    "n_donors": len(samples),
                    "n_young": int(young.sum()),
                    "n_old": int(old.sum()),
                    "n_genes_tested": len(frame),
                    "n_nominal_welch_p_lt_0_05": int((frame.welch_p < 0.05).sum()),
                    "n_welch_fdr_lt_0_05": int((frame.welch_padj < 0.05).sum()),
                    "n_age_spearman_fdr_lt_0_05": int((frame.spearman_padj_age < 0.05).sum()),
                })
        for comparison in ("all", "healthy"):
            full = next((f for c, comp, f in donor_rows if c == "full_13" and comp == comparison), None)
            reduced = next((f for c, comp, f in donor_rows if c == "without_1941_12" and comp == comparison), None)
            if full is None or reduced is None:
                continue
            paired = full.merge(
                reduced,
                on=["cell_type", "comparison", "ensembl"],
                suffixes=("_full", "_no1941"),
            )
            lfc_rho = stats.spearmanr(
                paired.log2fc_old_minus_young_full,
                paired.log2fc_old_minus_young_no1941,
            ).statistic
            sign_flip = (
                np.sign(paired.log2fc_old_minus_young_full)
                != np.sign(paired.log2fc_old_minus_young_no1941)
            )
            summaries.append({
                "cell_type": tag,
                "cohort": "comparison_full_vs_without_1941",
                "comparison": comparison,
                "n_genes_tested": len(paired),
                "log2fc_spearman_full_vs_no1941": lfc_rho,
                "log2fc_sign_flips": int(sign_flip.sum()),
                "log2fc_sign_flip_fraction": float(sign_flip.mean()),
            })

        saved_path = DE / f"de_heart_{cell_type.replace(' ', '_')}.csv"
        if saved_path.exists():
            saved = pd.read_csv(saved_path)
            full = next((f for c, comp, f in donor_rows if c == "full_13" and comp == "all"), None)
            if full is not None:
                paired = full.merge(
                    saved[["ensembl", "log2FC_old_vs_young_all"]],
                    on="ensembl",
                )
                paired = paired.dropna(
                    subset=["log2fc_old_minus_young", "log2FC_old_vs_young_all"]
                )
                validations.append({
                    "cell_type": tag,
                    "n_genes_compared": len(paired),
                    "log2fc_spearman_recomputed_vs_saved": stats.spearmanr(
                        paired.log2fc_old_minus_young,
                        paired.log2FC_old_vs_young_all,
                    ).statistic,
                })
    pd.concat(all_results, ignore_index=True).to_csv(
        OUT / "de_gene_tests_full_and_without_1941.csv", index=False
    )
    pd.DataFrame(summaries).to_csv(OUT / "de_sensitivity_summary.csv", index=False)
    pd.DataFrame(validations).to_csv(OUT / "de_reproduction_check.csv", index=False)


def grn_activity(meta_by_sid):
    detailed, summaries = [], []
    for tag in CT:
        auc = pd.read_parquet(GRN / f"aucell_{tag}.parquet")
        regulons = pd.read_csv(GRN / f"regulons_{tag}.csv")
        names = regulons.loc[regulons.n_targets >= 10, "regulon"]
        names = [name for name in names if name in auc.columns]
        donor = auc[names].groupby(
            auc.index.to_series().str.extract(r"^(\d+)_", expand=False).astype(int)
        ).mean()
        donor.index.name = "sid"
        stats_by_cohort = {}
        for cohort, exclude in (("full_13", False), ("without_1941_12", True)):
            values = donor.loc[donor.index != EXCLUDED] if exclude else donor
            for comparison in ("all", "healthy"):
                sid = [
                    s for s in values.index
                    if comparison == "all" or meta_by_sid.loc[s, "disease_status"] == "normal"
                ]
                groups = np.array([meta_by_sid.loc[s, "age_group"] for s in sid])
                ages = meta_by_sid.loc[sid, "age"].to_numpy(dtype=float)
                young, old = groups == "young", groups == "old"
                if young.sum() < 2 or old.sum() < 2:
                    continue
                rows = []
                for regulon in names:
                    scores = values.loc[sid, regulon].to_numpy()
                    r = stats.spearmanr(ages, scores)
                    ttest = stats.ttest_ind(
                        scores[old], scores[young], equal_var=True
                    )
                    donor_ids = np.asarray(sid)
                    mw = stats.mannwhitneyu(
                        values.loc[donor_ids[old], regulon],
                        values.loc[donor_ids[young], regulon],
                        alternative="two-sided",
                    )
                    rows.append({
                        "cell_type": tag,
                        "cohort": cohort,
                        "comparison": comparison,
                        "regulon": regulon,
                        "n_donors": len(sid),
                        "n_young": int(young.sum()),
                        "n_old": int(old.sum()),
                        "spearman_rho_age": r.statistic,
                        "spearman_p": r.pvalue,
                        "pooled_t_p": ttest.pvalue,
                        "mann_whitney_p": mw.pvalue,
                    })
                frame = pd.DataFrame(rows)
                frame["spearman_padj"] = bh(frame.spearman_p)
                frame["pooled_t_padj"] = bh(frame.pooled_t_p)
                frame["mann_whitney_padj"] = bh(frame.mann_whitney_p)
                detailed.append(frame)
                stats_by_cohort[(cohort, comparison)] = frame
                summaries.append({
                    "cell_type": tag,
                    "cohort": cohort,
                    "comparison": comparison,
                    "n_donors": len(sid),
                    "n_regulons_tested": len(frame),
                    "n_spearman_nominal_p_lt_0_05": int((frame.spearman_p < 0.05).sum()),
                    "n_spearman_fdr_lt_0_10": int((frame.spearman_padj < 0.10).sum()),
                    "n_pooled_t_nominal_p_lt_0_05": int((frame.pooled_t_p < 0.05).sum()),
                    "n_pooled_t_fdr_lt_0_10": int((frame.pooled_t_padj < 0.10).sum()),
                    "n_mwu_nominal_p_lt_0_05": int((frame.mann_whitney_p < 0.05).sum()),
                    "n_mwu_fdr_lt_0_10": int((frame.mann_whitney_padj < 0.10).sum()),
                })
        full = stats_by_cohort.get(("full_13", "all"))
        reduced = stats_by_cohort.get(("without_1941_12", "all"))
        if full is not None and reduced is not None:
            paired = full.merge(reduced, on="regulon", suffixes=("_full", "_no1941"))
            rho = stats.spearmanr(
                paired.spearman_rho_age_full,
                paired.spearman_rho_age_no1941,
            ).statistic
            flips = (
                np.sign(paired.spearman_rho_age_full)
                != np.sign(paired.spearman_rho_age_no1941)
            )
            summaries.append({
                "cell_type": tag,
                "cohort": "comparison_full_vs_without_1941",
                "comparison": "all",
                "n_regulons_tested": len(paired),
                "rho_spearman_full_vs_no1941": rho,
                "rho_sign_flips": int(flips.sum()),
                "median_abs_rho_change": float(np.median(np.abs(
                    paired.spearman_rho_age_full - paired.spearman_rho_age_no1941
                ))),
            })
    pd.concat(detailed, ignore_index=True).to_csv(
        OUT / "grn_activity_tests_full_and_without_1941.csv", index=False
    )
    pd.DataFrame(summaries).to_csv(OUT / "grn_sensitivity_summary.csv", index=False)


def write_report():
    de_summary = pd.read_csv(OUT / "de_sensitivity_summary.csv")
    de_tests = pd.read_csv(OUT / "de_gene_tests_full_and_without_1941.csv")
    grn_summary = pd.read_csv(OUT / "grn_sensitivity_summary.csv")
    grn_tests = pd.read_csv(OUT / "grn_activity_tests_full_and_without_1941.csv")
    pt = pd.read_csv(OUT / "pseudotime_age_tests.csv")
    with (OUT / "sensitivity_notes.md").open("w") as report:
        report.write("# Leave-one-out sensitivity: 9-year-old donor\n\n")
        report.write(
            "Excluded Sample_1941 (age 9, dilated cardiomyopathy). "
            "The original analyses remain unchanged. The age-group labels are "
            "the saved labels: Sample_1941 is young; Sample_1933 (age 53) remains "
            "young. The cohort changes from 6 young / 7 old donors to 5 young / "
            "7 old; the healthy/normal cohort remains 3 young / 3 old.\n\n"
        )
        report.write(
            "## Methods and scope\n\n"
            "- DE was recalculated from each processed sample's `layers['counts']`, "
            "using the saved cell-type labels and the original pseudobulk log2-CPM "
            "Welch/Spearman workflow. Full-cohort effect sizes are checked against "
            "the saved DE tables.\n"
            "- GRN age tests use the saved seed-0 AUCell matrices and the same "
            ">=10-target regulons. Sample_1941 is removed from donor-level tests; "
            "the GRN networks themselves were **not** refit without this donor.\n"
            "- Pseudotime pooled matrices, HVGs, PCA, diffusion maps, roots and "
            "Palantir/DPT axes were refit without Sample_1941, using the original "
            "fixed cell-sampling cap and seed. Reported axis-age correlations use "
            "the raw axis direction because its sign is arbitrary.\n\n"
        )
        report.write(
            "## DE count summary\n\n"
            "Welch-test FDR<0.05 gene counts (full → without Sample_1941):\n"
        )
        for tag in CT:
            rows = de_summary[
                (de_summary.cell_type == tag)
                & (de_summary.comparison == "all")
                & de_summary.cohort.isin(["full_13", "without_1941_12"])
            ].set_index("cohort")
            comparison = de_summary[
                (de_summary.cell_type == tag)
                & (de_summary.comparison == "all")
                & (de_summary.cohort == "comparison_full_vs_without_1941")
            ]
            rho = comparison.log2fc_spearman_full_vs_no1941.iloc[0]
            gene_hits = {}
            for cohort in ("full_13", "without_1941_12"):
                gene_hits[cohort] = sorted(
                    de_tests.loc[
                        (de_tests.cell_type == tag)
                        & (de_tests.cohort == cohort)
                        & (de_tests.comparison == "all")
                        & (de_tests.welch_padj < 0.05),
                        "symbol",
                    ].dropna().unique()
                )
            report.write(
                f"- {tag}: {int(rows.loc['full_13', 'n_welch_fdr_lt_0_05'])} "
                f"→ {int(rows.loc['without_1941_12', 'n_welch_fdr_lt_0_05'])} "
                f"({'; '.join(gene_hits['full_13']) or 'none'} → "
                f"{'; '.join(gene_hits['without_1941_12']) or 'none'}); "
                f"full-vs-leave-out log2FC rank rho={rho:.2f}.\n"
            )
        report.write(
            "\nSee `de_sensitivity_summary.csv` and the per-gene tests for "
            "details. Significance counts are descriptive, not a robust-signal "
            "claim.\n\n"
        )
        report.write(
            "## GRN activity summary\n\n"
            "Pooled-variance t-test FDR<0.10 regulon counts (full → without "
            "Sample_1941):\n"
        )
        for tag in CT:
            rows = grn_summary[
                (grn_summary.cell_type == tag)
                & (grn_summary.comparison == "all")
                & grn_summary.cohort.isin(["full_13", "without_1941_12"])
            ].set_index("cohort")
            regulon_hits = {}
            for cohort in ("full_13", "without_1941_12"):
                regulon_hits[cohort] = sorted(
                    grn_tests.loc[
                        (grn_tests.cell_type == tag)
                        & (grn_tests.cohort == cohort)
                        & (grn_tests.comparison == "all")
                        & (grn_tests.pooled_t_padj < 0.10),
                        "regulon",
                    ].dropna().unique()
                )
            report.write(
                f"- {tag}: {int(rows.loc['full_13', 'n_pooled_t_fdr_lt_0_10'])} "
                f"→ {int(rows.loc['without_1941_12', 'n_pooled_t_fdr_lt_0_10'])} "
                f"({'; '.join(regulon_hits['full_13']) or 'none'} → "
                f"{'; '.join(regulon_hits['without_1941_12']) or 'none'}).\n"
            )
        report.write(
            "\nSee `grn_sensitivity_summary.csv` and the per-regulon tests. "
            "Because networks were not refit, this assesses donor leverage on "
            "age-association tests, not stability of inferred network structure.\n\n"
        )
        report.write(
            "## Pseudotime summary\n\n"
            "See `pseudotime_age_tests.csv`, `pseudotime_donor_means.csv`, and "
            "the per-celltype `pseudotime_axis_stability_*.csv` files. "
        )
        for tag in CT:
            sub = pt[(pt.cell_type == tag) & (pt.comparison == "all")
                     & (pt.method == "palantir")]
            healthy = pt[(pt.cell_type == tag) & (pt.comparison == "healthy")
                         & (pt.method == "palantir")]
            if len(sub) != 2:
                continue
            a, b = sub.iloc[0], sub.iloc[1]
            ah, bh_ = healthy.iloc[0], healthy.iloc[1]
            rank_path = OUT / f"pseudotime_axis_stability_{tag}.csv"
            rank_rho = pd.read_csv(rank_path).donor_rank_rho_full_vs_refit.iloc[0]
            report.write(
                f"\n- **{tag}:** raw-axis Spearman rho "
                f"{a.spearman_rho_raw_axis:.2f} (p={a.p_permutation:.3g}, n=13) "
                f"versus {b.spearman_rho_raw_axis:.2f} "
                f"(p={b.p_permutation:.3g}, n=12) after refit; healthy-only rho "
                f"{ah.spearman_rho_raw_axis:.2f} (p={ah.p_permutation:.3g}) vs "
                f"{bh_.spearman_rho_raw_axis:.2f} (p={bh_.p_permutation:.3g}); "
                f"shared-donor axis rank rho={rank_rho:.2f}."
            )
        report.write(
            "\n\nA change in donor-rank ordering is not itself evidence of an age "
            "effect. Interpret rho and permutation p-values alongside the "
            "donor-level plots and the health-only results.\n"
        )


def main():
    if OUT.exists() and os.environ.get("AGE9_RESUME") != "1":
        raise FileExistsError(f"Output directory already exists; choose a fresh AGE9_OUT: {OUT}")
    OUT.mkdir(parents=True, exist_ok=os.environ.get("AGE9_RESUME") == "1")
    meta, meta_by_sid = load_metadata()
    flags = load_celltype_flags()
    build_inputs(meta, meta_by_sid, flags)
    run_palantir()
    rng = np.random.default_rng(SEED)
    pseudotime_sensitivity(rng)
    differential_expression(meta_by_sid)
    grn_activity(meta_by_sid)
    write_report()
    print(f"Sensitivity outputs: {OUT}")


if __name__ == "__main__":
    main()
