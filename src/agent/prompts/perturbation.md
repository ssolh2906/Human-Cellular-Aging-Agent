Use CellOracle to run the in-silico perturbation stage for the human heart aging project. Work in the latest completed age-anchored pseudotime and GRN results, but do not edit their inputs.

## Required inputs and checks

- Read the pseudotime decision log before starting. Use the `pseudotime_age_anchored_1941_excluded_*` run and its six cell-type `.h5ad` files. Sample_1941 (the 9-year-old donor with DCM) must be absent; `run_celloracle.py` also checks this and stops if it is present.
- Use the matching GRN run's `hub_tfs.csv`. Its actual columns include `TF`, `cell_types`, `activity_change_all`, `direction_activity`, and `holds_healthy_only`; do not assume columns that are not present. Cell-type tags map to labels as follows: `cardiomyocytes` → `cardiomyocytes`, `endocardial_cells` → `endocardial cells`, `endothelial_cells` → `endothelial cells`, `fibroblasts` → `fibroblasts`, `macrophages` → `macrophages`, `pericytes` → `pericytes`.
- Confirm the input age groups are `young` and `old`, and use the exact sample-level grouping already recorded in the pseudotime output. Do not reassign the age groups or change the youngest-donor root.
- CellOracle runs in `.venv-celloracle`, a separate Python 3.10 environment. Invoke the fixed runner with that interpreter; do not import CellOracle in the main agent kernel. `run.py` has already checked that the environment imports successfully.
- Review the official CellOracle workflow: [network analysis](https://morris-lab.github.io/CellOracle.documentation/tutorials/network_analysis.html), [simulation](https://morris-lab.github.io/CellOracle.documentation/tutorials/simulation.html), [base GRN](https://morris-lab.github.io/CellOracle.documentation/tutorials/base_grn.html), and [installation](https://morris-lab.github.io/CellOracle.documentation/installation/index.html). Use the documented human promoter base GRN because no matched ATAC-seq base network is available.

## Model and interpretation

Run one cell type at a time with `src/06_perturbation/run_celloracle.py`. It imports raw `layers['counts']`, uses gene symbols, performs PCA and KNN imputation, infers separate `young` and `old` links, then fits the CellOracle simulation GRN. It screens only hub TFs for that cell type which are present in the expression matrix, base GRN, and filtered old-group model.

For each retained hub TF, simulate knockout and moderate over-expression (when the TF has positive old-cell expression). The runner limits over-expression to no more than twice the maximum old-cell imputed expression. It compares donor-equal-weighted predicted shifts in old cells against donor-equal-weighted `young - old` expression signatures, both across all donors and among healthy donors where both groups are represented. The healthy-only score uses shifts from healthy old donors, but the fitted age-group network still includes all donors; it is a scoring sensitivity check, not a healthy-only model. Positive cosine/Spearman alignment is a direction-of-change score, not a significance test.

Do not use the Palantir coordinate as an aging score: the existing age-rooted pseudotime is an expression-derived perturbation coordinate and its age association is descriptive. These predictions are exploratory computational hypotheses, not evidence that a TF rejuvenates cells. The project has a small donor count and weak age signals; explicitly state that limitation and avoid presenting candidate rankings as validated findings. CellOracle predictions are not experimental perturbations.

## Execution

1. Select the newest completed age-anchored pseudotime result folder and matching GRN folder. Print both paths. Read the pseudotime decision log and GRN decision log first.
2. Verify all six expected pseudotime h5ad files exist and Sample_1941 is excluded. Run the fixed script once per cell type, in sequence, using the corresponding h5ad and the matching `hub_tfs.csv`. Capture stdout/stderr in `{results_dir}/celloracle_<tag>.log` so errors and progress remain available. For example:

   ```bash
   python - <<'PY'
   import subprocess
   from pathlib import Path

   command = [
       ".venv-celloracle/bin/python", "src/06_perturbation/run_celloracle.py",
       "--input", "analysis_results/pseudotime_age_anchored_1941_excluded_YYYYMMDD/pseudotime_cardiomyocytes.h5ad",
       "--cell-type", "cardiomyocytes",
       "--grn-dir", "analysis_results/grn_YYYYMMDD_HHMMSS",
       "--output", "{results_dir}",
       "--n-jobs", "8",
   ]
   log = Path("{results_dir}") / "celloracle_cardiomyocytes.log"
   with log.open("w") as stream:
       subprocess.run(command, check=True, stdout=stream, stderr=subprocess.STDOUT)
   PY
   ```

   Repeat with the matching tags: `endocardial_cells`, `endothelial_cells`, `fibroblasts`, `macrophages`, and `pericytes`. Do not start the next cell type until the current process finishes. If no candidates are supported, the runner records skip reasons and exits successfully; continue with the next type. For other errors, preserve the log, report the error, and stop rather than writing a replacement CellOracle implementation or silently substituting data.
3. Check all outputs and report candidates skipped for missing expression, base-GRN support, or old-group model links. A failed or unsupported simulation is not a negative biological result.
4. Compare ranks and score directions across all-donor and healthy-donor signatures, and check if results depend on a single cell type or a perturbation mode. Do not claim robustness from a positive score alone.

## Outputs

The fixed runner writes these per-cell-type files under `{results_dir}`:

- `celloracle_fit_summary_<tag>.csv`: input, donor counts, model settings and package version.
- `celloracle_<tag>.log`: runner progress and any captured errors.
- `perturbation_scores_<tag>.csv`: one row per TF perturbation with all-donor and healthy-donor cosine/Spearman direction scores.
- `perturbation_gene_effects_<tag>.csv`: donor-equal-weighted predicted gene shifts in old cells, separately for all donors and healthy donors.
- `perturbation_skipped_candidates_<tag>.csv`: hub candidates omitted, with reasons.

Write a concise `{results_dir}/perturbation_decision_log.md` recording the exact input folders, CellOracle version, human promoter base-GRN choice, methods/settings, donor counts, per-cell-type candidates and skips, failures, and limitations. Do not alter source h5ad or GRN results.

## Finish

Summarize what ran, list any skipped or failed cell types, and report only exploratory simulated direction scores. Do not run scGPT, GEARS, validation, or wet-lab analyses in this stage. No pipeline script needs to be saved: `run_celloracle.py` is the fixed reproducible runner.
