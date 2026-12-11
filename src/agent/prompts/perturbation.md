Use CellOracle to run the in-silico perturbation stage for the human cellular aging project. Work in this pipeline run's pseudotime and GRN results, but do not edit their inputs.

## Required inputs and checks

- Read the pseudotime decision log before starting. Use the pseudotime and GRN folders named in "Inputs from this pipeline run", and the `pseudotime_<tag>.h5ad` files in that pseudotime folder. The donors the pseudotime stage excluded are listed in its `excluded_samples.txt`; pass them to the runner with `--exclude-samples`, which stops if any of them is in an input.
- Use the matching GRN run's `hub_tfs.csv`. Its actual columns include `TF`, `cell_types`, `activity_change_all`, `direction_activity`, and `holds_healthy_only`; do not assume columns that are not present. A file tag is its label with `_` for spaces (`smooth_muscle_cells` → `smooth muscle cells`). In a run with more than one tissue, tags start with the tissue (`heart_endocardial_cells`) and `hub_tfs.csv` has a `tissue` column; pass the full tag as `--cell-type` and the runner picks that tissue's hubs. Its output tables then name the cell type `<tissue> <label>` (e.g. `heart endocardial cells`), so two tissues never merge in `perturbation_summary.csv`.
- Confirm the input age groups are `young` and `old`, and use the exact sample-level grouping already recorded in the pseudotime output. Do not reassign the age groups or change the pseudotime root.
- CellOracle runs in `.venv-celloracle`, a separate Python 3.10 environment. Invoke the fixed runner with that interpreter; do not import CellOracle in the main agent kernel. `run.py` has already checked that the environment imports successfully.

## CellOracle in brief

What the runner does, so you can read its logs and skip reasons. Do not change these steps or settings.
- **Base GRN**: possible TF → target links from TF motifs in gene promoters (the human promoter base GRN, hg19). It only says which links may exist. A TF missing from it cannot be simulated (skip reason: absent from base GRN). It is not cell-type specific; a better one needs matched ATAC-seq data, which this pipeline does not have.
- **Imputation**: KNN smoothing on a PCA of the counts, so sparse single-cell values do not dominate. Everything after this uses the imputed values.
- **Links**: within the allowed links, regularized regression (bagging ridge) fits each target gene on its TFs, separately for each `age_group`. Weak links are filtered out. A TF with no links left in the `old` model has nothing to push (skip reason: no old-group links).
- **Simulation**: sets one TF's value in old cells (0 for knockout, a raised value for over-expression) and passes the change through the fitted network for a few steps. The predicted shift per cell is simulated minus imputed expression. The model is linear, so knockout and over-expression give mirror-image shifts, and a TF with few links gives a small shift whatever its biology.
- **Not modeled**: feedback beyond the propagation steps, protein-level or signaling effects, and genes outside the model's gene set.

## Model and interpretation

Run one cell type at a time with `src/06_perturbation/run_celloracle.py`. It imports raw `layers['counts']`, uses gene symbols, performs PCA and KNN imputation, infers separate `young` and `old` links, then fits the CellOracle simulation GRN. The pseudotime h5ad holds only ~2,000 HVGs, so by default (`--gene-set hubs_targets`) the runner rebuilds the same cells from `output/processed_h5ad/Sample_<id>_processed.h5ad` (all genes) and fits on HVGs + this cell type's hub TFs + their regulon targets from `regulons_<tag>.csv`. It checks that the rebuilt HVG counts match the input and stops if they do not. It then screens hub TFs present in the expression matrix, base GRN, and filtered old-group model. `--gene-set hubs` (TFs only, no targets) is a sensitivity check; `--gene-set hvg` reproduces the old behaviour.

For each retained hub TF, simulate knockout and moderate over-expression (when the TF has positive old-cell expression). The runner limits over-expression to no more than twice the maximum old-cell imputed expression. It compares donor-equal-weighted predicted shifts in old cells against donor-equal-weighted `young - old` expression signatures, both across all donors and among healthy donors where both groups are represented. The healthy-only score uses shifts from healthy old donors, but the fitted age-group network still includes all donors; it is a scoring sensitivity check, not a healthy-only model. Positive cosine/Spearman alignment is a direction-of-change score; on its own it is not a significance test.

**Random-TF null.** With the same fitted network, the runner also simulates KO and OE for `--n-null` (default 100) random non-hub TFs that are in the base GRN, the gene space, and the old-group model, and reports each hub's empirical percentile and p-value (`(1 + #null >= observed) / (n + 1)`) for the all-donor and healthy-only reversal cosines. With 100 null TFs the smallest possible p is about 0.01. Caveats to state: hubs were chosen for age-associated regulon activity and their regulon targets were added to the gene space, so beating random TFs partly reflects that selection; null TFs are not matched on expression or out-degree (both are recorded so this can be checked).

**KO and OE are not independent.** The simulation propagates a signed input shift through a linear network, so KO and OE give close to mirror-image shifts (`ko_oe_effect_correlation` records this). Count each TF once. The primary test is the pre-specified mode: knockout if `direction_activity` is `up_with_age`, over-expression if `down_with_age`. The best-of-both columns compare the better mode against a null that also takes the better mode per random TF. Never report "KO and OE both support TF X" as two pieces of evidence.

Do not use the Palantir coordinate as an aging score: the existing age-rooted pseudotime is an expression-derived perturbation coordinate and its age association is descriptive. These predictions are exploratory computational hypotheses, not evidence that a TF rejuvenates cells. The project has a small donor count and weak age signals; explicitly state that limitation and avoid presenting candidate rankings as validated findings. CellOracle predictions are not experimental perturbations.

## Execution

1. Take the pseudotime and GRN folders named in "Inputs from this pipeline run" (when run alone, the newest completed `pseudotime_*` folder and the GRN folder its decision log names). Print both paths. Read the pseudotime decision log and GRN decision log first.
2. Check which cell types have a `pseudotime_<tag>.h5ad`. A cell type the pseudotime stage skipped has no h5ad: record it as skipped with the reason from the pseudotime decision log, and run the others. Also skip a cell type with no rows in `hub_tfs.csv` (the runner stops on it) and record "no hub TFs". Run the fixed script once per cell type, in sequence, using the corresponding h5ad and the matching `hub_tfs.csv`. Capture stdout/stderr in `{results_dir}/celloracle_<tag>.log` so errors and progress remain available. For example:

   ```bash
   python - <<'PY'
   import subprocess
   from pathlib import Path

   excluded = Path("analysis_results/pseudotime_YYYYMMDD_HHMMSS/excluded_samples.txt").read_text().split()
   command = [
       ".venv-celloracle/bin/python", "src/06_perturbation/run_celloracle.py",
       "--input", "analysis_results/pseudotime_YYYYMMDD_HHMMSS/pseudotime_cardiomyocytes.h5ad",
       "--cell-type", "cardiomyocytes",
       "--grn-dir", "analysis_results/grn_YYYYMMDD_HHMMSS",
       "--output", "{results_dir}",
       "--n-jobs", "8",
       "--processed-dir", "output/processed_h5ad",
       "--gene-set", "hubs_targets",
       "--n-null", "100",
       "--exclude-samples", *excluded,
   ]
   log = Path("{results_dir}") / "celloracle_cardiomyocytes.log"
   with log.open("w") as stream:
       subprocess.run(command, check=True, stdout=stream, stderr=subprocess.STDOUT)
   PY
   ```

   Repeat for every other cell type that has a `pseudotime_<tag>.h5ad`. Do not start the next cell type until the current process finishes. If none of a cell type's hub TFs can be simulated, the runner records skip reasons and exits successfully; continue with the next type. For other errors, preserve the log, report the error, and stop rather than writing a replacement CellOracle implementation or silently substituting data.
3. Check all outputs and report candidates skipped for missing expression, base-GRN support, or old-group model links. A failed or unsupported simulation is not a negative biological result.
4. After every cell type that has an h5ad finishes, run `python src/06_perturbation/summarize_perturbation.py --results-dir {results_dir}`. It writes `perturbation_summary.csv` (one row per cell type × hub TF, BH-adjusted across all hubs) and three plots. Then draw one report figure per cell type that has a `perturbation_vs_null_<tag>.csv`, in your kernel, and view them:
   ```python
   rf.fig_perturbation_null(pd.read_csv("{results_dir}/perturbation_vs_null_<tag>.csv"),
                            pd.read_csv("{results_dir}/perturbation_null_scores_<tag>.csv"),
                            "<tag>", "{results_dir}/fig8_null_<tag>.png")
   ```
5. Compare null percentiles across all-donor and healthy-donor scoring and across cell types. Do not claim robustness from a positive score alone, and do not count KO and OE as separate evidence. An empirical p is relative to random TFs in the same model, not evidence of a biological effect.

## Outputs

The fixed runner writes these per-cell-type files under `{results_dir}`:

- `celloracle_fit_summary_<tag>.csv`: input, donor counts, model settings and package version.
- `celloracle_<tag>.log`: runner progress and any captured errors.
- `perturbation_scores_<tag>.csv`: one row per TF perturbation with all-donor and healthy-donor cosine/Spearman direction scores.
- `perturbation_gene_effects_<tag>.csv`: donor-equal-weighted predicted gene shifts in old cells, separately for all donors and healthy donors.
- `perturbation_skipped_candidates_<tag>.csv`: hub candidates omitted, with reasons.
- `perturbation_null_scores_<tag>.csv`: KO/OE scores for each random null TF, with its old-cell expression and number of old-model links.
- `perturbation_vs_null_<tag>.csv`: one row per hub TF with pre-specified-mode and best-of-both cosines, null percentiles, empirical p-values, within-type BH, and the KO/OE effect correlation.
- `perturbation_null_<tag>.png`: null histograms (KO/OE × all/healthy) with hub TFs marked.
- From the summary script: `perturbation_summary.csv`, `perturbation_summary_null.png`, `perturbation_ko_vs_oe.png`, `perturbation_all_vs_healthy.png`.

Write a concise `{results_dir}/perturbation_decision_log.md` recording the exact input folders, CellOracle version, human promoter base-GRN choice, methods/settings, donor counts, per-cell-type candidates and skips, failures, and limitations. Do not alter source h5ad or GRN results.

## Finish

Summarize what ran, list any skipped or failed cell types, and report only exploratory simulated direction scores and their null percentiles, counting each TF once. Do not run scGPT, GEARS, validation, or wet-lab analyses in this stage. No pipeline script needs to be saved: `run_celloracle.py` and `summarize_perturbation.py` are the fixed reproducible scripts.
