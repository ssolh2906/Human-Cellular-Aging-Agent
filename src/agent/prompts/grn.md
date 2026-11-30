#ST  
Find which transcription factors (TFs) regulate the age-associated genes in **heart** samples, with SCENIC (pySCENIC). Then stop.

Heart only: skip every brain sample (tissue = brain).

## Input
- Processed data: `output/processed_h5ad/Sample_<id>_processed.h5ad`. `X` is log-normalized, raw counts are in `layers['counts']`, cell types in `obs['cell_type']` (set by the de_markers stage; `unknown` = unlabeled).
- Age markers: the newest `analysis_results/de_markers_<YYYYMMDD_HHMMSS>/` that has `age_markers.csv`. Print the folder you use. Read its `de_markers_decision_log.md` first: the markers are exploratory (almost nothing passed FDR), so treat them as candidates, not ground truth.
- `data/broad/metadata.json` for age, tissue, sex and disease status.
- SCENIC resources in `data/scenic/` (run.py checks and downloads them before this stage starts, not you):
  - `allTFs_hg38.txt` (TF list)
  - `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl` (motif to TF annotation)
  - one or more `hg38_*.genes_vs_motifs.rankings.feather` (cisTarget ranking databases)

If a resource is missing, or `import pyscenic` / `import arboreto` fails, report exactly what is missing or the error, and stop. Do not download the resources, install packages, or write your own replacement for GRNBoost2 or cisTarget.

## Design
Same donor logic as the DE stage: one sample per donor, so any young vs old comparison is between donors, and the unit is the donor. Age overlaps with disease; the healthy/normal contrast is 39, 40, 44 vs 68, 71, 75. Report every age comparison on all donors and on healthy/normal donors only, plus Spearman against age as a continuous variable.

GRNs are built per cell type, pooling all heart donors of that cell type, so the network is not biased toward one age group.

## Steps
1. **Choose cell types.** Start with cell types that have enough cells in both age groups (at least ~2 donors per group with ≥20 cells each) and that carry age markers. Say which cell types you run and which you skip.
2. **Expression matrix per cell type.** Take log-normalized `X`. Normalization fixed depth per cell, not the number of cells per donor, which differs up to ~10x (e.g. cardiomyocytes 325 to 3,448). GRNBoost2 treats each cell as one observation, so without balancing the network mostly reflects the largest donors. Cap cells per donor by random sampling with a fixed seed. Consider setting the cap near the smaller donors (e.g. the lower quartile of donor cell counts in that cell type, not below ~200), so the largest-to-smallest donor ratio stays small; weigh this against having too few cells overall. Report the cap and that ratio per cell type. Keep genes expressed in a reasonable fraction of cells, and always keep the age markers and the TFs that pass that filter. Report the cells × genes you end up with.
3. **GRNBoost2** (`arboreto.algo.grnboost2`, TF list from `allTFs_hg38.txt`, fixed seed) → TF-target adjacencies.
4. **cisTarget pruning** (`pyscenic.utils.modules_from_adjacencies`, `pyscenic.prune.prune2df`, `df2regulons`) with the ranking databases and motif annotation → regulons (TF + motif-supported targets). Keep regulons with at least ~10 targets.
5. **AUCell** (`pyscenic.aucell.aucell`) → regulon activity per cell. Average per donor × cell type, then test young vs old at the donor level (t-test or Mann-Whitney, BH correction) and Spearman against age, on all donors and healthy only.
6. **Link to the age markers.** For each regulon, count how many up and down age markers are among its targets and test the overlap (Fisher's exact test against the genes in that cell type's matrix). **Hub TFs** are TFs whose regulons hold many age markers or many targets, especially if the regulon's own activity also changes with age.
7. **Check your work.** Plot the activity of the top regulons as donor-level points by age (one point per donor) and view them. Re-check any result driven by one donor or one disease group. Check that well-known TFs of each cell type (e.g. GATA4/TBX5/MEF2 in cardiomyocytes, ERG/SOX17 in endothelial cells, TCF21 in fibroblasts) show up; if none do, something upstream is wrong.

## Keep in mind
- A single `run_python` call is limited to 600 seconds, and GRNBoost2 and pruning can take much longer. Write each long step as a script under `{results_dir}/`, start it in the background with `subprocess.Popen` (log to a file in `{results_dir}/`), then check the log with short `run_python` calls (`time.sleep` of at most ~500 s per call). On Windows, a script that starts a dask client must put its work under `if __name__ == "__main__":`.
- Run one cell type at a time and save its results before moving on, so a crash does not lose earlier ones.
- GRNBoost2 is stochastic: report the seed. If time allows, re-run the main cell type with a second seed and report how many regulons are found both times.
- Use gene symbols everywhere. Do not change the processed files, trees or cell type labels.

## Stop here
This stage ends once the regulons, the regulon age tests and the hub TF list are saved. Do not do pseudotime or perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs (the parameters you settled on, not your earlier attempts). Do not call it before the analysis is complete.

Save under `{results_dir}/`:
- `grn_adjacencies_<cell_type>.csv`: GRNBoost2 output (TF, target, importance)
- `regulons_<cell_type>.csv`: TF, n_targets, targets, motif support
- `regulon_activity_donor.csv`: mean AUCell per donor × cell type × regulon, with age and disease status
- `regulon_age_tests.csv`: per cell type × regulon, young vs old (all donors and healthy only) and Spearman with age
- `hub_tfs.csv`: TF, cell types, n_targets, up/down age markers among targets, overlap p-value, activity change with age, and whether it holds on healthy donors only. This is the input for the perturbation step.

Write `{results_dir}/grn_decision_log.md`, keeping it very short:
- which de_markers folder and cell types were used, cells × genes per cell type, cells per donor cap
- resource files used, seeds, filters
- regulons found per cell type, and how stable they were across seeds if checked
- what you re-ran and why

Then end with a brief summary: the strongest hub TFs per cell type, which regulons change with age, and anything you are unsure about.
