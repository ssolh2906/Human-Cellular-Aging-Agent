#ST
Find which transcription factors (TFs) regulate the age-associated genes, for each tissue in the run scope (see Run scope below), with SCENIC (pySCENIC). Then stop.

With more than one tissue, build and test networks separately per tissue, and prefix each cell type tag with its tissue (e.g. `heart_endocardial_cells`) so file names never collide. Add a `tissue` column to every table you write.

## Input
- Processed data: `output/processed_h5ad/Sample_<id>_processed.h5ad`. `X` is log-normalized, raw counts are in `layers['counts']`, cell types in `obs['cell_type']` (set by the de_markers stage; `unknown` = unlabeled). `var_names` are **Ensembl IDs**; gene symbols are in `var['symbol']`.
- Age markers: the newest `analysis_results/de_markers_<YYYYMMDD_HHMMSS>/` that has `age_markers.csv`. Print the folder you use. Read its `de_markers_decision_log.md` first: the markers are exploratory (almost nothing passed FDR), so treat them as candidates, not ground truth.
- `data/broad/metadata.json` for age, tissue, sex and disease status.
- SCENIC resources in `data/scenic/` (TF list, motif annotation, two hg38 ranking databases).

## How SCENIC runs here
pySCENIC does not work in your kernel's Python; it has its own env, `.venv-scenic`. Do not import pyscenic or arboreto in `run_python`. Instead run the fixed, tested script `src/04_grn/run_scenic.py` with that env's Python, once per cell type:

```
{scenic_python} src/04_grn/run_scenic.py --expr <cells x genes .parquet> --name <cell_type_tag> --out {results_dir} --seed 0 --workers 8
```

It runs GRNBoost2 → cisTarget pruning (both ranking databases) → AUCell, and writes to `--out`:
- `grn_adjacencies_<name>.csv` (TF, target, importance)
- `regulons_<name>.csv` (regulon, tf, n_targets, targets `;`-separated, motif_support)
- `aucell_<name>.parquet` (cells × regulons, same cell index as the input)

It reuses an existing `grn_adjacencies_<name>.csv` in `--out` (GRNBoost2 is slow). So a re-run with a different matrix or seed must use a different `--name` or `--out`, or it silently reuses the old network.

run.py has already checked that `.venv-scenic` and the resources are in place. If `run_scenic.py` still fails, report the error from its log and stop. Do not edit `run_scenic.py`, install packages, download files, or write your own replacement for GRNBoost2 or cisTarget.

## Design
Same donor logic as the DE stage: one sample per donor, so any young vs old comparison is between donors, and the unit is the donor. Age may overlap with disease; healthy donors are those with `disease_status` `normal` (heart) or `healthy` (brain), in the age groups of `age_groups.csv`. Report every age comparison on all donors and on healthy donors only, plus Spearman against age as a continuous variable.

GRNs are built per cell type, pooling all donors of that cell type within one tissue, so the network is not biased toward one age group.

## Steps
1. **Choose cell types.** Start with cell types that have enough cells in both age groups (at least ~2 donors per group with ≥20 cells each) and that carry age markers. Say which cell types you run and which you skip. Use a file-safe tag per cell type, as in the DE stage (e.g. `t/nk cells` → `t_nk_cells`).
2. **Expression matrix per cell type** (in your kernel).
   - Take log-normalized `X`.
   - Cap cells per donor. Normalization fixed depth per cell, not the number of cells per donor, which can differ ~10x between donors. GRNBoost2 treats each cell as one observation, so without balancing the network mostly reflects the largest donors. Sample randomly with a fixed seed. Consider setting the cap near the smaller donors (e.g. the lower quartile of donor cell counts in that cell type, not below ~200), so the largest-to-smallest donor ratio stays small; weigh this against having too few cells overall. Report the cap and that ratio per cell type.
   - Columns must be gene symbols: rename to `var['symbol']`, drop genes whose symbol is still an Ensembl ID (`ENSG...`), and sum genes that share a symbol. With Ensembl IDs no TF matches and `run_scenic.py` stops.
   - Keep genes expressed in a reasonable fraction of cells (e.g. ≥5–10%), and always keep the age markers and the TFs that pass the expression filter. Report the cells × genes you end up with.
   - Make the cell index unique across samples (e.g. `<sample>_<barcode>`) and keep a cell → sample table for step 4.
   - Save as float32 parquet to `{results_dir}/scenic_input/<cell_type_tag>.parquet`.
3. **Run `run_scenic.py`** for each cell type, one at a time.
   - It takes longer than one `run_python` call allows (600 s). A test with 450 cells × 4,000 genes took ~6 minutes, mostly cisTarget, and larger matrices take longer.
   - Start it in the background with `subprocess.Popen`, sending stdout and stderr to `{results_dir}/scenic_<cell_type_tag>.log`.
   - Check the log with short `run_python` calls (`time.sleep` of at most ~500 s per call). The log lines are timestamped and the last one is `done`.
   - Move on to the next cell type only after `done`.
4. **Regulon activity vs age** (in your kernel).
   - Keep regulons with at least ~10 targets.
   - Average AUCell per donor × cell type.
   - Test young vs old at the donor level (t-test or Mann-Whitney, BH correction) and Spearman against age, on all donors and on healthy only.
5. **Link to the age markers.**
   - For each regulon, count how many up and down age markers are among its targets.
   - Test the overlap with Fisher's exact test, against the genes in that cell type's matrix.
   - **Hub TFs** are TFs whose regulons hold many age markers or many targets, especially if the regulon's own activity also changes with age.
6. **Check your work.**
   - Plot the activity of the top regulons as donor-level points by age (one point per donor) and view them.
   - Re-check any result driven by one donor or one disease group.
   - Check that well-known TFs of each cell type show up, e.g. in heart GATA4/TBX5/MEF2 in cardiomyocytes, ERG/SOX17 in endothelial cells, TCF21/EBF1 in fibroblasts; in brain OLIG2/SOX10 in oligodendrocytes, SPI1/IRF8 in microglia. If none do, something upstream is wrong.

## Keep in mind
- Run one cell type at a time and keep its outputs before moving on, so a crash does not lose earlier ones.
- GRNBoost2 is stochastic: report the seed. If time allows, re-run the main cell type with a second seed (new `--name`, e.g. `<tag>_seed1`) and report how many regulons are found both times.
- Use gene symbols everywhere. Do not change the processed files, trees or cell type labels.

## Stop here
This stage ends once the regulons, the regulon age tests and the hub TF list are saved. Do not do pseudotime or perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs with the parameters you settled on, not your earlier attempts. It runs in the main env: it builds the matrices, calls `run_scenic.py` with `.venv-scenic`'s Python (`{scenic_python}`) through `subprocess.run`, then runs the analysis. Do not call it before the analysis is complete.

Under `{results_dir}/`, next to `run_scenic.py`'s outputs, save:
- `regulon_activity_donor.csv`: mean AUCell per donor × cell type × regulon, with age and disease status
- `regulon_age_tests.csv`: per cell type × regulon, young vs old (all donors and healthy only) and Spearman with age
- `hub_tfs.csv`: one row per (TF, cell type) hub. The next stage feeds it to CellOracle (`src/06_perturbation/run_celloracle.py`), which stops if any of the required columns below is missing, so use these exact names and values. You may add more columns after them.

  | column | content |
  |---|---|
  | `TF` | gene symbol |
  | `cell_types` | that row's single cell type label, e.g. `endocardial cells` (space, not underscore, no tissue prefix) |
  | `tissue` | the row's tissue (required when the run has more than one tissue; the runners match a tissue-prefixed tag on it) |
  | `all_hub_cell_types` | `;`-joined labels of every cell type where this TF is a hub |
  | `n_targets`, `n_up_markers`, `n_down_markers` | regulon size and age markers among its targets |
  | `p_overlap`, `padj_overlap` | Fisher overlap p and BH-adjusted p |
  | `diff_old_minus_young_all`, `t_p_all`, `spearman_rho_all`, `spearman_p_all` | regulon activity vs age, all donors |
  | `diff_old_minus_young_healthy`, `t_p_healthy`, `spearman_rho_healthy`, `spearman_p_healthy` | the same, healthy donors only |
  | `direction_activity` | `up_with_age` if `diff_old_minus_young_all > 0`, else `down_with_age`. CellOracle uses it to pick the pre-specified mode (knockout for up, over-expression for down) |
  | `activity_change_all` | `True` if `t_p_all < 0.05` or `spearman_p_all < 0.05` |
  | `holds_healthy_only` | `True` if `activity_change_all`, the healthy-only difference has the same sign as the all-donor one, and `t_p_healthy < 0.05` or `spearman_p_healthy < 0.05` |

  Check before you finish: `pd.read_csv("{results_dir}/hub_tfs.csv")` has every column above, and `direction_activity` holds only `up_with_age` / `down_with_age`.
- `regulon_age_tests.csv` must have the columns `cell_type` (label, as in `hub_tfs.csv`), `tf`, `spearman_rho_all`, `spearman_p_all`, `spearman_rho_healthy`, plus `tissue` when the run has more than one tissue.

Draw the report figure and view it:
```python
rf.fig_regulon_heatmap(pd.read_csv("{results_dir}/hub_tfs.csv"), pd.read_csv("{results_dir}/regulon_age_tests.csv"),
                       "{results_dir}/fig6_regulon_heatmap.png")
```

Write `{results_dir}/grn_decision_log.md`, keeping it very short:
- which de_markers folder and cell types were used, cells × genes per cell type, the cells per donor cap and the largest/smallest donor ratio
- seeds and filters
- regulons found per cell type, run time per cell type, and how stable they were across seeds if checked
- what you re-ran and why

Then end with a brief summary: the strongest hub TFs per cell type, which regulons change with age, and anything you are unsure about.
