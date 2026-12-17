#HH
Order the cells of each cell type, for each tissue in the run scope (see Run scope below), along a continuous axis with Palantir for downstream perturbation, and report how the resulting coordinate relates to donor age. Then stop.

With more than one tissue, do everything below separately per tissue: its own excluded donors, its own root donor, and the GRN run's tissue-prefixed cell type tags. Add a `tissue` column to every table you write.

## Input
- Processed data: `output/processed_h5ad/Sample_<id>_processed.h5ad`. `X` is log-normalized, raw counts are in `layers['counts']`, cell types in `obs['cell_type']` and flags in `obs['cell_type_flag']` (set by the de_markers stage; `unknown` = unlabeled). `var_names` are **Ensembl IDs**; gene symbols are in `var['symbol']`. Each sample was QC'd and PCA'd on its own, so its stored `obsm['X_pca']`, neighbor graph and UMAP cannot be compared across samples.
- GRN results: the newest `analysis_results/grn_<YYYYMMDD_HHMMSS>/` that has `hub_tfs.csv`. Print the folder you use. Read its `grn_decision_log.md` first. It has, per cell type: `aucell_<cell_type_tag>.parquet` (cells × regulons, only the cells sampled for SCENIC), `regulons_<cell_type_tag>.csv`, `regulon_age_tests.csv`, and `hub_tfs.csv`. Check the AUCell index format (it should be `<sample>_<barcode>`) before joining. If no GRN folder has `hub_tfs.csv`, report it and stop.
- Age markers: the `de_markers` folder named in the GRN decision log, so both stages use the same markers. If that folder does not exist, use the newest `analysis_results/de_markers_<YYYYMMDD_HHMMSS>/` that has `age_markers.csv`, and say clearly that it differs from the one GRN used. Print the folder you use and read its `de_markers_decision_log.md`: no gene passed FDR, so the markers are exploratory candidates.
- `data/broad/metadata.json` for age, tissue, sex and disease status.
- Palantir runs through the tested script `src/05_pseudotime/run_palantir.py` (main env), which supports `--root-sample`. Use that option for the age-anchored root. Do not import Palantir directly or change the runner for this stage.

## Design
Use the same young/old split as the GRN run (read it from its decision log) and say what it is, so the two stages agree. Same donor logic as the DE and GRN stages: one sample per donor, so every cell of a donor has the same age, and the unit for any age test is the donor, not the cell. Age may overlap with disease: healthy donors are those with `disease_status` `normal` (heart) or `healthy` (brain); print the healthy donors in each age group. Report every age test on all included donors and on healthy donors only.

**Excluded donors: age outliers only.** Decide from the metadata, before any analysis, which donors to exclude from every pseudotime input and donor-level test. Exclude a donor only if its age is far outside the adult age range of the others (e.g. a child among adults): it would sit alone at the young end, define the axis by itself, and its differences would reflect development rather than aging. Do not exclude a donor for disease, sex, cell count or how its cells look; diseased donors stay in every analysis, including young diseased donors. Excluding none is fine. Save one `Sample_<id>` per line to `{results_dir}/excluded_samples.txt` (empty file if none).

**Root donor: the youngest healthy donor.** After the exclusions, the root is the youngest remaining healthy donor (as defined above), even when a younger diseased donor is included: a diseased root would start the axis from a disease state, and the perturbation stage needs a young, healthy reference. Choose it once from the metadata, before running Palantir, and use the same root donor for every cell type of that tissue. Do not change it after seeing pseudotime results. Print the youngest included donor overall and the root, each with sample id, age, sex and disease, and the age gap between them.

Pseudotime tools were built for differentiation, where early and late cells sit in the same sample. Here they do not, so the axis Palantir finds may reflect cell state, stress or donor identity instead of aging. Because the root is selected from the youngest healthy donor by design, age associations are descriptive checks, not independent validation.

- This is an age-anchored coordinate for perturbation, not an age-blind discovery or independent test of aging. Build the cell-state space without age-selected genes: use highly variable genes, not age markers. Use `--root-sample <root donor>`; the runner selects the cell from that donor nearest its centroid in multiscale diffusion space. Use alternative roots from the same donor to assess root stability.
- Do not reverse or otherwise reorient the axis after looking at ages. Store raw root-defined Palantir and DPT values as `pseudotime_age` and `dpt_pseudotime_age`. A young root does not guarantee older donors will have larger pseudotime; age associations are descriptive diagnostics and must not be used to tune the axis.
- Do not batch-correct by donor (Harmony, BBKNN, ComBat, scVI with donor as batch). Each donor has exactly one age, so removing donor differences also removes age. If the metadata shows more than one chemistry or study among these donors, say so in the log as a possible batch effect; do not correct it here.

## Steps
1. **Choose cell types.** Use the cell type tags the GRN run used (its `regulons_<tag>.csv` files, seed re-runs aside), and no others. Read the GRN decision log and print the exact mapping from each GRN tag to `obs['cell_type']` labels you use. Drop the excluded donors before pooling. Keep only groups with at least 2 healthy donors per age group and ≥20 cells per donor, and with cells from the root donor (the runner needs them; skip a cell type without them rather than switching to another root). Exclude `unknown` and flagged cells. Say which groups you run and which you skip.
2. **Pooled matrix per cell type** (in your kernel).
   - Concatenate that cell type's cells from all donors of its tissue. Make the cell index `<sample>_<barcode>` so it matches the GRN AUCell files, and keep `sample`, `age`, `sex`, `disease_status`, `healthy` in `obs`.
   - Cap cells per donor with a fixed seed, as in the GRN stage, so the largest donors do not define the axis. Report the cap and the largest/smallest donor ratio.
   - `X` is already log-normalized. Do not normalize or log-transform again (skip the tutorial's `normalize_per_cell` and `palantir.preprocess.log_transform`).
   - Select highly variable genes on the pooled cells (e.g. 1,500–3,000). Remove sex-linked genes (XIST, TSIX and chrY genes, using `var['chrom']` from `add_gene_info`) before selecting, since sex differs between donors. Say whether any age markers ended up in the HVG set, but do not add them on purpose.
   - Run a new PCA on the pooled cells. Pick the number of components from the explained variance and report it.
3. **Check how much donors separate before running Palantir.** Compute the neighbor graph and a UMAP on the new PCA. Plot the UMAP coloured by donor, by age and by disease, and view them. Also measure, for each cell, the share of its ~30 nearest neighbors from the same donor, and report the median per donor. If cells cluster almost purely by donor, say so clearly: then any pseudotime mostly orders donors, and the result needs to be read as a donor-level ordering.
   - Save the pooled object to `{results_dir}/palantir_input/<cell_type_tag>.h5ad`: log-normalized `X` restricted to the HVGs, the raw counts of the same cells and HVGs in `layers['counts']` (subset the processed files' `layers['counts']`; never rebuild them from `X`), `var['symbol']`, the new `obsm['X_pca']`, the UMAP in `obsm['X_umap']`, and `obs` with `sample`, `age`, `age_group`, `sex`, `disease_status`, `healthy`, `total_counts`, `pct_counts_mt`. `run_palantir.py` keeps all of these in `pseudotime_<name>.h5ad`, which the perturbation stage needs (see Outputs).
4. **Run `run_palantir.py`** for each cell type, one at a time, with the root donor (the youngest included healthy donor) as the age-anchored root:

```
python src/05_pseudotime/run_palantir.py --in {results_dir}/palantir_input/<cell_type_tag>.h5ad --name <cell_type_tag> --out {results_dir} --seed 0 --root-sample <root donor>
```

   It runs diffusion maps → multiscale space → the root donor's cell nearest its multiscale-space centroid → Palantir, re-runs from 4 other cells of that donor, and runs scanpy DPT from the same root as a cross-check. It logs the root cell, donor, age, and disease. It writes to `--out`:
   - `pseudotime_<name>.h5ad` (the input plus diffusion components and `obs['palantir_pseudotime']`, `obs['palantir_entropy']`, `obs['dpt_pseudotime']`, `obs['is_root']`)
   - `pseudotime_cells_<name>.csv` (cell, sample, the three values, is_root)
   - `root_stability_<name>.csv` (alternative root, donor, Spearman vs the main root)

   Use your kernel's own Python (`sys.executable`), start it in the background with `subprocess.Popen`, and send stdout and stderr to `{results_dir}/palantir_<cell_type_tag>.log`. Check the log with short `run_python` calls (`time.sleep` of at most ~120 s per call). The log lines are timestamped and the last one is `done`. Move on to the next cell type only after `done`. If the script fails, report the error from its log and stop.
5. **Check each axis** (in your kernel), from the script's outputs.
   - Do not orient or flip based on donor ages. Store raw root-defined values as `obs['pseudotime_age']` in `pseudotime_<name>.h5ad` and as a column in `pseudotime_cells_<name>.csv`; do the same for DPT as `dpt_pseudotime_age`.
   - Report the root stability table (a good axis gives Spearman near 1 for every alternative root) and the Palantir vs DPT Spearman from the log.
   - Report the Spearman of pseudotime with `total_counts` and `pct_counts_mt` per cell. A strong correlation means the axis may be technical.
   - Plot the UMAP coloured by `pseudotime_age` and the diffusion components, and view them.
6. **Test against age at the donor level.**
   - Per donor, take the mean and median pseudotime.
   - Spearman of donor mean pseudotime vs age, on all included donors and on healthy donors only. Use an exact or permutation p-value (with 6 healthy donors, the smallest possible two-sided p is about 0.003). These are descriptive checks only: because the root donor was selected using age, they are not independent validation of an aging trajectory.
   - Leave-one-donor-out: drop each donor in turn and recompute; report the range of rho.
   - Young vs old on donor means (Mann-Whitney), all and healthy only.
   - Once `pseudotime_donor_check.csv` is saved, draw the report figure of donor mean pseudotime by age, once per tissue (that tissue's rows only), and view it: `rf.fig_pseudotime_by_age(<that tissue's rows of pseudotime_donor_check.csv>, "{results_dir}/fig7_pseudotime_by_age_<tissue>.png", age_groups=rf.read_age_groups("<bubbletree results folder>"))`. Also plot the per-donor pseudotime distributions (violin or box, ordered by age).
7. **Genes and regulons along the axis.** Do this for every cell type, but label results from cell types where step 6 shows no consistent age trend as "axis does not follow age".
   - For each gene in the HVG set plus the age markers: Spearman of expression vs pseudotime within each donor, then summarize across donors (median rho, number of donors with the same sign). A gene counts only if the sign holds in most donors; a pooled per-cell p-value is not evidence on its own, because cells are not independent.
   - Mark which age markers rise or fall along the axis, and whether that matches their direction in `age_markers.csv`.
   - Regulons: join AUCell on the cell index (only the SCENIC-sampled cells have values; report how many cells matched per donor) and do the same per-donor summary for each regulon with ≥10 targets.
   - Hub TFs: for every TF in `hub_tfs.csv` for this cell type, report whether its regulon activity rises or falls along pseudotime, and whether that agrees with `direction_activity` and `activity_change_all` in `hub_tfs.csv`. For a cell type whose GRN folder has a second-seed file (`regulons_<tag>_seed1.csv`), set `found_in_seed1` per regulon to `True` or `False` by matching against it; for the others set `not_tested`.
   - Do not use MAGIC-imputed values for these tests (imputation creates correlations between genes). Palantir gene trends (`palantir.presults.compute_gene_trends`) may be plotted for a few top genes as illustration only.

## Keep in mind
- Run one cell type at a time and save its outputs before moving on, so a crash does not lose earlier ones.
- A single `run_python` call is limited to 600 seconds. Load one sample at a time when pooling, and keep only the cells of the current cell type.
- Report seeds for cell sampling and Palantir. Palantir's fate probabilities and entropy assume branching differentiation: keep them, do not interpret them as aging fates.
- Use gene symbols in all tables. Do not change the processed files, trees, cell type labels or GRN outputs. Keep the runner's default age-blind root behavior intact; use its explicit `--root-sample` option for this age-anchored run.
- Reprogramming trajectories (Yamanaka factor data) are part of Step 3 in `docs/TASKS.md`, but this data set has no such samples. Do not look for or download any; note it in the log.
- If the axis does not follow age, that is a valid result. Report it plainly; do not tune genes, roots or the cell cap until it does.

## Stop here
This stage ends once the pseudotime per cell, the donor-level age tests and the gene and regulon tables are saved. Do not run CellOracle, scGPT, GEARS or any perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs with the parameters you settled on, not your earlier attempts. It builds the pooled inputs, calls `run_palantir.py` once per cell type through `subprocess.run` with `sys.executable`, then runs the analysis. Do not call it before the analysis is complete.

Under `{results_dir}/`, per cell type, next to `run_palantir.py`'s outputs, which you only add columns to:
- `pseudotime_<cell_type_tag>.h5ad` with `obs['pseudotime_age']` added (raw Palantir values rooted in the youngest included healthy donor). Do not claim that rooting at the youngest healthy donor proves older cells lie later. The next stage feeds this file to CellOracle (`src/06_perturbation/run_celloracle.py`), which stops if any of these is missing:

  | where | what |
  |---|---|
  | `X` | log-normalized values, HVGs only |
  | `layers['counts']` | raw counts of the same cells and HVGs, taken from the processed files. CellOracle rebuilds all-gene counts from the processed files and checks them against this layer to confirm the cells were matched |
  | `var['symbol']` | gene symbols (`var_names` stay Ensembl IDs) |
  | `obs_names` | `<sample id>_<barcode>`, e.g. `1931_<barcode>`, so each cell can be found again in `Sample_1931_processed.h5ad` |
  | `obs` | `sample` (`Sample_<id>`), `age`, `age_group` (`young`/`old`), `healthy`, `pseudotime_age` |
  | `obsm['X_umap']` | the UMAP from step 3 |
- `pseudotime_cells_<cell_type_tag>.csv` with age, healthy, `pseudotime_age` and `dpt_pseudotime_age` added

And across cell types:
- `excluded_samples.txt`: the excluded donors, one `Sample_<id>` per line (empty if none). The perturbation stage passes them to its runner.
- `pseudotime_donor_check.csv`: per cell type × donor, `sample`, `tissue`, `cell_type`, `age`, `healthy`, `sex`, `disease_status`, `age_group` (the young/old split used here), `n_cells`, `mean_pseudotime`, `median_pseudotime`
- `pseudotime_age_tests.csv`: per cell type, Spearman (all and healthy) with p-values, leave-one-donor-out rho range, Mann-Whitney young vs old, no post-hoc reversal, root stability, Palantir vs DPT rho, correlation with counts and percent mito
- `pseudotime_genes.csv`: per cell type × gene, median within-donor rho, donors with the same sign, whether it is an age marker and whether its direction matches
- `pseudotime_regulons.csv`: the same per regulon, with a hub TF flag
- `pseudotime_hub_tfs.csv`: per cell type × hub TF, direction along pseudotime, `direction_activity`, `activity_change_all`, agreement with the GRN age direction, and derived `found_in_seed1` (`True`, `False`, or `not_tested`). This is, with the pseudotime column, the input for the perturbation step.

Write `{results_dir}/pseudotime_decision_log.md`, keeping it very short:
- which de_markers and grn folders were used (and whether the de_markers folder matches the one GRN used), the young/old split, the GRN tag → cell type mapping
- **excluded donors:** each one's sample id, age and disease, and why its age counts as an outlier (e.g. its distance from the next youngest donor); or "none excluded" and why no age was far enough out
- **root donor:** its sample id, age, sex and disease; that it is the youngest included healthy donor; every included donor younger than it, with age and disease, and that each was kept in the analysis but not used as root because it is not healthy; the age gap to the youngest included donor
- which groups were run or skipped, cells × genes and the per-donor cap
- HVG count, PCs, diffusion components, root cells, and that no post-hoc reversal was applied
- how strongly cells grouped by donor
- what you re-ran and why

Then end with a brief summary: per cell type, whether pseudotime follows age (all donors and healthy only), the genes, regulons and hub TFs that change most consistently along it, and anything you are unsure about.
