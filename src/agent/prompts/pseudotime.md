# HH
Order the cells of each **heart** cell type along a continuous axis with Palantir, and test whether that axis follows donor age. Then stop.

Heart only: skip every brain sample (tissue = brain).

## Input
- Processed data: `output/processed_h5ad/Sample_<id>_processed.h5ad`. `X` is log-normalized, raw counts are in `layers['counts']`, cell types in `obs['cell_type']` and flags in `obs['cell_type_flag']` (set by the de_markers stage; `unknown` = unlabeled). `var_names` are **Ensembl IDs**; gene symbols are in `var['symbol']`. Each sample was QC'd and PCA'd on its own, so its stored `obsm['X_pca']`, neighbor graph and UMAP cannot be compared across samples.
- GRN results: the newest `analysis_results/grn_<YYYYMMDD_HHMMSS>/` that has `hub_tfs.csv`. Print the folder you use. Read its `grn_decision_log.md` first. It has, per cell type: `aucell_<cell_type_tag>.parquet` (cells × regulons, only the cells sampled for SCENIC), `regulons_<cell_type_tag>.csv`, `regulon_age_tests.csv`, and `hub_tfs.csv`. Check the AUCell index format (it should be `<sample>_<barcode>`) before joining. If no GRN folder has `hub_tfs.csv`, report it and stop.
- Age markers: the `de_markers` folder named in the GRN decision log, so both stages use the same markers. If that folder does not exist, use the newest `analysis_results/de_markers_<YYYYMMDD_HHMMSS>/` that has `age_markers.csv`, and say clearly that it differs from the one GRN used. Print the folder you use and read its `de_markers_decision_log.md`: no gene passed FDR, so the markers are exploratory candidates.
- `data/broad/metadata.json` for age, tissue, sex and disease status.
- Palantir is installed in your kernel: `import palantir`. It follows the Palantir basic tutorial (diffusion maps → multiscale space → `run_palantir`). If the import fails, report the error and stop. Do not install packages.

## Design
Use the same young/old split as the GRN run (read it from its decision log) and say what it is, so the two stages agree. Same donor logic as the DE and GRN stages: one sample per donor, so every cell of a donor has the same age, and the unit for any age test is the donor, not the cell. Age overlaps with disease; the healthy/normal contrast is 39, 40, 44 vs 68, 71, 75. Report every age test on all donors and on healthy/normal donors only.

Pseudotime tools were built for differentiation, where early and late cells sit in the same sample. Here they do not, so the axis Palantir finds may reflect cell state, stress or donor identity instead of aging. Treat "pseudotime follows age" as a hypothesis to test, not a given.

To keep that test fair:
- Build the axis without using age: genes come from highly variable genes, not from the age markers, and the root cell is chosen without looking at donor age.
- Use age for one thing only before testing: if old donors come out earlier than young ones, reverse the axis (`1 - pseudotime`), and say that you did.
- Do not batch-correct by donor (Harmony, BBKNN, ComBat, scVI with donor as batch). Each donor has exactly one age, so removing donor differences also removes age. All heart samples are 10x 5' v1, so there is no chemistry batch to correct.

## Steps
1. **Choose cell types.** Use the same cell type groups and tags as the GRN run, so pseudotime and regulon activity describe the same cells. The GRN decision log lists them; some groups merge two `obs['cell_type']` labels (e.g. `endothelial_endocardial_cells`, `macrophages_monocytes`). Print the mapping from GRN tag to `obs['cell_type']` labels you use. Keep only groups with at least 2 healthy donors per age group and ≥20 cells per donor. Exclude `unknown` and flagged cells. Say which groups you run and which you skip.
2. **Pooled matrix per cell type** (in your kernel).
   - Concatenate that cell type's cells from all heart donors. Make the cell index `<sample>_<barcode>` so it matches the GRN AUCell files, and keep `sample`, `age`, `sex`, `disease_status`, `healthy` in `obs`.
   - Cap cells per donor with a fixed seed, as in the GRN stage, so the largest donors do not define the axis. Report the cap and the largest/smallest donor ratio.
   - `X` is already log-normalized. Do not normalize or log-transform again (skip the tutorial's `normalize_per_cell` and `palantir.preprocess.log_transform`).
   - Select highly variable genes on the pooled cells (e.g. 1,500–3,000). Remove sex-linked genes (XIST, TSIX and chrY genes, using `var['chrom']` from `add_gene_info`) before selecting, since sex differs between donors. Say whether any age markers ended up in the HVG set, but do not add them on purpose.
   - Run a new PCA on the pooled cells. Pick the number of components from the explained variance and report it.
3. **Check how much donors separate before running Palantir.** Compute the neighbor graph and a UMAP on the new PCA. Plot the UMAP coloured by donor, by age and by disease, and view them. Also measure, for each cell, the share of its ~30 nearest neighbors from the same donor, and report the median per donor. If cells cluster almost purely by donor, say so clearly: then any pseudotime mostly orders donors, and the result needs to be read as a donor-level ordering.
4. **Run Palantir** per cell type.
   - `palantir.utils.run_diffusion_maps(ad, n_components=10)`, then `palantir.utils.determine_multiscale_space(ad)`. Plot the diffusion components (`palantir.plot.plot_diffusion_components`) and view them.
   - Root without age: `palantir.utils.early_cell(ad, celltype=<the cell type>, celltype_column='cell_type')` picks a cell at an extreme of the diffusion components; if it fails, take the cell with the lowest or highest value of the first multiscale component. Print the root cell and its donor.
   - `palantir.core.run_palantir(ad, root, num_waypoints=500, seed=0)`. Keep `palantir_pseudotime` and `palantir_entropy`. Do not set `terminal_states`. Palantir's fate probabilities assume branching differentiation; save them but do not interpret them as aging fates.
   - Orientation: compute mean pseudotime per donor. If it decreases with age, reverse the axis and say so.
5. **Robustness.**
   - Re-run with 3 to 5 other roots (other extremes of the diffusion components, or random cells from the same end) and report the Spearman correlation between the pseudotimes.
   - Run scanpy diffusion pseudotime as a second method on the same PCA (`sc.pp.neighbors`, `sc.tl.diffmap`, `adata.uns['iroot']` = the same root, `sc.tl.dpt`) and report its Spearman with Palantir.
   - Report the Spearman of pseudotime with total counts and with percent mitochondrial reads per cell. A strong correlation means the axis may be technical.
6. **Test against age at the donor level.**
   - Per donor, take the mean and median pseudotime.
   - Spearman of donor mean pseudotime vs age, on all donors and on healthy donors only. Use an exact or permutation p-value (with 6 healthy donors, the smallest possible two-sided p is about 0.003).
   - Leave-one-donor-out: drop each donor in turn and recompute; report the range of rho.
   - Young vs old on donor means (Mann-Whitney), all and healthy only.
   - Plot donor mean pseudotime by age, one point per donor, colour = disease, shape = sex, and view it. Also plot the per-donor pseudotime distributions (violin or box, ordered by age).
7. **Genes and regulons along the axis.** Do this for every cell type, but label results from cell types where step 6 shows no consistent age trend as "axis does not follow age".
   - For each gene in the HVG set plus the age markers: Spearman of expression vs pseudotime within each donor, then summarize across donors (median rho, number of donors with the same sign). A gene counts only if the sign holds in most donors; a pooled per-cell p-value is not evidence on its own, because cells are not independent.
   - Mark which age markers rise or fall along the axis, and whether that matches their direction in `age_markers.csv`.
   - Regulons: join AUCell on the cell index (only the SCENIC-sampled cells have values; report how many cells matched per donor) and do the same per-donor summary for each regulon with ≥10 targets.
   - Hub TFs: for every TF in `hub_tfs.csv` for this cell type, report whether its regulon activity rises or falls along pseudotime, and whether that agrees with its `activity_change_with_age` in `hub_tfs.csv`. The GRN log notes that some hub regulons were unstable across seeds (`found_in_seed1`); carry that column into your table.
   - Do not use MAGIC-imputed values for these tests (imputation creates correlations between genes). Palantir gene trends (`palantir.presults.compute_gene_trends`) may be plotted for a few top genes as illustration only.

## Keep in mind
- Run one cell type at a time and save its outputs before moving on, so a crash does not lose earlier ones.
- A single `run_python` call is limited to 600 seconds. Load one sample at a time when pooling, and keep only the cells of the current cell type.
- Report seeds for cell sampling and Palantir.
- Use gene symbols in all tables. Do not change the processed files, trees, cell type labels or GRN outputs.
- Reprogramming trajectories (Yamanaka factor data) are part of Step 3 in `docs/TASKS.md`, but this data set has no such samples. Do not look for or download any; note it in the log.
- If the axis does not follow age, that is a valid result. Report it plainly; do not tune genes, roots or the cell cap until it does.

## Stop here
This stage ends once the pseudotime per cell, the donor-level age tests and the gene and regulon tables are saved. Do not run CellOracle, scGPT, GEARS or any perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs with the parameters you settled on, not your earlier attempts. Do not call it before the analysis is complete.

Under `{results_dir}/`, save per cell type:
- `pseudotime_<cell_type_tag>.h5ad`: the pooled cells with the new PCA, diffusion components, UMAP and `obs['palantir_pseudotime']` (oriented young → old), `obs['palantir_entropy']`, `obs['dpt_pseudotime']`, and donor metadata. This is the input for the perturbation step (CellOracle reads a pseudotime column from `obs`).
- `pseudotime_cells_<cell_type_tag>.csv`: cell, sample, age, healthy, palantir_pseudotime, dpt_pseudotime, entropy

And across cell types:
- `pseudotime_donor_check.csv`: per cell type × donor, age, healthy, sex, disease, n_cells, mean and median pseudotime
- `pseudotime_age_tests.csv`: per cell type, Spearman (all and healthy) with p-values, leave-one-donor-out rho range, Mann-Whitney young vs old, whether the axis was reversed, root stability, Palantir vs DPT rho, correlation with counts and percent mito
- `pseudotime_genes.csv`: per cell type × gene, median within-donor rho, donors with the same sign, whether it is an age marker and whether its direction matches
- `pseudotime_regulons.csv`: the same per regulon, with a hub TF flag
- `pseudotime_hub_tfs.csv`: per cell type × hub TF, direction along pseudotime, agreement with the GRN age direction, `found_in_seed1`. This is, with the pseudotime column, the input for the perturbation step.

Write `{results_dir}/pseudotime_decision_log.md`, keeping it very short:
- which de_markers and grn folders were used (and whether the de_markers folder matches the one GRN used), the young/old split, the GRN tag → cell type mapping, which groups were run or skipped, cells × genes and the per-donor cap
- HVG count, PCs, diffusion components, root cells, whether the axis was reversed
- how strongly cells grouped by donor
- what you re-ran and why

Then end with a brief summary: per cell type, whether pseudotime follows age (all donors and healthy only), the genes, regulons and hub TFs that change most consistently along it, and anything you are unsure about.
