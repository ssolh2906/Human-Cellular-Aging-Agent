# Pseudotime (Palantir) decision log – heart

**Inputs.** GRN: `analysis_results/grn_20261206_163454` (newest with hub_tfs.csv). Age markers: `analysis_results/de_markers_20261206_162541`, the same de_markers folder the GRN log names (matches). Markers are exploratory (almost none pass FDR); per cell type I used the GRN rule (nominal all-donor hits listed for that cell type, direction = sign of old-vs-young log2FC in that cell type's DE table; Ensembl-only symbols dropped).

**Young/old split** (as GRN/DE): `age_group` young = 9, 27, 39, 40, 44, 53 (53 = diabetic); old = 58-75. Healthy contrast: 39, 40, 44 vs 68, 71, 75 (disease_status normal). 13 heart donors, brain skipped. One sample per donor; the unit of every age test is the donor.

**Script note.** The task names `src/05_pseudotime/run_palantir.py`; that file does not exist. The only script in the folder is `run_pseudotime.py`, whose docstring/steps match the description exactly (its own docstring calls it run_palantir.py). I ran it unchanged (`--seed 0`). Please confirm that is the intended tool.

**Mapping GRN tag -> obs['cell_type']:** cardiomyocytes -> "cardiomyocytes"; endocardial_cells -> "endocardial cells"; endothelial_cells -> "endothelial cells"; fibroblasts -> "fibroblasts"; macrophages -> "macrophages"; pericytes -> "pericytes". Nothing merged (the GRN log has no merge). `unknown` excluded.

**Flags.** The processed files have no `obs['cell_type_flag']`. I took the flags from `celltype_labels.csv` (per sample x bubble = obs['leiden']) and removed flagged cells: fibroblast bubbles in 1932 (65 cells) and 1950 (99), pericyte bubble in 1933 (17, tiny) -> 8131 fibroblasts, 2562 pericytes (GRN had 8228 / 2579).

**Groups run: all 6** (each 13 donors, >=20 cells per donor, 3 vs 3 healthy). Skipped: none from this list; T, NK, mast, lymphatic, smooth muscle, neurons, adipocytes, monocytes were not in the GRN run.

**Cells and cap.** Cell sampling replicates the GRN stage exactly (seed 0, same order, cap = max(200, lower quartile of donor counts)), then flagged cells removed, so cells are a subset of the SCENIC cells (all AUCell cells matched). Cells x genes after cap: cardiomyocytes 6369 (cap 548, donors 195-548), endocardial 2366 (cap 200, 56-200), endothelial 6695 (585, 195-585), fibroblasts 8131 (653, 521-653), macrophages 5943 (484, 347-484), pericytes 2562 (209, 91-209). Largest/smallest donor ratio: 2.8 / 3.6 / 3.0 / 1.3 / 1.4 / 2.3.

**Matrix.** X already log-normalized (no re-normalization). Genes shared by all donors (inner join, 11.8k-13.6k genes), genes in >=10 cells, XIST/TSIX/chrY removed (most sex genes already dropped by the inner join), 2000 HVGs (scanpy seurat flavor on pooled cells, no donor batch key). No donor batch correction. Age markers that landed in the HVG set by chance: cardiomyocytes 17/70, endocardial 22/68, endothelial 30/85, fibroblasts 39/135, macrophages 13/79, pericytes 22/86 (not added on purpose). Palantir run for HVG expression only.

**PCA.** 50 PCs on scaled HVGs, kept PCs with variance > 2x the mean of PCs 31-50 (clamped 10-40): 12 (cardiomyocytes, fibroblasts, macrophages) or 10 (others). The spectrum is flat (first 10-12 PCs explain only 5-7%).

**Palantir.** seed 0; multiscale diffusion components: cardiomyocytes 2, endocardial 8, endothelial 6, fibroblasts 7, macrophages 5, pericytes 2. Roots (lowest DC1, chosen without age): cardiomyocytes 1950_TWCM-13-47_TACGGATCAGATCTGT, endocardial 1945_..._AGAGCGAAGCTAGCCC, endothelial 1945_..._AGTGAGGCAATGGTCT, fibroblasts 1941_..._ATTCTACGTTGAACTC, macrophages 1945_..._TACGGTAGTTTGTTGG, pericytes 1936_..._TGGTTAGTCACTCCTG.

**Orientation.** Reversed (1 - pseudotime, also for DPT) for cardiomyocytes, endocardial, endothelial, macrophages, pericytes; fibroblasts kept. Orientation uses age, so the sign of rho in the "all donors" test is positive by construction; the reversal does not change two-sided p-values. The raw correlation was near zero in most cell types.

**Donor mixing.** Cells cluster strongly by donor (median share of 30 nearest neighbours from the same donor; chance ~0.08): cardiomyocytes 0.77, fibroblasts 0.53, endocardial 0.50, macrophages 0.43, endothelial 0.30, pericytes 0.30. The pseudotime therefore mostly orders donors / donor-specific states, not aging. In cardiomyocytes two donors (9 y and 68 y) sit at the low end and the other 11 all at ~0.95.

**Tests.** Permutation p (exact for 6 healthy donors, 100k permutations for 13) for Spearman of donor mean pseudotime vs age; leave-one-donor-out; Mann-Whitney young vs old. Within-donor Spearman gene/regulon vs pseudotime; "consistent" = same sign in >=77% of donors, >=10 donors, |median rho|>=0.1; sign test (binomial) across donors with BH. No MAGIC; Palantir gene-trend plots not made.

**Re-runs.** Palantir was run once per cell type (all `done`). Only re-run: the pooling/plotting code once (a pandas/pyarrow indexing error in the purity step, a matplotlib keyword). No tuning of genes, roots or cap. No Yamanaka/reprogramming samples in this data set, so none used.

**Caveats.** Macrophage root stability min rho -0.42 (one alternative root from donor 1941), endothelial 0.89: those axes are unstable. Age and disease overlap; healthy n = 6.
