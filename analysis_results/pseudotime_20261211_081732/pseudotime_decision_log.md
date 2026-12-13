# Pseudotime decision log (brain)
- de_markers: `analysis_results/de_markers_20261211_071939` = the folder GRN used (same). Read its log: no gene passes FDR meaningfully, markers are exploratory. grn: `analysis_results/grn_20261211_072447` (has hub_tfs.csv). bubbletree: `analysis_results/bubbletree_20261211_071828`.
- Young/old split = GRN's: young <50 (3443 35y MS, 3447 34y MS, 3458 34y healthy), old >=50 (3444 50y MS, 3450 68y, 3455 64y, 3460 61y healthy). Healthy donors: young = 3458 only; old = 3450, 3455, 3460.
- Excluded donors: none (all adults 34-68, no outlier). `excluded_samples.txt` is empty.
- Root: Sample_3458 (34 y, healthy). Tied in age with 3447 (34 y, MS); I picked the healthy one. Root cell = donor-medoid in multiscale space (cells in `palantir_*.log`); 4 alternative roots from the same donor.
- One batch: all 7 donors are the same study and chemistry (10x 3' v2). No batch correction applied. Tissue = brain only. No reprogramming (Yamanaka) samples exist; none sought.
- GRN tag -> obs['cell_type']: brain_astrocytes->astrocytes, brain_neurons->neurons, brain_oligodendrocyte_progenitor_cells->oligodendrocyte progenitor cells, brain_oligodendrocytes->oligodendrocytes (phagocytes tag not run).
- Cells excluded: `unknown` and cells in bubbles flagged in de_markers `celltype_labels.csv` (flags are not in the processed obs, so I mapped sample+leiden to bubble). The GRN run did not drop flagged cells, so AUCell overlap is partial (see `aucell_match_per_donor.csv`). Flagging removed all astrocytes of 3447 and all oligodendrocytes of 3460.
- DEVIATION: the rule "at least 2 healthy donors per age group" cannot be met by any group (only 1 healthy young donor). I used >=2 donors per age group (all donors) and >=20 cells per donor, as the GRN/DE stages did. Healthy-only tests therefore use 1 young + 3 old donors (oligodendrocytes 1 + 2) and are very weak.
- Run: astrocytes 1512 cells (6 donors; young 3443, 3458; old 4), neurons 4200 (7), OPC 1263 (7), oligodendrocytes 2602 (6; young 3; old 3444, 3450, 3455). Skipped: phagocytes (no root-donor cells; no healthy young), endothelial, unknown.
- Per-donor cap, same as GRN, rng seed 0: astrocytes 270 (largest/smallest 1.25), neurons 600 (1.0), OPC 200 (2.2), oligodendrocytes 500 (4.9, donor 3458 has 102 cells). Each matrix: 2000 HVGs (seurat flavour on pooled log X, no donor batch key; 24-28 sex-linked genes removed first), 19k shared genes before HVG.
- Age markers in HVG set (not added on purpose): astrocytes 39/142, neurons 37/104, OPC 36/131, oligodendrocytes 54/125.
- New PCA on scaled HVGs: PCs = 10 (astrocytes, OPC, oligodendrocytes; variance explained 5%, 4%, 3%) and 15 (neurons, 12%), chosen by elbow rule (floor 10). Multiscale diffusion components: 5, 3, 5, 7 (of 10 computed). Palantir seed 0, 30 neighbours, 500 waypoints.
- Donor mixing (median share of 30 nearest neighbours from the same donor, expected if mixed ~0.14-0.19): astrocytes 0.72, neurons 0.38, OPC 0.48, oligodendrocytes 0.79. Cells cluster strongly by donor (root donor 3458 forms its own island in astrocytes), so every axis is largely a donor-level ordering. See `donor_separation.csv`.
- No post-hoc reversal. `pseudotime_age` / `dpt_pseudotime_age` are the raw root-defined values.
- Re-runs: none for Palantir; pooled inputs and runner run once each. The whole script was re-run once from scratch to confirm identical outputs.
- Checks that the age tests are descriptive: root was picked by age.

# Summary
No cell type shows an axis that follows age; label "axis does not follow age" in all tables.
| cell type | rho all (exact p) | rho healthy (p) | LODO rho (all) | root stability min | Palantir vs DPT |
|---|---|---|---|---|---|
| astrocytes | 0.49 (0.36) | 0.40 (0.75) | 0.10 to 0.80 | 1.00 | 0.90 |
| neurons | -0.50 (0.25) | -0.20 (0.92) | -0.77 to -0.31 | 0.22 (1 of 4 roots) | 0.57 |
| OPC | 0.05 (0.92) | 1.00 (0.08) | -0.37 to 0.43 | 1.00 | 0.83 |
| oligodendrocytes | 0.23 (0.65) | 1.00 (0.33) | -0.36 to 0.50 | 0.33 (1 of 4 roots) | 0.62 |
- Mostly the axis separates the root donor 3458 (low) from all others (near equal). OPC and oligodendrocyte healthy rho = 1.0 is 4 (3) donors with the root as the lowest and tiny differences among old donors; with one young healthy donor it is not evidence of aging. Mann-Whitney young vs old is never significant (smallest exact p 0.23 all, 0.5 healthy).
- Neurons: axis runs towards a small group of cells with inhibitory-neuron genes (ERBB4, GAD1/GAD2, SLC6A1, rho 0.5-0.6 in all 7 donors) and falls for SATB2 (excitatory) regulon, so it is a neuron-subtype axis (merged excitatory/inhibitory), not age. Root stability is low for neurons and oligodendrocytes (one alternative root), so those axes are not stable.
- Counts/mito correlations are weak to moderate (|rho| <=0.39; strongest pct_mt 0.39 in neurons), so a technical axis is not the main driver but cannot be excluded.
- Genes/regulons: per-donor sign-consistent genes are mostly weak (|median rho| ~0.1-0.2) except neurons. Age markers that rise/fall consistently and also match their age direction: astrocytes 10, neurons 6, OPC 10, oligodendrocytes 17 (of 29, 58, 29, 58 consistent markers); with a non-age axis this is chance-level (about a third to a half). Consistent regulons: neurons MAF, ZBTB20, BACH2, SOX6 up, SATB2 down; astrocytes SMAD9 up, TCF7L2/GLI3 down; OPC and oligodendrocytes TCF4 up (weak, rho 0.1-0.2).
- Hub TFs (10 tested, `pseudotime_hub_tfs.csv`): rho small. Neurons KLF9 (-0.29, 6/7 donors) and OPC FOS (-0.14, 6/7) fall along pseudotime, in line with the GRN direction; all others are near 0 or inconsistent. Direction agreement with GRN is not meaningful since the axis is not age. found_in_seed1: JUN (astrocytes) True; others not_tested. SKI (phagocytes) not run.
- Unsure: tie at youngest age (3447 vs 3458; different root would change results, especially for the root-donor island); small donor numbers (n=6-7, 1 healthy young); flagged-cell removal makes AUCell coverage partial; HVG selection includes many age markers; MS and age are confounded.
