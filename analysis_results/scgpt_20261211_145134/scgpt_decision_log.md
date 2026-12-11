# scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

## Settings
- Model: `/app/data/scgpt/whole_human`; tokens per cell 1200 (top expressed genes, no random sampling); binning ties sent to the middle bin (deterministic).
- Cells per donor (max): 100; random null TFs requested: 100; seed 0.
- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, on all donors and on healthy donors; empirical p against the random TFs in the same mode.

## Cell types
| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |
|---|---|---|---|---|---|---|---|
| heart cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 2.0 of 2 | 100.0 | 258.0 |  |
| heart endocardial cells | cuda (NVIDIA GeForce RTX 5090) | - | nan | nan of 0 | nan | nan |  |
| heart fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 7.0 of 7 | 100.0 | 244.0 |  |
| heart smooth muscle cells | cuda (NVIDIA GeForce RTX 5090) | 4/4 | 710.0 | 17.0 of 17 | 100.0 | 154.0 |  |

**Failed cell types** (see `scgpt_<tag>.log`): heart_endothelial_cells, heart_macrophages, heart_pericytes

## Results (exploratory)
- 26 hub pairs scored; all-donor p<0.05: 3; p<0.10 in both scorings: 6; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_023734`): 25 hubs scored by both; Spearman rho of null percentiles 0.23; same cosine sign 16/25; p<0.10 in both scorings in both models: 2.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| heart smooth muscle cells | KLF7 | knockout | 0.010 / 0.010 | 0.010 / 0.010 |
| heart smooth muscle cells | THRB | knockout | 0.050 / 0.030 | 0.020 / 0.020 |
| heart smooth muscle cells | NFIC | knockout | 0.010 / 0.051 | 0.257 / 0.287 |
| heart smooth muscle cells | NFIA | knockout | 0.059 / 0.071 | 0.129 / 0.129 |
| heart smooth muscle cells | FOXO1 | knockout | 0.069 / 0.071 | 0.436 / 0.515 |
| heart smooth muscle cells | SOX6 | knockout | 0.079 / 0.051 | 0.485 / 0.446 |
| heart smooth muscle cells | MAFK | knockout | 0.267 / 0.374 | 0.020 / 0.020 |
| heart smooth muscle cells | KLF12 | knockout | 0.465 / 0.576 | 0.020 / 0.020 |
| heart smooth muscle cells | KLF3 | knockout | 0.683 / 0.657 | 0.030 / 0.040 |

## Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.
