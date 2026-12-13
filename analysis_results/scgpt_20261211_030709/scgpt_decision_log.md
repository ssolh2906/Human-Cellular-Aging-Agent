# scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

## Settings
- Model: `/app/data/scgpt/whole_human`; tokens per cell 1200 (top expressed genes, no random sampling); binning ties sent to the middle bin (deterministic).
- Cells per donor (max): 30; random null TFs requested: 30; seed 0.
- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, on all donors and on healthy donors; empirical p against the random TFs in the same mode.

## Cell types
| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |
|---|---|---|---|---|---|---|---|
| heart cardiomyocytes | cpu (default) | 4/8 | 360.0 | 2.0 of 2 | 30.0 | 2452.0 |  |
| heart endocardial cells | cpu (default) | - | nan | nan of 0 | nan | nan |  |
| heart endothelial cells | cpu (default) | 4/8 | 360.0 | 4.0 of 4 | 30.0 | 2319.0 |  |
| heart fibroblasts | cpu (default) | 4/8 | 360.0 | 7.0 of 7 | 30.0 | 2626.0 |  |
| heart macrophages | cpu (default) | 4/8 | 360.0 | 6.0 of 6 | 30.0 | 2737.0 |  |
| heart pericytes | cpu (default) | 4/8 | 360.0 | 8.0 of 8 | 30.0 | 2710.0 |  |
| heart smooth muscle cells | cpu (default) | 4/4 | 240.0 | 17.0 of 17 | 30.0 | 1802.0 |  |

## Results (exploratory)
- 44 hub pairs scored; all-donor p<0.05: 6; p<0.10 in both scorings: 4; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_023734`): 41 hubs scored by both; Spearman rho of null percentiles 0.35; same cosine sign 24/41; p<0.10 in both scorings in both models: 2.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| heart smooth muscle cells | KLF7 | knockout | 0.032 / 0.032 | 0.010 / 0.010 |
| heart smooth muscle cells | THRB | knockout | 0.032 / 0.032 | 0.020 / 0.020 |
| heart smooth muscle cells | NFIC | knockout | 0.032 / 0.065 | 0.257 / 0.287 |
| heart smooth muscle cells | SOX6 | knockout | 0.032 / 0.032 | 0.485 / 0.446 |
| heart smooth muscle cells | KLF3 | knockout | 0.290 / 0.355 | 0.030 / 0.040 |
| heart smooth muscle cells | MAFK | knockout | 0.355 / 0.419 | 0.020 / 0.020 |
| heart smooth muscle cells | KLF12 | knockout | 0.516 / 0.742 | 0.020 / 0.020 |

## Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.
