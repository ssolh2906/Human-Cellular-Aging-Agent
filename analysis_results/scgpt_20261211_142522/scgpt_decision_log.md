# scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

## Settings
- Model: `/app/data/scgpt/whole_human`; tokens per cell 1200 (top expressed genes, no random sampling); binning ties sent to the middle bin (deterministic).
- Cells per donor (max): 100; random null TFs requested: 100; seed 0.
- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, on all donors and on healthy donors; empirical p against the random TFs in the same mode.

## Cell types
| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |
|---|---|---|---|---|---|---|---|
| heart cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 1.0 of 1 | 100.0 | 257.0 |  |
| heart endocardial cells | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1170.0 | 1.0 of 1 | 100.0 | 251.0 |  |
| heart endothelial cells | cuda (NVIDIA GeForce RTX 5090) | 4/7 | 1100.0 | 1.0 of 1 | 100.0 | 201.0 |  |
| heart fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 14.0 of 14 | 100.0 | 256.0 |  |
| heart macrophages | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 1.0 of 1 | 100.0 | 232.0 |  |
| heart neurons | cuda (NVIDIA GeForce RTX 5090) | - | nan | nan of 0 | nan | nan |  |
| heart pericytes | cuda (NVIDIA GeForce RTX 5090) | 4/3 | 700.0 | 5.0 of 5 | 100.0 | 134.0 |  |
| heart smooth muscle cells | cuda (NVIDIA GeForce RTX 5090) | 3/2 | 486.0 | 6.0 of 6 | 100.0 | 113.0 |  |

## Results (exploratory)
- 29 hub pairs scored; all-donor p<0.05: 4; p<0.10 in both scorings: 3; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_103114`): 26 hubs scored by both; Spearman rho of null percentiles -0.01; same cosine sign 14/26; p<0.10 in both scorings in both models: 1.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| heart smooth muscle cells | THRB | knockout | 0.069 / 0.020 | 0.059 / 0.050 |
| heart pericytes | CREB3L2 | knockout | 0.010 / 0.061 | 0.069 / 0.178 |
| heart pericytes | BHLHE40 | knockout | 0.059 / 0.082 | 0.020 / 0.406 |
| heart smooth muscle cells | ELF1 | knockout | 0.158 / 0.050 | 0.050 / 0.050 |
| heart cardiomyocytes | NFIA | overexpression | 0.277 / 0.228 | 0.050 / 0.050 |
| heart smooth muscle cells | TCF7L2 | knockout | 0.545 / 0.317 | 0.010 / 0.020 |

## Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.
