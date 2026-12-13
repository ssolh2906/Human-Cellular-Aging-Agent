# scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

## Settings
- Model: `/app/data/scgpt/whole_human`; tokens per cell 1200 (top expressed genes, no random sampling); binning ties sent to the middle bin (deterministic).
- Cells per donor (max): 100; random null TFs requested: 100; seed 0.
- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, on all donors and on healthy donors; empirical p against the random TFs in the same mode.

## Cell types
| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |
|---|---|---|---|---|---|---|---|
| cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 2 of 2 | 100 | 260 |  |
| endocardial cells | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1156 | 1 of 1 | 100 | 248 |  |
| fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 19 of 19 | 100 | 270 |  |
| macrophages | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 2 of 2 | 100 | 236 |  |
| pericytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 4 of 4 | 100 | 207 |  |

## Results (exploratory)
- 28 hub pairs scored; all-donor p<0.05: 5; p<0.10 in both scorings: 0; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261210_065524`): 26 hubs scored by both; Spearman rho of null percentiles 0.02; same cosine sign 13/26; p<0.10 in both scorings in both models: 0.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| cardiomyocytes | JUND | knockout | 0.119 / 0.092 | 0.032 / 0.084 |
| cardiomyocytes | ATF3 | knockout | 0.317 / 0.034 | 0.011 / 0.021 |

## Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.
