# scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

## Settings
- Model: `/app/data/scgpt/whole_human`; tokens per cell 1200 (top expressed genes, no random sampling); binning ties sent to the middle bin (deterministic).
- Cells per donor (max): 100; random null TFs requested: 100; seed 0.
- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, on all donors and on healthy donors; empirical p against the random TFs in the same mode.

## Cell types
| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |
|---|---|---|---|---|---|---|---|
| brain astrocytes | cuda (NVIDIA GeForce RTX 5090) | 2/4 | 600 | 1 of 1 | 100 | 135 |  |
| brain neurons | cuda (NVIDIA GeForce RTX 5090) | 3/4 | 700 | 3 of 3 | 100 | 150 |  |
| brain oligodendrocyte progenitor cells | cuda (NVIDIA GeForce RTX 5090) | 3/4 | 689 | 4 of 4 | 100 | 141 |  |
| brain oligodendrocytes | cuda (NVIDIA GeForce RTX 5090) | 3/3 | 600 | 2 of 2 | 100 | 107 |  |

## Results (exploratory)
- 10 hub pairs scored; all-donor p<0.05: 0; p<0.10 in both scorings: 1; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_082549`): 10 hubs scored by both; Spearman rho of null percentiles -0.27; same cosine sign 9/10; p<0.10 in both scorings in both models: 1.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| brain neurons | MEF2D | overexpression | 0.069 / 0.069 | 0.029 / 0.029 |
| brain oligodendrocyte progenitor cells | ATF2 | overexpression | 0.129 / 0.337 | 0.013 / 0.025 |
| brain neurons | KLF9 | overexpression | 0.168 / 0.337 | 0.029 / 0.029 |
| brain oligodendrocyte progenitor cells | FOS | overexpression | 0.465 / 0.337 | 0.013 / 0.013 |
| brain neurons | GABPA | overexpression | 0.614 / 0.614 | 0.043 / 0.043 |
| brain oligodendrocytes | FOS | overexpression | 0.733 / 0.792 | 0.017 / 0.017 |

## Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.
