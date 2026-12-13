# scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

**Failed cell types** (see `scgpt_<tag>.log`): brain_astrocytes, brain_neurons, brain_oligodendrocyte_progenitor_cells, brain_oligodendrocytes

## Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.
