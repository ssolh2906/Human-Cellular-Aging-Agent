# PROPOSED laboratory validation plan (untested; for human review)

**Status: proposal only. Nothing here has been tested, validated, or run in a lab. No candidate is a validated target, a rejuvenation candidate, or a drug target.**

## Shared preamble
- Source: `analysis_results/perturbation_20261211_082549` (decision log read first) and scGPT folder `analysis_results/scgpt_20261211_175420`. Tissue: brain only.
- Scores are exploratory direction-of-change cosines from one linear CellOracle simulation on a generic hg19 promoter base GRN (not brain-specific), fitted on **7 brain donors** (3 young <50: 3443, 3447, 3458; 4 old >=50: 3444, 3450, 3455, 3460; ages 34–68, 3 with multiple sclerosis). Healthy-only scoring has **1 young healthy donor** (3458) vs 3 old healthy (oligodendrocytes: 1 vs 2). Age and MS are mixed. No age effect survived FDR in earlier stages, and the pseudotime axis does not follow age.
- **Zero candidates pass BH q<0.05 in both scorings.** The six shortlisted candidates only beat random TFs (empirical p<0.05 in both scorings) and have BH q of 0.056–0.071 (all-donor). Smallest possible empirical p is ~0.013–0.017 because only 58–79 null TFs were available.
- Hubs were selected for age-associated activity and their targets are in the gene set, so beating random TFs partly reflects selection. Null TFs are not matched on expression or out-degree.
- Each TF is counted once per cell type, in its pre-specified mode (all shortlisted: overexpression, because activity falls with age). KO and OE are mirror images of the same linear model (correlation about -1) and are not two pieces of support.
- All-donor and healthy-only scores come from one network fitted on all donors: agreement is consistency, not replication. scGPT (zero-shot) uses the same hubs, donors and selection; it is a second model view, not independent support. scGPT: no hub has p<0.05; only MEF2D (neurons) has p<0.10 in both scorings.
- FOS, ATF2 (and JUN/JUND, not shortlisted) are immediate-early/stress TFs; their age-associated signal may be a tissue-handling artefact, and the GRN log notes they are driven by the single young healthy donor.
- DGIdb (https://dgidb.org/api/graphql) returned records for all 5 genes (see decision log). Records carry no directionality. An empty or irrelevant drug list for a TF is expected. Delivery/feasibility statements marked *(my reasoning)* are not from DGIdb.
- Common design for every candidate: controls = non-targeting/scrambled controls plus mock delivery; use cells from at least 3 independent aged donors/lines with replicates; pre-register that the effect-size threshold and success criteria below are set before looking at data.

## 1. oligodendrocyte progenitor cells × FOS (UNTESTED hypothesis)

**Computational evidence (exploratory)**
- Pre-specified mode: overexpression (lab direction: gain_of_function; activity down_with_age)
- Reversal cosine: all donors 0.113, healthy-only 0.142
- Empirical p vs random TFs: all 0.013, healthy 0.013 (null TFs: 79)
- BH q (within all types): all 0.056, healthy 0.048; passes BH q<0.05 in both: **no**
- Stress/immediate-early flag: **YES**
- scGPT: cosine 0.36/0.48, p all 0.465 / healthy 0.337; **does not support (p>=0.10)** (same donors and selection, so consistency only)

- Stress-gene caveat: expression changes within minutes of tissue handling, so the age signal may be a dissection/protocol artefact, and the activity change is driven by one young healthy donor. The candidate is kept in the plan, not dropped, but an artefact is a live explanation; the first experiment should check whether FOS/ATF2 differences exist in rapidly fixed vs handled tissue or cultures.

**Perturbation to run**
- Gain of function: CRISPRa (dCas9-VPR/SAM, 2–3 independent guides) or FOS ORF/mRNA (LNP or lentiviral, dose titration to restore roughly young-level expression, not supraphysiologic).
- Drug: DGIdb lists 20 interactions (9 with an approved drug: baclofen, bromocriptine, dehydrated alcohol, nimodipine, protein-bound paclitaxel, phenobarbital, pilocarpine, thrombin alfa, ursodiol) but all are NCI-curated records with **no interaction type or directionality**, so none can be matched to a gain-of-function direction; several of these are known to change FOS expression as a downstream marker of neuronal activity (my reasoning), which is not a targeted FOS activator. No drug is proposed.
- Controls: non-targeting guide (CRISPRa) or empty-vector/GFP mRNA; a CRISPRi/siRNA knockdown arm as a sanity check only (mirror image of the same model, not extra support); a known ageing-linked TF from the literature (e.g., FOXO3 OE or a p53/CDKN1A-pathway manipulation, chosen by reviewer) as a positive control for the readouts.

**Cell model**
- primary human OPCs (adult-donor, if obtainable) or iPSC-derived OPCs; if iPSC-derived, note that reprogramming erases most age marks, so age-matched direct-conversion lines are preferable (my reasoning). Donor age range: cells from donors aged ≥60 where primary, or aged-donor-derived lines; passage kept low (≤ P5 for primary) and matched across arms. Primary adult human OPCs are scarce and iPSC-derived OPCs are developmentally young; I could not confirm a validated aged-OPC culture model.
- The simulation was fitted on brain tissue from this project's 7 donors (34–68 y), cell type 'oligodendrocyte progenitor cells'; the culture model is not the same system.

**Readouts**
- **Clocks (I could not confirm validation in any of these cultured brain cell types):** (a) epigenetic: Horvath pan-tissue clock (2013; built on many tissues including brain tissue, but not validated, to my knowledge, in cultured OPCs/oligodendrocytes/neurons) and the Shireby cortical clock (bulk human cortex; not single cell type, not culture); (b) transcriptomic: RNA-seq age predictors such as RNAAgeCalc (bulk tissue-based); no single-cell-type human brain transcriptomic clock that I can confirm. Fallback readout: score the cultures against this project's own young-minus-old signature (note this is circular with the simulation's donors).
- Senescence/stress: CDKN1A, CDKN2A (RT-qPCR), SA-β-gal, SASP cytokines (IL6, IL1B, CXCL8) — interpret cautiously in post-mitotic or glial cells.
- Predicted gene shift: RNA-seq compared with the simulated young-minus-old shift in `perturbation_gene_effects_brain_oligodendrocyte_progenitor_cells.csv` (rows for FOS, overexpression, all_donors/healthy_donors); test whether the sign of change is recovered (e.g., Spearman/cosine over the simulation gene set vs a non-targeting control).

**Feasibility**
- FOS is an immediate-early gene; any OE must be compared against handling/stimulation-induced FOS (e.g., include a mock-handled and a KCl/PMA-stimulated control; a constitutive or inducible low-dose CRISPRa is preferable to strong overexpression, which can itself be a stress/AP-1 effect).
- Expected effect size: small and uncertain, given the weak signal (few donors, no BH pass, generic GRN). Cosines of 0.1 mean the simulated direction is only weakly aligned with the ageing signature *(my reasoning)*.
- Worth pursuing if: the predicted gene shift is recovered beyond the non-targeting control in ≥3 donor lines, and a clock/senescence readout moves in the younger direction without a stress-response artefact. Drop if: no recovery of the predicted shift, effect only at supraphysiologic dose, or the effect is matched by a mock/stress control.

## 2. oligodendrocytes × FOS (UNTESTED hypothesis)

**Computational evidence (exploratory)**
- Pre-specified mode: overexpression (lab direction: gain_of_function; activity down_with_age)
- Reversal cosine: all donors 0.134, healthy-only 0.185
- Empirical p vs random TFs: all 0.017, healthy 0.017 (null TFs: 58)
- BH q (within all types): all 0.056, healthy 0.048; passes BH q<0.05 in both: **no**
- Stress/immediate-early flag: **YES**
- scGPT: cosine 0.24/0.30, p all 0.733 / healthy 0.792; **does not support (p>=0.10)** (same donors and selection, so consistency only)

- Stress-gene caveat: expression changes within minutes of tissue handling, so the age signal may be a dissection/protocol artefact, and the activity change is driven by one young healthy donor. The candidate is kept in the plan, not dropped, but an artefact is a live explanation; the first experiment should check whether FOS/ATF2 differences exist in rapidly fixed vs handled tissue or cultures.

**Perturbation to run**
- Gain of function: CRISPRa (dCas9-VPR/SAM, 2–3 independent guides) or FOS ORF/mRNA (LNP or lentiviral, dose titration to restore roughly young-level expression, not supraphysiologic).
- Drug: DGIdb lists 20 interactions (9 with an approved drug: baclofen, bromocriptine, dehydrated alcohol, nimodipine, protein-bound paclitaxel, phenobarbital, pilocarpine, thrombin alfa, ursodiol) but all are NCI-curated records with **no interaction type or directionality**, so none can be matched to a gain-of-function direction; several of these are known to change FOS expression as a downstream marker of neuronal activity (my reasoning), which is not a targeted FOS activator. No drug is proposed.
- Controls: non-targeting guide (CRISPRa) or empty-vector/GFP mRNA; a CRISPRi/siRNA knockdown arm as a sanity check only (mirror image of the same model, not extra support); a known ageing-linked TF from the literature (e.g., FOXO3 OE or a p53/CDKN1A-pathway manipulation, chosen by reviewer) as a positive control for the readouts.

**Cell model**
- iPSC-derived or primary human oligodendrocytes (mature cultures are hard to obtain; OPC differentiation is the usual route). Donor age range: cells from donors aged ≥60 where primary, or aged-donor-derived lines; passage kept low (≤ P5 for primary) and matched across arms. Mature human oligodendrocyte culture is technically difficult; I could not confirm an established aged model.
- The simulation was fitted on brain tissue from this project's 7 donors (34–68 y), cell type 'oligodendrocytes'; the culture model is not the same system.

**Readouts**
- **Clocks (I could not confirm validation in any of these cultured brain cell types):** (a) epigenetic: Horvath pan-tissue clock (2013; built on many tissues including brain tissue, but not validated, to my knowledge, in cultured OPCs/oligodendrocytes/neurons) and the Shireby cortical clock (bulk human cortex; not single cell type, not culture); (b) transcriptomic: RNA-seq age predictors such as RNAAgeCalc (bulk tissue-based); no single-cell-type human brain transcriptomic clock that I can confirm. Fallback readout: score the cultures against this project's own young-minus-old signature (note this is circular with the simulation's donors).
- Senescence/stress: CDKN1A, CDKN2A (RT-qPCR), SA-β-gal, SASP cytokines (IL6, IL1B, CXCL8) — interpret cautiously in post-mitotic or glial cells.
- Predicted gene shift: RNA-seq compared with the simulated young-minus-old shift in `perturbation_gene_effects_brain_oligodendrocytes.csv` (rows for FOS, overexpression, all_donors/healthy_donors); test whether the sign of change is recovered (e.g., Spearman/cosine over the simulation gene set vs a non-targeting control).

**Feasibility**
- FOS is an immediate-early gene; any OE must be compared against handling/stimulation-induced FOS (e.g., include a mock-handled and a KCl/PMA-stimulated control; a constitutive or inducible low-dose CRISPRa is preferable to strong overexpression, which can itself be a stress/AP-1 effect).
- Expected effect size: small and uncertain, given the weak signal (few donors, no BH pass, generic GRN). Cosines of 0.1 mean the simulated direction is only weakly aligned with the ageing signature *(my reasoning)*.
- Worth pursuing if: the predicted gene shift is recovered beyond the non-targeting control in ≥3 donor lines, and a clock/senescence readout moves in the younger direction without a stress-response artefact. Drop if: no recovery of the predicted shift, effect only at supraphysiologic dose, or the effect is matched by a mock/stress control.

## 3. oligodendrocyte progenitor cells × ATF2 (UNTESTED hypothesis)

**Computational evidence (exploratory)**
- Pre-specified mode: overexpression (lab direction: gain_of_function; activity down_with_age)
- Reversal cosine: all donors 0.142, healthy-only 0.074
- Empirical p vs random TFs: all 0.013, healthy 0.025 (null TFs: 79)
- BH q (within all types): all 0.056, healthy 0.048; passes BH q<0.05 in both: **no**
- Stress/immediate-early flag: **YES**
- scGPT: cosine 0.46/0.48, p all 0.129 / healthy 0.337; **does not support (p>=0.10)** (same donors and selection, so consistency only)

- Stress-gene caveat: expression changes within minutes of tissue handling, so the age signal may be a dissection/protocol artefact, and the activity change is driven by one young healthy donor. The candidate is kept in the plan, not dropped, but an artefact is a live explanation; the first experiment should check whether FOS/ATF2 differences exist in rapidly fixed vs handled tissue or cultures.

**Perturbation to run**
- Gain of function: CRISPRa (dCas9-VPR/SAM, 2–3 independent guides) or ATF2 ORF/mRNA (LNP or lentiviral, dose titration to restore roughly young-level expression, not supraphysiologic).
- Drug: DGIdb lists 6 interactions (3 approved: eflornithine, hydrogen peroxide, streptozocin), NCI records, no directionality. None are suitable as an ATF2 activator; no drug is proposed.
- Controls: non-targeting guide (CRISPRa) or empty-vector/GFP mRNA; a CRISPRi/siRNA knockdown arm as a sanity check only (mirror image of the same model, not extra support); a known ageing-linked TF from the literature (e.g., FOXO3 OE or a p53/CDKN1A-pathway manipulation, chosen by reviewer) as a positive control for the readouts.

**Cell model**
- primary human OPCs (adult-donor, if obtainable) or iPSC-derived OPCs; if iPSC-derived, note that reprogramming erases most age marks, so age-matched direct-conversion lines are preferable (my reasoning). Donor age range: cells from donors aged ≥60 where primary, or aged-donor-derived lines; passage kept low (≤ P5 for primary) and matched across arms. Primary adult human OPCs are scarce and iPSC-derived OPCs are developmentally young; I could not confirm a validated aged-OPC culture model.
- The simulation was fitted on brain tissue from this project's 7 donors (34–68 y), cell type 'oligodendrocyte progenitor cells'; the culture model is not the same system.

**Readouts**
- **Clocks (I could not confirm validation in any of these cultured brain cell types):** (a) epigenetic: Horvath pan-tissue clock (2013; built on many tissues including brain tissue, but not validated, to my knowledge, in cultured OPCs/oligodendrocytes/neurons) and the Shireby cortical clock (bulk human cortex; not single cell type, not culture); (b) transcriptomic: RNA-seq age predictors such as RNAAgeCalc (bulk tissue-based); no single-cell-type human brain transcriptomic clock that I can confirm. Fallback readout: score the cultures against this project's own young-minus-old signature (note this is circular with the simulation's donors).
- Senescence/stress: CDKN1A, CDKN2A (RT-qPCR), SA-β-gal, SASP cytokines (IL6, IL1B, CXCL8) — interpret cautiously in post-mitotic or glial cells.
- Predicted gene shift: RNA-seq compared with the simulated young-minus-old shift in `perturbation_gene_effects_brain_oligodendrocyte_progenitor_cells.csv` (rows for ATF2, overexpression, all_donors/healthy_donors); test whether the sign of change is recovered (e.g., Spearman/cosine over the simulation gene set vs a non-targeting control).

**Feasibility**
- ATF2 activity is largely controlled by phosphorylation (JNK/p38), so mRNA level may not change activity; consider also phospho-ATF2 readouts and a tractable upstream kinase (p38/JNK) as an alternative lever (my reasoning).
- Expected effect size: small and uncertain, given the weak signal (few donors, no BH pass, generic GRN). Cosines of 0.1 mean the simulated direction is only weakly aligned with the ageing signature *(my reasoning)*.
- Worth pursuing if: the predicted gene shift is recovered beyond the non-targeting control in ≥3 donor lines, and a clock/senescence readout moves in the younger direction without a stress-response artefact. Drop if: no recovery of the predicted shift, effect only at supraphysiologic dose, or the effect is matched by a mock/stress control.

## 4. neurons × KLF9 (UNTESTED hypothesis)

**Computational evidence (exploratory)**
- Pre-specified mode: overexpression (lab direction: gain_of_function; activity down_with_age)
- Reversal cosine: all donors 0.627, healthy-only 0.670
- Empirical p vs random TFs: all 0.029, healthy 0.029 (null TFs: 69)
- BH q (within all types): all 0.057, healthy 0.048; passes BH q<0.05 in both: **no**
- Stress/immediate-early flag: **no**
- scGPT: cosine 0.29/0.24, p all 0.168 / healthy 0.337; **does not support (p>=0.10)** (same donors and selection, so consistency only)

**Perturbation to run**
- Gain of function: CRISPRa (dCas9-VPR/SAM, 2–3 independent guides) or KLF9 ORF/mRNA (LNP or lentiviral, dose titration to restore roughly young-level expression, not supraphysiologic).
- Drug: DGIdb: 0 interactions, 0 approved drugs (expected for a TF; not evidence it is undruggable in principle).
- Controls: non-targeting guide (CRISPRa) or empty-vector/GFP mRNA; a CRISPRi/siRNA knockdown arm as a sanity check only (mirror image of the same model, not extra support); a known ageing-linked TF from the literature (e.g., FOXO3 OE or a p53/CDKN1A-pathway manipulation, chosen by reviewer) as a positive control for the readouts.

**Cell model**
- iPSC-derived cortical neurons, ideally induced neurons directly converted from aged-donor fibroblasts (they are reported to keep age-related signatures that iPSC neurons lose), or aged human cortical slice/organoid cultures. Donor age range: cells from donors aged ≥60 where primary, or aged-donor-derived lines; passage kept low (≤ P5 for primary) and matched across arms. Post-mitotic neurons are hard to transduce at scale and age-in-a-dish is limited.
- The simulation was fitted on brain tissue from this project's 7 donors (34–68 y), cell type 'neurons'; the culture model is not the same system.

**Readouts**
- **Clocks (I could not confirm validation in any of these cultured brain cell types):** (a) epigenetic: Horvath pan-tissue clock (2013; built on many tissues including brain tissue, but not validated, to my knowledge, in cultured OPCs/oligodendrocytes/neurons) and the Shireby cortical clock (bulk human cortex; not single cell type, not culture); (b) transcriptomic: RNA-seq age predictors such as RNAAgeCalc (bulk tissue-based); no single-cell-type human brain transcriptomic clock that I can confirm. Fallback readout: score the cultures against this project's own young-minus-old signature (note this is circular with the simulation's donors).
- Senescence/stress: CDKN1A, CDKN2A (RT-qPCR), SA-β-gal, SASP cytokines (IL6, IL1B, CXCL8) — interpret cautiously in post-mitotic or glial cells.
- Predicted gene shift: RNA-seq compared with the simulated young-minus-old shift in `perturbation_gene_effects_brain_neurons.csv` (rows for KLF9, overexpression, all_donors/healthy_donors); test whether the sign of change is recovered (e.g., Spearman/cosine over the simulation gene set vs a non-targeting control).

**Feasibility**
- The simulated KLF9 effect is the largest cosine here (0.63) but the neuron effect-size scale is not comparable with the glial types and shifts top neuronal identity genes (e.g., RALYL, SLC17A7, NRGN), which may reflect cell-type composition in the signature rather than ageing.
- Expected effect size: small and uncertain, given the weak signal (few donors, no BH pass, generic GRN). Cosines of 0.1 mean the simulated direction is only weakly aligned with the ageing signature *(my reasoning)*.
- Worth pursuing if: the predicted gene shift is recovered beyond the non-targeting control in ≥3 donor lines, and a clock/senescence readout moves in the younger direction without a stress-response artefact. Drop if: no recovery of the predicted shift, effect only at supraphysiologic dose, or the effect is matched by a mock/stress control.

## 5. neurons × MEF2D (UNTESTED hypothesis)

**Computational evidence (exploratory)**
- Pre-specified mode: overexpression (lab direction: gain_of_function; activity down_with_age)
- Reversal cosine: all donors 0.519, healthy-only 0.567
- Empirical p vs random TFs: all 0.029, healthy 0.029 (null TFs: 69)
- BH q (within all types): all 0.057, healthy 0.048; passes BH q<0.05 in both: **no**
- Stress/immediate-early flag: **no**
- scGPT: cosine 0.34/0.33, p all 0.069 / healthy 0.069; **agrees (p<0.10 both)** (same donors and selection, so consistency only)

**Perturbation to run**
- Gain of function: CRISPRa (dCas9-VPR/SAM, 2–3 independent guides) or MEF2D ORF/mRNA (LNP or lentiviral, dose titration to restore roughly young-level expression, not supraphysiologic).
- Drug: DGIdb lists 1 interaction (metformin, approved; ClinPGx record, no directionality). Not a MEF2D activator that I can confirm; no drug is proposed.
- Controls: non-targeting guide (CRISPRa) or empty-vector/GFP mRNA; a CRISPRi/siRNA knockdown arm as a sanity check only (mirror image of the same model, not extra support); a known ageing-linked TF from the literature (e.g., FOXO3 OE or a p53/CDKN1A-pathway manipulation, chosen by reviewer) as a positive control for the readouts.

**Cell model**
- iPSC-derived cortical neurons, ideally induced neurons directly converted from aged-donor fibroblasts (they are reported to keep age-related signatures that iPSC neurons lose), or aged human cortical slice/organoid cultures. Donor age range: cells from donors aged ≥60 where primary, or aged-donor-derived lines; passage kept low (≤ P5 for primary) and matched across arms. Post-mitotic neurons are hard to transduce at scale and age-in-a-dish is limited.
- The simulation was fitted on brain tissue from this project's 7 donors (34–68 y), cell type 'neurons'; the culture model is not the same system.

**Readouts**
- **Clocks (I could not confirm validation in any of these cultured brain cell types):** (a) epigenetic: Horvath pan-tissue clock (2013; built on many tissues including brain tissue, but not validated, to my knowledge, in cultured OPCs/oligodendrocytes/neurons) and the Shireby cortical clock (bulk human cortex; not single cell type, not culture); (b) transcriptomic: RNA-seq age predictors such as RNAAgeCalc (bulk tissue-based); no single-cell-type human brain transcriptomic clock that I can confirm. Fallback readout: score the cultures against this project's own young-minus-old signature (note this is circular with the simulation's donors).
- Senescence/stress: CDKN1A, CDKN2A (RT-qPCR), SA-β-gal, SASP cytokines (IL6, IL1B, CXCL8) — interpret cautiously in post-mitotic or glial cells.
- Predicted gene shift: RNA-seq compared with the simulated young-minus-old shift in `perturbation_gene_effects_brain_neurons.csv` (rows for MEF2D, overexpression, all_donors/healthy_donors); test whether the sign of change is recovered (e.g., Spearman/cosine over the simulation gene set vs a non-targeting control).

**Feasibility**
- Neuronal activity-dependent TF; OE could affect survival/synaptic genes. Neuron-type composition differences between donors could drive the simulated signal.
- Expected effect size: small and uncertain, given the weak signal (few donors, no BH pass, generic GRN). Cosines of 0.1 mean the simulated direction is only weakly aligned with the ageing signature *(my reasoning)*.
- Worth pursuing if: the predicted gene shift is recovered beyond the non-targeting control in ≥3 donor lines, and a clock/senescence readout moves in the younger direction without a stress-response artefact. Drop if: no recovery of the predicted shift, effect only at supraphysiologic dose, or the effect is matched by a mock/stress control.

## 6. neurons × GABPA (UNTESTED hypothesis)

**Computational evidence (exploratory)**
- Pre-specified mode: overexpression (lab direction: gain_of_function; activity down_with_age)
- Reversal cosine: all donors 0.413, healthy-only 0.459
- Empirical p vs random TFs: all 0.043, healthy 0.043 (null TFs: 69)
- BH q (within all types): all 0.071, healthy 0.061; passes BH q<0.05 in both: **no**
- Stress/immediate-early flag: **no**
- scGPT: cosine 0.15/0.15, p all 0.614 / healthy 0.614; **does not support (p>=0.10)** (same donors and selection, so consistency only)

**Perturbation to run**
- Gain of function: CRISPRa (dCas9-VPR/SAM, 2–3 independent guides) or GABPA ORF/mRNA (LNP or lentiviral, dose titration to restore roughly young-level expression, not supraphysiologic).
- Drug: DGIdb lists 8 interactions (5 approved: cisplatin, cyclosporine, doxorubicin, omaveloxolone, valproic acid), no directionality, and most are cytotoxic or unrelated; no drug is proposed.
- Controls: non-targeting guide (CRISPRa) or empty-vector/GFP mRNA; a CRISPRi/siRNA knockdown arm as a sanity check only (mirror image of the same model, not extra support); a known ageing-linked TF from the literature (e.g., FOXO3 OE or a p53/CDKN1A-pathway manipulation, chosen by reviewer) as a positive control for the readouts.

**Cell model**
- iPSC-derived cortical neurons, ideally induced neurons directly converted from aged-donor fibroblasts (they are reported to keep age-related signatures that iPSC neurons lose), or aged human cortical slice/organoid cultures. Donor age range: cells from donors aged ≥60 where primary, or aged-donor-derived lines; passage kept low (≤ P5 for primary) and matched across arms. Post-mitotic neurons are hard to transduce at scale and age-in-a-dish is limited.
- The simulation was fitted on brain tissue from this project's 7 donors (34–68 y), cell type 'neurons'; the culture model is not the same system.

**Readouts**
- **Clocks (I could not confirm validation in any of these cultured brain cell types):** (a) epigenetic: Horvath pan-tissue clock (2013; built on many tissues including brain tissue, but not validated, to my knowledge, in cultured OPCs/oligodendrocytes/neurons) and the Shireby cortical clock (bulk human cortex; not single cell type, not culture); (b) transcriptomic: RNA-seq age predictors such as RNAAgeCalc (bulk tissue-based); no single-cell-type human brain transcriptomic clock that I can confirm. Fallback readout: score the cultures against this project's own young-minus-old signature (note this is circular with the simulation's donors).
- Senescence/stress: CDKN1A, CDKN2A (RT-qPCR), SA-β-gal, SASP cytokines (IL6, IL1B, CXCL8) — interpret cautiously in post-mitotic or glial cells.
- Predicted gene shift: RNA-seq compared with the simulated young-minus-old shift in `perturbation_gene_effects_brain_neurons.csv` (rows for GABPA, overexpression, all_donors/healthy_donors); test whether the sign of change is recovered (e.g., Spearman/cosine over the simulation gene set vs a non-targeting control).

**Feasibility**
- Broadly expressed, NRF-2 related TF; broad-acting OE is likely to have pleiotropic effects. scGPT does not support it (p 0.61).
- Expected effect size: small and uncertain, given the weak signal (few donors, no BH pass, generic GRN). Cosines of 0.1 mean the simulated direction is only weakly aligned with the ageing signature *(my reasoning)*.
- Worth pursuing if: the predicted gene shift is recovered beyond the non-targeting control in ≥3 donor lines, and a clock/senescence readout moves in the younger direction without a stress-response artefact. Drop if: no recovery of the predicted shift, effect only at supraphysiologic dose, or the effect is matched by a mock/stress control.
