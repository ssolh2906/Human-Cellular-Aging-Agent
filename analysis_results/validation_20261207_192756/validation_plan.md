# PROPOSED laboratory validation plan (untested; for human review)

**Status: proposal only. Nothing in this document has been tested. No experiment has been run, and no candidate is validated, rejuvenating or a drug target.**

## Shared preamble

- **Source.** Perturbation run `analysis_results/perturbation_20261207_165643` (newest with `perturbation_summary.csv`; the earlier `perturbation_20261207_145500` has no summary). Its decision log was read first. Candidate table: `candidate_table.csv` in this folder.
- **What the scores are.** Exploratory direction-of-change cosines from one linear CellOracle simulation on heart tissue from this project's donors (5 young vs 7 old; 3 vs 3 healthy), using a generic hg19 promoter base GRN, not a tissue-specific one. Empirical p values are against 100 random non-hub TFs (smallest possible p about 0.01).
- **No candidate passes BH correction.** The best BH q is 0.064 (healthy-only) and 0.129 (all-donor). Every candidate below is a hypothesis for the bench. Shortlist rule: empirical p < 0.05 in both scorings (`beats_null_both`) or both < 0.10 (`near_miss`). 6 of 27 hub TFs qualified (4 beat the null in both, 2 near misses).
- **One TF counted once per cell type, in its pre-specified mode only.** All six are predicted knockouts, so all call for loss of function. KO and OE are mirror images of one linear model (correlation about -1), so over-expression is not extra support and I do not propose it.
- **All-donor and healthy-only scores come from one network fitted on all donors.** Agreement between them is consistency, not replication. The healthy-only score uses only 3 vs 3 donors.
- **Selection bias.** Hubs were picked for age-associated regulon activity and their targets were added to the gene space, so beating random TFs is partly selection. Null TFs were not matched on expression or out-degree. Age is confounded with disease in the donors.
- **Stress genes.** FOSL2 (two cell types) is flagged as immediate-early/dissociation-stress. The flag is discussed in each FOSL2 section; nothing was dropped.
- **Cell model note.** The simulation was fitted on heart tissue (nuclei/cells from this project's donors). Cultured primary cells lose tissue context, and culture itself changes aging readouts and the transcriptome, so a failure to reproduce does not by itself refute the model and a success does not show tissue relevance.
- **Clocks (what I can and cannot confirm).** I could not check the literature during this stage; statements below are from memory and need a reviewer's confirmation.
  - *Epigenetic:* Horvath pan-tissue clock (2013) and the Horvath skin-and-blood clock (2018). As I recall, the latter was developed with cultured fibroblasts and also endothelial cells, but I have **not confirmed** validation in cardiac fibroblasts or cardiac microvascular endothelial cells specifically. Methylation arrays (EPIC) are needed; clocks usually need several population doublings or weeks to move, so a short experiment may not show a change.
  - *Transcriptomic:* I know of bulk and single-cell transcriptomic clocks (e.g. blood-derived ones), but I **could not confirm** any validated in cardiac fibroblasts or cardiac endothelial cells. Fallback: score the in-project young-vs-old signature from this project's own data (a project-specific, unvalidated score).
  - *Senescence panel (not clocks):* CDKN1A, CDKN2A (RT-qPCR), SA-beta-gal, SASP (IL6, IL8/CXCL8, CCL2, SERPINE1, MMP3), plus proliferation (EdU/Ki-67) and DNA damage (gamma-H2AX).
- **General design.** Matched cells from at least 3 independent aged donors (biological replicates, not wells), plus young-donor cells as a reference. Non-targeting control (CRISPRi non-targeting guide, or scrambled siRNA) and at least 2 independent guides/siRNAs per gene. Confirm knockdown by RT-qPCR and/or Western. Blind the readout scoring where possible. Pre-register the success rule before running.
- **Predicted gene shift.** `perturbation_gene_effects_<tag>.csv` holds the simulated shift in old cells (`mean_shift_old`) per gene for the all-donor and healthy signature sets. It does not contain the young-minus-old signature itself, so recovery must be tested against the signature computed from this project's data. The TF's own row is always the largest (it is the knocked-out gene), so exclude it when judging recovery.

---

## 1. fibroblasts × BACH2 — UNTESTED hypothesis

*Proposal only. Not tested, not validated, not significant after correction.*

**Computational evidence** (rank 1; beats null in both scorings)
- Pre-specified mode: **knockout** (activity up with age). KO/OE mirror (correlation -0.98), so this is one piece of evidence.
- All-donor: cosine 0.262, empirical p 0.010, BH q 0.129.
- Healthy-only: cosine 0.408, empirical p 0.010, BH q 0.064. Same network as all-donor, so this is consistency, not replication.
- BH q ≥ 0.05 in both: **does not pass correction.** Stress-gene flag: no. The GRN-stage 'holds in healthy donors' check was not met (as recorded in the table).

**Perturbation** (loss_of_function): CRISPRi (dCas9-KRAB) knockdown of BACH2 with ≥2 guides, or siRNA/RNAi as a faster alternative. Do not over-express: over-expression is the mirror of the same model, not independent support.
- Drug option: DGIdb lists 1 interaction (octenidine, an approved antiseptic, from the PRISM screen, no stated direction, no publications). I would not use it: it is a screening record, not evidence that octenidine modulates BACH2. No drug-based option is supported by DGIdb.
- Controls: non-targeting guide / scrambled siRNA; BACH2 is not a stress gene. I know of no literature TF control that fits; as a readout control only (own suggestion), include CDKN1A knockdown to confirm the senescence assays can detect a change.

**Cell model:** primary aged human cardiac fibroblasts (adult ventricular, donors ≥65 y, ideally matched to the 68–75 y healthy old donors here; young comparator donors ~25–45 y), used at low passage (P2–P5) and checked for baseline senescence. The simulation was fitted on heart tissue from this project's donors, not on cultured cells.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood / pan-tissue; EPIC array) after sustained knockdown; not confirmed as validated in this cell type.
- Transcriptomic: RNA-seq with the project's young-minus-old signature score (project-specific, unvalidated); no established transcriptomic clock confirmed for this cell type.
- Senescence: CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, EdU, gamma-H2AX.
- Predicted gene shift (old cells, KO, all-donor / healthy): all-donor BACH2 (-0.383), CFH (-0.236), FOXP2 (-0.176), LINC-PINT (-0.165), KDM6A (-0.162), SLC2A13 (-0.159), CBLB (-0.144), PDGFD (-0.141); healthy BACH2 (-0.542), CFH (-0.337), FOXP2 (-0.249), LINC-PINT (-0.234), KDM6A (-0.230), SLC2A13 (-0.229), CBLB (-0.204), PDGFD (-0.201). Test whether the sign of the non-self shifts is recovered and whether it moves toward the young state. Several top non-self shifts in fibroblasts (e.g. MYH7, MB) are cardiomyocyte genes; I suspect ambient RNA in the tissue data (own reasoning), so those shifts cannot be recovered in culture and should be ignored.

**Feasibility**
- Delivery (own reasoning): lentiviral dCas9-KRAB plus guides, or siRNA/LNP transfection, is routine in primary fibroblasts and endothelial cells, though aged primary cells transduce less well and have few passages available.
- Expected effect size: small. The cosines are 0.1–0.4 and the model is linear with a generic base GRN, so I expect modest and possibly no change in clocks.
- Worth pursuing if: knockdown is efficient, and in ≥3 donors the senescence markers fall (or the signature moves toward young) with both guides, without loss of viability or proliferation. Drop if: no signature recovery, or senescence/SASP rise, or the effect appears only with one guide.

---

## 2. endothelial cells × FOSL2 — UNTESTED hypothesis

*Proposal only. Not tested, not validated, not significant after correction.*

**Computational evidence** (rank 2; beats null in both scorings)
- Pre-specified mode: **knockout** (activity up with age). KO/OE mirror (correlation -0.99), so this is one piece of evidence.
- All-donor: cosine 0.318, empirical p 0.040, BH q 0.129.
- Healthy-only: cosine 0.425, empirical p 0.030, BH q 0.129. Same network as all-donor, so this is consistency, not replication.
- BH q ≥ 0.05 in both: **does not pass correction.** **Stress-gene flag: YES.** The GRN-stage 'holds in healthy donors' check was not met (as recorded in the table).

**Perturbation** (loss_of_function): CRISPRi (dCas9-KRAB) knockdown of FOSL2 with ≥2 guides, or siRNA/RNAi as a faster alternative. Do not over-express: over-expression is the mirror of the same model, not independent support.
- Drug option: DGIdb lists 0 interactions (only the category 'transcription factor'). An empty result is expected for a TF. Own reasoning, not DGIdb: a small-molecule AP-1 inhibitor such as T-5224 exists, but it is not selective for FOSL2 and I have not checked its record here, so genetic knockdown is the cleaner test.
- Controls: non-targeting guide / scrambled siRNA; FOSL2 is flagged as an immediate-early / dissociation-stress AP-1 TF. Its up-with-age signal may reflect time-to-fixation or tissue handling in the donor samples rather than aging. A hit in culture would not rule this out, because cultured cells also activate AP-1. Control: record serum/handling state and compare with an unrelated AP-1 member (e.g. FOS or JUN knockdown) to see whether the effect is FOSL2-specific or generic AP-1. FOSL2 also gave opposite results in other cell types in the simulation (cardiomyocyte cosine about -0.03), so it is not a consistent signal.

**Cell model:** primary aged human cardiac microvascular endothelial cells (donors ≥65 y; young comparator ~25–45 y), low passage (P2–P5), checked for baseline senescence and endothelial identity (PECAM1, VWF). The simulation was fitted on heart tissue from this project's donors, not on cultured cells.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood / pan-tissue; EPIC array) after sustained knockdown; not confirmed as validated in this cell type.
- Transcriptomic: RNA-seq with the project's young-minus-old signature score (project-specific, unvalidated); no established transcriptomic clock confirmed for this cell type.
- Senescence: CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, EdU, gamma-H2AX.
- Predicted gene shift (old cells, KO, all-donor / healthy): all-donor FOSL2 (-0.082), ID1 (-0.047), CD36 (+0.035), XAF1 (-0.031), GRB10 (-0.030), ABLIM1 (-0.029), TTN (-0.028), MYH7 (-0.026); healthy FOSL2 (-0.093), ID1 (-0.053), CD36 (+0.039), XAF1 (-0.035), GRB10 (-0.034), ABLIM1 (-0.032), TTN (-0.032), MYH7 (-0.029). Test whether the sign of the non-self shifts is recovered and whether it moves toward the young state. Some top non-self shifts (MYH7, TTN) are cardiomyocyte genes; I suspect ambient RNA in the tissue data (own reasoning), so ignore them as readouts.

**Feasibility**
- Delivery (own reasoning): lentiviral dCas9-KRAB plus guides, or siRNA/LNP transfection, is routine in primary fibroblasts and endothelial cells, though aged primary cells transduce less well and have few passages available.
- Expected effect size: small. The cosines are 0.1–0.4 and the model is linear with a generic base GRN, so I expect modest and possibly no change in clocks. Endothelial FOSL2 predicted shifts are very small (largest non-self shift about 0.05 log units), so a transcriptomic effect may be undetectable.
- Worth pursuing if: knockdown is efficient, and in ≥3 donors the senescence markers fall (or the signature moves toward young) with both guides, without loss of viability or proliferation. Drop if: no signature recovery, or senescence/SASP rise, or the effect appears only with one guide.

---

## 3. fibroblasts × FOSL2 — UNTESTED hypothesis

*Proposal only. Not tested, not validated, not significant after correction.*

**Computational evidence** (rank 3; beats null in both scorings)
- Pre-specified mode: **knockout** (activity up with age). KO/OE mirror (correlation -0.99), so this is one piece of evidence.
- All-donor: cosine 0.126, empirical p 0.040, BH q 0.129.
- Healthy-only: cosine 0.420, empirical p 0.010, BH q 0.064. Same network as all-donor, so this is consistency, not replication.
- BH q ≥ 0.05 in both: **does not pass correction.** **Stress-gene flag: YES.** Healthy-only agreement is flagged as holding in the GRN-stage activity check.

**Perturbation** (loss_of_function): CRISPRi (dCas9-KRAB) knockdown of FOSL2 with ≥2 guides, or siRNA/RNAi as a faster alternative. Do not over-express: over-expression is the mirror of the same model, not independent support.
- Drug option: DGIdb lists 0 interactions (only the category 'transcription factor'). An empty result is expected for a TF. Own reasoning, not DGIdb: a small-molecule AP-1 inhibitor such as T-5224 exists, but it is not selective for FOSL2 and I have not checked its record here, so genetic knockdown is the cleaner test.
- Controls: non-targeting guide / scrambled siRNA; FOSL2 is flagged as an immediate-early / dissociation-stress AP-1 TF. Its up-with-age signal may reflect time-to-fixation or tissue handling in the donor samples rather than aging. A hit in culture would not rule this out, because cultured cells also activate AP-1. Control: record serum/handling state and compare with an unrelated AP-1 member (e.g. FOS or JUN knockdown) to see whether the effect is FOSL2-specific or generic AP-1. FOSL2 also gave opposite results in other cell types in the simulation (cardiomyocyte cosine about -0.03), so it is not a consistent signal.

**Cell model:** primary aged human cardiac fibroblasts (adult ventricular, donors ≥65 y, ideally matched to the 68–75 y healthy old donors here; young comparator donors ~25–45 y), used at low passage (P2–P5) and checked for baseline senescence. The simulation was fitted on heart tissue from this project's donors, not on cultured cells.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood / pan-tissue; EPIC array) after sustained knockdown; not confirmed as validated in this cell type.
- Transcriptomic: RNA-seq with the project's young-minus-old signature score (project-specific, unvalidated); no established transcriptomic clock confirmed for this cell type.
- Senescence: CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, EdU, gamma-H2AX.
- Predicted gene shift (old cells, KO, all-donor / healthy): all-donor FOSL2 (-0.122), ADH1B (-0.116), ABI3BP (-0.108), MYH7 (-0.098), RNF19A (-0.091), VIT (-0.089), DCN (-0.081), LINC-PINT (-0.074); healthy FOSL2 (-0.204), ADH1B (-0.195), ABI3BP (-0.181), MYH7 (-0.164), RNF19A (-0.152), VIT (-0.148), DCN (-0.135), LINC-PINT (-0.124). Test whether the sign of the non-self shifts is recovered and whether it moves toward the young state. Several top non-self shifts in fibroblasts (e.g. MYH7, MB) are cardiomyocyte genes; I suspect ambient RNA in the tissue data (own reasoning), so those shifts cannot be recovered in culture and should be ignored.

**Feasibility**
- Delivery (own reasoning): lentiviral dCas9-KRAB plus guides, or siRNA/LNP transfection, is routine in primary fibroblasts and endothelial cells, though aged primary cells transduce less well and have few passages available.
- Expected effect size: small. The cosines are 0.1–0.4 and the model is linear with a generic base GRN, so I expect modest and possibly no change in clocks.
- Worth pursuing if: knockdown is efficient, and in ≥3 donors the senescence markers fall (or the signature moves toward young) with both guides, without loss of viability or proliferation. Drop if: no signature recovery, or senescence/SASP rise, or the effect appears only with one guide.

---

## 4. fibroblasts × FOXN3 — UNTESTED hypothesis

*Proposal only. Not tested, not validated, not significant after correction.*

**Computational evidence** (rank 4; beats null in both scorings)
- Pre-specified mode: **knockout** (activity up with age). KO/OE mirror (correlation -1.00), so this is one piece of evidence.
- All-donor: cosine 0.130, empirical p 0.040, BH q 0.129.
- Healthy-only: cosine 0.393, empirical p 0.010, BH q 0.064. Same network as all-donor, so this is consistency, not replication.
- BH q ≥ 0.05 in both: **does not pass correction.** Stress-gene flag: no. The GRN-stage 'holds in healthy donors' check was not met (as recorded in the table).

**Perturbation** (loss_of_function): CRISPRi (dCas9-KRAB) knockdown of FOXN3 with ≥2 guides, or siRNA/RNAi as a faster alternative. Do not over-express: over-expression is the mirror of the same model, not independent support.
- Drug option: DGIdb lists 0 interactions (only the category 'transcription factor'). Empty is the expected answer for a TF. Genetic knockdown is the feasible route.
- Controls: non-targeting guide / scrambled siRNA; FOXN3 is not a stress gene. Known-literature control: none confirmed; use a non-targeting guide plus a second, independent guide against FOXN3.

**Cell model:** primary aged human cardiac fibroblasts (adult ventricular, donors ≥65 y, ideally matched to the 68–75 y healthy old donors here; young comparator donors ~25–45 y), used at low passage (P2–P5) and checked for baseline senescence. The simulation was fitted on heart tissue from this project's donors, not on cultured cells.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood / pan-tissue; EPIC array) after sustained knockdown; not confirmed as validated in this cell type.
- Transcriptomic: RNA-seq with the project's young-minus-old signature score (project-specific, unvalidated); no established transcriptomic clock confirmed for this cell type.
- Senescence: CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, EdU, gamma-H2AX.
- Predicted gene shift (old cells, KO, all-donor / healthy): all-donor FOXN3 (-0.572), NEGR1 (-0.501), NAALADL2 (-0.329), EPHA3 (-0.322), AKAP13 (-0.307), LINC-PINT (-0.300), MB (-0.296), TFPI (-0.291); healthy FOXN3 (-0.727), NEGR1 (-0.637), MB (-0.445), NAALADL2 (-0.415), EPHA3 (-0.408), AKAP13 (-0.397), LINC-PINT (-0.393), LINC01088 (-0.374). Test whether the sign of the non-self shifts is recovered and whether it moves toward the young state. Several top non-self shifts in fibroblasts (e.g. MYH7, MB) are cardiomyocyte genes; I suspect ambient RNA in the tissue data (own reasoning), so those shifts cannot be recovered in culture and should be ignored.

**Feasibility**
- Delivery (own reasoning): lentiviral dCas9-KRAB plus guides, or siRNA/LNP transfection, is routine in primary fibroblasts and endothelial cells, though aged primary cells transduce less well and have few passages available.
- Expected effect size: small. The cosines are 0.1–0.4 and the model is linear with a generic base GRN, so I expect modest and possibly no change in clocks.
- Worth pursuing if: knockdown is efficient, and in ≥3 donors the senescence markers fall (or the signature moves toward young) with both guides, without loss of viability or proliferation. Drop if: no signature recovery, or senescence/SASP rise, or the effect appears only with one guide.

---

## 5. endothelial cells × FOXO1 — UNTESTED hypothesis

*Proposal only. Not tested, not validated, not significant after correction.*

**Computational evidence** (rank 5; near miss (both p < 0.10, not both < 0.05))
- Pre-specified mode: **knockout** (activity up with age). KO/OE mirror (correlation -0.99), so this is one piece of evidence.
- All-donor: cosine 0.341, empirical p 0.040, BH q 0.129.
- Healthy-only: cosine 0.293, empirical p 0.059, BH q 0.221. Same network as all-donor, so this is consistency, not replication.
- BH q ≥ 0.05 in both: **does not pass correction.** Stress-gene flag: no. The GRN-stage 'holds in healthy donors' check was not met (as recorded in the table).

**Perturbation** (loss_of_function): CRISPRi (dCas9-KRAB) knockdown of FOXO1 with ≥2 guides, or siRNA/RNAi as a faster alternative. Do not over-express: over-expression is the mirror of the same model, not independent support.
- Drug option: DGIdb lists 5 interactions, 3 with approved drugs (epirubicin, cyclophosphamide, fluorouracil). All three are ClinPGx pharmacogenomic records with no stated direction; they are cytotoxic chemotherapy and are not FOXO1 inhibitors. None matches a loss-of-function intent and none should be used as a tool. Own reasoning, not DGIdb: the literature has a selective FOXO1 inhibitor (AS1842856) that could be a secondary tool; I have not checked it here.
- Controls: non-targeting guide / scrambled siRNA; FOXO1 is not a stress gene. Literature control: FOXO1 is a well-studied TF; compare with FOXO3 knockdown in the same cells. Biological caution (own reasoning): FOXO factors are generally regarded as stress-resistance/longevity-associated, so a predicted benefit of knocking them out is unexpected and more likely a model artifact; plan for the opposite outcome (more senescence).

**Cell model:** primary aged human cardiac microvascular endothelial cells (donors ≥65 y; young comparator ~25–45 y), low passage (P2–P5), checked for baseline senescence and endothelial identity (PECAM1, VWF). The simulation was fitted on heart tissue from this project's donors, not on cultured cells.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood / pan-tissue; EPIC array) after sustained knockdown; not confirmed as validated in this cell type.
- Transcriptomic: RNA-seq with the project's young-minus-old signature score (project-specific, unvalidated); no established transcriptomic clock confirmed for this cell type.
- Senescence: CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, EdU, gamma-H2AX.
- Predicted gene shift (old cells, KO, all-donor / healthy): all-donor FOXO1 (-0.315), LDB2 (-0.221), MYRIP (-0.128), RORA (-0.122), EPB41L2 (+0.111), RUNX1T1 (-0.111), WWTR1 (-0.111), MBNL1 (-0.100); healthy FOXO1 (-0.342), LDB2 (-0.240), MYRIP (-0.143), RORA (-0.133), RUNX1T1 (-0.121), EPB41L2 (+0.121), WWTR1 (-0.120), MBNL1 (-0.109). Test whether the sign of the non-self shifts is recovered and whether it moves toward the young state. Some top non-self shifts (MYH7, TTN) are cardiomyocyte genes; I suspect ambient RNA in the tissue data (own reasoning), so ignore them as readouts.

**Feasibility**
- Delivery (own reasoning): lentiviral dCas9-KRAB plus guides, or siRNA/LNP transfection, is routine in primary fibroblasts and endothelial cells, though aged primary cells transduce less well and have few passages available.
- Expected effect size: small. The cosines are 0.1–0.4 and the model is linear with a generic base GRN, so I expect modest and possibly no change in clocks.
- Worth pursuing if: knockdown is efficient, and in ≥3 donors the senescence markers fall (or the signature moves toward young) with both guides, without loss of viability or proliferation. Drop if: no signature recovery, or senescence/SASP rise, or the effect appears only with one guide.

---

## 6. fibroblasts × FOXO3 — UNTESTED hypothesis

*Proposal only. Not tested, not validated, not significant after correction.*

**Computational evidence** (rank 6; near miss (both p < 0.10, not both < 0.05))
- Pre-specified mode: **knockout** (activity up with age). KO/OE mirror (correlation -1.00), so this is one piece of evidence.
- All-donor: cosine 0.110, empirical p 0.069, BH q 0.180.
- Healthy-only: cosine 0.316, empirical p 0.020, BH q 0.103. Same network as all-donor, so this is consistency, not replication.
- BH q ≥ 0.05 in both: **does not pass correction.** Stress-gene flag: no. The GRN-stage 'holds in healthy donors' check was not met (as recorded in the table).

**Perturbation** (loss_of_function): CRISPRi (dCas9-KRAB) knockdown of FOXO3 with ≥2 guides, or siRNA/RNAi as a faster alternative. Do not over-express: over-expression is the mirror of the same model, not independent support.
- Drug option: DGIdb lists 20 interactions, 7 with approved drugs (mercaptopurine, mozavaptan, podofilox, resveratrol, tilmicosin, vinblastine, vincristine). None has a stated direction. They are mostly PRISM cell-line screen records or non-selective compounds, so none is a validated FOXO3 inhibitor and none matches the loss-of-function intent. Resveratrol in particular is non-selective and is often described as pro-longevity, so it would not be a clean test.
- Controls: non-targeting guide / scrambled siRNA; FOXO3 is not a stress gene. Literature control: FOXO3 is a well-studied TF; compare with FOXO1. Biological caution (own reasoning): FOXO3 variants are associated with human longevity, so a predicted benefit of knocking it out is unexpected and more likely a model artifact; plan for the opposite outcome (more senescence).

**Cell model:** primary aged human cardiac fibroblasts (adult ventricular, donors ≥65 y, ideally matched to the 68–75 y healthy old donors here; young comparator donors ~25–45 y), used at low passage (P2–P5) and checked for baseline senescence. The simulation was fitted on heart tissue from this project's donors, not on cultured cells.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood / pan-tissue; EPIC array) after sustained knockdown; not confirmed as validated in this cell type.
- Transcriptomic: RNA-seq with the project's young-minus-old signature score (project-specific, unvalidated); no established transcriptomic clock confirmed for this cell type.
- Senescence: CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, EdU, gamma-H2AX.
- Predicted gene shift (old cells, KO, all-donor / healthy): all-donor FOXO3 (-0.549), ABCA6 (-0.400), NOX4 (-0.339), AFF1 (-0.261), CFH (-0.251), LAMA2 (-0.219), LINC-PINT (-0.219), PLXDC2 (-0.213); healthy FOXO3 (-0.710), ABCA6 (-0.517), NOX4 (-0.451), AFF1 (-0.339), CFH (-0.331), LAMA2 (-0.284), LINC-PINT (-0.283), PLXDC2 (-0.276). Test whether the sign of the non-self shifts is recovered and whether it moves toward the young state. Several top non-self shifts in fibroblasts (e.g. MYH7, MB) are cardiomyocyte genes; I suspect ambient RNA in the tissue data (own reasoning), so those shifts cannot be recovered in culture and should be ignored.

**Feasibility**
- Delivery (own reasoning): lentiviral dCas9-KRAB plus guides, or siRNA/LNP transfection, is routine in primary fibroblasts and endothelial cells, though aged primary cells transduce less well and have few passages available.
- Expected effect size: small. The cosines are 0.1–0.4 and the model is linear with a generic base GRN, so I expect modest and possibly no change in clocks.
- Worth pursuing if: knockdown is efficient, and in ≥3 donors the senescence markers fall (or the signature moves toward young) with both guides, without loss of viability or proliferation. Drop if: no signature recovery, or senescence/SASP rise, or the effect appears only with one guide.
