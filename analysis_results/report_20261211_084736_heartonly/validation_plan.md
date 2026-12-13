# PROPOSED laboratory validation plan (untested; for human review)

**Status:** proposal only. No experiment has been run. Nothing here is validated, and no candidate should be called rejuvenating or a drug target. A person must review and decide before any bench work.

## Shared background
- **Source:** CellOracle perturbation run `analysis_results/perturbation_20261211_233155`, scGPT run `analysis_results/scgpt_20261212_000405`, pipeline run 20261211_084736. Tissue: heart only (single study, 10x 5' v1, 13 donors, Sample_1941 (age 9, excluded from pseudotime/perturbation) left out; 12 donors ages 27–75 y; young <53 y, old >=53 y).
- **Donors are few:** typically 4 young / 7–8 old (3 healthy young / 3 healthy old); pericytes 3 young / 4 old (CellOracle); smooth muscle cells (SMC) only 3 young / 2 old.
- **Model:** one linear CellOracle simulation per cell type with a generic hg19 promoter base GRN (no matched ATAC), no feedback or protein effects. Scores are exploratory direction-of-change cosines versus the young-minus-old shift. The empirical p value is against 100 random non-hub TFs (smallest possible p = 0.0099). Hubs were chosen for age-associated activity and their targets were added to the gene space, so beating random TFs is partly built in. Null TFs are not matched on expression or out-degree.
- **No candidate passes BH correction.** The best BH q is 0.086 (SMC TCF7L2). All five are hypotheses, not results.
- **Counted once:** each TF is counted once per cell type in its pre-specified mode. KO and OE are near mirror images (correlation about -1), so they are not two lines of evidence. All-donor and healthy-only scores come from one network fitted on all donors, so agreement is consistency, not replication.
- **scGPT** (zero-shot, embedding space) shares the same hubs, donors and selection. It is a second model view, not independent replication; it agrees closely with CellOracle for only one shortlisted candidate (THRB). Across all hubs the Spearman rho of null percentiles between the models was 0.07.
- **Stress genes:** immediate-early/dissociation-stress TFs (FOS, FOSL2, ATF3) were flagged. None of them is shortlisted; see the decision log. None of the five shortlisted TFs carries the flag.
- **Selection:** shortlist = nominal p<=0.05 in both scorings, or a near miss (p<0.10 in both), same sign; 3 + 2 candidates. `candidate_table.csv` has the full ranking.
- **Cell-model caveat:** culture changes cell state and ageing signals are often lost, so a negative bench result may reflect the model rather than the gene.
- **Proposed generic design:** n>=3 independent donors per age group in culture, >=3 replicates, non-targeting control (gRNA or scrambled siRNA), pre-registered readouts and a pre-set effect threshold, and the same perturbation in young cells as a specificity check.

## 1. Heart smooth muscle cells x TCF7L2 — UNTESTED proposal

**Computational evidence (exploratory; hypothesis only)**
- Pre-specified mode: **knockout (KO)** (GRN activity up with age; healthy-only activity holds: False). KO/OE are mirrors, counted once.
- CellOracle cosine with young-minus-old: all donors 0.60, healthy only 0.62.
- Empirical p vs random TFs: all 0.010, healthy 0.030. BH q: all 0.086, healthy 0.172. Passes BH: **False**. Tier: nominal p<=0.05 in both.
- Stress-gene flag: False.
- scGPT: all cosine -0.06 (p 0.545), healthy cosine 0.08 (p 0.317): does not agree. Same donors/hubs, so consistency only.
- Comment: Strongest CellOracle score (p 0.010 all-donor), but it is the only shortlisted candidate where scGPT does not agree at all (all-donor cosine slightly negative, p 0.54). Healthy-only GRN activity did not hold (`holds_healthy_only` = False). Only 2 old SMC donors.

**Perturbation to run:** CRISPRi (dCas9-KRAB) and/or siRNA (loss of function), matching the predicted direction. Use 2–3 independent guides/siRNAs; confirm knock-down or over-expression by qPCR and Western.
- DGIdb: 6 interactions, 6 approved drugs (cyclosporine, hydrochlorothiazide, linagliptin, metformin, repaglinide, sirolimus), all from ClinPGx with **no interaction type or directionality**. These are pharmacogenomic associations, not records of drugs that inhibit TCF7L2. No drug is proposed. Feasible instead (my reasoning): CRISPRi or siRNA against TCF7L2; the Wnt/beta-catenin pathway is upstream, but modulating it would be much less specific.
- Controls: non-targeting guide (and scrambled siRNA); Literature control (my suggestion): beta-catenin/TCF inhibitor such as a tankyrase inhibitor, as a pathway-level comparison only.

**Cell model:** Primary human coronary-artery (or aortic) smooth muscle cells from older donors (e.g. >=60 y), early passage (P3–P6), plus young-donor cells (<45 y) as a comparison. Note the simulation was fitted on **heart-tissue** smooth muscle cells (13 heart donors, 12 used; SMC only 3 young / 2 old donors), not on cultured vascular cells, so the match is approximate (my reasoning).

**Readouts**
- **Transcriptomic aging clock:** I would use a published single-cell or bulk transcriptomic age predictor and also an in-house young-vs-old signature from this project's data (top age-associated genes per cell type). I could not confirm that any published transcriptomic clock has been validated in cultured smooth muscle cells; treat any clock score as exploratory.
- **Epigenetic clock:** Horvath pan-tissue clock (2013) and Horvath skin-and-blood clock on bulk DNA methylation (EPIC array). The pan-tissue clock was built across many tissues; I could not confirm that either clock is validated specifically in smooth muscle cells, and cultured cells show weak age signals in clocks.
- **Senescence readouts:** CDKN1A (p21), CDKN2A (p16) by qPCR, SA-beta-gal staining, and SASP cytokines (IL6, IL1B, CXCL8, MMP3) by qPCR or ELISA, plus EdU for proliferation.
- **Predicted-shift check:** RNA-seq after perturbation, then ask whether the young-minus-old direction of the genes in `perturbation_gene_effects_heart_smooth_muscle_cells.csv` is recovered (rank correlation of observed vs predicted shift; the predicted shift is from a linear model with a generic hg19 promoter GRN, so a poor match is likely).

**Feasibility and decision rule**
- Delivery: see above; primary cells of old donors are slow-growing and transfect poorly (my reasoning).
- Expected effect size: small. The cosine is 0.60 from a linear model with weak donor numbers; I expect at best a modest shift in the young-minus-old signature and probably no change in a methylation clock within a few days.
- Worth pursuing if: knockdown/over-expression is confirmed, the old-cell signature moves toward young in >=2 donors with a pre-set effect size, senescence markers do not worsen, and the effect is absent with the non-targeting control.
- Drop if: no shift beyond control, shift in the wrong direction, or toxicity/senescence increases.
- This is an untested proposal; it does not show the gene drives ageing.

## 2. Heart smooth muscle cells x ELF1 — UNTESTED proposal

**Computational evidence (exploratory; hypothesis only)**
- Pre-specified mode: **knockout (KO)** (GRN activity up with age; healthy-only activity holds: False). KO/OE are mirrors, counted once.
- CellOracle cosine with young-minus-old: all donors 0.47, healthy only 0.49.
- Empirical p vs random TFs: all 0.040, healthy 0.040. BH q: all 0.129, healthy 0.172. Passes BH: **False**. Tier: nominal p<=0.05 in both.
- Stress-gene flag: False.
- scGPT: all cosine 0.25 (p 0.158), healthy cosine 0.32 (p 0.050): does not agree. Same donors/hubs, so consistency only.
- Comment: Moderate CellOracle score; scGPT healthy-only p 0.050 but all-donor p 0.158, so only partial agreement.

**Perturbation to run:** CRISPRi (dCas9-KRAB) and/or siRNA (loss of function), matching the predicted direction. Use 2–3 independent guides/siRNAs; confirm knock-down or over-expression by qPCR and Western.
- DGIdb: 0 interactions, 0 approved drugs (listed only as TRANSCRIPTION FACTOR). Expected for a TF; not evidence it is undruggable. Feasible (my reasoning): CRISPRi or siRNA (lipid nanoparticle or electroporation in primary cells).
- Controls: non-targeting guide (and scrambled siRNA); Literature control: none confirmed for ELF1 in SMC aging; use non-targeting control and a housekeeping-TF-matched siRNA.

**Cell model:** Primary human coronary-artery or aortic smooth muscle cells, as above; heart-tissue SMC (3 young / 2 old donors) was the simulation source.

**Readouts**
- **Transcriptomic aging clock:** I would use a published single-cell or bulk transcriptomic age predictor and also an in-house young-vs-old signature from this project's data (top age-associated genes per cell type). I could not confirm that any published transcriptomic clock has been validated in cultured smooth muscle cells; treat any clock score as exploratory.
- **Epigenetic clock:** Horvath pan-tissue clock (2013) and Horvath skin-and-blood clock on bulk DNA methylation (EPIC array). The pan-tissue clock was built across many tissues; I could not confirm that either clock is validated specifically in smooth muscle cells, and cultured cells show weak age signals in clocks.
- **Senescence readouts:** CDKN1A (p21), CDKN2A (p16) by qPCR, SA-beta-gal staining, and SASP cytokines (IL6, IL1B, CXCL8, MMP3) by qPCR or ELISA, plus EdU for proliferation.
- **Predicted-shift check:** RNA-seq after perturbation, then ask whether the young-minus-old direction of the genes in `perturbation_gene_effects_heart_smooth_muscle_cells.csv` is recovered (rank correlation of observed vs predicted shift; the predicted shift is from a linear model with a generic hg19 promoter GRN, so a poor match is likely).

**Feasibility and decision rule**
- Delivery: see above; primary cells of old donors are slow-growing and transfect poorly (my reasoning).
- Expected effect size: small. The cosine is 0.47 from a linear model with weak donor numbers; I expect at best a modest shift in the young-minus-old signature and probably no change in a methylation clock within a few days.
- Worth pursuing if: knockdown/over-expression is confirmed, the old-cell signature moves toward young in >=2 donors with a pre-set effect size, senescence markers do not worsen, and the effect is absent with the non-targeting control.
- Drop if: no shift beyond control, shift in the wrong direction, or toxicity/senescence increases.
- This is an untested proposal; it does not show the gene drives ageing.

## 3. Heart smooth muscle cells x THRB — UNTESTED proposal

**Computational evidence (exploratory; hypothesis only)**
- Pre-specified mode: **knockout (KO)** (GRN activity up with age; healthy-only activity holds: True). KO/OE are mirrors, counted once.
- CellOracle cosine with young-minus-old: all donors 0.46, healthy only 0.48.
- Empirical p vs random TFs: all 0.040, healthy 0.040. BH q: all 0.129, healthy 0.172. Passes BH: **False**. Tier: nominal p<=0.05 in both.
- Stress-gene flag: False.
- scGPT: all cosine 0.33 (p 0.069), healthy cosine 0.39 (p 0.020): agrees (p<0.10 in both scorings). Same donors/hubs, so consistency only.
- Comment: The only candidate where scGPT is also near-significant in both scorings (p 0.069 / 0.020) and where GRN activity holds in healthy-only donors. Still p>0.05 after BH (q 0.129).

**Perturbation to run:** CRISPRi (dCas9-KRAB) and/or siRNA (loss of function), matching the predicted direction. Use 2–3 independent guides/siRNAs; confirm knock-down or over-expression by qPCR and Western.
- DGIdb: 109 interactions, 28 approved drugs. Directionality is recorded for only 16 of them: 15 are ACTIVATING (agonists, incl. approved levothyroxine, liothyronine, dextrothyroxine, tiratricol, resmetirom), the wrong direction for a predicted knockout. The only INHIBITORY record is NH-3 (not approved, research compound). The other 93 records have no direction (e.g. anthracyclines, dactinomycin, spironolactone) and are probably non-specific or assay hits; I would not use them. Option (my reasoning): a pharmacological THR antagonist such as NH-3 as a secondary arm, but CRISPRi/siRNA is the cleaner test. Thyroid hormone in the culture medium (serum) will confound a THRB test: use charcoal-stripped or defined medium.
- Controls: non-targeting guide (and scrambled siRNA); Literature control: thyroid hormone (T3) treatment as a pathway-activation control (opposite direction), to show the cells respond to THRB signalling.

**Cell model:** Primary human coronary-artery or aortic smooth muscle cells, as above; heart-tissue SMC (3 young / 2 old donors) was the simulation source.

**Readouts**
- **Transcriptomic aging clock:** I would use a published single-cell or bulk transcriptomic age predictor and also an in-house young-vs-old signature from this project's data (top age-associated genes per cell type). I could not confirm that any published transcriptomic clock has been validated in cultured smooth muscle cells; treat any clock score as exploratory.
- **Epigenetic clock:** Horvath pan-tissue clock (2013) and Horvath skin-and-blood clock on bulk DNA methylation (EPIC array). The pan-tissue clock was built across many tissues; I could not confirm that either clock is validated specifically in smooth muscle cells, and cultured cells show weak age signals in clocks.
- **Senescence readouts:** CDKN1A (p21), CDKN2A (p16) by qPCR, SA-beta-gal staining, and SASP cytokines (IL6, IL1B, CXCL8, MMP3) by qPCR or ELISA, plus EdU for proliferation.
- **Predicted-shift check:** RNA-seq after perturbation, then ask whether the young-minus-old direction of the genes in `perturbation_gene_effects_heart_smooth_muscle_cells.csv` is recovered (rank correlation of observed vs predicted shift; the predicted shift is from a linear model with a generic hg19 promoter GRN, so a poor match is likely).

**Feasibility and decision rule**
- Delivery: see above; primary cells of old donors are slow-growing and transfect poorly (my reasoning).
- Expected effect size: small. The cosine is 0.46 from a linear model with weak donor numbers; I expect at best a modest shift in the young-minus-old signature and probably no change in a methylation clock within a few days.
- Worth pursuing if: knockdown/over-expression is confirmed, the old-cell signature moves toward young in >=2 donors with a pre-set effect size, senescence markers do not worsen, and the effect is absent with the non-targeting control.
- Drop if: no shift beyond control, shift in the wrong direction, or toxicity/senescence increases.
- This is an untested proposal; it does not show the gene drives ageing.

## 4. Heart cardiomyocytes x NFIA — UNTESTED proposal

**Computational evidence (exploratory; hypothesis only)**
- Pre-specified mode: **over-expression (OE)** (GRN activity down with age; healthy-only activity holds: False). KO/OE are mirrors, counted once.
- CellOracle cosine with young-minus-old: all donors 0.31, healthy only 0.48.
- Empirical p vs random TFs: all 0.059, healthy 0.040. BH q: all 0.154, healthy 0.172. Passes BH: **False**. Tier: near miss.
- Stress-gene flag: False.
- scGPT: all cosine 0.03 (p 0.129), healthy cosine -0.03 (p 0.238): does not agree. Same donors/hubs, so consistency only.
- Comment: Near miss: all-donor p 0.059 (just above 0.05). scGPT does not agree (p 0.129 / 0.238). The largest simulated shifts besides NFIA itself are sarcomere genes (ACTA1, ACTC1); I would check these are not driven by ambient RNA from cardiomyocytes in other cell types (my reasoning).

**Perturbation to run:** CRISPRa and/or mRNA/LNP over-expression (gain of function), matching the predicted direction. Use 2–3 independent guides/siRNAs; confirm knock-down or over-expression by qPCR and Western.
- DGIdb: 0 interactions, 0 approved drugs (TRANSCRIPTION FACTOR only). Expected for a TF. Feasible (my reasoning): CRISPRa (dCas9-VPR/SAM) or NFIA mRNA delivered by LNP or AAV (cardiomyocytes are hard to transfect in vitro; AAV9 or electroporation).
- Controls: non-targeting guide or GFP mRNA (and scrambled siRNA); Literature control: none confirmed for NFIA in cardiomyocyte aging. Use a non-targeting gRNA (CRISPRa) or a GFP mRNA, and an inert-TF OE as a dose control.

**Cell model:** iPSC-derived cardiomyocytes are fetal-like and poorly suited to testing aging; better: primary adult human cardiomyocytes (short-lived in culture) or human engineered heart tissue from aged-donor-derived material if available (my reasoning). The simulation was fitted on heart-tissue cardiomyocytes (4 young / 8 old donors, ages 27–75 y).

**Readouts**
- **Transcriptomic aging clock:** I would use a published single-cell or bulk transcriptomic age predictor and also an in-house young-vs-old signature from this project's data (top age-associated genes per cell type). I could not confirm that any published transcriptomic clock has been validated in cultured cardiomyocytes; treat any clock score as exploratory.
- **Epigenetic clock:** Horvath pan-tissue clock (2013) and Horvath skin-and-blood clock on bulk DNA methylation (EPIC array). The pan-tissue clock was built across many tissues; I could not confirm that either clock is validated specifically in cardiomyocytes, and cultured cells show weak age signals in clocks.
- **Senescence readouts:** CDKN1A (p21), CDKN2A (p16) by qPCR, SA-beta-gal staining, and SASP cytokines (IL6, IL1B, CXCL8, MMP3) by qPCR or ELISA, plus EdU for proliferation.
- **Predicted-shift check:** RNA-seq after perturbation, then ask whether the young-minus-old direction of the genes in `perturbation_gene_effects_heart_cardiomyocytes.csv` is recovered (rank correlation of observed vs predicted shift; the predicted shift is from a linear model with a generic hg19 promoter GRN, so a poor match is likely).

**Feasibility and decision rule**
- Delivery: see above; primary cells of old donors are slow-growing and transfect poorly (my reasoning).
- Expected effect size: small. The cosine is 0.31 from a linear model with weak donor numbers; I expect at best a modest shift in the young-minus-old signature and probably no change in a methylation clock within a few days.
- Worth pursuing if: knockdown/over-expression is confirmed, the old-cell signature moves toward young in >=2 donors with a pre-set effect size, senescence markers do not worsen, and the effect is absent with the non-targeting control.
- Drop if: no shift beyond control, shift in the wrong direction, or toxicity/senescence increases.
- This is an untested proposal; it does not show the gene drives ageing.

## 5. Heart pericytes x CREB3L2 — UNTESTED proposal

**Computational evidence (exploratory; hypothesis only)**
- Pre-specified mode: **knockout (KO)** (GRN activity up with age; healthy-only activity holds: False). KO/OE are mirrors, counted once.
- CellOracle cosine with young-minus-old: all donors 0.32, healthy only 0.33.
- Empirical p vs random TFs: all 0.070, healthy 0.080. BH q: all 0.165, healthy 0.231. Passes BH: **False**. Tier: near miss.
- Stress-gene flag: False.
- scGPT: all cosine 0.22 (p 0.050), healthy cosine 0.01 (p 0.333): does not agree. Same donors/hubs, so consistency only.
- Comment: Near miss (p 0.070 / 0.080). scGPT all-donor p 0.050 but healthy-only 0.333, so not consistent. One of the weakest candidates. GATA6 (a pericyte hub) was not simulated, but that does not affect this one.

**Perturbation to run:** CRISPRi (dCas9-KRAB) and/or siRNA (loss of function), matching the predicted direction. Use 2–3 independent guides/siRNAs; confirm knock-down or over-expression by qPCR and Western.
- DGIdb: 0 interactions, 0 approved drugs (TRANSCRIPTION FACTOR, CLINICALLY ACTIONABLE category only). Expected for a TF. Feasible (my reasoning): CRISPRi or siRNA; or target an upstream ER-stress/ATF6-like regulator of CREB3L2 cleavage (CREB3L2 is a membrane-bound ER TF activated by proteolysis), which would need a separate rationale.
- Controls: non-targeting guide (and scrambled siRNA); Literature control: ER-stress inducer (tunicamycin) to show the CREB3L2 pathway responds (my suggestion).

**Cell model:** Primary human cardiac pericytes (commercial, adult donors >=60 y vs <45 y, early passage). Simulation source: heart-tissue pericytes, 4 young / 3 old donors (3 healthy young / 2 healthy old).

**Readouts**
- **Transcriptomic aging clock:** I would use a published single-cell or bulk transcriptomic age predictor and also an in-house young-vs-old signature from this project's data (top age-associated genes per cell type). I could not confirm that any published transcriptomic clock has been validated in cultured pericytes; treat any clock score as exploratory.
- **Epigenetic clock:** Horvath pan-tissue clock (2013) and Horvath skin-and-blood clock on bulk DNA methylation (EPIC array). The pan-tissue clock was built across many tissues; I could not confirm that either clock is validated specifically in pericytes, and cultured cells show weak age signals in clocks.
- **Senescence readouts:** CDKN1A (p21), CDKN2A (p16) by qPCR, SA-beta-gal staining, and SASP cytokines (IL6, IL1B, CXCL8, MMP3) by qPCR or ELISA, plus EdU for proliferation.
- **Predicted-shift check:** RNA-seq after perturbation, then ask whether the young-minus-old direction of the genes in `perturbation_gene_effects_heart_pericytes.csv` is recovered (rank correlation of observed vs predicted shift; the predicted shift is from a linear model with a generic hg19 promoter GRN, so a poor match is likely).

**Feasibility and decision rule**
- Delivery: see above; primary cells of old donors are slow-growing and transfect poorly (my reasoning).
- Expected effect size: small. The cosine is 0.32 from a linear model with weak donor numbers; I expect at best a modest shift in the young-minus-old signature and probably no change in a methylation clock within a few days.
- Worth pursuing if: knockdown/over-expression is confirmed, the old-cell signature moves toward young in >=2 donors with a pre-set effect size, senescence markers do not worsen, and the effect is absent with the non-targeting control.
- Drop if: no shift beyond control, shift in the wrong direction, or toxicity/senescence increases.
- This is an untested proposal; it does not show the gene drives ageing.

