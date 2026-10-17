
# Random-Effects IVW Causal Review

Review of whether the random-effects IVW (rIVW) test supported causality in each of the 8 sampled
papers that used rIVW. Conducted 2026-03-28.

**Coding rule:** `IVW_Rand_Causal = TRUE` if the paper reports at least one rIVW p-value below the
paper's stated significance threshold, and the significant result is for a primary or major secondary
analysis. Papers where rIVW is used only as a secondary confirmatory check (Park S 2022) are coded
TRUE if it passes the secondary threshold (p < 0.05) alongside the Bonferroni-significant primary
result. Papers where the authors explicitly disclaim causality despite significance are noted.

---

## Papers confirmed as TRUE (8 papers)

### 1. PMID 38455666 | Song Z 2024
**Title:** Association of immune cell traits with Parkinson's disease: a Mendelian randomization study
**rIVW role:** Primary analysis; rIVW used throughout (stated fallback if heterogeneity detected, but applied regardless as no significant Q-test heterogeneity was found).
**rIVW result:** 7 immune cell traits significant at p < 0.05:

| Trait | Direction | OR (95% CI) | p-value |
|---|---|---|---|
| Myeloid DC | Protective | 0.924 (0.876–0.975) | 0.004 |
| CD14+ CD16+ monocytes | Risk | 1.091 (1.027–1.158) | 0.005 |
| HVEM on CD45RA− CD4+ T cells | Protective | 0.945 (0.907–0.985) | 0.007 |
| CD62L− CD86+ Myeloid DC | Protective | 0.945 (0.903–0.989) | 0.015 |
| HLA DR on monocytes | Protective | 0.951 (0.911–0.992) | 0.019 |
| HLA DR+ NK cells | Risk | 1.062 (1.008–1.119) | 0.023 |
| CD28 on activated & secreting Tregs | Risk | 1.043 (1.004–1.083) | 0.032 |

**Causality statement:** Authors frame all seven associations as supporting causal effects of immune cell traits on PD risk, presenting them as "potential druggable protein targets for immunomodulatory therapeutic strategies."
**Significance threshold:** p < 0.05 (no multiple testing correction stated).
**Decision:** TRUE. Caveat: 731 immune cell phenotypes tested in the source GWAS; no correction for multiple testing across traits.

---

### 2. PMID 37805541 | Wang Z 2023
**Title:** Effects of iron homeostasis on epigenetic age acceleration: a two-sample Mendelian randomization study
**rIVW role:** Primary analysis, used throughout. Exact quote: *"Random effect inverse variance weighted (IVW) analyses were carried out with iron-related traits from three meta-GWAS as exposures and EAAs as outcomes."* Rationale: *"provided stable causal inference regardless of heterogeneity."*
**rIVW result:** Multiple significant results across three iron exposures (serum iron, transferrin saturation, ferritin) and five epigenetic age acceleration (EAA) outcomes. Representative p-values:

| Exposure (GWAS) | Outcome | p-value |
|---|---|---|
| Serum Iron (2014) | IEAA | 5.33×10⁻⁴ |
| Serum Iron (2014) | HannumAA | 4.50×10⁻³ |
| Serum Iron (2014) | GrimAA | 8.54×10⁻³ |
| Serum Iron (2021) | IEAA | 9.94×10⁻⁴ |
| Transferrin Saturation (2014) | IEAA | 2.36×10⁻⁴ |
| Transferrin Saturation (2014) | GrimAA | 1.45×10⁻³ |
| Ferritin (2014) | IEAA | 5.04×10⁻⁴ |
| Ferritin (2014) | PhenoAA | 6.90×10⁻⁴ |

**Causality statement:** *"The results of present investigation unveiled the causality of iron overload on acceleration of epigenetic clocks."* Consistent with sensitivity analyses (weighted median, MR-Egger, MR-PRESSO; all pleiotropy tests p > 0.05).
**Significance threshold:** p < 0.05 (two-sided).
**Decision:** TRUE.

---

### 3. PMID 39148061 | Ye D 2024
**Title:** Genetically predicted metabolites mediate the association between immune cells and metabolic dysfunction-associated steatotic liver disease: a mendelian randomization study
**rIVW role:** Explicitly the primary analysis. Exact quote: *"We used two-sample MR with variance weighting (IVW) of the random effects model as the main analysis method."*
**rIVW result:** *"A total of eight immunophenotypes were significantly associated with MASLD (FDR\textsubscript{IVW} < 0.1)"* and *"thirty-five metabolite/metabolite ratios were found to be correlated with MASLD (FDR\textsubscript{IVW} < 0.1)."* Individual p-values are in supplementary tables; example from main text: cysteine-glutathione disulfide → MASLD p\textsubscript{IVW} = 0.004.
**Causality statement:** *"provide support for the independent causal role of circulating immune cells and plasma metabolites in MASLD."* Reverse MR excluded one immunophenotype (CD64 on CD14+CD16+ monocytes, reverse FDR = 0.026).
**Significance threshold:** FDR\textsubscript{IVW} < 0.1 (Benjamini-Hochberg, applied to rIVW p-values).
**Decision:** TRUE.

---

### 4. PMID 38909247 | Zhang Y 2024
**Title:** The causal relationship and potential mediators between plasma lipids and atopic dermatitis: a bidirectional two-sample, two-step mendelian randomization
**rIVW role:** Explicitly the primary analysis. Exact quote: *"The primary analytical method in our study was the Multiplicative random-effects inverse variance weighted (IVW) approach."*
**rIVW result:** *"After applying the Bonferroni correction, the IVW method indicated that six plasma lipid species were significantly associated with the risk of AD."* p-values:

| Lipid species | Direction | OR (95% CI) | rIVW p-value |
|---|---|---|---|
| PC (18:1_20:4) | Protective | 0.950 (0.929–0.972) | 6.65×10⁻⁶ |
| PC (18:1_20:2) | Risk | 1.053 (1.028–1.079) | 2.11×10⁻⁵ |
| TAG (56:6) | Protective | 0.937 (0.906–0.969) | 1.48×10⁻⁴ |
| PC (O-18:1_20:3) | Risk | 1.086 (1.039–1.135) | 2.47×10⁻⁴ |
| TAG (56:8) | Protective | 0.918 (0.876–0.961) | 2.72×10⁻⁴ |
| PE (O-18:1_20:4) | Protective | 0.938 (0.906–0.971) | 2.79×10⁻⁴ |

Reverse direction (AD → lipids): *"after the Bonferroni correction, all results were no longer statistically significant."*
**Causality statement:** *"Our research suggests that plasma lipids can affect circulating inflammatory proteins and may serve as one of the pathogenic factors for atopic dermatitis."*
**Significance threshold:** p < 2.79×10⁻⁴ (Bonferroni: 0.05/179 exposures).
**Decision:** TRUE.

---

### 5. PMID 38784581 | Deng Z 2024
**Title:** Causality between sleep traits and the risk of frailty: a Mendelian randomization study
**rIVW role:** Conditional primary analysis. Exact quote: *"In the case of significant heterogeneity between IVs (Q\_pval < 0.05), the MR effect size was estimated using random-effect IVW. Otherwise, fixed-effect IVW was adopted."* Bidirectional MR.
**rIVW result:** rIVW applied for analyses where Cochran's Q p < 0.05. Significant forward-direction results:

| Exposure → Outcome | OR (95% CI) | rIVW p-value |
|---|---|---|
| Insomnia → Frailty | 2.27 (1.97–2.61) | 8.59×10⁻¹³ |
| Sleep duration → Frailty | 0.75 (0.67–0.83) | 3.19×10⁻⁸ |
| Napping during day → Frailty | 1.30 (1.16–1.46) | 5.23×10⁻⁶ |
| Getting up in morning → Frailty | 0.83 (0.75–0.93) | 1.01×10⁻³ |

Reverse direction: Frailty → sleep duration rIVW p = 0.037 (significant); frailty → snoring p = 0.081 (not significant).
**Causality statement:** *"Bidirectional MR analyses both suggested a bidirectional negative correlation causality."* Authors conclude that "optimizing sleep could hinder, postpone, or even reverse the state of frailty."
**Significance threshold:** p < 0.05.
**Decision:** TRUE.

---

### 6. PMID 37900136 | Liu X 2023
**Title:** Association between sarcopenia-related traits and cardiovascular diseases: a bi-directional Mendelian randomization study
**rIVW role:** Conditional primary analysis. Exact quote: *"Subsequently, the results of heterogeneity evaluated by Cochran's Q analysis were used to determine the models of IVW. We conduct the fixed-effect model IVW if the p-value is greater than 0.05; otherwise, the random-effects model IVW is more suitable."*
**rIVW result:** Heterogeneity present for ALM and grip strength → CVD analyses, so rIVW applied:

| Exposure → Outcome | OR (95% CI) | rIVW p-value |
|---|---|---|
| ALM → MI | 0.810 (0.694–0.901) | 1.27×10⁻¹³ |
| ALM → CHD | 0.848 (0.804–0.894) | 8.20×10⁻¹⁰ |
| Right-hand grip → MI | 0.634 (0.518–0.776) | 9.07×10⁻⁶ |
| Right-hand grip → CHD | 0.681 (0.558–0.832) | 1.70×10⁻⁵ |
| Left-hand grip → CHD | 0.737 (0.601–0.904) | 3.35×10⁻³ |
| ALM → Stroke | 0.931 (0.890–0.975) | 2.22×10⁻³ |

Reverse direction (CVD → sarcopenia): all results non-significant.
**Causality statement:** *"The loss of muscle mass and strength has a significant causal role in promoting the occurrence and development of CVD."* Unidirectional causal effect (sarcopenia → CVD).
**Significance threshold:** p < 0.05 (bold in tables).
**Decision:** TRUE.

---

### 7. PMID 35856088 | Park S 2022
**Title:** Mendelian randomization reveals causal effects of kidney function on various biochemical parameters
**rIVW role:** Secondary confirmatory analysis. Exact quote: *"We considered a Bonferroni-adjusted significant result (P < 0.05/60) in the fixed-effects inverse variance–weighted model, supported by the results from random-effects inverse variance–weighted model, MR-Egger regression with bootstrapped error, and median-based methods with conventional significance threshold (P < 0.05), to be a significant finding."* rIVW must pass p < 0.05 to count as support.
**rIVW result:** Table 1 — all 11 Bonferroni-significant FE-IVW outcomes also pass rIVW p < 0.05:

| Outcome | FE-IVW p | rIVW p |
|---|---|---|
| Urea | 1.86×10⁻²²⁷ | 6.30×10⁻³⁷ |
| Insulin-like growth factor-1 | 3.02×10⁻³² | 3.10×10⁻¹⁰ |
| Triglycerides | 5.65×10⁻¹⁸ | 6.68×10⁻⁶ |
| Vitamin D | 1.10×10⁻¹³ | 7.79×10⁻⁶ |
| Lymphocyte % | 1.94×10⁻¹³ | 6.40×10⁻⁵ |
| Urate | 1.59×10⁻⁴⁰ | 9.63×10⁻⁵ |
| Hemoglobin | 3.67×10⁻¹⁰ | 3.71×10⁻² |
| Calcium | 1.34×10⁻¹⁰ | 8.81×10⁻³ |
| HDL cholesterol | 4.23×10⁻⁶ | 2.67×10⁻² |
| Alanine aminotransferase | 1.58×10⁻⁶ | 7.09×10⁻³ |
| Urine creatinine | 2.30×10⁻⁷ | 1.86×10⁻³ |

Note: rIVW SEs are substantially inflated relative to FE-IVW (e.g. hemoglobin: SE 0.0057 → 0.0173), reflecting heterogeneity. All 11 nonetheless pass p < 0.05.
**Causality statement:** *"Mendelian randomization reveals causal effects of kidney function on various biochemical parameters"* (title). All 11 associations framed as causal.
**Significance threshold:** rIVW secondary threshold p < 0.05; primary Bonferroni threshold p < 8.33×10⁻⁴.
**Decision:** TRUE.

---

### 8. PMID 32997995 | Bou Sleiman M 2020
**Title:** The Gene-Regulatory Footprint of Aging Highlights Conserved Central Regulators
**rIVW role:** Primary MR method in a secondary analysis within a multi-omics aging paper. From Figure 6 caption: *"The graph shows only TFs and targets that have at least one significant MR regression (random-effects inverse variance-weighted regression p < 0.05)."* TwoSampleMR pipeline applied to GTEx transcription factor expression (exposure) → parental ages at death from UK Biobank (outcome).
**rIVW result:** Main text: *"The MR analysis yielded 11 significant associations (MR p < 0.05), with the strongest being in the liver."* Named significant TFs include ZNF518B, CXXC1 (lifespan-promoting), and BBC3/PUMA (lifespan-reducing) in liver. Individual p-values are in supplementary Table S4 only and were not accessible.
**Causality statement:** Authors explicitly hedge: *"However, as the number of participants in GTEx is small compared with the UK Biobank studies...the results must be treated with caution and may not necessarily imply causality."* The abstract uses the phrase "possible epidemiological links," not confirmed causal effects.
**Significance threshold:** p < 0.05 (no multiple testing correction).
**Decision:** TRUE (formally: 11 associations at p < 0.05 with rIVW, and IVW_Rand_Causal=TRUE in CSV is consistent). Caveat: authors themselves disclaim causality; p-values accessible only in supplementary Excel; no multiple testing correction applied.
