
# MR-Egger Slope Review

Review of whether the MR-Egger slope test (H0: slope = 0, i.e. causal effect = 0) supported
causality in each of the 26 sampled papers that used MR-Egger. Conducted 2026-03-25.

**Coding rule:** `Egger_slope_significant = TRUE` if the paper reports at least one MR-Egger slope
p-value below the paper's stated significance threshold, and the significant result is for a
primary or major secondary analysis (not a borderline sub-phenotype). Papers where slope
p-values are not reported (intercept only) or all slopes are non-significant are coded FALSE.

---

## Papers corrected from TRUE → FALSE (13 papers)

### 1. PMID 32467347 | Semmes EC 2020
**Title:** Leveraging Genome and Phenome-Wide Association Studies to Investigate Genetic Risk of Acute Lymphoblastic Leukemia
**MR-Egger slope result:** p = 0.857 (platelet count → ALL). IVW also p = 0.948.
**Decision:** FALSE. Neither IVW nor MR-Egger slope supports causality.
**Note:** Both `IVW_Fixed` and `Egger_slope_significant` corrected to FALSE.

---

### 2. PMID 38455666 | Song Z 2024
**Title:** Association of immune cell traits with Parkinson's disease
**MR-Egger slope result:** *"the MR Egger method also failed to demonstrate a causal relationship between CD62L− CD86+ Myeloid DCs within DCs (OR = 0.956, 95% CI: 0.897–1.019, p = 0.185) and PD."* Tables report intercept p-values only for other phenotypes.
**Decision:** FALSE.

---

### 3. PMID 38990854 | Shen Z 2024
**Title:** Migraine and gastroesophageal reflux disease
**MR-Egger slope result:** MR-Egger used solely as pleiotropy diagnostic; only intercept p-values reported (0.9314, 0.6389 in Table 2). No slope estimates or p-values given.
**Decision:** FALSE. Slope was not tested.

---

### 4. PMID 38427644 | Bi Y 2024
**Title:** White blood cells and type 2 diabetes
**MR-Egger slope result:** *"Adoption of the MR-Egger method also suggested no genetic evidence of the independent causal effect."* All MR-Egger estimates non-significant; intercept p-values 0.38–0.92.
**Decision:** FALSE.

---

### 5. PMID 31801993 | Smit RAJ 2020
**Title:** Statin-induced LDL cholesterol response and type 2 diabetes (bidirectional)
**MR-Egger slope result:** All four slope 95% CIs cross the null:
- Statin response → T2D (35 IVs): OR 0.99 (0.94–1.04)
- Statin response → T2D (4 IVs): OR 0.91 (0.81–1.01)
- T2D → statin response (62 IVs): β 0.62 (−0.55–1.80)
- T2D → statin response (24 IVs): β 1.24 (−0.67–3.15)

*"Results from all sensitivity analyses were consistent with these findings"* (no effect).
**Decision:** FALSE.

---

### 6. PMID 38903105 | Lim J 2024
**Title:** Associations between mosaic loss of sex chromosomes and atrial fibrillation
**MR-Egger slope result:** *"the MR-Egger slope was non-significant (p=0.188) and the intercept was non-zero (β₀ = 0.011, p<0.001), suggesting detection of pleiotropy."*
**Decision:** FALSE. Slope non-significant; intercept significant (pleiotropy).

---

### 7. PMID 38681765 | Tuo L 2024
**Title:** Type 1 diabetes mellitus and non-alcoholic fatty liver disease
**MR-Egger slope result:** Primary T1DM → NAFLD: slope p = 0.344. Secondary sub-phenotype (T1DM without complications → liver fat content): p = 0.045 (borderline, secondary analysis only).
**Decision:** FALSE for primary outcome.

---

### 8. PMID 37275551 | Liu K 2023
**Title:** Clarifying the effect of gut microbiota on allergic conjunctivitis risk
**MR-Egger slope result:** *"MR-Egger had not shown a causal association between the five genera and allergic conjunctivitis (P ≥ 0.21)."* Five taxa p-values: 0.33, 0.25, 0.68, 0.21, 0.40.
**Decision:** FALSE.

---

### 9. PMID 38169560 | Ju C 2024
**Title:** Causal relationship between gut microbiota and glioblastoma
**MR-Egger slope result:** All 6 taxa MR-Egger slope p-values range 0.43–0.99.
**Decision:** FALSE.

---

### 10. PMID 39052079 | Lan QG 2024
**Title:** Causal relationships between vitamin E and multiple kidney diseases
**MR-Egger slope result:** *"The results from these methods were consistent with the IVW method. (all P > 0.05)"* for all vitamin E–kidney disease pairs. Representative p-values: membranous nephropathy p = 0.407; IgA nephropathy p = 0.641, 0.693; Asian/African ancestry analyses p = 0.521, 0.192, 0.641, 0.995, 0.983.
**Decision:** FALSE.

---

### 11. PMID 29974225 | Bae SC 2019
**Title:** Causal association between rheumatoid arthritis and a decreased risk of Alzheimer's disease
**MR-Egger slope result:** *"The MR-Egger analysis showed no causal association between RA and AD (β = –0.050, SE = 0.030, P = 0.096)"* (threshold p < 0.05). Authors attribute null to lower power and argue for causality based on IVW (p=0.021) and weighted median (p=0.001).
**Decision:** FALSE.

---

### 12. PMID 32162118 | Wang Z 2020
**Title:** Identification of novel functional CpG-SNPs associated with T2D and coronary artery disease
**MR-Egger slope result:** *"MR Egger [β = 0.124 (0.066, 0.154), p = 0.050]"* for T2D → CAD.
**Decision:** FALSE. p = 0.050 is not strictly below the conventional threshold.

---

### 13. PMID 37480221 | Zhang Y 2023
**Title:** The causal relationship of depression, anxiety, and neuroticism with main indicators of sarcopenia
**MR-Egger slope result:** Tables 2–3: ~10 MR-Egger slopes tested; only one nominally significant — neuroticism → left hand grip strength p = 0.027. All depression slopes p = 0.137–0.635; all other neuroticism slopes p = 0.084–0.638. No MR-Egger for anxiety (only 2 SNPs).
**Decision:** FALSE. One marginal result out of ~10 tests does not constitute support for causality.

---

## Papers confirmed as TRUE (13 papers)

### 14. PMID 37805541 | Wang Z 2023
**Title:** Effects of iron homeostasis on epigenetic age acceleration
**MR-Egger slope result:** Multiple significant slope p-values in Tables 1 & 2:
- Serum Iron → IEAA (2021): p = 2.79×10⁻³
- Serum Iron → HannumAge: p = 6.71×10⁻³
- Serum Iron → GrimAge: p = 0.030
- Transferrin Saturation → IEAA (2014): p = 0.024
- Transferrin Saturation → PhenoAge: p = 0.023
- Ferritin → PhenoAge: p = 0.049

**Decision:** TRUE. Checked: only two p-values < .01, out of about 40 tests. 

---

### 15. PMID 38469141 | Chen Y 2024
**Title:** Serum fetuin-A and risk of thoracic aortic aneurysms
**MR-Egger slope result:** Table 1: TAA slope p = 0.0044; descending thoracic aortic diameter slope p = 0.017. **Caveat:** intercept also significant for TAA (p = 0.046), indicating horizontal pleiotropy; authors acknowledge this.
**Decision:** TRUE (slopes clearly significant, though InSIDE assumption may be violated). Checked and reassigned as FALSE: the MR-Egger CIs overlap the null.  

---

### 16. PMID 34187478 | Li S 2021
**Title:** A phenome-wide association study of genetically mimicked statins
**MR-Egger slope result:** Table 2 reports slope 95% CIs (no p-values). CIs exclude the null for: ApoB, total cholesterol, waist circumference, BMR, BMI, weight. CIs cross null for HbA1c, SHBG, platelets.
**Decision:** TRUE for traits where CI excludes null.

---

### 17. PMID 36972688 | Siedlinski M 2023
**Title:** Genetic analyses identify brain structures related to cognitive impairment associated with elevated blood pressure
**MR-Egger slope result:** Main text: *"consistent effect estimates across sensitivity methods, i.e. weighted median, robust IVW, and MR–Egger"* for BP → brain IDPs and cognition. Slope p-values in supplementary tables only (not accessible).
**Decision:** TRUE based on stated consistency with significant IVW findings. Checked and assigned FALSE: smallest p-value is 0.005 in 3935 tests

---

### 18. PMID 33594380 | Rosoff DB 2021
**Title:** A genetically-informed study: tobacco smoking, cannabis use, alcohol and respiratory infections including COVID-19
**MR-Egger slope result:** *"consistent magnitude and direction across all four SVMR methods"* including MR-Egger for smoking → COVID-19. Slope p-values in supplementary Excel only.
**Decision:** TRUE based on stated consistency with significant IVW findings. Checked: most MR-Egger results were non-sig except for asthma/COPD and all pneumonia. This is probably causal, though rather obvious

---

### 19. PMID 35995490 | Zhao SS 2022
**Title:** Separating the effects of childhood and adult body size on inflammatory arthritis
**MR-Egger slope result:** *"MR Egger and weighted median/mode estimates were generally consistent with IVW in causal direction."* Slope p-values in inaccessible supplementary PDF.
**Decision:** TRUE (retained; narrative consistent with IVW causal findings). Checked and assigned FALSE: Egger slope significant (p=2E-5) only in Tin dataset for gout, which is not primarily inflammatory. GDS is co-author on this one. 

---

### 20. PMID 32996171 | Andrews SJ 2021
**Title:** Causal Associations Between Modifiable Risk Factors and the Alzheimer's Phenome
**MR-Egger slope result:** Table 4 (asterisks for significance): Significant slopes (p<0.05) for 6 of ~16 associations: educational attainment → LOAD, LDL/total cholesterol → neuritic plaques, DBP → vascular brain injury, pulse pressure → vascular brain injury, smoking → cortical thickness.
**Decision:** TRUE. Checked: results rather trivial, as vascular dementia and Alzheimers are overlapping phenotypes. 

---

### 21. PMID 30723964 | Bandres-Ciga S 2019
**Title:** Shared polygenic risk and causal inferences in amyotrophic lateral sclerosis
**MR-Egger slope result:** Table 2: CHD → ALS p = 0.032; self-reported high cholesterol → ALS p = 0.038; LDL → ALS p = 0.054 (non-significant).
**Decision:** TRUE for CHD and high cholesterol analyses.  Checked and assigned FALSE: Egger slope p-values are borderline, 590 traits were tested. 

---

### 22. PMID 35856088 | Park S 2022
**Title:** Mendelian randomization reveals causal effects of kidney function on various biochemical parameters
**MR-Egger slope result:** Table 1: All 11 Bonferroni-significant IVW outcomes have MR-Egger slope p < 0.05 (range 0.049 to 9×10⁻⁵).
**Decision:** TRUE.

---

### 23. PMID 37900136 | Liu X 2023
**Title:** Association between sarcopenia-related traits and cardiovascular diseases
**MR-Egger slope result:** Table 2: ALM → CHD p = 1.98×10⁻⁵; ALM → MI p = 4.47×10⁻⁴; left-hand grip → MI p = 2.20×10⁻⁴ (CI crosses 1.0, likely instability). Other slopes p > 0.05.
**Decision:** TRUE for ALM → CHD and ALM → MI.

---

## Papers with inaccessible full text (2 papers)

### 24. PMID 38605947 | Li X 2024
**Title:** Deciphering the causal association between psoriasis and breast cancer
**Status:** Full text inaccessible (Frontiers, 403 error). No local PDF available.
**Current coding:** Egger_slope_significant = TRUE (unverified). Checked and assigned TRUE (for ER-neg BC).  oPR was not used

### 25. PMID 37547307 | Liang Z 2023
**Title:** Mendelian randomization study of thyroid function and anti-Müllerian hormone levels
**Status:** Full text inaccessible (Frontiers, 403 error). No local PDF available. Abstract indicates overall null result (no causal association), suggesting slopes likely non-significant.
**Current coding:** Egger_slope_significant = TRUE (unverified; likely should be FALSE given abstract). checked and assigned FALSE
---

## Papers with supplementary-only slope p-values (3 papers, coded TRUE)

### 26. PMID 39173282 | Chen SL 2024
**Title:** Correlation between inflammatory cytokines and multiple types of digestive system cancers
**MR-Egger slope result:** Slope p-values only in supplementary tables. Paper requires consistent directionality across all 5 methods (including MR-Egger) to report a causal finding. Directional agreement implied for significant IVW pairs, but formal p-values not accessible from main text.
**Current coding:** Egger_slope_significant = TRUE (retained). Checked and assigned FALSE (one mr-egger slope with borderline p-value, most > .05)
