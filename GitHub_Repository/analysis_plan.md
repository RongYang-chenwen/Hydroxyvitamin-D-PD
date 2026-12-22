# Revised Analysis Plan

**Manuscript:** 25-Hydroxyvitamin D and Mortality in Adults Taking Medications Commonly Prescribed for Parkinson's Disease: An Exploratory NHANES Analysis

**Status.** This revised analysis plan was prepared after peer review and is deposited publicly for transparency and reproducibility. It was not deposited before the original submission and is not a preregistration. The study is exploratory. The higher-specificity medication subgroup was not externally prespecified, and no confirmatory or causal claims are made.

## 1. Data source, survey design, and follow-up

Five continuous NHANES cycles (2001–2002, 2003–2004, 2005–2006, 2007–2008, and 2009–2010; 52,195 participants) were pooled and linked to the 2019 public-use National Death Index (NDI) file, with follow-up through December 31, 2019. Follow-up time was measured from the Mobile Examination Center (MEC) examination. The survey design was constructed on all 52,195 participants with the 10-year MEC weight WTMEC2YR/5. The pooled design contained 76 strata and 153 primary sampling units (77 design degrees of freedom overall). The analytic cohort was treated as a domain occupying 40 strata and 54 primary sampling units (14 domain degrees of freedom). Design-based variance estimation used the full NHANES design, with the analytic cohort analyzed as a domain. Point estimates and standard errors from 20 imputations were pooled using Rubin's rules.

## 2. Study population and medication definitions

The target medication list comprised levodopa; dopamine agonists (bromocriptine, pramipexole, ropinirole, pergolide, and rotigotine); monoamine oxidase B (MAO-B) inhibitors (selegiline and rasagiline); and catechol-O-methyltransferase (COMT) inhibitors (entacapone). Apomorphine and tolcapone were also included in the initial ingredient list but did not appear in the 2001–2010 prescription records for this cohort. Prescription records (RXDDRUG in 2003–2010; RXD240B in 2001–2002; RXDDRGID for drug codes) were searched for these ingredients.

A participant was classified as exposed to a class if any record contained an ingredient from that class. Fixed-dose combination products were counted according to their ingredients: carbidopa/levodopa was counted as levodopa, and carbidopa/entacapone/levodopa was counted as levodopa plus a COMT inhibitor. Carbidopa-only records were not counted in the absence of levodopa. The observed drug names and RXDDRGID codes are listed in Supplementary Table S2 of the manuscript.

Exclusions were age younger than 40 years (n = 7), missing baseline 25(OH)D (n = 11), malignancy other than non-melanoma skin cancer (n = 23), and NDI ineligibility or no follow-up after the MEC examination (n = 1), leaving 84 participants. No self-reported or physician-diagnosed PD item is available in the 2001–2010 public-use questionnaire files; the cohort is therefore described as a medication-defined population, not a clinical PD cohort. This exploratory secondary analysis included all eligible participants; no a priori sample size or power calculation was performed.

Malignancy was defined from self-reported cancer questions MCQ220 and MCQ230A–D; code 32 for non-melanoma skin cancer was not excluded. A narrower, higher-specificity medication definition retained participants who used levodopa, an MAO-B inhibitor, or a COMT inhibitor, or who used at least two of the four medication classes. This definition excluded dopamine agonist monotherapy users (n = 47) and left 37 participants. It is a medication-based subgroup, not a validated clinical phenotype.

## 3. Exposure and outcome

Serum total 25(OH)D was measured at baseline. The standardized LC-MS/MS-equivalent variable LBDVIDMS was used for 2001–2006 and LBXVIDMS for 2007–2010. Historical Endocrine Society thresholds from 2011 were used: deficient (<50 nmol/L), insufficient (50 to <75 nmol/L), and sufficient (≥75 nmol/L). These categories are treated as historical exposure groups, not clinical targets. All-cause mortality was defined by the NDI mortality indicator, with follow-up from the MEC examination.

## 4. Covariates and physical activity harmonization

For the balance audit and limited adjustment, six covariates were selected: age, sex, examination season (November–April vs. May–October), estimated glomerular filtration rate (eGFR), vitamin D supplement use, and physical activity. A conceptual framework for this parsimonious adjustment set is presented in Supplementary Figure S2 of the manuscript. It is not a formal causal identification model and does not establish that these six variables are sufficient to control confounding. Other measured variables, including BMI, education, income, smoking, alcohol, comorbidity, and race/ethnicity, were not included in the parsimonious model. Residual confounding by these and unmeasured variables remains possible.

eGFR was calculated with the 2021 Chronic Kidney Disease Epidemiology Collaboration creatinine equation. Serum creatinine was obtained from LBDSCR in 2001–2002 and LBXSCR in 2003–2010. Vitamin D supplement use was determined by linking dietary supplement records to the NHANES Dietary Supplement Database (DSII/DSPI) and, for 2007–2010, the supplemental vitamin D variable DSQTVD. A participant was classified as a supplement user if any reported supplement contained vitamin D or if total supplemental vitamin D exceeded 0 mcg on the recall day. After linkage, supplement status was available for all 84 participants.

Physical activity was placed on a common minutes-per-week scale. For 2001–2006, minutes per week were calculated from PAQIAF as sum(PADTIMES × PADDURAT) / 4.345; participants with no PAQIAF records were assigned 0 minutes per week. For 2007–2010, total minutes per week were calculated from the Global Physical Activity Questionnaire items as PAQ610 × PAD615 + PAQ625 × PAD630 + PAQ640 × PAD645 + PAQ655 × PAD660 + PAQ670 × PAD675, with skipped domains set to 0 and 7777/9999 treated as missing. Because the earlier cycles captured leisure-time activity in less detail than the later cycles captured work, transport, and leisure activity, this variable is a crude proxy. Models used log(PA + 1); raw medians, interquartile ranges, and distributional balance statistics are reported.

## 5. Missing data

In the analytic cohort, eGFR was missing for 1 participant (1.2%), physical activity for 1 (1.2%), family income-to-poverty ratio for 8 (9.5%), and body mass index for 10 (11.9%); vitamin D supplement status was complete. Multiple imputation by chained equations was performed with m = 20, 20 iterations, and predictive mean matching for continuous variables.

The imputation model included, as predictors, the exposure, the six confounders, auxiliary variables (race and ethnicity, education, body mass index, income-to-poverty ratio, hypertension, diabetes, coronary heart disease, stroke, heart failure, and higher-specificity medication group), the event indicator (all-cause death), follow-up time, a Nelson–Aalen estimate of cumulative hazard, survey weights, strata, and PSUs. Only body mass index, income-to-poverty ratio, physical activity, and eGFR were imputed; all other variables were complete. Auxiliary variables were used only for imputation and not in the propensity or outcome models. For the malignancy-retained sensitivity analysis (n = 107), the same imputation model and predictor set were fitted separately within that cohort. Estimates were pooled using Rubin's rules.

## 6. Balance diagnostics and overlap weights

In each imputed dataset, an unpenalized multinomial logit propensity model was fitted for the three 25(OH)D categories that included the six covariates. Generalized overlap weights (average treatment effect in the overlap population, ATO) were used and combined with the MEC survey weights. Balance was assessed using the maximum absolute standardized mean difference (SMD) across the three pairwise exposure-group comparisons, with |SMD| < 0.10 as the balance criterion. The Kolmogorov–Smirnov statistic was used to examine distributional balance for the skewed physical activity variable. Weighted effective sample sizes were calculated within each exposure group.

Discrimination was evaluated with a stratified 5-fold cross-validated macro-average area under the receiver operating characteristic curve, repeated five times per imputation. The cross-validation model used a small ridge penalty (decay = 0.1) to stabilize estimation, and macro-average one-versus-rest AUCs were averaged across classes and imputations. Because balance remained inadequate, overlap-weighted outcome estimates were not used for inference.

## 7. Outcome models and sensitivity analyses

Survey-weighted Cox proportional hazards models were fit within the full pooled design, with the analytic cohort defined as a domain. Models were (1) unadjusted; (2) adjusted for age and sex; and (3) adjusted for age, sex, examination season, eGFR, vitamin D supplement use, and log(PA + 1). A continuous model replaced the three exposure categories with 25(OH)D per 10 nmol/L. The limited-adjusted model estimated 8 regression coefficients (two indicators for the three-level exposure plus one coefficient each for age, sex, examination season, eGFR, supplement use, and log-transformed physical activity).

Models were fitted in each imputed dataset and pooled across the 20 imputations. Design-based standard errors were obtained within each imputation and combined with Rubin's rules; 95% confidence intervals used the Rubin degrees of freedom derived from between-imputation variance. P-values were omitted because all estimates are exploratory; no multiplicity-adjusted claims were made.

Sensitivity analyses included excluding deaths within the first 2 years, restricting to vitamin D supplement nonusers (age- and sex-adjusted), retaining participants with baseline malignancy (limited-adjusted; same imputation model fitted separately within the n = 107 cohort), and restricting to the higher-specificity medication subgroup (age- and sex-adjusted). The nonuser and higher-specificity subgroup analyses used age- and sex-adjusted models because of sparse data. Weighted outcome models, Model 2, the E-value, and a restricted cubic spline were not retained.

## 8. Analytical scope and reporting

Propensity-weighted outcome estimates were not used for inference because balance was not achieved after overlap weighting. The higher-specificity medication subgroup was retained only as a descriptive sensitivity analysis. A restricted cubic spline was not retained because the small number of deaths limited the stability of a flexible exposure-response curve. All outcome models are exploratory and were not propensity weighted.

The study is reported according to the STROBE and RECORD statements. Completed checklists are provided in Supplementary Tables S6 and S7 of the manuscript.

## 9. Software and reproducibility

Analyses were performed in R version 4.6.0 with the survey, survival, mice, WeightIt, cobalt, nnet, pROC, dplyr, tidyr, readr, and foreign packages. Public-use input files, URLs, byte counts, and SHA-256 hashes are listed in `data_manifest.csv`. Code is provided in `Supplementary_Code_S1.txt` and in the `code/` folder.
