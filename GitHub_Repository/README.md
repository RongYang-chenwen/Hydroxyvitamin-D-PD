# Revised analysis plan and R code

**25-Hydroxyvitamin D and Mortality in Adults Taking Medications Commonly Prescribed for Parkinson's Disease: An Exploratory NHANES Analysis**

Authors: Wen Chen, Mou Sun, Chunhong Zhu, Rong Yang

Repository: https://github.com/RongYang-chenwen/Hydroxyvitamin-D-PD  
SSH remote: git@github.com:RongYang-chenwen/Hydroxyvitamin-D-PD.git

## Purpose

This repository provides the revised statistical analysis plan, R code, and data manifest for the NHANES 2001–2010 exploratory analysis described in the associated manuscript.

**Status of the analysis plan.** The analysis plan was not deposited before the original submission and is not a preregistration. It was prepared after peer review and is made publicly available for transparency and reproducibility. The study is exploratory; the higher-specificity medication subgroup was not externally prespecified, and no confirmatory or causal claims are made.

## Repository contents

- `analysis_plan.md` — revised statistical analysis plan.
- `Supplementary_Code_S1.txt` — complete R code in a single text file (Parts 1 and 2).
- `code/Supplementary_Code_S1_01_build_cohort.R` — Part 1: cohort construction.
- `code/Supplementary_Code_S1_02_run_models.R` — Part 2: multiple imputation, overlap-weight diagnostics, survey-weighted Cox models, and summary tables.
- `data_manifest.csv` — 65 public-use NHANES files with CDC/FTP URLs, byte counts, and SHA-256 hashes.
- `CITATION.cff` — citation metadata.
- `LICENSE` and `LICENSE-DOCS.md` — license information.

## Data

The raw NHANES files are publicly available from the National Center for Health Statistics and are not redistributed here. Download the 65 files listed in `data_manifest.csv` and place them in a folder named `data` in the repository root. The `data/` and `results/` folders are ignored by Git.

## How to run the code

Run the commands from the repository root.

1. Place the 65 public-use NHANES files in `data/`.
2. Run Part 1:

   ```bash
   Rscript code/Supplementary_Code_S1_01_build_cohort.R
   ```

3. Run Part 2:

   ```bash
   Rscript code/Supplementary_Code_S1_02_run_models.R
   ```

The two parts are also provided sequentially in `Supplementary_Code_S1.txt`. Outputs are written to `results/`.

## Key outputs

- `cohort_flow.csv` — medication-identified, exclusion, and final cohort counts (Figure 1).
- `model_results.csv` — Cox model estimates, 95% CIs, n, and deaths (Tables 3 and 5).
- `balance_summary.csv`, `overall_balance.csv`, `ess_summary.csv`, `cv_auc.csv`, `cv_auc_summary.csv`, `overlap_weighted_stats.csv` — balance diagnostics, effective sample sizes, cross-validated AUC, and overlap-weighted summaries (Table 2 and Supplementary Tables S3–S4).
- `table1_baseline_by_vitd.csv` and `table4_medication_group.csv` — unweighted baseline characteristics and mortality by exposure or medication-definition group (Tables 1 and 4).

## Software

Analyses were performed in R version 4.6.0. Required packages are listed at the beginning of each code part, including `survey`, `survival`, `mice`, `WeightIt`, `cobalt`, `nnet`, `pROC`, `dplyr`, `tidyr`, `readr`, and `foreign`.

## Citation

If you use the analysis plan or code, please cite the associated manuscript and this repository. Citation metadata are provided in `CITATION.cff`.

## License

The R code is released under the MIT License (see `LICENSE`). The analysis plan and documentation are shared under the Creative Commons Attribution 4.0 International License (CC BY 4.0; see `LICENSE-DOCS.md`).

## Contact

Rong Yang  
Email: yangr0221@163.com
