# STAT 230A Final Project: Structural Predictors of Community-Level Homelessness

**Team:** Madison MacDonald · Sonya Kiskachi · Shary Ali  
**Course:** STAT 230A: Linear Models, UC Berkeley, Spring 2026  
**Due:** May 13, 2026 at 5:00 PM (report) · May 14, 2026 at 11:59 PM (self-reflection)

---

## Overview

We model community-level homelessness across California Continuums of Care (CoCs) from 2010 to 2017 using a prespecified linear regression framework. The outcome is the log homelessness rate (homeless count divided by population), which handles the wide variation in CoC sizes across the state. Our primary research question is whether mental health provider shortage (measured via HRSA HPSA scores) predicts higher homelessness rates after accounting for eviction rates, shelter capacity, and local economic conditions.

All five candidate models (M1 through M5) were defined before examining results to keep model selection and inference separate. The final model is M4, which adds HPSA score to housing, shelter, and economic controls with year fixed effects. HC1 robust standard errors are used throughout following a significant Breusch-Pagan test (p = 0.005).

---

## Repository Structure

```
stat-230-final-project/
│
├── code/
│   ├── clean.py               <- Python: filter HUD HPMD to CA, merge HRSA HPSA scores
│   ├── clean.R                <- R: load merged CSV, drop uninformative columns, save analysis file
│   ├── eda.R                  <- R: 6 EDA figures (outcome distribution, trends, correlations)
│   ├── analysis.R             <- R: full regression pipeline (M1-M5, Lasso, diagnostics, WLS)
│   ├── 01_model_table.R       <- R: M1-M5b comparison figure
│   ├── 02_stepwise.R          <- R: forward and backward stepwise AIC selection
│   ├── 03_ridge.R             <- R: cross-validated Ridge regression
│   └── 04_wls.R               <- R: WLS sensitivity check using population weights
│
├── data/
│   ├── 05b_analysis_file_update.csv          <- raw HUD HPMD data
│   ├── BCD_HPSA_FCT_DET_MH.csv               <- raw HRSA HPSA mental health designations
│   ├── county_coc_match.csv                  <- CoC-to-county crosswalk
│   ├── hpmd_ca_allyears_with_mh.csv          <- merged dataset (304 rows x 336 cols)
│   ├── hpmd_ca_clean.csv                     <- cleaned analysis file (304 rows x 177 cols)
│   ├── m_final.rds                           <- fitted M4 model object
│   └── HUD TO3 - 05b Analysis File - Data Dictionary.xlsx
│
├── figures/                      <- all figures created in the analysis (including those referenced in the report)
│
├── documents/
│   ├── 230-Project-Proposal.tex
│   └── Final_Project_Instructions.pdf
│
├── notebooks/
│   └── initial_EDA.ipynb         <- exploratory work
│
├── report/
│   └── 230A-final-project.tex
│
└── README.md
```

---

## Environment Setup

All dependencies are specified in `environment.yaml` at the project root. To
create a reproducible environment from scratch:

```bash
# Create the environment (takes 5-10 minutes on first run)
conda env create -f environment.yaml

# Activate it
conda activate stat230a-project
```

Then run the scripts in order as described in the next section. To verify the
environment installed correctly:

```bash
python -c "import pandas; print('pandas OK')"
Rscript -e "library(glmnet); library(tidyverse); cat('R packages OK\n')"
```

If conda is not installed, download Miniconda from
https://docs.conda.io/en/latest/miniconda.html before running the above.

---

## Reproducing the Analysis

Run scripts in order from the project root:

```bash
python code/clean.py          # produces data/hpmd_ca_allyears_with_mh.csv
Rscript code/clean.R           # produces data/hpmd_ca_clean.csv
Rscript code/eda.R             # produces figures/fig1 through fig6
Rscript code/analysis.R        # produces data/m_final.rds and all analysis figures
Rscript code/01_model_table.R  # produces figures/fig9_model_comparison.png
Rscript code/02_stepwise.R     # produces figures/fig10_stepwise_compare.png
Rscript code/03_ridge.R        # produces figures/fig11_ridge_vs_lasso.png
Rscript code/04_wls.R          # produces figures/fig12_wls_comparison.png
```

All scripts install missing packages automatically on first run. Core dependencies are `sandwich`, `lmtest`, `car`, `glmnet`, `modelsummary`, `tidyverse`, `ggcorrplot`, and `patchwork`.

---

## Data

**HUD HPMD** is a panel dataset at the CoC × year level covering 2007 to 2017 with over 300 variables drawn from HUD PIT counts, Census ACS estimates, BLS unemployment figures, Fair Market Rents, and NOAA climate data.

**HRSA HPSA** mental health shortage designations provide a score from 0 to 25 for each federally designated shortage area. We aggregate to the county level by taking the maximum score across active designations, then crosswalk to CoCs.

After restricting to California and 2010 to 2017, the dataset has 304 CoC-year observations across 38 CoCs. We use two analytic samples. SPEC A (n=297) uses predictors with full sample coverage and includes all 38 CoCs. SPEC B (n=75) adds ACS-derived housing variables but is limited to larger urban CoCs that meet Census reporting thresholds.

---

## Key Results

All results from M4, SPEC A (n=297), HC1 robust standard errors.

| Predictor | Estimate | p-value | Note |
|-----------|----------|---------|------|
| Eviction rate | -0.168 | <0.001 | Most robust finding across all specs |
| Emergency shelter beds | +0.0003 | <0.001 | Reverse causality |
| Transitional housing beds | -0.0001 | 0.004 | Expected direction |
| HPSA shortage score | +0.0035 | 0.773 | Not significant; limited variance in sample |
| Unemployment rate | -0.031 | 0.001 | |
| Urbanicity | -0.170 | <0.001 | More urban = higher rates |

Adj. R² = 0.172. Joint F-test on policy-actionable predictors: F(3,283) = 14.58, p < 0.001.

The HPSA null result most likely reflects limited variance: all 38 California CoCs score between 12 and 24 out of 25, leaving insufficient range to detect an effect. It is not evidence that mental health investment is irrelevant.

---

## Submission

ZIP name: `230a_project_files_MM_SK_SA.zip`

Contents: `clean.py`, `clean.R`, `eda.R`, `analysis.R`, `01_model_table.R`, `02_stepwise.R`, `03_ridge.R`, `04_wls.R`, `data/`, `figures/`, `README.md`. Submit one ZIP plus the PDF report to Gradescope, tagging all three group members.

---

## References

1. Byrne, T., Treglia, D., Culhane, D. P., Kuhn, J., and Kane, V. (2019). *Market Predictors of Homelessness.* HUD. https://www.huduser.gov/portal/publications/Market-Predictors-of-Homelessness.html
2. HUD (2019). *HPMD Dataset.* https://www.huduser.gov/portal/datasets/hpmd.html
3. HRSA (2024). *HPSA Mental Health Designations.* https://data.hrsa.gov/DataDownload/DD_Files/BCD_HPSA_FCT_DET_MH.csv
4. Byrne, T. (2020). *HUD CoC Geography Crosswalk.* https://github.com/tomhbyrne/HUD-CoC-Geography-Crosswalk

---

## AI Assistance

Claude (Anthropic) was used throughout this project as a coding and writing assistant. Specific uses included iterative debugging of R and Python scripts, LaTeX formatting and report polishing and help structuring prose in the report. All statistical decisions, model specifications, and substantive interpretations are our own. All code was reviewed, tested, and run locally by team members before submission.