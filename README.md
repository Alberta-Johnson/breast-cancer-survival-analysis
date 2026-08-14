# Breast Cancer Survival Analysis

Survival analysis of breast cancer patients using Kaplan–Meier estimation and Cox proportional hazards regression in R.

## Project Overview

This project examines patient and tumor characteristics associated with survival following a breast cancer diagnosis.

The analysis includes data from 4,024 breast cancer patients and evaluates factors such as age, tumor size, tumor grade, lymph node involvement, cancer stage, and estrogen receptor status.

## Data

The analysis uses a SEER-derived breast cancer dataset containing 4,024 patients. The dataset includes demographic characteristics, tumor and staging information, hormone receptor status, lymph node information, survival time, and vital status.

The primary survival variables are:

- **Survival Months** — observed survival time following diagnosis
- **Status** — indicates whether the patient was alive or deceased at the end of follow-up

Patients who were alive at the end of follow-up were treated as right-censored observations.

## Statistical Methods

- Descriptive analysis
- Kaplan–Meier survival estimation
- Log-rank tests
- Cox proportional hazards regression
- Hazard ratio estimation
- Proportional hazards assumption testing
- Schoenfeld residual diagnostics

## Key Findings

- Patients with more advanced cancer stages had lower survival probabilities.
- Higher tumor grade was associated with an increased hazard of death.
- Estrogen receptor-negative patients experienced substantially poorer survival than estrogen receptor-positive patients.
- Greater lymph node involvement was associated with increased mortality risk.
- Older age and larger tumor size were also associated with an increased hazard of death.
- The Cox proportional hazards model achieved a concordance of approximately **0.72**, indicating reasonable discrimination between patients with different survival outcomes.
- Proportional hazards diagnostics showed evidence of non-proportionality for estrogen receptor status, suggesting that its association with mortality may vary over time.

## Tools and Packages

- R
- `survival`
- `survminer`
- `ggplot2`
- `dplyr`
- `broom`
- `readr`
- `janitor`
- `tidyr`

## Repository Files

- [`Analysis.R`](Analysis.R) — R code used for data preparation, exploratory analysis, survival modeling, and model diagnostics
- [`Breast_Cancer_Survival_Analysis.pdf`](Breast_Cancer_Survival_Analysis.pdf) — Full statistical analysis report

## Reproducibility

The analysis script documents the complete statistical workflow used to prepare the data, construct the survival outcome, generate descriptive summaries, estimate Kaplan–Meier survival curves, conduct log-rank tests, fit the Cox proportional hazards model, calculate hazard ratios, and evaluate the proportional hazards assumption.

## Model Diagnostics

The proportional hazards assumption was evaluated using Schoenfeld residual tests and diagnostic plots.

Most predictors showed no meaningful evidence of violating the proportional hazards assumption. However, estrogen receptor status showed evidence of non-proportionality. Therefore, its estimated hazard ratio should be interpreted as an average association over the observed follow-up period rather than as a constant effect at every point in time.

## Project Report

The full statistical report provides detailed results, survival curves, hazard ratio estimates, model interpretation, and proportional hazards diagnostics.

**[View the Full Statistical Report](Breast_Cancer_Survival_Analysis.pdf)**
