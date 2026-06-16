# SOLPCS-Based Extrapolation Framework for AD Long-Term Efficacy

This repository contains the R scripts used to perform the long-term efficacy extrapolation for Alzheimer's disease (AD) therapies based on the Self-Organized Prediction-Classification-Superposition (SOLPCS) methodology.

These scripts have been updated and rigorously structured to ensure the highest numerical stability and reproducibility, as detailed in our revised manuscript.

## Overview

The framework mathematically extrapolates short-term clinical trial data to simulate long-term disease progression and treatment-associated time delays. The analytical pipeline is divided into four main steps:

### Step 1: Estimation of Progression Parameters ($\gamma$)
Scripts to estimate the disease progression parameter ($\gamma$) from the raw clinical trial data.
- `SOLPCS_gammaCI_BMCrevisedR1_Conduct.R`: Main analysis using the standard sigmoid model.
- `SOLPCS_gammaCI_GLM_BMCrevisedR1_Conduct.R`: Sensitivity analysis using Generalized Linear Models (GLM) with shape parameters $\nu = 0.5$ and $\nu = 2.0$.
- `SOLPCS_gammaCI_MI_BMCrevisedR1_Conduct.R`: Sensitivity analysis using Multiple Imputation (MI) to handle missing data.
*(Note: These scripts source their respective core functions from `SOLPCS_gammaCI_*_BMCrevisedR1.R`)*

### Step 2: Trajectory Simulation and Time-Delay Calculation
- `01_Core_Functions.R`: Core mathematical functions (including ODE solving via `lsoda` or `ode45`) for generating extrapolated clinical trajectories.
- `02_Run_Analyses.R`: Main execution script. It reads the estimated $\gamma$ parameters, simulates the placebo-arm and treated-arm trajectories, and calculates the 5-year and 10-year time delays across all scenarios.

### Step 3: Reference Cohort Analysis
- `03_Run_ADNI_Analyses.R`: Script dedicated to evaluating the trajectory and estimating parameters specifically for the ADNI (Alzheimer's Disease Neuroimaging Initiative) observational reference cohort.

### Step 4: Visualization
- `04_Plot_Placebo_5Cohorts_withCI.R`: Generates the integrated placebo-arm progression curves with 95% confidence bands for the four RCT cohorts and the ADNI cohort.

## Requirements
- R (version 4.0 or higher recommended)
- Required R packages: `dplyr`, `tidyr`, `lme4`, `lmerTest`, `deSolve`, `mice`, `ggplot2`, `patchwork`, `openxlsx`

## Execution Instructions
1. Ensure all raw dataset files (e.g., `LZAM_Origin.csv`, `ADNI_Origin.csv`) are placed in the root directory.
2. Run the scripts in Step 1 to generate the `Master_Gamma_Results_*.csv` files.
3. Run `02_Run_Analyses.R` and `03_Run_ADNI_Analyses.R` to generate the extrapolation results (Table S3, etc.).
4. Run `04_Plot_Placebo_5Cohorts_withCI.R` to generate the trajectory plots.
