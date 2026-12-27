# Correlation-Selection-Stability
Reproducible R code for Correlation and Selection Stability in High-Dimensional Penalized Regression: Theory, Simulation, and Real-Data Applications.

# Correlation and Selection Stability in High-Dimensional Penalized Regression

## Author
Francis Okyere and Isaac Adisa
Department of Statistics, Florida State University, USA

## Overview
This repository contains reproducible R code and supporting numerical results for the research paper entitled **Correlation and Selection Stability in High-Dimensional Penalized Regression: Theory, Simulation, and Real-Data Applications**.

## Statistical Methods
- Lasso
- Adaptive Lasso
- Elastic Net
- Adaptive Elastic Net

## Real-Data Applications
- Corn NIR spectroscopy dataset (n = 80, p = 700)
- Riboflavin gene-expression dataset (n = 71, p = 4088)

## Requirements
The study was conducted using R 4.5.0 with glmnet 5.2 and quadprog 1.5-8.

```r
install.packages(c("glmnet", "quadprog"))
```

## Reproducing the Analysis
Download or clone the repository. Open the project directory in RStudio and run:

```r
Sys.setenv(HD_PROJECT_DIR = getwd())
Sys.setenv(HD_FULL_STAGES = "theory,simulation,real")
Sys.setenv(HD_FULL_REAL_DATASETS = "Corn,Riboflavin")
source("HD_Full_Study_Analysis.R")
```

The script automatically downloads the original datasets when required and generates results in HD_results_final_full. For a completely fresh run, use a clean project directory without existing study checkpoints. The complete analysis is computationally intensive.

## Citation
Okyere, F. and Adisa, I. Correlation and Selection Stability in High-Dimensional Penalized Regression: Theory, Simulation, and Real-Data Applications. Manuscript in preparation.

## Contact
https://github.com/francisokyeregh
