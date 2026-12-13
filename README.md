# Temporal validation of state-level zero-dose prevalence in Nigeria

This repository contains R and Stan code for comparing spatial and nonspatial estimates across the 36 Nigerian states and the Federal Capital Territory. Survey outcomes from 2008, 2013 and 2018 inform estimation. The 2024 survey contributes contemporaneous contextual summaries. Its four outcomes and their sampling variances are withheld from the model fits. The primary target is the area-level proportion of living children aged 12–23 months with no recorded first dose of a diphtheria–tetanus–pertussis-containing vaccine among children with known status.

The repository is a study-specific extraction of the research workflow. It retains the Stan likelihood, survey resampling, domain definitions, diagnostic thresholds, loss functions, historical tuning and evaluation code. It replaces the original multi-project data loader, local paths and machine-specific recovery ledgers with a four-survey loader and a single-run interface. The manuscript’s Additional file 2 is the numerical record of the completed run. The public extraction was syntax-checked, and its workbook checker and illustration scripts were exercised against that file. No model was fitted to prepare this release. Sampling and component recovery can vary across platforms.

## Check the archived results without fitting anything

Python 3 with openpyxl reads the manuscript’s Additional file 2. The sheet values are text so that spreadsheet software preserves the original decimals. From this directory, run the following command using the local path of the workbook.

```sh
python3 check_workbook.py "/path/to/Additional file 2.xlsx"
```

This checks the denominators and graph dimensions, all 288 performance point estimates and 360 paired differences, nine conditional summaries from the 2,000 saved draws, 24 adjusted permutation probabilities, eight coverage summaries and the decision to withhold full-refit limits. It uses no respondent records. It also checks the 111 historical sampling covariance blocks, the 407 diagonal terms against the direct standard errors, and the 37 areas used in each period. It does not reconstruct the full set of conditional replicates for the secondary indicators.

The Historical_covariance worksheet supplies the upper triangle of each historical sampling covariance on the empirical-logit scale. Use the same entry for the transposed pair. The two covariance columns distinguish the matrix computed from the 1,000 saved joint survey replicates from its numerical reconstruction after the eigenvalue check. The floor count applies to the whole block and was zero for each historical block. R/point.R exports these inputs from the in-memory estimate object. The Direct, Context and Adjacency worksheets contain the associated direct observations, predictors and graph. The original survey files are required to rebuild the underlying populations and resampling distributions.

## Reproduce the illustrations

The map requires the 2024 Nigeria DHS survey boundary ZIP from the [DHS Spatial Data Repository](https://spatialdata.dhsprogram.com/boundaries/). The geometry extraction needs R with sf and jsonlite. The drawing step needs Python 3, openpyxl and ReportLab. It uses the fonts bundled with ReportLab. The JSON file is a local, simplified display layer. Adjacency in the analysis is built from the original polygons.

```sh
Rscript --vanilla boundaries.R "/path/to/Nigeria 2024 DHS - sdr_subnational_boundaries_2026-10-22.zip" geo.json
python3 figures.py "/path/to/Additional file 2.xlsx" geo.json illustrations
```

## Reproduction from authorised survey data

Obtain authorised access through [The DHS Program](https://dhsprogram.com/data/available-datasets.cfm). No DHS records, survey extracts, boundary files, cached fits, posterior draws or identifiers are distributed here. Keep the input folder and all caches private. Use a separate working copy for each project run. The loader expects the SPSS birth, child, household and individual women’s recodes (BR, KR, HR and IR) for each of 2008, 2013, 2018 and 2024. Save the original .sav filenames under directories named by survey year. Subdirectories are allowed. Add exactly one 2024 survey boundary ZIP whose name starts with “Nigeria 2024 DHS ”. Use the same state layer, shstate, and preserve the original order of respondent records.

The analysis used R 4.6.1, data.table 1.18.6.1, haven 2.6.0, Matrix 1.7-6, rstan 2.32.7 and StanHeaders 2.39.1.1. The primary run used posterior 1.8.0 and sf 1.1-3. The supplementary validation session used posterior 1.8.1 and sf 1.1-4. The scripts also require spdep, tidyselect, filelock and ggplot2. Install a toolchain compatible with RStan and the spatial libraries. Use the repository root as the working directory. NDHS_CORES controls the number of simultaneous chains for a point fit, up to four.

```sh
export NDHS_INPUT="/path/to/private/survey-directory"
export NDHS_CORES=2
Rscript --vanilla run.R point
Rscript --vanilla run.R validate
```

The first command after configuration creates the private cache, constructs the four indicator series, estimates within-area sampling covariance using 1,000 common rescaled cluster draws, and fits both Bayesian models. The validation command reads accepted fits, reconstructs the fixed-prediction comparisons and generates the supplementary tables. It checks all 555 area–indicator–round cells and 296 Bayesian predictions. The 2018 benchmark is fixed. The trend, contextual ridge and graph regressions were added after inspecting the 2024 results. Their penalties were selected on earlier rounds only. Outputs are local under results/states. Repeated validation calls create separate directories.

## Computationally intensive full survey refits

The following command is separate from validation. Use posterior 1.8.0. It can take substantial time and memory. It uses one chain at a time for each refit and resumes completed component attempts in the same working copy.

```sh
Rscript --vanilla run.R refit
```

The original comparison required at least 190 successful spatial–nonspatial pairs out of 200 prespecified draws. The recorded total was 186. No interval from that subset is reported. The six warm-up and retained-draw budgets are in R/recovery.R. Every retry reuses its assigned resampled survey, and a passing component is retained. The recovery driver checks all components against the same criteria on the local machine. It does not import historical pass flags. A change of input or source versions requires a fresh working copy.

The 2,000 paired Rao–Wu replicates in the post hoc evaluation quantify variation in the 2024 reference survey with predictions, covariates and evaluation weights held fixed. They exclude training variation. R/conditional.R implements the primary survey-only check and R/diagnostics.R verifies it against the joint evaluation of all four indicators. The resampling frame includes all 1,380 primary sampling units in 74 strata. Analyses of earlier rounds keep the singleton 2013 stratum fixed. All reported spatial comparisons concern previously observed areas.

## Interpreting the code

R/domains.R defines eligibility and resampling. R/likelihood.R constructs the empirical logits, sampling covariance, state graph and Gaussian sufficient statistics. The Stan file integrates Gaussian area effects and generates conditional probabilities. R/point.R applies the diagnostic gate. R/recovery.R implements full survey refitting. Each validation statistic, prediction interval and Monte Carlo check has a distinct target, described in Additional file 1. Read the primary difference as spatial minus nonspatial mean squared error. The absence of a demonstrated advantage is insufficient to establish equivalence.

