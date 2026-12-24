# From Subgroups to Population Composition: A Transportability Approach to Effect Heterogeneity

The approach estimates how the population-level effect of an exposure would differ in hypothetical populations with different prevalences of a binary effect modifier. It has three steps:

1. Select confounders and effect modifiers.
2. Estimate the exposure effect in hypothetical populations across a grid of effect modifier prevalences, using transportability methods.
3. Model the estimated effects as a function of prevalence.

It provides two results: the change in the population-level exposure effect associated with an increase in the prevalence of an effect modifier, and a descriptive ranking of effect estimates across effect modifiers and prevalences.

This repository contains a **Shiny app** for applying the approach to your own data and the **R script for the case study** in the paper, which runs independently of the app.

## Contents

| Path | Description |
|---|---|
| `run.sh`, `global.R`, `ui.R`, `server.R`, `mod-*.R`, `helper-functions.R` | Shiny app |
| `R/estimators.R` | Estimation functions shared by the app and the case study |
| `case_study/case_study.R` | Case study: main analysis and sensitivity analyses |
| `data/toy_data.csv`, `data/make_toy_data.R` | Synthetic sample data for the app and the script that generates it |
| `docs.md` | Documentation of the method as implemented, the functions, and the app's variables |
| `test/walkthrough.pdf` | Illustrated walkthrough of the app |
| `test/test_estimators.R` | Tests on simulated data |

## Shiny app

R (4.1 or later) is required. Install the packages once, in R:

```r
install.packages(c("shiny", "bslib", "shinyWidgets", "shinyFeedback", "shinyjs", "DT", "plotly",
                   "RColorBrewer", "future", "promises", "ipc"))
```

Then download the repository and launch the app from a terminal:

```bash
git clone https://github.com/benmarhnia-lab/heterogeneity_resampling_approach.git
cd heterogeneity_resampling_approach
sh run.sh
```

or, from R with the repository as the working directory, `shiny::runApp()`.

See `test/walkthrough.pdf` for a step-by-step guide using the sample data. The sample data are synthetic and have no substantive interpretation.

**Scope.** The exposure and effect modifiers must be binary, and each effect modifier is analyzed separately. The outcome can be binary, or numeric on the difference scale. Categorical, continuous, and joint effect modifiers, survey weights, and clustered sampling are not supported. Rows with missing values in the selected variables are dropped.

## Case study

`case_study/case_study.R` reproduces Tables 2 and 3, Figure 1, and Supplementary Tables S1 (balance diagnostics) and S2 (inverse probability × inverse odds weighting, g-computation, and augmented inverse probability weighting on the risk difference, risk ratio, and odds ratio scales).

**Data.** The analysis file is derived from [Demographic and Health Surveys](https://dhsprogram.com/data/) data and is not included here, because access is granted by the DHS Program. The Supplementary Appendix of the paper describes how the file was constructed. The script expects a CSV file with one row per child, no missing values, and these columns, all coded 0/1:

| Role | Columns |
|---|---|
| Outcome | `stunted` |
| Exposure | `drought` |
| Confounders | `sex_male`, `age_under2`, `small_birthsize`, `never_breastfed`, `education_none`, `mass_media`, `single_mother`, `agri_occupation`, `rural_residence`, `wealth_poor` |
| Effect modifiers (also confounders) | `education_none`, `mass_media`, `rural_residence` |

**Run.** Install the packages once, in R:

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "geomtextpath", "future", "future.apply", "flextable"))
```

Save the data as `data/data_droughts_malnutrition.csv` and run, from the repository root:

```bash
Rscript case_study/case_study.R
```

Results are written to `case_study/output/`. The 5,000 bootstrap replicates run in parallel and take about a minute on a recent laptop. Use the `CASE_STUDY_DATA` and `CASE_STUDY_B` environment variables to change the data path and the number of replicates. To adapt the script to other data, edit the variables in Step 1.

## References

Westreich D, Edwards JK, Lesko CR, Stuart E, Cole SR. Transportability of trial results using inverse odds of sampling weights. *American Journal of Epidemiology*. 2017;186(8):1010-1014.
