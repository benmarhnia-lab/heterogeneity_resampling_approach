# Documentation

## Method as implemented

Notation follows the paper: `A` is the exposure, `E` a binary effect modifier, `L` the remaining confounders, `Y` the outcome, and `p` the target prevalence of `E`.

The estimand is ψ(p) = h{μ₁(p), μ₀(p)}, where μₐ(p) = p νₐ(1) + (1 − p) νₐ(0), νₐ(e) = E[Y(a) | E = e], and h is the risk difference, risk ratio, or odds ratio. Only the prevalence of `E` changes across hypothetical populations. The distribution of `L` given `E` is held fixed.

For each effect modifier:

1. **Exposure model.** Logistic regression of `A` on `E`, the confounders, and all `E` × confounder interactions, giving stabilized inverse probability weights. Leaving `E` out of this model leaves it imbalanced between exposure groups and produces artificial curvature in ψ(p) (Supplementary Appendix of the paper).
2. **Inverse odds weights.** Closed form: p / P̂(E = 1) if E = 1, and (1 − p) / (1 − P̂(E = 1)) if E = 0.
3. **Counterfactual means.** Weighted means of `Y` by exposure group, using the product of the two weights, then the contrast h.
4. **Uncertainty.** Rows are resampled with replacement and steps 1 to 3 are repeated in every replicate. Intervals are 2.5th and 97.5th percentiles.
5. **Effect as a function of prevalence.**
   - *Risk difference:* linear regression of the estimates on prevalence, refit in every replicate. ψ(p) is exactly linear, so the intercept is the effect in the stratum E = 0 and 100 times the slope is the difference between strata.
   - *Risk ratio and odds ratio:* ψ(p) is nonlinear with a known form, so the curve is computed by mixing the stratum-specific means and then applying h. No regression is fit.

The **average treatment effect** uses inverse probability weights from a main effects exposure model, with robust (sandwich) standard errors. It corresponds to ψ(p) at the observed prevalence of each effect modifier. The two are estimated with different exposure models, so they can differ slightly.

**Balance diagnostics** compare the weighted prevalence of `E` among exposed (p₁) and unexposed (p₀) units with the target p.

## `R/estimators.R`

Models are fit to counts of distinct rows, which gives the same estimates as row-level fits and is much faster when variables are discrete.

| Function | Purpose |
|---|---|
| `make_cells`, `cell_counts` | Collapse data to distinct rows; count them in the original data or a bootstrap resample |
| `ps_formula`, `fit_ps`, `ip_weights` | Exposure model formula, fitted probabilities, stabilized weights |
| `inverse_odds_weights` | Closed-form transport weights |
| `contrast` | Risk difference, risk ratio, or odds ratio |
| `transported_means` | μ₁(p), μ₀(p), p₁, and p₀ at each target prevalence |
| `estimate_replicate` | Estimates for one effect modifier and one replicate (`b = 0` is the original data) |
| `estimate_ate` | Average treatment effect and robust interval |
| `summarise_effects` | Estimates with percentile intervals |
| `second_stage`, `summarise_second_stage` | Second-stage regression in each replicate, and its summary |
| `effect_curve` | ψ(p) over 0 to 100% with pointwise bands |
| `balance_diagnostics` | Maximum imbalance over the target prevalences |

Replicate-level results are data frames with columns `e` (effect modifier), `b` (replicate), `q` (target prevalence in percent), `estimate`, `mu1`, `mu0`, `p1`, and `p0`.

## Shiny app

| File | Purpose |
|---|---|
| `global.R` | Packages, options, and sourcing of the other files |
| `ui.R`, `server.R` | Page layout; shared state and tab switching |
| `mod-about.R` | About tab |
| `mod-data.R` | Upload Data tab: data source, variable selection, checks, 0/1 coding |
| `mod-bootstrap.R` | Set Parameters tab; `run_analysis()` runs in a background process |
| `mod-results.R` | Results tab: plot, tables, downloads |
| `helper-functions.R` | Variable type checks, prevalence grids |

Modules share state through `store` (a `reactiveValues` object created in `server.R`):

| Variable | Contents |
|---|---|
| `store$data` | The uploaded or sample data |
| `store$source` | `"sample"` or `"upload"` |
| `store$verification` | Table and row counts shown under Variable Verification |
| `store$analysis` | Input to the analysis: `data` (complete rows of the selected variables, binary variables coded 0/1), `y`, `a`, `covariates`, `ems`, and `labels` (display names of effect modifiers). Cleared when the data or variables change |
| `store$results` | Output of `run_analysis()`: `scale`, `q`, `B`, `labels`, `ate`, `effects`, `curves`, `second_stage` (risk difference only), `stratum_means`, and `balance` |

## Tests

`Rscript test/test_estimators.R` compares the functions with row-level regressions, checks linearity and balance, checks bootstrap interval coverage against known effects, and runs the app's analysis on each scale. It uses simulated data only.
