##### Case study: heterogeneous effects of drought on child stunting (Section 3) ##############################
##### Michael Cheung, Candus Shi, Tarik Benmarhnia ############################################################
#
# Reproduces Tables 2 and 3, Figure 1, and Supplementary Tables S1 and S2. Runs independently of the Shiny app.
#
# Run from the repository root:   Rscript case_study/case_study.R
#
# Data: the analysis file is derived from Demographic and Health Surveys (DHS) data and is not included in this
# repository. See "Case study" in README.md for access and the required columns. Settings can be changed with
# environment variables, e.g.   CASE_STUDY_DATA=path/to/file.csv CASE_STUDY_B=200 Rscript case_study/case_study.R

library(dplyr)          # data manipulation
library(tidyr)          # reshape Supplementary Table S2
library(ggplot2)        # Figure 1
library(geomtextpath)   # label for the ATE on Figure 1
library(future)         # parallel backend
library(future.apply)   # parallel lapply with reproducible random numbers
library(flextable)      # Word tables

if (!file.exists("R/estimators.R")) stop("Run this script from the repository root.")
source("R/estimators.R")

data_path <- Sys.getenv("CASE_STUDY_DATA", "data/data_droughts_malnutrition.csv")
B <- as.integer(Sys.getenv("CASE_STUDY_B", "5000")) # number of bootstrap replicates
out_dir <- "case_study/output"
if (!file.exists(data_path)) stop("Data file not found: ", data_path, ". See 'Case study' in README.md.")
dir.create(out_dir, showWarnings = FALSE)

##### Step 1: Select the outcome, exposure, confounders, and effect modifiers #################################

y <- "stunted" # outcome
z <- "drought" # exposure
L <- c("sex_male", "age_under2", "small_birthsize", "never_breastfed", "education_none", "mass_media",
       "single_mother", "agri_occupation", "rural_residence", "wealth_poor") # confounders
E <- c("education_none", "mass_media", "rural_residence") # effect modifiers, each analyzed separately

data <- read.csv(data_path)
cells <- make_cells(data, c(y, z, L)) # all variables are binary: fit models to counts of distinct rows

##### Step 2: Estimate the exposure effect in hypothetical populations with different prevalences #############

Q <- c(0, 20, 40, 60, 80, 100) # grid of target prevalences (%) in 20 percentage point increments

# For every effect modifier and bootstrap replicate, the exposure model (effect modifier, confounders, and effect
# modifier x confounder interactions) is refit and the inverse odds weights are re-estimated. b = 0 is the original data.
jobs <- expand.grid(e = E, b = c(seq_len(B), 0), stringsAsFactors = FALSE)

plan(multisession, workers = max(1, availableCores() - 1)) # leave one core free
start_time <- Sys.time()
boots <- bind_rows(future_lapply(seq_len(nrow(jobs)),
                                 function(i) estimate_replicate(cells$cells, cells$id, y = y, a = z, e = jobs$e[i],
                                                                covariates = L, q = Q, b = jobs$b[i], scale = "rd"),
                                 future.seed = 2025)) # reproducible regardless of the number of workers
print(Sys.time() - start_time)
plan(sequential)

# average treatment effect in the study sample (main effects exposure model, robust standard errors)
ate <- estimate_ate(cells$cells, cells$id, y, z, L, scale = "rd")

##### Step 3: Model the exposure effects as a function of prevalence ##########################################

em_labels <- c(education_none = "Mother\u2019s Education - None",
               mass_media = "Mass Media Consumption - Yes",
               rural_residence = "Residence - Rural")
fmt <- function(x, d) { # fixed decimals without negative zeros
  s <- sprintf(paste0("%.", d, "f"), x)
  ifelse(as.numeric(s) == 0, sub("^-", "", s), s)
}

# Table 2: exposure effects ranked by estimate, with the study sample ATE inserted in rank order
effects <- summarise_effects(boots)
ate_label <- "Average treatment effect in the study sample"
table_2_num <- effects %>%
  transmute(`Effect Modifier` = unname(em_labels[e]), Prevalence = as.character(q), estimate, ci_lwr, ci_upr, is_ate = FALSE) %>%
  bind_rows(tibble(`Effect Modifier` = ate_label, Prevalence = "", estimate = ate[["estimate"]],
                   ci_lwr = ate[["ci_lwr"]], ci_upr = ate[["ci_upr"]], is_ate = TRUE)) %>%
  arrange(desc(estimate))
table_2 <- table_2_num %>%
  mutate(across(c(estimate, ci_lwr, ci_upr), \(x) ifelse(is_ate, as.character(signif(x, 2)), fmt(x, 3)))) %>%
  rename(Estimate = estimate, `Lower 95% CI` = ci_lwr, `Upper 95% CI` = ci_upr)
ate_row <- which(table_2$is_ate)

# prevalences whose pointwise confidence interval excludes the ATE (compared before rounding; Section 3)
excludes_ate <- effects %>%
  mutate(ci_vs_ate = case_when(ci_lwr > ate[["estimate"]] ~ "above", ci_upr < ate[["estimate"]] ~ "below")) %>%
  filter(!is.na(ci_vs_ate))

# Table 3: second-stage linear regression refit in each bootstrap replicate
table_3_num <- summarise_second_stage(second_stage(boots))
table_3 <- table_3_num %>%
  transmute(`Effect Modifier` = unname(em_labels[e]),
            Term = ifelse(term == "intercept", "Intercept (prevalence = 0%)", "Prevalence (per 1 percentage point)"),
            Estimate = fmt(coefficient, 5), `Lower 95% CI` = fmt(ci_lwr, 5), `Upper 95% CI` = fmt(ci_upr, 5))

##### Supplementary Table S1: balance diagnostics #############################################################

line_deviation <- boots %>%
  filter(b == 0) %>%
  group_by(e) %>%
  summarise(max_abs_deviation_from_line = max(abs(estimate - (estimate[q == 0] + q / 100 * (estimate[q == 100] - estimate[q == 0])))))
balance <- left_join(balance_diagnostics(boots), line_deviation, by = "e")
fmt2 <- function(x) format(signif(x, 2), scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
table_s1 <- balance %>%
  transmute(e = unname(em_labels[e]),
            across(c(max_abs_p1_minus_p0, max_abs_p1_minus_target, max_abs_p0_minus_target, max_abs_deviation_from_line),
                   \(x) sapply(x, fmt2)))
names(table_s1) <- c("Effect Modifier", "Max |p\u2081 \u2212 p\u2080|", "Max |p\u2081 \u2212 p|",
                     "Max |p\u2080 \u2212 p|", "Max |deviation from line|")

##### Supplementary Table S2: stratum-specific effects by estimator and effect scale ##########################
#
# Each estimator targets nu_a(e) = E[Y(a) | E = e], averaging L over f(L | E = e). These means determine psi(p) at
# every prevalence on every scale.
#   IPW x IOSW    : main analysis estimator at p = 0 and p = 100% (inverse odds weights cancel within a stratum)
#   g-computation : logistic outcome model with exposure x confounder interactions fit within the stratum
#   AIPW          : g-computation predictions augmented with inverse probability weighted residuals
# Ratio measures are marginal within each stratum (averaged over L given E), not outcome model coefficients.

estimators <- c("IPW \u00d7 IOSW (main analysis)", "g-computation", "AIPW")
stratum_means <- function(e) {
  d <- cells$cells
  d$.n <- cell_counts(cells$id, nrow(d))
  d$.ps <- fit_ps(cells$cells, d$.n, ps_formula(z, L, e)) # main analysis exposure model, full sample
  bind_rows(lapply(0:1, function(v) {
    s <- d[d[[e]] == v, ]
    A <- s[[z]]; Y <- s[[y]]; n <- s$.n; ps <- s$.ps
    w <- ip_weights(A, ps, n) * n
    m <- glm(as.formula(paste(y, "~", z, "* (", paste(setdiff(L, e), collapse = " + "), ")")),
             family = binomial, data = s, weights = .n)
    m1 <- predict(m, newdata = replace(s, z, 1), type = "response")
    m0 <- predict(m, newdata = replace(s, z, 0), type = "response")
    tibble(e = e, stratum = v, estimator = estimators,
           nu1 = c(weighted.mean(Y[A == 1], w[A == 1]), weighted.mean(m1, n), weighted.mean(m1 + A * (Y - m1) / ps, n)),
           nu0 = c(weighted.mean(Y[A == 0], w[A == 0]), weighted.mean(m0, n), weighted.mean(m0 + (1 - A) * (Y - m0) / (1 - ps), n)))
  }))
}
s2_means <- bind_rows(lapply(E, stratum_means)) %>%
  mutate(RD = contrast(nu1, nu0, "rd"), RR = contrast(nu1, nu0, "rr"), OR = contrast(nu1, nu0, "or"))

# check: IPW x IOSW reproduces the main analysis at 0% and 100% prevalence
s2_check <- s2_means %>%
  filter(estimator == estimators[1]) %>%
  mutate(q = 100 * stratum) %>%
  left_join(filter(boots, b == 0) %>% select(e, q, estimate), by = c("e", "q"))
stopifnot(max(abs(s2_check$RD - s2_check$estimate)) < 1e-8)

table_s2 <- s2_means %>%
  select(e, estimator, stratum, RD, RR, OR) %>%
  pivot_wider(names_from = stratum, values_from = c(RD, RR, OR), names_glue = "{.value}, E = {stratum}") %>%
  mutate(across(starts_with("RD"), \(x) sub("^-", "\u2212", fmt(x, 4))), across(starts_with(c("RR", "OR")), \(x) fmt(x, 3))) %>%
  transmute(`Effect Modifier` = unname(em_labels[e]), Estimator = estimator,
            `RD, E = 0`, `RD, E = 1`, `RR, E = 0`, `RR, E = 1`, `OR, E = 0`, `OR, E = 1`)

##### Figure 1 ################################################################################################

curves <- effect_curve(boots, scale = "rd")
em_colors <- c(education_none = "red", mass_media = "blue", rural_residence = "green")
figure_1 <- ggplot() +
  geom_ribbon(data = curves, aes(x = q, ymin = ci_lwr, ymax = ci_upr, fill = e), alpha = 0.15) +
  geom_line(data = curves, aes(x = q, y = fit, color = e)) +
  geom_point(data = effects, aes(x = q, y = estimate, color = e)) +
  geom_labelhline(yintercept = ate[["estimate"]], label = "ATE", hjust = 0.95, color = "#A6A6A6", linewidth = 1.5, textcolour = "black") +
  scale_x_continuous(breaks = Q) +
  labs(x = "Prevalence", y = "Exposure Effect (Risk Difference)") +
  scale_color_manual(name = "Effect Modifier", values = em_colors, labels = em_labels) +
  scale_fill_manual(values = em_colors, guide = "none")

##### Save output #############################################################################################

ggsave(file.path(out_dir, "figure_1.png"), figure_1, width = 9, height = 6.8, dpi = 220)
ft <- function(x, center) flextable(x) %>% align(j = center, align = "center", part = "all") %>% autofit()
ft_2 <- ft(select(table_2, -is_ate), 2:5) %>% merge_at(i = ate_row, j = 1:2) %>% italic(i = ate_row)
ft_3 <- ft(table_3, 3:5) %>% merge_v(j = 1) %>% valign(j = 1, valign = "top")
ft_s2 <- ft(table_s2, 3:8) %>% merge_v(j = 1) %>% valign(j = 1, valign = "top")
save_as_docx("Table 2: Estimated exposure effects ranked by estimate (risk differences; pointwise 95% bootstrap percentile intervals)" = ft_2,
             "Table 3: Second-stage linear regression of the estimated exposure effects on prevalence" = ft_3,
             "Supplementary Table S1: Balance diagnostics of the weighted sample" = ft(table_s1, 2:5),
             "Supplementary Table S2: Stratum-specific exposure effects estimated using alternative estimators" = ft_s2,
             path = file.path(out_dir, "tables.docx"))
saveRDS(list(boots = boots, ate = ate, effects = effects, second_stage = table_3_num, balance = balance, s2 = s2_means),
        file.path(out_dir, "results.rds"))

options(width = 200)
print(as.data.frame(table_2)); print(as.data.frame(table_3)); print(as.data.frame(table_s1)); print(as.data.frame(table_s2))
cat("\nPrevalences with confidence intervals excluding the ATE:\n"); print(as.data.frame(excludes_ate), digits = 4)
