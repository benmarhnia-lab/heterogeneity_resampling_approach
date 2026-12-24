# Generates data/toy_data.csv: fully synthetic data for demonstrating the Shiny app.
# No survey records are used. Variable names echo the case study, but the coefficients below are
# made up, so results from this file have no substantive interpretation.
# Run from the repository root:   Rscript data/make_toy_data.R

set.seed(2025)
n <- 10000
rural <- rbinom(n, 1, 0.65)
poor <- rbinom(n, 1, plogis(-1.2 + 1.5 * rural))
education_none <- rbinom(n, 1, plogis(-1 + 0.6 * rural + 0.9 * poor))
mass_media <- rbinom(n, 1, plogis(0.9 - 0.5 * rural - 0.8 * poor - 0.5 * education_none))
sex_male <- rbinom(n, 1, 0.5)
age_under2 <- rbinom(n, 1, 0.4)
drought <- rbinom(n, 1, plogis(-1.2 + 0.4 * rural + 0.3 * poor + 0.3 * education_none))
risk0 <- 0.15 + 0.05 * rural + 0.08 * poor + 0.05 * education_none - 0.03 * mass_media + 0.02 * sex_male - 0.04 * age_under2
effect <- 0.01 + 0.08 * education_none + 0.03 * rural # risk difference
stunted <- rbinom(n, 1, risk0 + drought * effect)

write.csv(data.frame(stunted, drought, education_none, mass_media, rural_residence = rural,
                     wealth_poor = poor, sex_male, age_under2),
          "data/toy_data.csv", row.names = FALSE)
