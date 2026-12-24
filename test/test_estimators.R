# Tests for R/estimators.R and the app's analysis function, using simulated data only.
# Run from the repository root:   Rscript test/test_estimators.R

source("R/estimators.R")
suppressPackageStartupMessages(library(shiny))
source("mod-bootstrap.R")
check <- function(name, ok) { cat(if (isTRUE(ok)) "ok   " else "FAIL ", name, "\n", sep = ""); if (!isTRUE(ok)) quit(status = 1) }
near <- function(x, y, tol = 1e-6) max(abs(x - y)) < tol

simulate <- function(n) {
  L <- rbinom(n, 1, 0.4); E <- rbinom(n, 1, 0.3 + 0.3 * L)
  A <- rbinom(n, 1, plogis(-1 + 0.8 * L + 0.6 * E))
  data.frame(Y = rbinom(n, 1, 0.2 + 0.15 * L + 0.05 * E + A * (0.02 + 0.10 * E)), A, E, L)
}
set.seed(1)
d <- simulate(5000)
cl <- make_cells(d, names(d))
q <- c(0, 20, 40, 60, 80, 100)
r <- estimate_replicate(cl$cells, cl$id, "Y", "A", "E", "L", q, 0)

# 1. row-level weighted regression with stacked-data logistic inverse odds weights
ps <- glm(A ~ E * L, binomial, d)$fitted.values
w <- ifelse(d$A == 1, mean(d$A) / ps, (1 - mean(d$A)) / (1 - ps))
ref <- sapply(c(20, 40, 60, 80), function(k) {
  h <- d; h$E <- rep(1:0, round(c(k / 100, 1 - k / 100) * nrow(d))); s <- rbind(cbind(d, S = 1), cbind(h, S = 0))
  f <- glm(S ~ E, binomial, s)$fitted.values[s$S == 1]
  coef(lm(Y ~ A, d, weights = w * (1 - f) / f))[["A"]]
})
check("closed-form inverse odds weights match the logistic model", near(r$estimate[2:5], ref))

# 2. endpoints are the stratum-specific effects, and the risk difference is linear in between
strat <- sapply(0:1, function(e) { k <- d$E == e; coef(lm(Y ~ A, d[k, ], weights = w[k]))[["A"]] })
check("effects at 0% and 100% equal the stratified estimates", near(r$estimate[c(1, 6)], strat))
check("saturated exposure model balances the effect modifier", near(c(r$p1, r$p0), rep(q / 100, 2)))
check("risk difference is linear in prevalence", near(r$estimate, strat[1] + q / 100 * diff(strat)))

# 3. ratio scales mix the counterfactual means, then apply the contrast
for (s in c("rr", "or")) {
  b <- do.call(rbind, lapply(0:20, function(b) estimate_replicate(cl$cells, cl$id, "Y", "A", "E", "L", q, b, s)))
  cv <- effect_curve(b, s)
  check(paste("known nonlinear curve passes through the", s, "estimates"), near(cv$fit[match(q, cv$q)], b$estimate[b$b == 0]))
}

# 4. ATE and robust interval match lm + sandwich (HC0)
ate <- estimate_ate(cl$cells, cl$id, "Y", "A", "L")
wl <- { p <- glm(A ~ L, binomial, d)$fitted.values; ifelse(d$A == 1, mean(d$A) / p, (1 - mean(d$A)) / (1 - p)) }
m <- lm(Y ~ A, d, weights = wl); X <- model.matrix(m); br <- solve(crossprod(X, wl * X))
se <- sqrt((br %*% crossprod(X * wl * (d$Y - fitted(m))) %*% br)[2, 2])
check("ATE and sandwich interval match row-level regression", near(ate, coef(m)[["A"]] + c(0, -1, 1) * qnorm(0.975) * se))

# 5. second-stage refits match lm
b <- do.call(rbind, lapply(0:20, function(b) estimate_replicate(cl$cells, cl$id, "Y", "A", "E", "L", q, b)))
k <- second_stage(b); f <- coef(lm(estimate ~ q, b[b$b == 7, ]))
check("second-stage coefficients match lm", near(c(k$intercept[k$b == 7], k$slope[k$b == 7]), f))

# 6. the bootstrap resamples whole rows: coverage of the true effects 0.02 (0%) and 0.12 (100%)
cores <- if (.Platform$OS.type == "unix") max(1, min(8, parallel::detectCores() - 2)) else 1
RNGkind("L'Ecuyer-CMRG"); set.seed(2)
cover <- rowMeans(simplify2array(parallel::mclapply(1:400, function(i) {
  s <- simulate(2000); c2 <- make_cells(s, names(s))
  e <- summarise_effects(do.call(rbind, lapply(0:200, function(b) estimate_replicate(c2$cells, c2$id, "Y", "A", "E", "L", c(0, 100), b))))
  e$ci_lwr <= c(0.02, 0.12) & e$ci_upr >= c(0.02, 0.12)
}, mc.cores = cores)))
cat("     coverage:", cover, "\n")
check("95% interval coverage is between 90% and 99%", all(cover > 0.90 & cover < 0.99))

# 7. full app analysis; categorical and continuous covariates, names that are not syntactic, unselected columns ignored
d$`house hold` <- sample(c("a", "b", "c"), nrow(d), TRUE); d$x <- rnorm(nrow(d))
input <- list(data = d, y = "Y", a = "A", covariates = c("E", "L", "house hold", "x"), ems = "E", labels = c(E = "E"))
for (s in c("rd", "rr", "or")) {
  o <- run_analysis(input, q, 5, s, 1)
  check(paste("app analysis runs on the", s, "scale"), nrow(o$effects) == 6 && !anyNA(o$effects$estimate) && is.null(o$second_stage) == (s != "rd"))
}
cat("All tests passed.\n")
