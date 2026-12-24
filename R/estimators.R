# Estimation functions shared by the Shiny app and case_study/case_study.R.
#
# Notation follows the manuscript: A = binary exposure, E = binary effect modifier,
# L = remaining confounders, Y = outcome, p = target prevalence of E (as a proportion).
#
# Estimand (Section 2.2): mu_a(p) = p * nu_a(1) + (1 - p) * nu_a(0) and
# psi(p) = h{mu_1(p), mu_0(p)}, where h is the risk difference, risk ratio, or odds ratio.

# collapse the data to one row per distinct combination of the analysis variables
#   Model fits with frequency weights are identical to row-level fits, and much faster when
#   the variables are discrete. `id` maps each original row to its row in `cells`.
make_cells <- function(data, vars) {
  data <- as.data.frame(data)[, vars, drop = FALSE]
  if (anyNA(data)) stop("The analysis variables contain missing values.")
  key <- do.call(paste, c(lapply(data, function(x) match(x, unique(x))), sep = "_"))
  first <- !duplicated(key)
  cells <- data[first, , drop = FALSE]
  rownames(cells) <- NULL
  list(cells = cells, id = match(key, key[first]), n = nrow(data))
}

# cell counts for the original data (b = 0) or for a nonparametric bootstrap resample of rows
cell_counts <- function(id, n_cells, resample = FALSE) {
  if (resample) id <- id[sample.int(length(id), length(id), replace = TRUE)]
  tabulate(id, nbins = n_cells)
}

bt <- function(x) paste0("`", x, "`")

# exposure (propensity score) model formula
#   With an effect modifier `e`: e, the remaining confounders, and all e x confounder interactions
#   (Section 2.4). With e = NULL: main effects of the confounders only (used for the ATE).
ps_formula <- function(a, covariates, e = NULL) {
  L <- setdiff(covariates, e)
  rhs <- if (is.null(e)) {
    if (length(L)) paste(bt(L), collapse = " + ") else "1"
  } else if (length(L)) {
    paste0(bt(e), " * (", paste(bt(L), collapse = " + "), ")")
  } else bt(e)
  as.formula(paste(bt(a), "~", rhs))
}

fit_ps <- function(cells, counts, formula) {
  cells$.n <- counts
  # non-integer/convergence warnings are left visible on purpose
  as.numeric(predict(glm(formula, family = binomial, data = cells, weights = .n), type = "response"))
}

# stabilized inverse probability of exposure weights
ip_weights <- function(A, ps, counts) {
  p_a <- weighted.mean(A, counts)
  ifelse(A == 1, p_a / ps, (1 - p_a) / (1 - ps))
}

# inverse odds (transport) weights in closed form (Section 2.4):
#   w_i = P_p(E = e_i) / P-hat(E = e_i)
inverse_odds_weights <- function(E, p, counts = rep(1, length(E))) {
  p_hat <- weighted.mean(E, counts)
  ifelse(E == 1, p / p_hat, (1 - p) / (1 - p_hat))
}

# contrast h{mu_1, mu_0}
contrast <- function(mu1, mu0, scale = c("rd", "rr", "or")) {
  switch(match.arg(scale),
         rd = mu1 - mu0,
         rr = mu1 / mu0,
         or = (mu1 / (1 - mu1)) / (mu0 / (1 - mu0)))
}

# weighted counterfactual means at one or more target prevalences, with balance diagnostics
#   p1, p0 = weighted prevalence of E among exposed and unexposed units (Supplementary Table S1)
transported_means <- function(cells, counts, y, a, e, covariates, p) {
  A <- cells[[a]]; E <- cells[[e]]; Y <- cells[[y]]
  for (s in 0:1) if (length(unique(A[E == s & counts > 0])) < 2)
    stop("Positivity violation: both exposure levels are needed in the stratum ", e, " = ", s, ".")
  w_ip <- ip_weights(A, fit_ps(cells, counts, ps_formula(a, covariates, e)), counts) * counts
  out <- lapply(p, function(pp) {
    w <- w_ip * inverse_odds_weights(E, pp, counts)
    data.frame(p = pp,
               mu1 = weighted.mean(Y[A == 1], w[A == 1]), mu0 = weighted.mean(Y[A == 0], w[A == 0]),
               p1 = weighted.mean(E[A == 1], w[A == 1]), p0 = weighted.mean(E[A == 0], w[A == 0]))
  })
  do.call(rbind, out)
}

# one replicate (b = 0 is the original data) for one effect modifier; prevalences q in percent
estimate_replicate <- function(cells, id, y, a, e, covariates, q, b, scale = "rd") {
  counts <- cell_counts(id, nrow(cells), resample = b != 0)
  m <- transported_means(cells, counts, y, a, e, covariates, q / 100)
  data.frame(e = e, b = b, q = q, estimate = contrast(m$mu1, m$mu0, scale),
             mu1 = m$mu1, mu0 = m$mu0, p1 = m$p1, p0 = m$p0)
}

# average treatment effect in the study sample: inverse probability weighted marginal model with a
# main effects propensity score model and a robust (sandwich, HC0) variance; delta method on the
# log scale for the risk ratio and odds ratio. Weights are treated as known.
estimate_ate <- function(cells, id, y, a, covariates, scale = "rd") {
  counts <- cell_counts(id, nrow(cells))
  A <- cells[[a]]; Y <- cells[[y]]
  w <- ip_weights(A, fit_ps(cells, counts, ps_formula(a, covariates)), counts)
  arm <- function(g) {
    k <- A == g
    mu <- weighted.mean(Y[k], (w * counts)[k])
    c(mu = mu, v = sum(counts[k] * w[k]^2 * (Y[k] - mu)^2) / sum((w * counts)[k])^2)
  }
  m1 <- arm(1); m0 <- arm(0)
  est <- contrast(m1[["mu"]], m0[["mu"]], scale)
  z <- qnorm(0.975)
  if (scale == "rd") {
    ci <- est + c(-1, 1) * z * sqrt(m1[["v"]] + m0[["v"]])
  } else {
    d <- function(m) if (scale == "rr") 1 / m[["mu"]] else 1 / (m[["mu"]] * (1 - m[["mu"]]))
    ci <- exp(log(est) + c(-1, 1) * z * sqrt(d(m1)^2 * m1[["v"]] + d(m0)^2 * m0[["v"]]))
  }
  c(estimate = est, ci_lwr = ci[1], ci_upr = ci[2])
}

# pointwise bootstrap percentile intervals for each effect modifier and prevalence
summarise_effects <- function(boots) {
  out <- lapply(split(boots, list(boots$q, boots$e), drop = TRUE), function(d) {
    r <- d$estimate[d$b != 0]
    data.frame(e = d$e[1], q = d$q[1], estimate = d$estimate[d$b == 0],
               ci_lwr = quantile(r, 0.025, names = FALSE), ci_upr = quantile(r, 0.975, names = FALSE))
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}

# second-stage linear regression, estimate ~ q, refit within every bootstrap replicate (Section 2.5).
# Only for the risk difference scale, where psi(p) is exactly linear for a binary effect modifier.
second_stage <- function(boots) {
  out <- lapply(split(boots, boots$e), function(d) {
    d <- d[order(d$b, d$q), ]
    q <- sort(unique(d$q)); b <- unique(d$b)
    B <- qr.coef(qr(cbind(1, q)), matrix(d$estimate, nrow = length(q)))
    data.frame(e = d$e[1], b = b, intercept = B[1, ], slope = B[2, ])
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}

summarise_second_stage <- function(coefs) {
  out <- lapply(split(coefs, coefs$e), function(d) do.call(rbind, lapply(c("intercept", "slope"), function(t) {
    r <- d[[t]][d$b != 0]
    data.frame(e = d$e[1], term = t, coefficient = d[[t]][d$b == 0],
               ci_lwr = quantile(r, 0.025, names = FALSE), ci_upr = quantile(r, 0.975, names = FALSE))
  })))
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}

# psi(p) over a fine grid with pointwise bootstrap bands
#   Risk difference: fitted second-stage line. Risk ratio and odds ratio: the known nonlinear form,
#   mixing the stratum-specific counterfactual means and then applying the contrast.
effect_curve <- function(boots, scale = "rd", q_grid = seq(0, 100, by = 1)) {
  out <- lapply(split(boots, boots$e), function(d) {
    if (scale == "rd") {
      k <- second_stage(d)
      fit <- outer(q_grid, k$slope) + rep(k$intercept, each = length(q_grid)); b <- k$b
    } else {
      s0 <- d[d$q == 0, ]; s1 <- d[d$q == 100, ]
      s1 <- s1[match(s0$b, s1$b), ]; b <- s0$b; g <- q_grid / 100
      mix <- function(m) outer(g, s1[[m]]) + outer(1 - g, s0[[m]])
      fit <- contrast(mix("mu1"), mix("mu0"), scale)
    }
    r <- fit[, b != 0, drop = FALSE]
    data.frame(e = d$e[1], q = q_grid, fit = fit[, b == 0],
               ci_lwr = apply(r, 1, quantile, 0.025, names = FALSE),
               ci_upr = apply(r, 1, quantile, 0.975, names = FALSE))
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}

# balance diagnostics in the original data, maximum over the target prevalences (Supplementary Table S1)
balance_diagnostics <- function(boots) {
  out <- lapply(split(boots[boots$b == 0, ], boots$e[boots$b == 0]), function(d) {
    p <- d$q / 100
    data.frame(e = d$e[1], max_abs_p1_minus_p0 = max(abs(d$p1 - d$p0)),
               max_abs_p1_minus_target = max(abs(d$p1 - p)), max_abs_p0_minus_target = max(abs(d$p0 - p)))
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}
