# verify if variable is binary (numeric or text)
check_binary <- function(column) {
  if (length(unique(na.omit(column))) == 2) {
    return(T)
  }
  else return(F)
}

# verify if variable is binary numeric (assuming variable is binary)
check_binary_numeric <- function(column) {
  if (all(sort(unique(na.omit(column))) == c(0, 1))) {
    return(T)
  }
  else return(F)
}

# verify if variable is continuous (numeric, binary inclusive)
check_continuous <- function(column) {
  if (inherits(column, c("numeric", "integer", "complex", "double", "logical"))) {
    return(T)
  }
  else return(F)
}

# verify if variable is continuous (binary exclusive)
check_decimal <- function(column) {
  unique_values <- unique(na.omit(column))
  any_decimal <- sapply(unique_values, function(x) {x == round(x)})
  return(!all(any_decimal))
}

# traditional quantile values
trad_prevalences <- c(
  "Median: 0, 50, 100" = "0, 50, 100",
  "Tertile: 0, 33.33, 66.66, 100" = "0, 33.33, 66.66, 100",
  "Quartile: 0, 25, 50, 75, 100" = "0, 25, 50, 75, 100",
  "Quintile: 0, 20, 40, 60, 80, 100" = "0, 20, 40, 60, 80, 100",
  "Decile: 0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100" = "0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100"
)

# calculate IP weights (unstabilized or stabilized, full or subset)
ipweights <- function(dataset, covariates, exposure, stabilize=T) {
  testform <- reformulate(names(covariates), exposure)
  w.out <- weightit(testform, data=dataset, method="glm", estimand="ATE", stabilize=stabilize)
  return(w.out$weights)
}

# estimate ATE using specified method
estimate_ate <- function(data, y, z, X, estimand, family, propensity) {
    
    model <- glm(y ~ z + as.matrix(X), family=family, weights=propensity)
    
    if (estimand == "or") {
      ate <- exp(model$coefficients["z"])
      ate_confint <- exp(confint(model, parm = "z"))
    } else if (estimand == "rd") {
      ate <- model$coefficients["z"]
      ate_confint <- coefci(model, parm = "z", vcov = sandwich)
    } else if (estimand == "rr") {
      ate <- exp(model$coefficients["z"])
      ate_confint <- exp(coefci(model, parm = "z", vcov = sandwich))
    } else {}
    
  return(c(ate, ate_confint))
}

# estimate CATE using specified method
estimate_cate <- function(b_data, y, z, em, q, estimand, family, propensity) {
    
    ind1 <- sample(1:nrow(b_data), size = round(q/100*nrow(b_data)), replace = F)
    
    r_data <- b_data %>%
        mutate(!!em := ifelse(row_number() %in% ind1, 1, 0),
               R = 0) %>%
        bind_rows(., b_data)
    
    iosw_mod <- glm(as.formula(paste("R ~", em)), family = binomial, data = r_data)
    iosw <- ifelse(r_data$R == 1, (1 - iosw_mod$fitted.values)/iosw_mod$fitted.values * length(which(r_data$R==1))/length(which(r_data$R==0)), 0)
    iosw <- iosw[iosw != 0]
    
    model <- glm(y ~ z, family = family, weights = propensity*iosw)
    cate <- model$coefficients[2]
    
    if (estimand == "or" | estimand == "rr") {
        cate <- exp(cate)
    } else {}
    
  return(cate)
}

# create matrix of covariates that doesn't include specified candidate effect modifier (local function for conditional bootstrap method)
generate_adj_X <- function(em, X, P) {
    curr_em <- str_split(em, ":")[[1]]
    ind_rep_em <- which(c(paste0(names(P), "_1"), paste0(names(P), "_0"), names(P)) %in% curr_em) %% ncol(P)
    ind_rep_em <- ifelse(ind_rep_em == 0, ind_rep_em + ncol(P), ind_rep_em)
    
    adj_X <- X %>%
        dplyr::select(-any_of(names(P)[ind_rep_em]))
    
    return(adj_X)
}
