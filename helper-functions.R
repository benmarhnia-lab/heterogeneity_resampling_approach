# helper functions for the Shiny app (estimation functions are in R/estimators.R)

# exactly two distinct non-missing values
check_binary <- function(x) length(unique(na.omit(x))) == 2

# binary and coded 0/1
check_binary_numeric <- function(x) check_binary(x) && all(na.omit(x) %in% c(0, 1))

# recode a binary variable to 0/1, where `level` (as text) is coded 1
recode_binary <- function(x, level) ifelse(is.na(x), NA, as.numeric(as.character(x) == level))

# level of a binary variable coded 1: "1" for 0/1 variables, otherwise the last level in sorted order
default_level <- function(x) as.character(max(sort(unique(na.omit(x)))))

variable_type <- function(x) {
  if (check_binary(x)) return("binary")
  if (is.numeric(x)) return("numeric")
  "categorical"
}

# target prevalence grids (%)
prevalence_grids <- c(
  "50 percentage point increments: 0, 50, 100" = "0, 50, 100",
  "25 percentage point increments: 0, 25, 50, 75, 100" = "0, 25, 50, 75, 100",
  "20 percentage point increments: 0, 20, 40, 60, 80, 100" = "0, 20, 40, 60, 80, 100",
  "10 percentage point increments: 0, 10, ..., 100" = paste(seq(0, 100, 10), collapse = ", ")
)

# parse a comma-separated prevalence grid. 0 and 100 are always included because the effects at these
# prevalences are the stratum-specific effects that determine the effect at every other prevalence.
parse_prevalences <- function(text) {
  q <- suppressWarnings(as.numeric(trimws(strsplit(text, ",")[[1]])))
  if (!length(q) || anyNA(q) || any(q < 0 | q > 100)) return(NULL)
  sort(unique(c(0, q, 100)))
}

scale_labels <- c(rd = "risk difference", rr = "risk ratio", or = "odds ratio")
