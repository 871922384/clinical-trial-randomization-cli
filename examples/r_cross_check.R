#!/usr/bin/env Rscript
# Independent R 4.6.1 reference values for the clinical-rand test suite.
#
# Usage: Rscript examples/r_cross_check.R [output.json]
# Run from the repository root. Base R only; no CRAN packages required.
#
# The script emits JSON with 17 significant digits so the Python side can
# compare at the 1e-10 level without printing-rounding artifacts.

args <- commandArgs(trailingOnly = TRUE)
out_path <- if (length(args) >= 1) args[1] else ""

dat <- read.csv("examples/synthetic_baseline.csv", stringsAsFactors = FALSE)
arms <- sort(unique(dat$arm))

num <- function(value) sprintf("%.17g", value)
strq <- function(value) paste0('"', gsub('"', '\\\\"', value), '"')

# --- Austin (2009) continuous SMD: arm versus all other arms -----------------
cont_vars <- c("age", "bmi", "sbp")
smd_continuous <- function(x, group, arm) {
  a <- x[group == arm]
  b <- x[group != arm]
  (mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 2)
}

cont_lines <- character(0)
for (arm in arms) {
  for (variable in cont_vars) {
    value <- smd_continuous(dat[[variable]], dat$arm, arm)
    cont_lines <- c(
      cont_lines,
      paste0(strq(paste0(arm, ":", variable)), ": ", num(value))
    )
  }
}

# --- Austin (2009) binary risk-difference SMD --------------------------------
binary_specs <- list(
  c("sex", "M"),
  c("smoker", "Y"),
  c("stage", "II"),
  c("stage", "III")
)
smd_binary <- function(indicator, group, arm) {
  a <- indicator[group == arm]
  b <- indicator[group != arm]
  pa <- mean(a)
  pb <- mean(b)
  (pa - pb) / sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2)
}
bin_lines <- character(0)
for (spec in binary_specs) {
  variable <- spec[1]
  level <- spec[2]
  indicator <- as.integer(dat[[variable]] == level)
  for (arm in arms) {
    value <- smd_binary(indicator, dat$arm, arm)
    bin_lines <- c(
      bin_lines,
      paste0(strq(paste0(arm, ":", variable, "=", level)), ": ", num(value))
    )
  }
}

# --- Chi-square goodness of fit ---------------------------------------------
gof <- function(observed, probabilities) {
  test <- chisq.test(observed, p = probabilities, correct = FALSE)
  list(
    statistic = as.numeric(test$statistic),
    df = as.integer(test$parameter),
    p_value = as.numeric(test$p.value)
  )
}
gof_equal <- gof(c(52, 61, 67), rep(1 / 3, 3))
gof_weighted <- gof(c(20, 45, 55), c(1, 2, 3) / 6)

gof_json <- function(name, result) {
  paste0(
    strq(name), ": {\"statistic\": ", num(result$statistic),
    ", \"df\": ", result$df,
    ", \"p_value\": ", num(result$p_value), "}"
  )
}

# --- Chi-square test of independence ----------------------------------------
independence <- function(variable) {
  tab <- table(dat[[variable]], dat$arm)
  test <- suppressWarnings(chisq.test(tab, correct = FALSE))
  list(
    statistic = as.numeric(test$statistic),
    df = as.integer(test$parameter),
    p_value = as.numeric(test$p.value)
  )
}
indep_json <- function(name, result) {
  paste0(
    strq(name), ": {\"statistic\": ", num(result$statistic),
    ", \"df\": ", result$df,
    ", \"p_value\": ", num(result$p_value), "}"
  )
}

# --- Minimization imbalance scores ------------------------------------------
score_range <- function(counts) max(counts) - min(counts)
score_variance <- function(counts) {
  center <- mean(counts)
  sum((counts - center) ^ 2)
}
candidate <- function(counts, index) {
  modified <- counts
  modified[index] <- modified[index] + 1
  modified
}

factors <- list(
  f1 = c(5, 2, 3),
  f2 = c(1, 4, 4)
)
min_lines <- character(0)
for (name in names(factors)) {
  counts <- factors[[name]]
  for (index in seq_along(arms)) {
    modified <- candidate(counts, index)
    min_lines <- c(
      min_lines,
      paste0(
        strq(paste0(name, ":candidate:", arms[index], ":range")), ": ",
        num(score_range(modified))
      ),
      paste0(
        strq(paste0(name, ":candidate:", arms[index], ":variance")), ": ",
        num(score_variance(modified))
      )
    )
  }
  min_lines <- c(
    min_lines,
    paste0(strq(paste0(name, ":observed:range")), ": ", num(score_range(counts))),
    paste0(strq(paste0(name, ":observed:variance")), ": ", num(score_variance(counts)))
  )
}

json_lines <- c(
  "{",
  paste0('  "r_version": ', strq(paste(R.version$major, R.version$minor, sep = ".")), ","),
  paste0('  "n": ', nrow(dat), ","),
  paste0('  "arms": [', paste(vapply(arms, strq, character(1)), collapse = ", "), "],"),
  paste0('  "continuous_smd": {', paste(cont_lines, collapse = ", "), "},"),
  paste0('  "binary_smd": {', paste(bin_lines, collapse = ", "), "},"),
  paste0(
    '  "chi2_gof": {',
    gof_json("equal", gof_equal), ", ",
    gof_json("weighted", gof_weighted), "},"
  ),
  paste0(
    '  "chi2_independence": {',
    indep_json("sex", independence("sex")), ", ",
    indep_json("stage", independence("stage")), ", ",
    indep_json("smoker", independence("smoker")), "},"
  ),
  paste0('  "minimization": {', paste(min_lines, collapse = ", "), "}"),
  "}"
)

payload <- paste(json_lines, collapse = "\n")
if (nzchar(out_path)) {
  writeLines(payload, con = out_path)
} else {
  cat(payload, "\n", sep = "")
}
