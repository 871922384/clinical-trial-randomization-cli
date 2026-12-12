#!/usr/bin/env Rscript
# Independent base-R cross-check of an rct-rand allocation table.
#
# Usage:
#   Rscript examples/r_balance_check.R gallery/stratified_allocation_demo.csv 2:1
#
# The script verifies the row count, duplicate identifiers, exact allocation
# ratio inside every complete permuted block, and the Pearson chi-square test
# of arm counts across strata. It prints one JSON line for machine comparison.
# Base R only (stats, utils); no CRAN packages.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: Rscript examples/r_balance_check.R <allocation.csv> [ratio, e.g. 2:1]")
}

path <- args[1]
ratio_text <- if (length(args) >= 2) args[2] else "1:1"
ratio <- suppressWarnings(as.integer(strsplit(ratio_text, ":", fixed = TRUE)[[1]]))
if (any(is.na(ratio)) || any(ratio <= 0)) {
  stop("ratio must look like 2:1")
}

data <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("subject_id", "allocation_order", "stratum", "block_id", "block_size", "block_position", "arm")
missing <- setdiff(required, names(data))
if (length(missing) > 0) {
  stop(paste("missing columns:", paste(missing, collapse = ", ")))
}
if (nrow(data) == 0) {
  stop("allocation table is empty")
}

arms <- unique(data$arm)
if (length(arms) != length(ratio)) {
  stop(sprintf("found %d arms but ratio has %d components", length(arms), length(ratio)))
}

duplicates <- sum(duplicated(data$subject_id))
ordered_ids <- sum(duplicated(data$allocation_order))

strata_levels <- unique(data$stratum)
table_counts <- table(
  factor(data$stratum, levels = strata_levels),
  factor(data$arm, levels = arms)
)

if (nrow(table_counts) > 1 && ncol(table_counts) > 1) {
  test <- suppressWarnings(chisq.test(table_counts, correct = FALSE))
  chi_square <- as.numeric(test$statistic)
  df <- as.integer(test$parameter)
  p_value <- as.numeric(test$p.value)
} else {
  chi_square <- 0
  df <- 0L
  p_value <- 1
}

block_ids <- sort(unique(data$block_id[data$block_id > 0]))
blocks_checked <- 0L
blocks_ok <- 0L
for (bid in block_ids) {
  block <- data[data$block_id == bid, ]
  size <- block$block_size[1]
  if (nrow(block) != size || !all(seq_len(size) %in% block$block_position)) {
    next  # truncated final block
  }
  blocks_checked <- blocks_checked + 1L
  counts <- as.integer(table(factor(block$arm, levels = arms)))
  if (all(counts * sum(ratio) == size * ratio)) {
    blocks_ok <- blocks_ok + 1L
  }
}

cat(sprintf(
  paste0(
    '{"rows":%d,"strata":%d,"chi_square":%.10g,"df":%d,"p_value":%.12g,',
    '"blocks_checked":%d,"blocks_ok":%d,"duplicate_ids":%d,"duplicate_orders":%d}\n'
  ),
  nrow(data), length(strata_levels), chi_square, df, p_value,
  blocks_checked, blocks_ok, duplicates, ordered_ids
))
