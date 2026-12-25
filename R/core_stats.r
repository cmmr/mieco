# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The core's own versions of R's descriptive statistics (src/core/stats.h),
# which stand in for R's in mieco's functions: mean(x), stats::sd(x), ...
# Their sums are compensated sums of doubles, the same on every platform;
# R's, in long doubles where the machine has them, may differ in the last
# bit. For vectors of numbers (they become doubles). plans/core_stats.md
# lists what has moved to them, and what else could.

core_mean   <- function (x) .Call(C_core_stats, 'mean',   as.double(x), NULL, 0)
core_sd     <- function (x) .Call(C_core_stats, 'sd',     as.double(x), NULL, 0)
core_cumsum <- function (x) .Call(C_core_stats, 'cumsum', as.double(x), NULL, 0)
core_median <- function (x) .Call(C_core_stats, 'median', as.double(x), NULL, 0)

# stats::quantile(x, probs, names = FALSE, type = 7), of x without missing
# values.
core_quantile <- function (x, probs) .Call(C_core_stats, 'quantile', as.double(x), as.double(probs), 0)

# colMeans(x) and apply(x, 2, stats::sd) of a matrix, without names.
core_col_means <- function (x) {
  storage.mode(x) <- 'double'
  .Call(C_core_stats, 'colMeans', x, NULL, 0)
}
core_col_sds <- function (x) vapply(seq_len(ncol(x)), function (j) core_sd(x[, j]), 0)
