# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/mieco_test.r, for the tests alone: README.md, here.

# Permutation p-values: the proportion of the permutations, counting the
# observed one, with a statistic at least as extreme as the observed one,
# (count + 1) / (n_perm + 1). As vegan, values within `tol` of the observed
# one count as ties; give `tol` on the statistic's scale when it has units.
# Permuted values that are NA or NaN never count.
#
#   stat         The observed statistics (length m).
#   perm         The permuted ones: a vector (m = 1) or n_perm x m matrix.
#   alternative  'greater' (larger is more extreme), 'less', or 'two.sided'
#                (larger in absolute value).
perm_p <- function (
    stat, perm, alternative = 'greater', tol = sqrt(.Machine$double.eps) ) {

  perm   <- as.matrix(perm)
  n_perm <- nrow(perm)
  if (n_perm == 0) return (rep(NA_real_, length(stat)))

  lim <- rep(switch(alternative, less = stat + tol, two.sided = abs(stat) - tol, stat - tol), each = n_perm)
  hit <- switch(alternative,
    greater   = perm >= lim,
    less      = perm <= lim,
    two.sided = abs(perm) >= lim )

  p <- (colSums(hit, na.rm = TRUE) + 1) / (n_perm + 1)
  p[is.na(stat)] <- NA_real_
  unname(p)
}

# z-scores of statistics against their permuted values, as
# summary(vegan::permustats()): (stat - mean(perm)) / sd(perm). `perm` is a
# vector (one statistic) or an n_perm x m matrix. NA with fewer than 2
# permutations, or when the permuted values are all equal (an sd that is
# only rounding noise would give a huge, meaningless z).
perm_z <- function (stat, perm) {

  perm <- as.matrix(perm)
  if (nrow(perm) < 2) return (rep(NA_real_, length(stat)))

  vapply(seq_along(stat), function (j) {
    p <- perm[, j]
    s <- core_sd(p)
    if (is.na(stat[[j]]) || !is.finite(s) || s <= 1e-12 * max(abs(p))) return (NA_real_)
    z <- (stat[[j]] - core_mean(p)) / s
    if (is.finite(z)) z else NA_real_
  }, numeric(1))
}
