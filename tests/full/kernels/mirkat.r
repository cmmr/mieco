# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/mirkat.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# P(sum_j w_j X_j > 0), X_j ~ chi-squared with h_j degrees of freedom: 1
# without terms (Q is 0, the test has nothing to go on).
#------------------------------------------------------------------------------
mirkat_qf <- function (w, h) {
  if (length(w) == 0) return (1)
  res <- .Call(C_mirkat_qf, as.double(w), as.double(h))
  if (res[[2]] != 1)
    warning('The p-value of the chi-squared mixture did not converge fully.', call. = FALSE) # nocov
  res[[1]]
}

#------------------------------------------------------------------------------
# Liu, Tang & Zhang (2009): P(sum_j lam_j X_j > q), X_j ~ chi-squared(1),
# lam_j > 0, from a chi-squared with the same skewness.
#------------------------------------------------------------------------------
mirkat_liu <- function (q, lam) {

  if (length(lam) == 0) return (1)

  c1 <- core_sum(lam)
  c2 <- core_sum(lam^2)
  c3 <- core_sum(lam^3)
  s1 <- c3 / c2^1.5

  # The chi-squared is central: s1^2 <= s2, as c3^2 <= c2 c4
  # (Cauchy-Schwarz). (Liu et al.'s noncentrality, of s1^2 > s2, is for
  # noncentral terms.)
  l <- 1 / s1^2
  x <- (q - c1) / sqrt(2 * c2) * sqrt(2) / s1 + l
  core_pchisq(x, l, lower.tail = FALSE)
}
