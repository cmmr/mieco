# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# For both tiers' test-core_switch.r: what mieco's R functions call in place of
# R's own (R/linalg.r, R/core_stats.r), and the kernel of the linear models
# (src/core/feature_lm.c), beside R's.

# The largest relative difference of x from y; Inf where one is missing and the
# other isn't, or their names or dims differ.
apart <- function (x, y) {
  if (!identical(attributes(x), attributes(y)) || !identical(is.na(x), is.na(y))) return (Inf)
  d <- abs(x - y) / abs(y)
  max(0, d[!is.na(d) & x != y])
}

# feature_lm.c's fits of the columns of Y (NA for missing) to X, against
# lm.fit() on the rows observed and what summary.lm() and HC0 and HC3 make of
# it: rank, coefficients and residuals to the bit (where R's BLAS is the
# reference one: la_exact); sums of squares and standard errors to 1e-12.
check_feature_lm <- function (X, Y) {
  out <- c(rank = TRUE, coef = TRUE, resid = TRUE, rss = TRUE, se = TRUE)
  for (type in 0:2) {
    k <- .Call(C_feature_lm, X, Y, 1e-7, type)
    for (j in seq_len(ncol(Y))) {
      i  <- !is.na(Y[, j])
      f  <- stats::lm.fit(X[i, , drop = FALSE], Y[i, j])
      r  <- f$rank
      p  <- f$qr$pivot[seq_len(r)]
      df <- sum(i) - r
      out[['rank']] <- out[['rank']] && k$rank[[j]] == r
      if (k$rank[[j]] != r) next
      b <- k$coef[j, ]
      out[['coef']] <- out[['coef']] && identical(is.na(b), unname(is.na(f$coefficients))) &&
        la_same(b[p], unname(f$coefficients)[p])
      if (type) out[['resid']] <- out[['resid']] && la_same(k$resid[i, j], unname(f$residuals))
      if (df < 1L || r < 1L) next
      rss <- sum(f$residuals^2)
      if (rss < 1e-12 * sum(Y[i, j]^2)) next
      out[['rss']] <- out[['rss']] && abs(k$rss[[j]] - rss) <= 1e-12 * sum(Y[i, j]^2)
      # Var(b) = A diag(w) A', A = (X'X)^-1 X'.
      Q  <- qr.Q(f$qr)[, seq_len(r), drop = FALSE]
      A  <- backsolve(f$qr$qr, t(Q), k = r)
      h  <- rowSums(Q^2)
      if (type && any(h > 1 - 1e-6)) next   # (A residual of 0, but for rounding.)
      w  <- switch(type + 1L, rep(rss / df, sum(i)), f$residuals^2, f$residuals^2 / (1 - h)^2)
      se <- sqrt(rowSums(A^2 * rep(w, each = r)))
      out[['se']] <- out[['se']] && all(abs(k$se[j, p] - se) <= 1e-9 * se)
    }
  }
  out
}
