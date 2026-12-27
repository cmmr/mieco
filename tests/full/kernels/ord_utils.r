# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/ord_utils.r, for the tests alone: README.md, here.

# Checks a numeric scalar argument against [lo, hi]; returns it as an
# integer if `whole`, else as a double. `msg` is the error message.
ord_arg <- function (x, msg, whole = FALSE, lo = 0, hi = Inf) {

  ok <- is.numeric(x) && length(x) == 1 && is.finite(x) && x >= lo && x <= hi &&
    (!whole || x == floor(x))  # not x %% 1, which warns for huge x

  if (!isTRUE(ok)) stop_input(msg)

  if (whole) as.integer(min(x, .Machine$integer.max)) else as.double(x)
}

# The first k PCoA axes of `dm` (packed, n samples), as starting coordinates
# for tsne() and umap(), which scale them their own ways. NULL if there are
# fewer than k axes with positive eigenvalues.
pcoa_start <- function (dm, n, k, cpus) {

  if (k > n - 1) return (NULL)

  res <- .Call(C_pcoa, dm, n, k, cpus)
  eig <- res$eig
  if (length(eig) < k || !isTRUE(all(eig > max(0, sqrt(.Machine$double.eps) * eig[[1]]))))   # (NaN: squares too large.)
    return (NULL)

  res$points
}

# Flips each column of `x` so that its first element whose magnitude is
# within a relative 1e-8 of the largest is positive, as lz_sign_index() does
# in C. Allowing for rounding keeps last-bit differences between platforms
# from breaking a tie the other way.
ord_flip <- function (x) {
  for (j in seq_len(ncol(x))) {
    v <- x[, j]
    if (length(v) == 0) next
    a <- abs(v)
    i <- which(a >= max(a) * (1 - 1e-8))[[1]]
    if (v[[i]] < 0) x[, j] <- -v
  }
  x
}
