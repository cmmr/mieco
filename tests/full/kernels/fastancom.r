# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# fastANCOM, written from Zhou et al. (2022)'s abstract, the documentation
# of fastANCOM 0.0.4 (its Rd page, README and manual) and its outputs
# (fastANCOM is GPL-3; its code was not read). How each step was settled
# from outputs is recorded in plans/fastancom.md.
#
# From R/fastancom.r, for the tests alone: README.md, here.

# The original ANCOM's empirical cutoff (Mandal et al. 2015), as
# fastANCOM applies it: the smallest W detected, or NA when nothing is
# (fewer than 10 features, or max(W) / K below 0.26).
fastancom_detect <- function (W, K) {

  if (K < 10L) return (NA_real_)
  c0 <- max(W) / K
  if (!(c0 >= 0.26)) return (NA_real_)

  cut <- c0 - c(0.05, 0.10, 0.15, 0.20, 0.25)
  pc  <- vapply(cut, function (cc) mean(W >= K * cc), numeric(1))
  del <- abs(diff(pc))
  tau <- 0.02

  nu <- if      (del[1] <  tau && del[2] < tau && del[3] < tau) cut[1]
        else if (del[1] >= tau && del[2] < tau && del[3] < tau) cut[2]
        else if (del[2] >= tau && del[3] < tau && del[4] < tau) cut[3]
        else                                                   cut[4]

  as.double(min(W[W >= nu * K]))
}

# fastANCOM's REJECT from the W of K features: W >= detect_rate * K, or
# detected by ANCOM's cutoff with W >= K / 2. Returns list(reject, cutoff),
# the cutoff being the smallest W that is rejected.
fastancom_reject <- function (W, K, detect_rate) {
  up  <- fastancom_detect(W, K)
  thr <- detect_rate * K
  if (is.na(up)) return (list(reject = W >= thr, cutoff = thr))
  list(
    reject = W >= thr | (W >= up & W >= 0.5 * K),
    cutoff = min(thr, max(up, 0.5 * K)) )
}
