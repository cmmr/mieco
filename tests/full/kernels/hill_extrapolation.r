# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Interpolated and extrapolated Hill numbers (iNEXT-style), of abundance and
# incidence data, written from the papers in a clean room: Chao et al. (2014,
# 2023), Colwell et al. (2012), Chao & Jost (2012), Chao, Wang & Jost (2013)
# and Hsieh, Ma & Chao (2016). iNEXT (GPL) was run only for its outputs. The
# computations are in src/core/hill_extrapolation.c; the bootstrap's binomial and
# multinomial draws in src/rng_binomial.c (ported from NumPy). See
# plans/hill_extrapolation.md and plans/hill_incidence.md.
#
# From R/hill_extrapolation.r, for the tests alone: README.md, here.

# Runs C_hill_ext(). `size`, `cov_level`, `cov_given`: lists with one
# numeric vector per sample (depths; coverage levels, NA for the coverage at
# the given depth; the depth of the point estimate, NA to solve). `boot`:
# NULL, or a list of one numeric matrix per sample of bootstrap counts (for
# tests). Returns the estimates and their bootstrap standard deviations,
# one row per size or coverage row.
hx_run <- function (counts, margin, size, cov_level, cov_given, q, n_bootstraps,
                    seed, cpus, boot = NULL, grp = NULL) {

  size_pos <- as.integer(c(0L, cumsum(lengths(size))))
  cov_pos  <- as.integer(c(0L, cumsum(lengths(cov_level))))
  sd_      <- as.double(unlist(size, use.names = FALSE))
  cl       <- as.double(unlist(cov_level, use.names = FALSE))
  cg       <- as.double(unlist(cov_given, use.names = FALSE))
  need     <- as.integer(0:2 %in% q)
  if (!is.null(boot)) boot <- lapply(boot, function (b) { storage.mode(b) <- 'double'; b })

  r <- .Call(
    C_hill_ext, counts, margin, size_pos, sd_, cov_pos, cl, cg, need,
    as.integer(n_bootstraps), as.integer(seed), boot,
    if (is.null(grp)) NULL else as.integer(grp),
    as.integer(length(size)), as.integer(cpus) )

  R  <- length(sd_)
  C  <- length(cl)
  n  <- length(size)
  out <- list(
    size      = t(r$size),
    cov_depth = r$cov_depth,
    cov       = t(r$cov)[, 1:3, drop = FALSE],
    cov_reach = t(r$cov)[, 4],
    cov_level = r$cov_level,
    asy       = t(r$asy),
    info      = t(r$info) )
  dim(out$size) <- c(R, 4)
  dim(out$cov)  <- c(C, 3)
  dim(out$asy)  <- c(n, 3)

  # Each sample's replicate values: 4 per size row, 3 per coverage row,
  # then 3 asymptotes.
  size_sd <- matrix(NA_real_, R, 4)
  cov_sd  <- matrix(NA_real_, C, 3)
  asy_sd  <- matrix(NA_real_, n, 3)
  if (n_bootstraps > 0) {
    vp <- r$val_pos
    for (s in seq_len(n)) {
      v  <- r$sd[(vp[[s]] + 1L):vp[[s + 1L]]]
      nr <- size_pos[[s + 1L]] - size_pos[[s]]
      nc <- cov_pos[[s + 1L]]  - cov_pos[[s]]
      if (nr) size_sd[size_pos[[s]] + seq_len(nr), ] <- matrix(v[seq_len(4 * nr)], nr, 4, byrow = TRUE)
      if (nc) cov_sd[cov_pos[[s]] + seq_len(nc), ]   <- matrix(v[4 * nr + seq_len(3 * nc)], nc, 3, byrow = TRUE)
      asy_sd[s, ] <- v[4 * nr + 3 * nc + 1:3]
    }
  }
  out$size_sd <- size_sd
  out$cov_sd  <- cov_sd
  out$asy_sd  <- asy_sd
  out
}
