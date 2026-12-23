# (Validation tier. The build tier's tests/full/build/test-sparcc.r has the rest.)

#test_that("sparcc", {

  # sparcc(): the deterministic steps (given log fractions) against a base-R
  # implementation of Friedman & Alm (2012) (data-raw/expected/sparcc.r),
  # dense solves of the variance system, invariances, threading, the
  # Dirichlet draws against FastSpar 1.0.0 and SpiecEasi 1.1.1 (GPL; their
  # outputs only, data-raw/expected/sparcc/), p-values, clustering and
  # argument checks.

  maxabs <- function (a, b) max(abs(a - b), na.rm = TRUE)

  # Packed pairs (i < j), in a dist's order.
  pairs_of <- function (D) {
    cbind(
      i = unlist(lapply(seq_len(D - 1L), function (i) rep(i, D - i))),
      j = unlist(lapply(seq_len(D - 1L), function (i) (i + 1L):D)) )
  }
  variation <- function (L) {
    pr <- pairs_of(ncol(L))
    vapply(seq_len(nrow(pr)), function (k) var(L[, pr[k, 1]] - L[, pr[k, 2]]), numeric(1))
  }

  # Basis variances by a dense solve, with the packed pairs `ex` excluded and
  # only the `active` features.
  dense_w <- function (t, D, ex, active) {
    pr   <- pairs_of(D)
    keep <- matrix(TRUE, D, D)
    keep[pr[ex, , drop = FALSE]] <- FALSE
    keep[pr[ex, 2:1, drop = FALSE]] <- FALSE
    diag(keep) <- FALSE
    T <- matrix(0, D, D)
    T[pr] <- t; T[pr[, 2:1]] <- t
    idx <- which(active)
    K <- keep[idx, idx]
    w <- rep(NA_real_, D)
    w[idx] <- solve(diag(rowSums(K), length(idx)) + K * 1, rowSums(T[idx, idx] * K))
    w
  }
  rho_from <- function (w, t, D) {
    pr <- pairs_of(D)
    wi <- w[pr[, 1]]; wj <- w[pr[, 2]]
    r  <- suppressWarnings((wi + wj - t) / (2 * sqrt(wi) * sqrt(wj)))
    r[!is.na(wi) & !is.na(wj) & !(wi > 0 & wj > 0)] <- NaN
    r
  }


  # -----------------------------------------------------------------------
  # Exclusion threshold 0: rounding decides which pairs whose correlation
  # is 0 are excluded, so features are dropped and systems become singular.
  # Each draw against dense solves with its own exclusions.
  # -----------------------------------------------------------------------

  set.seed(3)
  stops <- character(0)
  for (k in 1:30) {
    D <- 4L + k %% 4L
    n <- 9L
    L <- lapply(1:3, function (d) matrix(rnorm(n * D), n, D))
    got <- suppressWarnings(sparcc_details(
      matrix(1L, n, D), log_fractions = L, exclusion_threshold = 0, cpus = 1L ))
    stops <- c(stops, got$stop)
    for (d in seq_along(L)) {
      info <- paste(k, d)
      t  <- variation(L[[d]])
      e  <- got$exclusions[, d]; e <- e[!is.na(e)]
      pr <- pairs_of(D)
      # A feature is dropped when all its pairs are excluded.
      kept   <- setdiff(seq_len(nrow(pr)), e)
      active <- seq_len(D) %in% pr[kept, ]
      w_got  <- got$draw_variances[d, ]
      expect_identical(is.na(w_got), !active, info = info)
      expect_true(sum(active) >= 3L, info = info)
      # The variances that the last rho came from: for a stop at 3 features,
      # those before the last exclusion.
      if (got$stop[[d]] == 'three') {
        e0 <- e[-length(e)]
        a0 <- seq_len(D) %in% pr[setdiff(seq_len(nrow(pr)), e0), ]
        w  <- dense_w(t, D, e0, a0)
        w[!active] <- NA
      }
      else {
        w <- dense_w(t, D, e, active)
      }
      expect_true(maxabs(w_got, w) < 1e-10 * max(abs(w), na.rm = TRUE), info = info)
      r <- rho_from(w_got, t, D)
      expect_identical(is.na(got$draw_rho[d, ]), is.na(r), info = info)
      expect_true(maxabs(got$draw_rho[d, ], r) < 1e-12, info = info)
    }
  }
  expect_true(all(c('three', 'singular', 'threshold') %in% stops))


  # -----------------------------------------------------------------------
  # Closed form (no exclusions) equals solve(M, t_i).
  # -----------------------------------------------------------------------

  set.seed(4)


  # -----------------------------------------------------------------------
  # The Dirichlet draws: threads, input types, seeds, blocks.
  # -----------------------------------------------------------------------

  set.seed(5)
  n <- 40; D <- 25
  basis <- matrix(rnorm(n * D), n, D)
  basis[, 2] <- basis[, 1] + rnorm(n, sd = 0.3)
  basis[, 4] <- -basis[, 3] + rnorm(n, sd = 0.3)
  x <- matrix(rpois(n * D, exp(basis + 3)), n, D,
    dimnames = list(paste0('s', 1:n), paste0('f', 1:D)) )
  x[1:5, 6] <- 0L

  r1 <- sparcc(x, n_draws = 20L, cpus = 1L)
  for (cpus in c(2L, 3L, 4L, 8L))
    expect_identical(sparcc(x, n_draws = 20L, cpus = cpus), r1, info = cpus)
  expect_identical(sparcc(Matrix::Matrix(x, sparse = TRUE), n_draws = 20L, cpus = 4L), r1)

  # Pairs stored in blocks (draws made again for each) give the same.
  for (bp in c(1, 7, 100, 299))
    expect_identical(
      no_mieco(sparcc_details(x, n_draws = 20L, block_pairs = bp, details = FALSE, cpus = 3L)),
      no_mieco(r1), info = bp )

#})
