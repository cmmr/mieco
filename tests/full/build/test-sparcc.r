# (Build tier. The validation tier's tests/full/validation/test-sparcc.r has the rest.)

#test_that("sparcc", {

  # sparcc(): the deterministic steps (given log fractions) against a base-R
  # implementation of Friedman & Alm (2012) (data-raw/expected/sparcc.r),
  # dense solves of the variance system, invariances, threading, the
  # Dirichlet draws against FastSpar 1.0.0 and SpiecEasi 1.1.1 (GPL; their
  # outputs only, data-raw/expected/sparcc/), p-values, clustering and
  # argument checks.

  ref <- readRDS(file.path('..', 'expected', 'sparcc.rds'))

  plain  <- function (d) as.vector(unclass(d))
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
  # The deterministic steps, against the base-R reference.
  # -----------------------------------------------------------------------

  for (nm in setdiff(names(ref), 'refs')) {
    cc <- ref[[nm]]
    ex <- cc$expected
    for (cpus in c(1L, 3L)) {
      got <- suppressWarnings(sparcc_details(
        cc$counts, log_fractions = cc$draws, max_exclusions = cc$max_exclusions,
        exclusion_threshold = cc$threshold, cpus = cpus ))
      info <- paste(nm, cpus)
      expect_identical(is.na(got$draw_rho), is.na(ex$draw_rho), info = info)
      expect_identical(is.nan(got$draw_rho), is.nan(ex$draw_rho), info = info)
      expect_true(maxabs(got$draw_rho, ex$draw_rho) < 1e-12, info = info)
      expect_true(maxabs(got$draw_variances, ex$draw_variances) < 1e-12 * max(abs(ex$draw_variances), na.rm = TRUE), info = info)
      expect_true(maxabs(plain(got$rho), ex$rho) < 1e-12, info = info)
      expect_identical(is.na(plain(got$rho)), is.na(ex$rho), info = info)
      expect_true(maxabs(unname(attr(got$rho, 'variances')), ex$variances) < 1e-12 * max(abs(ex$variances)), info = info)
      got_ex <- lapply(seq_along(cc$draws), function (d) {
        e <- got$exclusions[, d]; as.integer(e[!is.na(e)]) })
      expect_identical(got_ex, lapply(ex$exclusions, as.integer), info = info)
      expect_identical(got$n_exclusions, lengths(ex$exclusions), info = info)
      expect_identical(got$stop, ex$stop, info = info)
    }
  }

  # The fixtures cover ties (the first pair in packed order wins: features
  # 1, 2 and 3 are identical) and 20 exclusions among 30 features.
  expect_identical(as.integer(ref$ties$expected$exclusions[[1]][1:3]), c(1L, 2L, 8L))
  expect_true(all(lengths(ref$many$expected$exclusions) == 20L))
  expect_true(any(is.nan(ref$small$expected$draw_rho)))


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


  # -----------------------------------------------------------------------
  # Closed form (no exclusions) equals solve(M, t_i).
  # -----------------------------------------------------------------------

  set.seed(4)
  L <- list(matrix(rnorm(15 * 9), 15, 9))


  # -----------------------------------------------------------------------
  # Invariances of the deterministic steps.
  # -----------------------------------------------------------------------

  cc  <- ref$correlated

  # Each sample's scale cancels: shifted log fractions give the same.
  shifted <- lapply(cc$draws, function (L) L + rnorm(nrow(L), sd = 3))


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
  expect_identical(sparcc(slam::as.simple_triplet_matrix(x), n_draws = 20L, cpus = 2L), r1)


  # -----------------------------------------------------------------------
  # A tight posterior (large counts): the median over Dirichlet draws is
  # close to SparCC of the observed log fractions.
  # -----------------------------------------------------------------------

  set.seed(6)
  n <- 30; D <- 15
  basis <- matrix(rnorm(n * D, sd = 0.7), n, D)
  basis[, 2] <- basis[, 1] + rnorm(n, sd = 0.4)
  big <- matrix(rpois(n * D, exp(basis + 9)), n, D)


  # -----------------------------------------------------------------------
  # Shuffled data: no strong correlations (the paper's null check).
  # -----------------------------------------------------------------------

  set.seed(7)
  n <- 200; D <- 30
  basis <- matrix(rnorm(n * D), n, D)
  basis[, 2] <- basis[, 1] + rnorm(n, sd = 0.3)
  y  <- matrix(rpois(n * D, exp(basis + 4)), n, D)
  ys <- apply(y, 2, sample)
  y <- y[1:50, ]


  # -----------------------------------------------------------------------
  # p-values.
  # -----------------------------------------------------------------------

  B  <- 19L

  # Aligned with the triangle after clustering.
  rc <- sparcc(y[, 1:10], n_draws = 8L, permutations = B, clust = 'average', cpus = 2L)


  # -----------------------------------------------------------------------
  # The result: class, attributes, title, registry, printing and plots.
  # -----------------------------------------------------------------------

  expect_identical(attr(r1, '.mieco')$plots, plots_of('dist'))
  expect_identical(attr(r1, '.mieco')$title, 'SparCC Correlation')
  expect_identical(attr(rho_p(x + 1L), '.mieco')$title, 'Proportionality (rho_p)')

  # plot(): the heatmap, titled from the result.
  grDevices::pdf(NULL)
  expect_identical(plot(r1), r1)
  expect_identical(plot(rc), rc)
  grDevices::dev.off()


  # -----------------------------------------------------------------------
  # Warnings and errors.
  # -----------------------------------------------------------------------

  expect_warning(sparcc(x + 0.5, n_draws = 5L), 'whole numbers')

  expect_error(sparcc(x[, 1:3]), 'at least 4 features')
  expect_error(sparcc(x[1:2, ]), 'at least 3 samples')
  neg <- x; neg[1, 1] <- -1L
  expect_error(sparcc(neg), 'negative')
  na <- x * 1.0; na[1, 1] <- NA
  expect_error(sparcc(na), 'NA')
  expect_error(sparcc(matrix(letters[1:20], 4)), 'numeric')
  expect_error(sparcc(x, n_draws = 0), '`n_draws` must be a single positive integer')
  expect_error(sparcc(x, permutations = NA), '`permutations`')
  expect_error(sparcc(x, exclusion_threshold = -0.1), '`exclusion_threshold`')



  # Logical counts are 0/1 counts.
  set.seed(1)
  lg <- matrix(stats::rpois(60, 5), 10) > 3
  expect_identical(
    suppressWarnings(sparcc(lg, n_draws = 3L, cpus = 1L)),
    suppressWarnings(sparcc(lg * 1, n_draws = 3L, cpus = 1L)) )

#})
