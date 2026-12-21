# (Validation tier. The build tier's tests/full/build/test-vegdist_metrics.r has the rest.)

#test_that("vegdist metrics", {

  # Fixtures: data-raw/expected/vegdist_metrics.r (vegan 2.7-8, output
  # only; abdiv 0.2.0; SciPy's Mahalanobis).

  fx  <- readRDS(file.path('..', 'expected', 'vegdist_metrics.rds'))
  tol <- 1e-12

  # Equal within `tol` (relative to values above 1), with NaN in the same
  # places.
  same <- function (a, b, tol = 1e-12) {
    a <- as.vector(a); b <- as.vector(b)
    identical(is.na(a), is.na(b)) &&
      isTRUE(all(abs(a[!is.na(a)] - b[!is.na(b)]) <= tol * pmax(1, abs(b[!is.na(b)]))))
  }

  # vegan's NA for pairs with an empty sample, where mieco's differs on
  # purpose (documented): chisq_distance() gives finite values.
  empty_pair <- function (x) {
    e <- rowSums(x) == 0
    as.vector(stats::as.dist(outer(e, e, `|`)))
  }



  # vegan's vegdist(), every table and method ====

  for (tab in names(fx$tables)) {
    x <- fx$tables[[tab]]
    for (nm in names(fx$vegan[[tab]])) {
      binary <- endsWith(nm, '_binary')
      f      <- sub('_binary$', '', nm)
      d      <- if (binary) do.call(f, list(x, norm = 'binary', cpus = 1L))
                else        do.call(f, list(x, cpus = 1L))
      ref    <- fx$vegan[[tab]][[nm]]
      tl     <- if (f == 'mountford') 1e-9 else tol
      if (f == 'chisq_distance') {
        ep <- empty_pair(x)
        expect_true(all(is.finite(d[ep])), info = paste(tab, nm))
        d <- d[!ep]; ref <- ref[!ep]
      }
      expect_true(same(d, ref, tl), info = paste(tab, nm))
    }
  }



  # Protocol grids ====

  pa_pair <- function (a, b, j, S = a + b - j) {
    x <- matrix(0, 2, S)
    x[1, seq_len(a)] <- 1
    if (b > 0) x[2, (a - j) + seq_len(b)] <- 1
    x
  }

  # Raup-Crick: vegan, and phyper()'s upper tail at full precision.
  g <- fx$raup_grid
  r <- mapply(function (S, a, b, j) as.vector(raup_crick(pa_pair(a, b, j, S))), g$S, g$a, g$b, g$j)
  expect_true(same(r, g$vegan, 1e-12))
  p <- stats::phyper(g$j - 1, g$a, g$S - g$a, g$b, lower.tail = FALSE)
  expect_true(all(abs(r - p) <= 1e-12 * p + 1e-300))


  # Wrapper, aliases and registry ====


  # A brute-force search for triangle-inequality violations: the metrics
  # registered as not metric have one.
  set.seed(1)
  r <- matrix(rpois(15 * 8, 2), 15, 8)



  # Threads, pairs, sparse input ====

  x  <- fx$tables$sparse
  xm <- x[, 1:10]
  xm <- xm[rowSums(xm) > 0, ]
  xm <- xm + matrix(rpois(length(xm), 3), nrow(xm))
  fns <- c('kulczynski', 'mountford', 'raup_crick', 'binomial_deviance',
           'chao_jaccard', 'cao', 'alt_gower', 'chisq_distance', 'mahalanobis_distance')
  for (f in fns) {
    xx <- if (f == 'mahalanobis_distance') xm else x
    d1 <- do.call(f, list(xx, cpus = 1L))
    for (cp in c(2L, 4L, 7L))
      expect_identical(do.call(f, list(xx, cpus = cp)), d1, info = paste(f, cp))
    expect_identical(no_mieco(do.call(f, list(t(xx), margin = 2L, cpus = 2L))), no_mieco(d1), info = f)
    pr <- c(1L, 5L, 9L)
    dp <- do.call(f, list(xx, pairs = pr, cpus = 2L))
    expect_identical(as.vector(dp)[pr], as.vector(d1)[pr], info = f)
    expect_true(all(is.na(as.vector(dp)[-pr])), info = f)
    if (requireNamespace('Matrix', quietly = TRUE)) {
      expect_identical(as.vector(do.call(f, list(Matrix::Matrix(xx, sparse = TRUE), cpus = 2L))),
                       as.vector(d1), info = f)
    }
    if (requireNamespace('slam', quietly = TRUE)) {
      expect_identical(as.vector(do.call(f, list(slam::as.simple_triplet_matrix(xx), cpus = 2L))),
                       as.vector(d1), info = f)
    }
  }

#})
