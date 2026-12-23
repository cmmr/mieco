# (Validation tier. The build tier's tests/full/build/test-ca.r has the rest.)

#test_that("ca", {

  # Inputs and reference results, written by data-raw/expected/ca.r.
  ref <- readRDS(file.path('..', 'expected', 'ca.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  # Flips the columns of `x` to match `y`'s signs.
  flip <- function (x, y) sweep(x, 2, sign(colSums(x * y)), '*')



  # Same as vegan::ca() (vegan::cca() without constraints), ade4::dudi.coa()
  # and scikit-bio's ca(), up to the sign of each axis: stored results, so
  # at home only. ====

  if (at_home()) {

    for (cs in ref$cases) {

      exp <- cs$expected
      k   <- ncol(exp$sites)
      lbl <- cs$name

      if (is.null(cs$warn)) {
        ord <- ca(cs$counts, n_axes = cs$k, cpus = 1)
      } else {
        expect_warning(ord <- ca(cs$counts, n_axes = cs$k, cpus = 1), cs$warn, info = lbl)
      }

      expect_identical(dim(ord), c(nrow(cs$counts), k), info = lbl)
      expect_identical(dimnames(ord), dimnames(exp$sites), info = lbl)

      s <- sign(colSums(unclass(ord) * exp$sites))
      expect_equal(sweep(unclass(ord), 2, s, '*'), exp$sites, check.attributes = FALSE, tolerance = 1e-10, info = lbl)

      ld <- attr(ord, 'loadings')
      expect_identical(dimnames(ld), dimnames(exp$loadings), info = lbl)
      expect_equal(sweep(ld, 2, s, '*'), exp$loadings, tolerance = 1e-10, info = lbl)

      expect_equal(attr(ord, 'eig'),   exp$eig,   tolerance = 1e-10, info = lbl)
      expect_equal(attr(ord, 'prop'),  exp$prop,  tolerance = 1e-10, info = lbl)
      expect_equal(attr(ord, 'trace'), exp$trace, tolerance = 1e-10, info = lbl)

      # ade4: every eigenvalue (their sum is the trace), $l1 is ca()'s
      # scores, and $co its loadings (of the features with observations).
      a <- cs$ade4
      expect_equal(attr(ord, 'eig'),   a$eig[seq_len(k)], tolerance = 1e-10, info = lbl)
      expect_equal(attr(ord, 'trace'), sum(a$eig),        tolerance = 1e-10, info = lbl)
      expect_equal(flip(unclass(ord)[, ], a$l1), a$l1, check.attributes = FALSE, tolerance = 1e-10, info = lbl)
      seen <- colSums(cs$counts) > 0
      expect_equal(flip(ld[seen, , drop = FALSE], a$co), a$co, check.attributes = FALSE, tolerance = 1e-10, info = lbl)
    }


    # scikit-bio's ca() in scaling 2, every axis.
    for (nm in names(ref$skbio)) {
      sk  <- ref$skbio[[nm]]
      m   <- ncol(sk$sites)
      ord <- ca(sk$counts, n_axes = m, cpus = 1)
      expect_identical(ncol(ord), m, info = nm)
      s <- sign(colSums(unclass(ord) * sk$sites))
      expect_equal(sweep(unclass(ord), 2, s, '*'),           sk$sites,   check.attributes = FALSE, tolerance = 1e-10, info = nm)
      expect_equal(sweep(attr(ord, 'loadings'), 2, s, '*'), sk$species, check.attributes = FALSE, tolerance = 1e-10, info = nm)
      expect_equal(attr(ord, 'eig'), unname(sk$eigvals), tolerance = 1e-10, info = nm)
    }
  }



  # Result format. ====

  x   <- case('dune')$counts



  # Ways to call it. ====

  counts <- x



  # Sparse and dense input, and either margin, give the same result. ====

  d1 <- ca(counts, n_axes = 5, cpus = 1)
  tc <- t(counts)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(tc, sparse = TRUE)
    expect_true(inherits(sp, 'dgCMatrix'))
    expect_equal(no_mieco(ca(sp, margin = 2, n_axes = 5, cpus = 1)), no_mieco(d1), tolerance = 1e-12)
    expect_equal(ca(Matrix::t(sp), n_axes = 5, cpus = 1), d1, tolerance = 1e-12)
    expect_error(ca(sp[, 3, drop = FALSE] * 0, margin = 2), '1 sample with no observations')
    expect_identical(dim(ca(sp[, 3, drop = FALSE], margin = 2)), c(1L, 0L))
  }



  # Deterministic, for any number of threads. ====

  for (nm in c('n = 110', 'varespec')) {
    cs  <- case(nm)
    o   <- ca(cs$counts, n_axes = cs$k, cpus = 1)
    expect_identical(ca(cs$counts, n_axes = cs$k, cpus = 1),        o, info = nm)
    expect_identical(ca(cs$counts, n_axes = cs$k, cpus = 2),        o, info = nm)
    expect_identical(ca(cs$counts, n_axes = cs$k, cpus = max_cpus), o, info = nm)
    if (at_home()) expect_identical(ca(cs$counts, n_axes = cs$k, cpus = 3), o, info = nm)
  }

  # A larger, sparse table, where the products run in several blocks.
  set.seed(7)
  nb   <- 300
  bigc <- matrix(rpois(nb * 150, 2) * rbinom(nb * 150, 1, 0.2), nb, 150,
                 dimnames = list(paste0('S', 1:nb), paste0('F', 1:150)))
  bigc[, 1] <- bigc[, 1] + 1
  ob <- ca(bigc, n_axes = 6, cpus = 1)
  if (at_home()) {
    eb <- outer(rowSums(bigc), colSums(bigc)) / sum(bigc)
    sb <- svd((bigc - eb) / sqrt(eb) / sqrt(sum(bigc)), nu = 0, nv = 0)$d
    expect_equal(attr(ob, 'eig'), sb[1:6] ^ 2, tolerance = 1e-10)
  }


  # Edge cases. ====


  # A single non-zero cell per sample, all in one feature: no inertia.
  expect_warning(os <- ca(matrix(c(1, 2, 3, 0, 0, 0), 3), cpus = 1), 'The result has no axes')
  expect_identical(ncol(os), 0L)
  expect_identical(attr(os, 'trace'), 0)
  expect_identical(attr(os, 'prop'), numeric(0))

#})
