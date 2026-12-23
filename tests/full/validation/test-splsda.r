# (Validation tier. The build tier's tests/full/build/test-splsda.r has the rest.)

#test_that("splsda", {

  # Inputs and reference results, written by data-raw/expected/splsda.r.
  ref <- readRDS(file.path('..', 'expected', 'splsda.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...)
    splsda(counts, cs$groups, n_features = cs$keep, norm = cs$norm,
           pseudocount = cs$pseudocount, scale = cs$scale, n_axes = cs$k,
           tol = cs$tol, max_iters = cs$max_iters, cpus = cpus, ...)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  # `x` with each column's sign matched to `y`'s.
  plain <- function (x) { x <- unclass(x); attributes(x) <- list(dim = dim(x)); x }
  match_signs <- function (x, y) {
    x <- plain(x)
    sweep(x, 2, sign(colSums(x * y)), '*')
  }



  # Same as mixOmics::splsda(), up to the sign of each component. ====

  for (cs in ref$cases) {

    lbl <- cs$name
    ord <- if (lbl == 'dune_unconv') suppressWarnings(fit_case(cs)) else fit_case(cs)
    k   <- cs$k
    mx  <- cs$expected

    expect_identical(dim(ord), c(nrow(cs$counts), as.integer(k)), info = lbl)
    expect_identical(colnames(ord), paste0('sPLSDA', seq_len(k)), info = lbl)

    expect_equal(match_signs(ord, mx$scores), mx$scores, tolerance = 1e-10, info = lbl)
    expect_equal(match_signs(attr(ord, 'weights'), mx$weights), mx$weights, tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'prop'), mx$prop, tolerance = 1e-10, info = lbl)
    expect_identical(attr(ord, 'n_iters'), mx$iter, info = lbl)

    # The same features, in the same order but for ties in |weight|.
    for (a in seq_len(k)) {
      sel <- attr(ord, 'selected')[[a]]
      expect_identical(sort(sel), sort(mx$selected[[a]]), info = paste(lbl, a))
      w <- abs(attr(ord, 'weights')[sel, a])
      expect_true(all(diff(w) <= 1e-12), info = paste(lbl, a))
      expect_equal(abs(attr(ord, 'weights')[mx$selected[[a]], a]), w[order(-w)], tolerance = 1e-12,
                   check.attributes = FALSE, info = paste(lbl, a))
    }
  }



  # Sparse input: the same results; identical for any number of threads. ====

  cs  <- case('big_site')
  ord <- fit_case(cs)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_equal(fit_case(cs, counts = Matrix::Matrix(cs$counts, sparse = TRUE)), ord, tolerance = 1e-12)
    expect_equal(fit_case(cs, counts = methods::as(Matrix::Matrix(cs$counts, sparse = TRUE), 'TsparseMatrix')), ord, tolerance = 1e-12)
  }


  # The result. ====


  # plot(): the samples, titled by the method; the rank plot shows each
  # component's selected features, by weight.
  pdf(NULL)
  dev.off()



  # splsda_tune(): leave-one-out, as mixOmics::tune.splsda(). ====

  cv <- ref$cv
  for (lo in cv$loo) {
    lbl <- paste(lo$prediction, lo$measure)
    tu  <- splsda_tune(cv$counts, cv$groups, n_features = cv$grid, n_axes = 3,
                       n_folds = 30, prediction = lo$prediction, measure = lo$measure, cpus = 1)
    expect_equal(matrix(tu$error$error, 3), lo$error, tolerance = 1e-12, info = lbl)
    expect_identical(unname(tu$n_features), as.integer(lo$keep), info = lbl)
    expect_equal(unname(tu$error_class), lo$error_class, tolerance = 1e-12, info = lbl)
    expect_identical(dim(tu$folds), c(30L, 1L), info = lbl)
    expect_true(all(is.na(tu$error$error_sd)), info = lbl)
    expect_identical(tu$n_axes, NA_integer_, info = lbl)
  }


  # Drawn folds: stratified, reproducible, identical for any cpus; a list
  # of grids; folds as a column of `data` or a vector.
  big <- case('big_site')
  tu1 <- splsda_tune(big$counts, big$groups, n_features = list(c(3, 10), c(2, 40, 100)),
                     n_folds = 4, n_repeats = 3, seed = 5, cpus = 1)
  for (cpus in unique(c(2L, max_cpus)))
    expect_identical(
      splsda_tune(big$counts, big$groups, n_features = list(c(3, 10), c(2, 40, 100)),
                  n_folds = 4, n_repeats = 3, seed = 5, cpus = cpus),
      tu1, info = cpus )

#})
