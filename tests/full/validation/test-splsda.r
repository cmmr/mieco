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

  cs  <- case('dune_mgmt')

  # plot(): the samples, titled by the method; the rank plot shows each
  # component's selected features, by weight.
  pdf(NULL)
  dev.off()


  # predict(): as mixOmics' predict(). ====


  # A singular within-group covariance (one sample per group): an error, as
  # in mixOmics.
  m4 <- matrix(c(1, 5, 2, 8, 3, 1, 4, 0, 2, 7, 6, 5), 4, 3, dimnames = list(LETTERS[1:4], c('x', 'y', 'z')))



  # splsda_tune(): leave-one-out, as mixOmics::tune.splsda(). ====

  cv <- ref$cv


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

  meta <- data.frame(row.names = rownames(cv$counts), g = cv$groups, f = cv$folds[, 1])
  t1 <- splsda_tune(cv$counts, 'g', meta, n_features = cv$grid, n_axes = 2, folds = 'f',
                    prediction = 'mahalanobis', measure = 'overall', cpus = 1)
  t2 <- splsda_tune(cv$counts, cv$groups, n_features = cv$grid, n_axes = 2, folds = cv$folds[, 1],
                    prediction = 'mahalanobis', measure = 'overall', cpus = 1)
  t3 <- splsda_tune(cv$counts, cv$groups, n_features = cv$grid, n_axes = 2,
                    folds = as.data.frame(cv$folds[, 1, drop = FALSE]),
                    prediction = 'mahalanobis', measure = 'overall', cpus = 1)
  expect_identical(t1$error, t2$error)
  expect_identical(t1$error, t3$error)
  expect_identical(attr(t1, 'prediction'), 'mahalanobis')
  out <- capture.output(print(t2))
  expect_true(any(grepl('not chosen', out)))
  expect_true(grepl('overall error rate', out[[1]]))
  pdf(NULL)
  dev.off()


  # Invalid input to splsda_tune().
  X <- cv$counts; g <- cv$groups
  expect_error(splsda_tune(X, g, prediction = 'x'),                '`prediction` must be one of')
  expect_error(splsda_tune(X, g, measure = 'auc'),                 '`measure` must be one of')
  expect_error(splsda_tune(X, g, norm = 'tmm'),                    'depends on all the samples')
  expect_error(splsda_tune(X, g, seed = 1.5),                      '`seed` must be an integer between')
  expect_error(splsda_tune(X, g, scale = 1),                       '`scale` must be TRUE or FALSE')
  expect_error(splsda_tune(X, g, max_iters = 0),                   '`max_iters` must be a whole number of at least 1')
  expect_error(splsda_tune(X, g, n_features = 0),                  '`n_features` must be whole numbers')
  expect_error(splsda_tune(X, g, n_folds = 1),                     '`n_folds` must be a whole number of at least 2')
  # `n_folds = "auto"` (the default): 5, or as many as the smallest group has
  # samples (at least 2), said in a message; the same as giving that number.
  g2 <- rep(c('a', 'b', 'c'), c(2, 3, 3))
  m  <- tryCatch(splsda_tune(X[1:8, ], g2, n_features = 1:2, n_repeats = 3), mieco_auto = function (m) m)
  expect_identical(m[c('fn', 'arg', 'value')], list(fn = 'splsda_tune', arg = 'n_folds', value = 2L))
  expect_identical(conditionMessage(m), 'n_folds = 2: the smallest group has 2 samples.')
  expect_message(t2 <- splsda_tune(X[1:8, ], g2, n_features = 1:2, n_repeats = 3), class = 'mieco_auto')
  t3 <- splsda_tune(X[1:8, ], g2, n_features = 1:2, n_repeats = 3, n_folds = 2)
  attr(t2, '.mieco') <- attr(t3, '.mieco') <- NULL
  expect_identical(t2, t3)
  expect_warning(splsda_tune(X, g, folds = c(NA, rep(1:2, length.out = 29))), class = 'mieco_na_dropped')
  expect_error(splsda_tune(X, 'g', data.frame(g = g, f = 1)[1:2, ]), 'rows')
  expect_error(splsda_tune(X, 'g', list(g = g), folds = 'g'),      '`data` must be a data.frame')



  # Edge cases of splsda(). ====

  m <- m4

  # Two samples: one component.
  o <- splsda(m[1:2, ], c('a', 'b'), n_features = 1, n_axes = 3, cpus = 1)
  expect_identical(dim(o), c(2L, 1L))

  # More components than the table can fit: fewer, with a warning.
  dup <- cbind(x = m[, 'x'], x2 = m[, 'x'] * 2)
  expect_warning(o <- splsda(dup, c('a', 'a', 'b', 'b'), n_features = 1, n_axes = 3, cpus = 1), 'only 1 of the first 2 components')
  expect_identical(ncol(o), 1L)

  # Unnamed input: features by position.
  o <- splsda(unname(m), c('a', 'b', 'a', 'b'), n_features = 2, cpus = 1)
  expect_true(is.integer(attr(o, 'selected')[[1]]))
  expect_null(names(attr(o, 'center')))
  expect_identical(colnames(predict(o, unname(m), type = 'scores')), colnames(o))

  # Every feature constant: no components.
  expect_warning(o <- splsda(matrix(3, 4, 2), c('a', 'b', 'a', 'b'), cpus = 1), 'only 0 of the first 2')
  expect_identical(dim(o), c(4L, 0L))
  expect_identical(unname(attr(o, 'scale')), c(0, 0))

  # Constant features: never selected, weight 0.
  cs2 <- cs; cs2$counts <- cbind(cs$counts, Const = 3)
  o <- splsda(cs2$counts, cs2$groups, n_features = 31, n_axes = 2, cpus = 1)
  expect_identical(unname(attr(o, 'weights')['Const', ]), c(0, 0))
  expect_false('Const' %in% unlist(attr(o, 'selected')))



  # Invalid input to splsda(). ====

  g4 <- c('a', 'b', 'a', 'b')
  expect_error(splsda(m, rep('a', 4)),                      'at least two different values')
  expect_error(splsda(m, g4, n_features = 0),               '`n_features` must be whole numbers')
  expect_error(splsda(m, g4, n_features = 1.5),             '`n_features` must be whole numbers')
  expect_error(splsda(m, g4, n_features = 'a'),             '`n_features` must be whole numbers')
  expect_error(splsda(m, g4, scale = NA),                   '`scale` must be TRUE or FALSE')
  expect_error(splsda(m, g4, max_iters = 0),                '`max_iters` must be a whole number')
  expect_error(splsda(m, g4, tol = -1),                     '`tol` must be a number greater than 0')
  expect_error(splsda(m, g4, n_axes = 0),                   '`n_axes` must be a whole number')
  expect_error(splsda(m, g4, cpus = 0),                     'cpus')

#})
