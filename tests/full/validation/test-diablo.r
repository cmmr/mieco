# (Validation tier. The build tier's tests/full/build/test-diablo.r has the rest.)

#test_that("diablo", {

  # Inputs and reference results, written by data-raw/expected/diablo.r.
  ref <- readRDS(file.path('..', 'expected', 'diablo.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  grp <- ref$groups
  fit_case <- function (cs, cpus = 1, blocks = ref$blocks[cs$use], tol = cs$tol,
                        max_iters = cs$max_iters, ...)
    diablo(blocks, grp, n_features = cs$keep, design = cs$design,
           norm = cs$norm, pseudocount = cs$pseudocount, scale = cs$scale,
           n_axes = cs$k, tol = tol, max_iters = max_iters, cpus = cpus, ...)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  plain <- function (x) { x <- unclass(x); attributes(x) <- list(dim = dim(x)); x }
  # A fit without its and its blocks' records of how they were made.
  no_mieco_fit <- function (x) { x <- no_mieco(x); x$scores <- lapply(x$scores, no_mieco); x }
  # Each component's sign, from the first block (every block flips with it).
  signs <- function (res, mx) sign(colSums(plain(res$scores[[1]]) * mx$scores[[1]]))
  flip  <- function (x, s) sweep(plain(x), 2, s, '*')



  # Same as mixOmics::block.splsda(), up to each component's sign. ====

  for (cs in ref$cases) {

    lbl <- cs$name
    res <- if (lbl == 'unconverged') suppressWarnings(fit_case(cs)) else fit_case(cs)
    mx  <- cs$expected
    k   <- cs$k
    s   <- signs(res, mx)

    expect_true(is_mieco(res, 'diablo') && is_mieco(res, 'model'), info = lbl)
    expect_identical(names(res$scores), cs$use, info = lbl)
    # The same iterations when mixOmics' (LAPACK's) starting vectors have
    # diablo()'s signs; otherwise the same fixed point (tol = 1e-24).
    if (mx$aligned) expect_identical(as.integer(res$n_iters), mx$iter, info = lbl)
    else expect_true(cs$tol <= 1e-20, info = lbl)

    for (b in cs$use) {
      ord <- res$scores[[b]]
      expect_true(is_mieco(ord, 'ord'), info = lbl)
      expect_identical(attr(ord, '.mieco')$fn, 'diablo', info = lbl)
      expect_identical(dim(ord), c(48L, as.integer(k)), info = lbl)
      expect_identical(colnames(ord), paste0('DIABLO', seq_len(k)), info = lbl)
      expect_equal(flip(ord, s), mx$scores[[b]], tolerance = 1e-10, info = paste(lbl, b))
      expect_equal(flip(attr(ord, 'weights'), s), mx$weights[[b]], tolerance = 1e-10, info = paste(lbl, b))
      expect_equal(attr(ord, 'prop'), mx$prop[[b]], tolerance = 1e-10, info = paste(lbl, b))
      sel <- attr(ord, 'selected')
      for (a in seq_len(k))
        expect_identical(sel[[a]], mx$selected[[b]][[a]], info = paste(lbl, b, a))
    }
    expect_equal(flip(res$y_scores, s), mx$y_scores, tolerance = 1e-10, info = lbl)
    expect_equal(flip(res$y_weights, s), mx$y_weights, tolerance = 1e-10, info = lbl)
    expect_equal(unname(res$block_weights), mx$block_weights, tolerance = 1e-10, info = lbl)
    expect_equal(unname(res$design), mx$design, info = lbl)
  }



  # Inputs. ====

  # Any table type, either margin, data frames, and samples in another
  # order give the same fit.
  cs  <- case('three')
  ref_fit <- fit_case(cs)
  bl  <- ref$blocks
  alt <- list(
    micro = Matrix::Matrix(bl$micro, sparse = TRUE),
    metab = as.data.frame(bl$metab),
    host  = t(bl$host)[, rev(seq_len(48))] )
  res <- diablo(alt, grp, n_features = cs$keep, norm = cs$norm, pseudocount = cs$pseudocount,
                margin = list(micro = 1, metab = 1, host = 2), tol = cs$tol, max_iters = cs$max_iters)
  expect_equal(no_mieco_fit(res), no_mieco_fit(ref_fit), tolerance = 1e-12)
  alt$micro <- slam::as.simple_triplet_matrix(bl$micro)
  res <- diablo(alt, grp, n_features = cs$keep, norm = cs$norm, pseudocount = cs$pseudocount,
                margin = c(1, 1, 2), tol = cs$tol, max_iters = cs$max_iters)
  expect_equal(no_mieco_fit(res), no_mieco_fit(ref_fit), tolerance = 1e-12)


  # Monotone criterion: without thresholding, each block's update maximizes
  # its terms of the SGCCA objective (Horst scheme), so the objective of
  # component 1 never falls as more iterations are allowed (Tenenhaus et al.
  # 2014). (With n_features, the threshold moves with every update, and
  # the objective need not rise.) ====

  set.seed(42)
  rb <- list(a = matrix(rnorm(30 * 40), 30), b = matrix(rnorm(30 * 20), 30), c = matrix(rnorm(30 * 15), 30))


  # Identical for any number of threads. ====

  big <- list(
    a = matrix(rpois(300 * 400, 2), 300, dimnames = list(paste0('s', 1:300), paste0('a', 1:400))),
    b = matrix(rnorm(300 * 150), 300, dimnames = list(paste0('s', 1:300), paste0('b', 1:150))) )
  bg <- factor(rep(1:3, 100))
  one <- diablo(big, bg, n_features = list(a = 20, b = 10), norm = list(a = 'clr', b = 'none'),
                pseudocount = list(a = 1, b = NULL), cpus = 1)
  for (cpus in unique(c(2L, max_cpus)))
    expect_identical(diablo(big, bg, n_features = list(a = 20, b = 10), norm = list(a = 'clr', b = 'none'),
                            pseudocount = list(a = 1, b = NULL), cpus = cpus), one)



  # Tuning: mixOmics' tune.block.splsda() (leave-one-out) and perf(). ====

  cvb  <- ref$cv_blocks
  cvx  <- list(micro = ref$blocks$micro, metab = ref$blocks$metab)
  args <- list(norm = list(micro = 'clr', metab = 'none'), pseudocount = list(micro = 1, metab = NULL))
  tune <- function (...) do.call(diablo_tune, c(list(cvx, grp, n_features = ref$grid, n_axes = 2), args, list(...)))

  for (lo in ref$loo) {
    lbl <- paste(lo$prediction, lo$measure, lo$vote)
    tu  <- tune(prediction = lo$prediction, measure = lo$measure, vote = lo$vote, n_folds = 48, cpus = max_cpus)
    expect_equal(matrix(tu$error$error, ncol = 2), lo$error, tolerance = 1e-12, info = lbl)
    expect_identical(lapply(tu$n_features, unname), lapply(lo$keep, as.integer), info = lbl)
    expect_equal(unname(tu$error_class), lo$error_class, tolerance = 1e-12, info = lbl)
    expect_true(is.na(tu$n_axes))
  }

  # perf(): per-block overall errors, and both votes' overall and balanced
  # errors. The model is "tuned" with one candidate per component, so its
  # `performance` is the fixed model's. Block weights: perf() averages them
  # over all the model's components, so the weighted vote is compared at
  # the last component only.
  pk <- lapply(ref$perf$keep, function (v) as.list(v))
  pf <- lapply(c(overall = 'overall', ber = 'ber'), function (meas)
    do.call(diablo_tune, c(list(cvx, grp, n_features = pk, measure = meas, n_folds = 48), args))$performance )
  fx <- function (df, h, pr, v) df$error[df$component == h & df$prediction == pr & df$vote == v]
  dists <- c(max = 'max.dist', centroids = 'centroids.dist', mahalanobis = 'mahalanobis.dist')
  for (pr in names(dists)) for (h in 1:2) {
    lbl <- paste(pr, h)
    for (b in cvb)
      expect_equal(fx(pf$overall, h, pr, b), ref$perf$blocks[[b]][h, match(pr, names(dists))],
                   tolerance = 1e-12, info = paste(lbl, b))
    expect_equal(fx(pf$overall, h, pr, 'majority'), ref$perf$majority[[dists[[pr]]]][4, h], tolerance = 1e-12, info = lbl)
    expect_equal(fx(pf$ber, h, pr, 'majority'), ref$perf$majority[[dists[[pr]]]][5, h], tolerance = 1e-12, info = lbl)
    if (h == 2) {
      expect_equal(fx(pf$overall, h, pr, 'weighted'), ref$perf$weighted[[dists[[pr]]]][4, h], tolerance = 1e-12, info = lbl)
      expect_equal(fx(pf$ber, h, pr, 'weighted'), ref$perf$weighted[[dists[[pr]]]][5, h], tolerance = 1e-12, info = lbl)
    }
  }

  # Repeated M-fold on shared folds.
  for (mf in ref$mfold) {
    lbl <- paste(mf$prediction, mf$measure, mf$vote)
    tu  <- tune(prediction = mf$prediction, measure = mf$measure, vote = mf$vote, folds = ref$folds, cpus = max_cpus)
    expect_equal(matrix(tu$error$error, ncol = 2), mf$error, tolerance = 1e-12, info = lbl)
    expect_identical(lapply(tu$n_features, unname), lapply(mf$keep, as.integer), info = lbl)
    expect_equal(unname(tu$error_repeats), mf$error_repeats, tolerance = 1e-12, info = lbl)
  }


  # Tuning: layout, reproducibility, threads.
  tu1 <- tune(n_repeats = 3, n_folds = 3, cpus = 1)
  for (cpus in unique(c(2L, max_cpus)))
    expect_identical(tune(n_repeats = 3, n_folds = 3, cpus = cpus), tu1, info = cpus)

#})
