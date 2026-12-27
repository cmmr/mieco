# (Build tier. The validation tier's tests/full/validation/test-spiec_easi.r has the rest.)

#test_that("spiec_easi", {

  # spiec_easi_mb() and spiec_easi_glasso(): the solvers against
  # scikit-learn 1.9.1 (data-raw/expected/spiec_easi.py), the pipeline and
  # StARS against SpiecEasi 1.1.2 (GPL; its outputs only, with pulsar's
  # subsamples recorded: data-raw/expected/spiec_easi_refs.r), optimality
  # conditions, the StARS rule, threading, input types and argument checks.

  ref    <- readRDS(file.path('..', 'expected', 'spiec_easi.rds'))
  plain  <- function (d) as.vector(unclass(d))
  maxabs <- function (a, b) max(abs(a - b))
  low    <- function (D) lower.tri(diag(D))


  #--------------------------------------------------------------------
  # The graphical lasso against scikit-learn's graphical_lasso() (no
  # penalty on the diagonal), iteration for iteration: same tolerances and
  # iteration caps.
  #--------------------------------------------------------------------
  for (g in ref$glasso) {
    S    <- ref$cors[[g$table]]
    got  <- .Call(C_se_glasso, S, g$alpha, 0L, g$max_iter, g$tol, g$tol, NULL)
    info <- paste(g$table, g$alpha, g$tol)
    expect_identical(got[[3]], 0L, info = info)
    # scikit-learn's run at alpha = 0.3, tol = 1e-4 on d20 doesn't converge:
    # it cycles for 100 iterations, which accumulates rounding.
    tl <- if (g$n_iter == g$max_iter) 1e-6 else 1e-10
    expect_identical(got[[4]], as.integer(g$n_iter == g$max_iter), info = info)
    expect_true(maxabs(got[[2]], g$prec) <= tl * max(abs(g$prec)), info = info)
    if (!is.null(g$cov))
      expect_true(maxabs(got[[1]], g$cov) <= tl * max(abs(g$cov)), info = info)
  }

  # lambda = 0: the inverse of S (n > D). A clr correlation matrix is
  # singular (the clr sums to 0), so this takes another one.
  S0  <- cor(matrix(sin(1:400) + cos((1:400)^2), 50, 8))
  got <- .Call(C_se_glasso, S0, 0, 1L, 100L, 1e-4, 1e-4, NULL)
  expect_identical(got[[3]], 0L)
  expect_true(maxabs(got[[2]], solve(S0)) <= 1e-10 * max(abs(solve(S0))))

  # A singular S at lambda = 0 fails: 45 features of 40 samples.
  expect_identical(.Call(C_se_glasso, ref$cors$d45, 0, 1L, 100L, 1e-4, 1e-4, NULL)[[3]], 1L)


  #--------------------------------------------------------------------
  # Optimality (KKT) at every lambda of a path, on the full data.
  #--------------------------------------------------------------------
  x <- ref$tables$d20
  expect_warning(
    r <- spiec_easi_glasso(x, lambda = c(2, 1.5), n_subsamples = 2L, cpus = 1L),
    'smallest lambda' )
  expect_true(all(r == 0))
  expect_identical(attr(r, 'stability'), rep(0, 190))


  #--------------------------------------------------------------------
  # The StARS rule.
  #--------------------------------------------------------------------
  expect_identical(stars_select(c(0, 0.01, 0.04, 0.06, 0.2), 0.05), 3L)
  expect_identical(stars_select(c(0, 0.01, 0.05, 0.06), 0.05), 3L)     # at the cap
  expect_identical(stars_select(c(0.1, 0.2, 0.3), 0.05), 1L)           # never under
  expect_identical(stars_select(c(0, 0.01, 0.02), 0.05), 3L)           # end of path
  # Monotonization: a dip after the cap is passed doesn't count.
  inst <- stars_instability(cbind(c(0, 0, 0), c(10, 0, 0), c(20, 20, 20)), 20, 3)
  expect_equal(inst$raw, c(0, 4 * 0.25 / 3, 0))
  expect_equal(inst$monotone, c(0, 1 / 3, 1 / 3))
  expect_identical(stars_select(c(0, 0.06, 0.06, 0.06), 0.05), 1L)


  #--------------------------------------------------------------------
  # The result.
  #--------------------------------------------------------------------
  set.seed(1)
  n <- 60; D <- 12
  basis <- matrix(rnorm(n * D), n, D)
  basis[, 2] <- basis[, 1] + rnorm(n, sd = 0.4)
  basis[, 4] <- -basis[, 3] + rnorm(n, sd = 0.4)
  counts <- matrix(
    rpois(n * D, exp(basis + 3)), n, D,
    dimnames = list(paste0('s', 1:n), paste0('f', 1:D)) )

  expect_identical(match_feature_assoc('glasso')$id, 'spiec_easi_glasso')
  expect_identical(match_feature_assoc('neighbourhood selection')$id, 'spiec_easi_mb')
  expect_identical(match_feature_assoc('spiec_easi_mb')$sparse, TRUE)
  expect_error(match_feature_assoc('spiec_easi'), 'matches multiple')
  pdf(NULL)
  expect_error(plot_curve(bray(counts)), 'cannot draw')
  dev.off()

  # rule = 'and' keeps a subset of 'or''s edges, given the same subsamples.
  ro <- suppressWarnings(spiec_easi_mb(counts, lambda = attr(spiec_easi_mb(counts, cpus = 2L), 'lambda')[6], cpus = 2L))
  ra <- suppressWarnings(spiec_easi_mb(counts, rule = 'and', lambda = attr(ro, 'lambda'), cpus = 2L))
  expect_true(all(ro[ra != 0] != 0))
  expect_true(sum(ra != 0) <= sum(ro != 0))

  # The weights of MB are SpiecEasi's symBeta(): (b_ij + b_ji) / 2.
  d <- suppressWarnings(spiec_easi_details(counts, 'mb', lambda = 0.1, n_subsamples = 2L, cpus = 1L))
  B <- d$path[, , 1]
  W <- (B + t(B)) / 2
  expect_equal(plain(d$result), W[low(D)])


  # The node-wise lasso on a Gram matrix (C_se_lasso_gram(), which the
  # validation tier compares with scikit-learn): with orthonormal columns,
  # soft thresholding.
  expect_equal(.Call(C_se_lasso_gram, diag(2), c(0.5, -0.05), 1, 0.1, 1000L, 1e-12), c(0.4, 0, 1))

  # StARS by whole paths (no memory for rounds: state_bytes = 0) gives
  # the counts of the rounds, on threads too.
  for (m in c('mb', 'glasso')) {
    d1 <- suppressWarnings(spiec_easi_details(counts, m, n_subsamples = 4L, n_lambdas = 4L, cpus = 2L))
    d0 <- suppressWarnings(spiec_easi_details(counts, m, n_subsamples = 4L, n_lambdas = 4L, cpus = 2L, state_bytes = 0))
    expect_identical(d0$frequencies, d1$frequencies, info = m)
    expect_identical(d0$instability, d1$instability, info = m)
  }


  #--------------------------------------------------------------------
  # Subsample sizes, and the recorded subsamples.
  #--------------------------------------------------------------------
  d <- spiec_easi_details(counts, 'mb', n_subsamples = 3L, cpus = 1L)
  expect_identical(dim(d$subsamples), c(48L, 3L))          # floor(0.8 * 60)
  expect_true(all(apply(d$subsamples, 2, function (s) !is.unsorted(s) && !anyDuplicated(s))))
  big <- counts[rep(1:60, 3), ]
  d <- suppressWarnings(spiec_easi_details(big, 'mb', n_subsamples = 2L, n_lambdas = 3L, cpus = 1L))
  expect_identical(nrow(d$subsamples), 134L)               # floor(10 * sqrt(180))
  d <- suppressWarnings(spiec_easi_details(counts, 'mb', n_subsamples = 2L, subsample_size = 30L, n_lambdas = 3L, cpus = 1L))
  expect_identical(nrow(d$subsamples), 30L)
  # Given subsamples are used as they are.
  s <- matrix(c(1:30, 31:60), 30)
  d <- suppressWarnings(spiec_easi_details(counts, 'glasso', subsamples = s, n_lambdas = 3L, cpus = 1L))
  expect_identical(d$subsamples, s)


  #--------------------------------------------------------------------
  # Warnings and edge cases.
  #--------------------------------------------------------------------

  # A feature with zero variance after the clr: an isolated node.
  cz <- counts * 1.0
  cz[, 12] <- exp(rowMeans(log(cz[, 1:11] + 1))) - 1
  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {
    expect_warning(r <- fn(cz, cpus = 1L), 'zero variance after the clr \\(f12\\) has no edges')
    expect_true(all(as.matrix(r)[12, ] == 0))
    expect_true(all(is.finite(r)))
  }
  # Two such features; unnamed features are numbered.
  cz2 <- counts * 1.0
  cz2[, 11] <- cz2[, 12] <- exp(rowMeans(log(cz2[, 1:10] + 1))) - 1
  expect_warning(spiec_easi_mb(cz2, cpus = 1L), '2 features with zero variance after the clr [(]f11, f12[)] have no edges')
  expect_warning(spiec_easi_mb(unname(cz), cpus = 1L), 'zero variance after the clr [(]12[)] has no edges')

  # The selection at the end of the path, or above the cap everywhere.
  expect_warning(
    spiec_easi_mb(counts, lambda_min_ratio = 0.9, n_lambdas = 3L, cpus = 1L),
    'smallest lambda of the path' )
  expect_warning(
    r <- spiec_easi_mb(counts, lambda = c(0.05, 0.01), max_instability = 1e-9, cpus = 1L),
    'above `max_instability`' )
  expect_identical(attr(r, 'lambda_selected'), 0.05)

  # The graphical lasso's failure with more features than samples.
  x60 <- ref$tables$d60
  expect_error(spiec_easi_glasso(x60, lambda = 0, cpus = 1L), 'graphical lasso failed at lambda = 0')
  pdf(NULL)
  dev.off()

  # Non-convergence at or above the selected lambda.
  warns <- function (expr) {
    w <- character()
    withCallingHandlers(expr, warning = function (e) {
      w <<- c(w, conditionMessage(e))
      invokeRestart('muffleWarning') })
    w
  }
  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {
    w <- warns(fn(counts, lambda = c(0.2, 0.05), max_instability = 1, max_iters = 1L, tol = 1e-12, cpus = 1L))
    expect_true(any(grepl('did not converge within `max_iters` \\(1\\)', w)))
  }

  # Minimal tables: 3 features, 4 samples.
  r <- suppressWarnings(spiec_easi_mb(counts[1:4, 1:3], cpus = 1L))
  expect_identical(attr(r, 'Size'), 3L)
  expect_true(all(is.finite(r)))
  r <- suppressWarnings(spiec_easi_glasso(counts[1:4, 1:3], cpus = 1L))
  expect_true(all(is.finite(r)))

  # Unnamed features.
  r <- spiec_easi_mb(unname(counts), cpus = 1L)
  expect_null(attr(r, 'Labels'))


  #--------------------------------------------------------------------
  # Argument checks.
  #--------------------------------------------------------------------
  expect_error(spiec_easi_mb(counts[, 1:2]), 'at least 3 features')
  expect_error(spiec_easi_mb(counts[1:3, ]), 'at least 4 samples')
  expect_error(spiec_easi_mb(counts, rule = 'xor'), "`rule` must be one of 'or', 'and'")
  expect_error(spiec_easi_mb(counts, n_lambdas = 0), '`n_lambdas` must be')
  expect_error(spiec_easi_mb(counts, lambda_min_ratio = 1), '`lambda_min_ratio` must be')
  expect_error(spiec_easi_mb(counts, lambda = c(0.1, 0.2)), '`lambda` must be')
  expect_error(spiec_easi_mb(counts, lambda = -1), '`lambda` must be')
  expect_error(spiec_easi_mb(counts, n_subsamples = 1), '`n_subsamples` must be')
  expect_error(spiec_easi_mb(counts, subsample_size = 60), 'smaller than the number of samples')
  expect_error(spiec_easi_mb(counts, subsample_size = 1), '`subsample_size` must be')
  expect_error(spiec_easi_mb(counts, max_instability = 0), '`max_instability` must be')
  expect_error(spiec_easi_mb(counts, max_instability = 1.5), '`max_instability` must be')
  expect_error(spiec_easi_mb(counts, max_iters = 0), '`max_iters` must be')
  expect_error(spiec_easi_mb(counts, tol = 0), '`tol` must be')
  expect_error(spiec_easi_mb(counts, pseudocount = -1), 'pseudocount')
  expect_error(spiec_easi_mb(counts, seed = 1.5), 'seed')
  expect_error(spiec_easi_mb(counts, clust = 'x'), '`clust` must be')
  expect_error(spiec_easi_glasso(-counts), 'negative')



  # -----------------------------------------------------------------------
  # The ends of the lambda path.
  # -----------------------------------------------------------------------

  # The neighbourhood lasso at lambda = 0: ordinary least squares.
  d20 <- ref$tables$d20
  r0  <- suppressWarnings(spiec_easi_mb(d20, lambda = c(0.1, 0), max_instability = 1, n_subsamples = 3L, cpus = 1L))
  expect_identical(attr(r0, 'lambda_selected'), 0)

  # The graphical lasso failing at the end of the path on every subsample:
  # StARS keeps the lambda before it, and says so.
  w <- warns(r <- spiec_easi_glasso(
    x60, lambda = c(0.9, 0.5, 0), n_subsamples = 3L, max_instability = 1, cpus = 1L ))
  expect_true(any(grepl('failed at lambda = 0 and below', w)))
  expect_identical(attr(r, 'lambda_selected'), 0.5)
  # The same by whole paths; with details, the failed lambdas' path is NA.
  d <- suppressWarnings(spiec_easi_details(x60, 'glasso', lambda = c(0.9, 0.5, 0), n_subsamples = 3L,
                                           max_instability = 1, cpus = 1L, state_bytes = 0))
  expect_identical(d$selected, 2L)
  expect_identical(d$n_fit, 2L)
  expect_true(all(is.na(d$path[, , 3])) && !anyNA(d$path[, , 1:2]))

  # The path starts at the largest correlation itself, where nothing is
  # linked; and of features that are the same, or in proportion, no lambda
  # makes an edge of a rounding error.
  like <- cbind(d20[, 1:8], a = d20[, 1], b = 3 * d20[, 2], c = d20[, 3])
  z    <- log(like + 1)
  top  <- max(abs(stats::cor(z - rowMeans(z)))[upper.tri(diag(11))])
  for (m in c('mb', 'glasso')) {
    d <- suppressWarnings(spiec_easi_details(like, m, n_subsamples = 3L, n_lambdas = 15L, max_instability = 1, cpus = 1L))
    expect_equal(d$lambda[1], top, tolerance = 1e-14)
    p <- apply(d$path, 3, function (x) x[upper.tri(x) | lower.tri(x)])
    expect_true(all(p[, 1] == 0))
    p <- p[!is.na(p)]
    expect_true(all(p == 0 | abs(p) > 1e-12))
  }

  # Features that don't vary: no edges, by either (the glasso's path was NaN).
  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {
    d <- suppressWarnings(fn(matrix(5, 12, 4), n_subsamples = 3L, cpus = 1L))
    expect_identical(as.vector(d), numeric(6))
    expect_identical(attr(d, 'lambda'), numeric(20))
  }

  # plot(type = 'curve') takes logs, and a title-less result.
  grDevices::pdf(NULL)
  expect_error(plot(r0, type = 'curve'), 'needs positive lambdas')
  r1 <- suppressWarnings(spiec_easi_mb(d20, n_subsamples = 3L, n_lambdas = 3L, cpus = 1L))
  attr(r1, '.mieco')$title <- NULL
  expect_true(is_mieco(plot(r1, type = 'curve'), 'dist'))
  # A single lambda; and its pairs, strictly non-zero.
  r2 <- suppressWarnings(spiec_easi_mb(counts, lambda = 0.1, n_subsamples = 3L, cpus = 1L))
  expect_true(is_mieco(plot(r2, type = 'curve'), 'dist'))
  expect_identical(attr(r2, '.mieco')$history[[1]]$args, list(lambda = 0.1, n_subsamples = 3L))
  grDevices::dev.off()
  expect_stdout(print(assoc_pairs(r2)), 'pairs with |r| > 0', fixed = TRUE)

#})
