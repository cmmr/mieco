# (Validation tier. The build tier's tests/full/build/test-spiec_easi.r has the rest.)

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


  # The node-wise lasso against scikit-learn's Lasso(fit_intercept = FALSE)
  # on the standardized clr data.
  S <- ref$cors$d20
  for (l in ref$lasso) {
    got <- t(vapply(1:20, function (i) {
      o <- setdiff(1:20, i)
      w <- .Call(C_se_lasso_gram, S[o, o], S[o, i], 1, l$alpha, 100000L, 1e-14)
      expect_identical(w[20], 1)
      append(w[1:19], 0, after = i - 1L)
    }, numeric(20)))
    expect_true(maxabs(got, l$coef) <= 1e-10, info = l$alpha)
  }


  #--------------------------------------------------------------------
  # Against SpiecEasi, given pulsar's subsamples. huge's solvers and
  # scikit-learn's stop at different tolerances, so mieco runs at a tight
  # one here.
  #--------------------------------------------------------------------
  for (r in ref$spieceasi) {

    x    <- ref$tables[[r$table]]
    D    <- ncol(x)
    info <- paste(r$table, r$method, r$sym)

    # The lambda path.
    fn <- if (r$method == 'mb') spiec_easi_mb else spiec_easi_glasso
    lp <- attr(suppressWarnings(fn(x, n_subsamples = 2L, cpus = 2L)), 'lambda')
    expect_true(maxabs(lp, r$lambda) <= 1e-12 * r$lambda[1], info = info)

    # StARS: the same selection and (where the problem is well posed: p < n,
    # or the top of the path) the same edge counts, but for pairs at the
    # solvers' tolerance; the instability, to the same. With p > n, only
    # the top of the path is fitted: each lambda's fit depends only on the
    # ones before it.
    wp  <- if (r$table == 'd20') seq_along(r$lambda) else 1:7
    d <- suppressWarnings(spiec_easi_details(
      x, r$method, rule = r$sym, lambda = r$lambda[seq_len(min(max(wp) + 1L, 20L))],
      subsamples = r$subsamples, tol = 1e-8, max_iters = 1000L, cpus = 2L ))
    cnt <- round(d$frequencies * 20)[, wp]
    expect_true(sum(cnt != r$counts[, wp]) <= 6L, info = info)
    expect_true(max(abs(cnt - r$counts[, wp])) <= 1L, info = info)
    expect_true(maxabs(d$instability[wp], r$summary[wp]) <= 1e-3, info = info)
    expect_identical(d$selected, as.integer(r$selected), info = info)

    # The full data's edges along the well-posed path. At the largest lambda,
    # huge reports the pair at exactly lambda_max with a weight of 1e-16.
    for (k in setdiff(wp, 1L)) {
      Q <- d$path[, , k]
      A <- if (r$method == 'glasso') Q != 0
           else if (r$sym == 'or') Q != 0 | t(Q) != 0
           else Q != 0 & t(Q) != 0
      expect_identical(A[low(D)], r$edges[, k], info = paste(info, k))
    }

    # The estimates (precision, or coefficients) at the selected lambda and
    # the next, and the result's weights.
    for (i in which(r$at <= r$selected + 1L)) {
      k <- r$at[i]
      expect_true(maxabs(d$path[, , k], r$est[[i]]) <= 1e-4 * max(abs(r$est[[i]])), info = paste(info, k))
    }
    expect_identical(plain(d$result) != 0, r$refit, info = info)
    expect_true(maxabs(plain(d$result), r$weights) <= 1e-5, info = info)
    expect_equal(attr(d$result, 'lambda_selected'), r$lambda[r$selected], tolerance = 1e-12)
  }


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
  pdf(NULL)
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


  #--------------------------------------------------------------------
  # StARS stops at the first lambda above the cap: the same selection and
  # weights as along the whole path. By rounds, with or without each
  # subsample's correlations kept, or each subsample's whole path (when the
  # saved states would need too much memory): the same results.
  #--------------------------------------------------------------------
  for (m in c('mb', 'glasso')) {
    fn   <- if (m == 'mb') spiec_easi_mb else spiec_easi_glasso
    r    <- fn(counts, cpus = 2L)
    full <- spiec_easi_details(counts, m, cpus = 2L)
    inst <- attr(r, 'instability')
    kx   <- which(inst > 0.05)[1]
    expect_true(!is.na(kx) && kx < 20L, info = m)
    expect_true(all(is.na(inst[-seq_len(kx)])), info = m)
    expect_identical(inst[seq_len(kx)], full$instability[seq_len(kx)], info = m)
    expect_identical(plain(r), plain(full$result), info = m)
    expect_identical(attr(r, 'stability'), attr(full$result, 'stability'), info = m)
    bytes <- 20 * 12^2 * 8
    for (sb in c(bytes, 0)) {
      d <- spiec_easi_details(counts, m, cpus = 2L, details = FALSE, state_bytes = sb)
      expect_identical(no_mieco(d), no_mieco(r), info = paste(m, sb))
      d <- spiec_easi_details(counts, m, cpus = 2L, state_bytes = sb)
      expect_identical(d$frequencies, full$frequencies, info = paste(m, sb))
      expect_identical(d$subsamples, full$subsamples, info = paste(m, sb))
    }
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
  d <- suppressWarnings(spiec_easi_details(x60, 'glasso', n_subsamples = 4L, cpus = 2L))
  expect_true(d$n_fit < 20L)
  expect_true(all(is.na(d$instability[-seq_len(d$n_fit)])))
  expect_true(d$selected <= d$n_fit)
  pdf(NULL)
  expect_true(is_mieco(plot(d$result, type = 'curve'), 'dist'))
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
  expect_error(spiec_easi_mb(counts, rule = 'xor'), "'arg' should be one of")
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
