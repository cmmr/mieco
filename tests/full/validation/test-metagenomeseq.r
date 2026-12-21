# (Validation tier. The build tier's tests/full/build/test-metagenomeseq.r has the rest.)

#test_that("metagenomeseq", {

  # metagenomeseq() and metagenomeseq_zig(): metagenomeSeq 1.56.0 with
  # limma 4.0.0 (fitFDistUnequalDF1() for unequal df) and glmnet 5.2 (data-raw/expected/
  # metagenomeseq.r) on the cases described there.

  ref <- readRDS(file.path('..', 'expected', 'metagenomeseq.rds'))
  md  <- mieco:::metagenomeseq_details

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b)) return (Inf)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(is.infinite(a), is.infinite(b))) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  # fitZig() and MRcoefs().
  check_zig <- function (r, R, tol = 1e-10, lab = '') {
    f <- r$fit; o <- r$result; eb <- r$eb
    K <- ncol(R$t)
    byk <- function (v) matrix(v, ncol = K, byrow = TRUE)
    expect_true(maxrel(f$coef, R$coef) < tol, info = lab)
    expect_true(maxrel(f$stdev_unscaled, R$sdu) < tol, info = lab)
    expect_true(maxrel(f$sigma, R$sigma) < tol, info = lab)
    expect_true(maxrel(f$df, R$df) < tol, info = lab)
    expect_true(maxrel(f$amean, R$amean) < tol, info = lab)
    expect_identical(as.logical(f$active), R$active, info = lab)
    expect_true(maxrel(f$zero_coef, R$zero_coef) < tol, info = lab)
    expect_true(maxrel(eb$df_prior, R$df_prior) < tol, info = lab)
    expect_true(maxrel(eb$var_prior, R$s2_prior) < tol, info = lab)
    expect_true(maxrel(byk(o$t), R$t) < tol, info = lab)
    expect_true(maxrel(byk(o$p_value), R$p_value) < tol, info = lab)
    expect_true(maxrel(byk(o$p_adjusted), R$p_adjusted) < tol, info = lab)
    expect_true(maxrel(f$n_effective, R$n_effective) < tol, info = lab)
    expect_identical(o$reject, as.vector(t(!is.na(R$p_adjusted) & R$p_adjusted <= 0.05)), info = lab)
    if (!is.null(R[['z']])) expect_true(maxrel(f$z, R[['z']]) < 1e-12, info = lab)
    if (!is.null(R$norm_factors) && !is.null(attr(o, 'norm_factors')))
      expect_true(maxrel(attr(o, 'norm_factors'), R$norm_factors) < 1e-14, info = lab)   # long double sums
  }


  # -----------------------------------------------------------------------
  # fitFeatureModel().
  # -----------------------------------------------------------------------

  B <- ref$b
  mode_of <- function (x) .Call(mieco:::C_mgs_density_mode, as.double(x))
  set.seed(3)
  for (x in list(stats::rexp(200), stats::rnorm(50), c(1, 1, 1, 1), c(0, 0, 0), c(2, 2, 2, 5), c(Inf, NaN, stats::rexp(30)))) {
    d  <- stats::density(x[is.finite(x)])
    mo <- mode_of(x)
    expect_true(abs(mo[2] - d$bw) <= 1e-14 * d$bw)
    expect_true(any(abs(d$x - mo[1]) <= 1e-12 * max(1, abs(mo[1]))))   # on R's grid
  }
  d  <- stats::density(xx <- stats::rexp(200))


  # -----------------------------------------------------------------------
  # fitZig().
  # -----------------------------------------------------------------------

  for (k in 1:3) {
    zk <- md(B$x[, 1:60], groups = B$groups, max_iters = k, zig = TRUE, cpus = 1L)
    expect_identical(zk$fit$n_iters, k)
    check_zig(zk, ref$e[[paste0('it', k)]], lab = paste('iteration', k))
  }

  # A feature with no zeros is an ordinary least squares fit (z = 0).
  set.seed(2)
  xz <- matrix(stats::rpois(16 * 30, 20), 16, 30)
  xz[sample(length(xz), 150)] <- 0L
  xz[, 1] <- stats::rpois(16, 50) + 1L
  xz[1, ] <- xz[1, ] + 1L                          # a sample with no zeros


  # -----------------------------------------------------------------------
  # Threads, input types, da_test().
  # -----------------------------------------------------------------------
  set.seed(9)
  xt <- matrix(stats::rnbinom(30 * 160, mu = rep(exp(stats::runif(160, 0, 4)), each = 30), size = 0.5), 30, 160)
  colnames(xt) <- paste0('t', 1:160)
  rownames(xt) <- paste0('s', 1:30)
  gt <- rep(c('u', 'v', 'w'), each = 10)
  for (zig in c(FALSE, TRUE)) {
    run <- function (x, cpus, margin = 1L) suppressWarnings(
      if (zig) metagenomeseq_zig(x, groups = gt, margin = margin, cpus = cpus) else
               metagenomeseq(x, gt, contrast = c('w', 'u'), margin = margin, cpus = cpus) )
    r1 <- run(xt, 1L)
    expect_identical(run(xt, 2L), r1)
    expect_identical(run(xt, 4L), r1)
    expect_identical(no_mieco(run(t(xt), 2L, margin = 2L)), no_mieco(r1))
    if (requireNamespace('Matrix', quietly = TRUE))
      expect_identical(run(Matrix::Matrix(xt, sparse = TRUE), 2L), r1)
    if (requireNamespace('slam', quietly = TRUE))
      expect_identical(run(slam::as.simple_triplet_matrix(xt), 2L), r1)
  }

#})
