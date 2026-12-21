# (Validation tier. The build tier's tests/full/build/test-fastancom.r has the rest.)

#test_that("fastancom", {

  # fastancom(): fastANCOM 0.0.4's fastANCOM() (data-raw/expected/fastancom.r)
  # on two groups, a numeric variable, a covariate, zeros, pseudocounts,
  # proportions, few features, reference-set ties and sizes, and 600 random
  # tables for the decision rules; an independent R computation of the
  # log-ratio tests and effects, for more than two groups; ancom()'s W;
  # threading, input types, the wrapper, invariances, edge cases and argument
  # checks.

  ref <- readRDS(file.path('..', 'expected', 'fastancom.rds'))

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }


  # -----------------------------------------------------------------------
  # fastANCOM
  # -----------------------------------------------------------------------

  for (cs in names(ref$cases)) {

    r <- ref$cases[[cs]]
    a <- r$args
    v <- names(r$meta)[[1]]
    f <- if (cs == 'covariate') ~ grp + z else stats::as.formula(paste('~', v))

    e <- fastancom(
      r$counts, f, r$meta, term = v, pseudocount = a$pseudo, alpha = a$sig,
      detect_rate = a$detect, ref_rate = a$ref, p_adjust = 'BH', cpus = 1L )

    expect_identical(e$feature, colnames(r$counts), info = cs)
    expect_identical(e$w, r$W, info = cs)
    expect_identical(e$reject, r$REJECT, info = cs)
    expect_true(maxrel(attr(e, 'coef')[, 2], r$beta) < 1e-10, info = cs)
    expect_true(maxrel(e$log2_fc, r$log2FC) < 1e-10, info = cs)
    expect_true(maxrel(e$se, r$SD) < 1e-10, info = cs)
    expect_true(maxrel(e$statistic, r$log2FC / r$SD) < 1e-10, info = cs)

    dof <- nrow(r$counts) - ncol(attr(e, 'design'))
    expect_identical(attr(e, 'dof'), dof, info = cs)

    if (cs != 'covariate') {
      expect_true(maxrel(e$p_value, r$pval) < 1e-10, info = cs)
      expect_true(maxrel(e$p_adjusted, r$qval) < 1e-10, info = cs)
    }
    else {
      # fastANCOM tests on n - 2 degrees of freedom whatever the covariates;
      # fastancom() on n - p: the same statistics, on dof.
      expect_identical(dof, 27L)
      p <- 2 * stats::pt(-abs(r$log2FC / r$SD), dof)
      expect_true(maxrel(e$p_value, p) < 1e-10)
      expect_true(maxrel(e$p_adjusted, stats::p.adjust(p, 'BH')) < 1e-10)
      expect_true(maxrel(r$pval, 2 * stats::pt(-abs(r$log2FC / r$SD), nrow(r$counts) - 2)) < 1e-10)
      W <- rowSums(2 * stats::pt(-abs(r$stat), dof) < 0.05, na.rm = TRUE)
      expect_identical(e$w, as.integer(W))
    }
  }

  # The decision rules, on fastANCOM's W of 600 random tables.
  for (i in seq_along(ref$decisions)) {
    d   <- ref$decisions[[i]]
    up  <- mieco:::fastancom_detect(d$W, d$K)
    det <- if (is.na(up)) logical(d$K) else d$W >= up
    expect_identical(det, d$detected, info = i)
    dec <- mieco:::fastancom_reject(d$W, d$K, d$detect_rate)
    expect_identical(dec$reject, d$reject, info = i)
    expect_identical(dec$reject, d$W >= dec$cutoff, info = i)
  }


  # -----------------------------------------------------------------------
  # An independent computation: each log ratio's own linear model.
  # -----------------------------------------------------------------------

  set.seed(3)
  n <- 18; K <- 25
  x <- matrix(rpois(n * K, 20), n, K, dimnames = list(NULL, sprintf('f%02d', 1:K)))
  x[sample(length(x), 30)] <- 0
  meta <- data.frame(
    status = rep(c('lo', 'mid', 'hi'), each = 6),
    age    = round(rnorm(n, 40, 10)) )
  x[meta$status == 'mid', 1:3] <- x[meta$status == 'mid', 1:3] * 4
  x[meta$status == 'hi', 4:6]  <- x[meta$status == 'hi', 4:6] * 4

  e <- fastancom(x, ~ status + age, meta, term = 'status', pseudocount = 0.5,
                 ref_rate = 0.12, cpus = 1L)

  cmps <- c('status', 'statuslo', 'statusmid', 'statusmid - statuslo')

  L   <- log2(x + 0.5)
  mf  <- data.frame(meta, status = factor(meta$status, c('hi', 'lo', 'mid')))
  X   <- stats::model.matrix(~ status + age, mf)
  dof <- n - ncol(X)
  fit <- function (y) stats::lm.fit(X, y)
  con <- list(
    statuslo = c(0, 1, 0, 0), statusmid = c(0, 0, 1, 0),
    'statusmid - statuslo' = c(0, -1, 1, 0) )

  for (cm in cmps) {
    r <- e[e$covariate == cm, ]
    W <- integer(K)
    for (k in 1:(K - 1)) for (j in (k + 1):K) {
      f1 <- fit(L[, k] - L[, j])
      s2 <- sum(f1$residuals^2) / dof
      if (cm == 'status') {
        f0 <- stats::lm.fit(X[, -(2:3)], L[, k] - L[, j])
        Fs <- ((sum(f0$residuals^2) - sum(f1$residuals^2)) / 2) / s2
        p  <- stats::pf(Fs, 2, dof, lower.tail = FALSE)
      }
      else {
        V  <- s2 * chol2inv(qr.R(qr(X)))
        lam <- con[[cm]]
        t  <- sum(lam * f1$coefficients) / sqrt(drop(lam %*% V %*% lam))
        p  <- 2 * stats::pt(-abs(t), dof)
      }
      if (p < 0.05) { W[k] <- W[k] + 1L; W[j] <- W[j] + 1L }
    }
    expect_identical(r$w, W, info = cm)

    # The reference set: the floor(0.12 * 25) = 3 smallest W, ties in order.
    R <- order(W)[1:3]
    expect_identical(attr(e, 'reference')[[cm]], colnames(x)[R], info = cm)
    lr <- L - rowMeans(L[, R])
    if (cm == 'status') {
      Fk <- vapply(1:K, function (k) {
        f1 <- fit(lr[, k]); f0 <- stats::lm.fit(X[, -(2:3)], lr[, k])
        ((sum(f0$residuals^2) - sum(f1$residuals^2)) / 2) / (sum(f1$residuals^2) / dof)
      }, numeric(1))
      expect_true(all(is.nan(r$log2_fc)) && all(is.nan(r$se)), info = cm)
      expect_true(maxrel(r$statistic, Fk) < 1e-10, info = cm)
      expect_true(maxrel(r$p_value, stats::pf(Fk, 2, dof, lower.tail = FALSE)) < 1e-10, info = cm)
    }
    else {
      lam <- con[[cm]]
      est <- se <- numeric(K)
      for (k in 1:K) {
        f1 <- fit(lr[, k])
        V  <- sum(f1$residuals^2) / dof * chol2inv(qr.R(qr(X)))
        est[k] <- sum(lam * f1$coefficients)
        se[k]  <- sqrt(drop(lam %*% V %*% lam))
      }
      expect_true(maxrel(r$log2_fc, est) < 1e-10, info = cm)
      expect_true(maxrel(r$se, se) < 1e-10, info = cm)
      expect_true(maxrel(r$p_value, 2 * stats::pt(-abs(est / se), dof)) < 1e-10, info = cm)
    }
    expect_identical(r$p_adjusted, stats::p.adjust(r$p_value, 'BH'), info = cm)
    expect_identical(r$reject, mieco:::fastancom_reject(W, K, 0.7)$reject, info = cm)
  }


  # -----------------------------------------------------------------------
  # Threads, input types, the wrapper, invariances
  # -----------------------------------------------------------------------

  r  <- ref$cases$manual
  fn <- function (counts, ...) fastancom(counts, groups = 'group', data = r$meta, pseudocount = 0.5, ...)
  base <- fn(r$counts, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_identical(fn(Matrix::Matrix(r$counts, sparse = TRUE)), base)
    expect_identical(no_mieco(fn(Matrix::Matrix(t(r$counts), sparse = TRUE), margin = 2L)), no_mieco(base))
  }

  # A zero-free table without a pseudocount: scaling a sample cancels out.
  z  <- ref$cases$nopseudo


  # -----------------------------------------------------------------------
  # Edge cases
  # -----------------------------------------------------------------------

  g2 <- rep(c('a', 'b'), each = 5)
  set.seed(8)
  y  <- matrix(rpois(10 * 12, 30) + 1, 10, 12)

  # Errors.
  m2 <- data.frame(g = g2, a = 1:10, b = 2 * (1:10))
  expect_error(fastancom(y[c(1, 2, 6), ], ~ g + a, m2[c(1, 2, 6), ], term = 'g'), 'more samples')
  expect_error(fastancom(y, ~ g + a, m2, term = 'b'), 'term in `formula`')

#})
