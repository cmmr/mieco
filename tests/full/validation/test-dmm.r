# (Validation tier. The build tier's tests/full/build/test-dmm.r has the rest.)

#test_that("dmm", {

  # Threads compared for identical results.
  max_cpus <- 4L


  # The model in base R, independently of src/core/dmm.c: the negative log
  # posterior (with the multinomial coefficients and the prior's constants)
  # and the Laplace approximation, from the Dirichlet parameters `alpha`
  # (types x features), weights `w` and posteriors `z` (samples x types).
  dmm_nle <- function (X, alpha, w, eta = 0.1, nu = 0.1) {
    J  <- rowSums(X)
    ll <- sapply(seq_len(nrow(alpha)), function (k) {
      a <- alpha[k, ]
      A <- sum(a)
      lgamma(A) - lgamma(A + J) + rowSums(lgamma(sweep(X, 2, a, '+'))) - sum(lgamma(a)) })
    ll <- sweep(matrix(ll, nrow(X)), 2, log(w), '+')
    m  <- apply(ll, 1, max)
    lse <- m + log(rowSums(exp(ll - m)))
    mc <- lgamma(J + 1) - rowSums(lgamma(X + 1))
    prior <- sum(eta * log(nu) - lgamma(eta) + eta * log(alpha) - nu * alpha)
    -sum(lse + mc) - prior
  }

  dmm_laplace <- function (X, alpha, w, z, nle, eta = 0.1, nu = 0.1) {
    J  <- rowSums(X)
    K  <- nrow(alpha)
    S  <- ncol(alpha)
    ld <- (K - 1) * log(nrow(X)) - sum(log(w))
    for (k in seq_len(K)) {
      a  <- alpha[k, ]
      A  <- sum(a)
      zk <- z[, k]
      Xa <- sweep(X, 2, a, '+')
      t  <- colSums(zk * (digamma(Xa) - matrix(digamma(a), nrow(X), S, byrow = TRUE))) -
            sum(zk * (digamma(A + J) - digamma(A)))
      u  <- colSums(zk * (trigamma(Xa) - matrix(trigamma(a), nrow(X), S, byrow = TRUE)))
      cc <- sum(zk * (trigamma(A + J) - trigamma(A)))
      H  <- cc * outer(a, a)
      diag(H) <- diag(H) - a * t - a^2 * u + nu * a
      ld <- ld + as.numeric(determinant(H, logarithm = TRUE)$modulus)
    }
    M <- K * S + K - 1
    nle + ld / 2 - M / 2 * log(2 * pi)
  }

  rel <- function (x, y) max(abs(x - y) / abs(y))



  # Results from DirichletMultinomial (data-raw/expected/dmm.r). ====


  ref <- readRDS(file.path('..', 'expected', 'dmm.rds'))

  for (case in names(ref)) {

    X <- ref[[case]]$counts

    for (f in ref[[case]]$fits) {

      K    <- f$k
      info <- paste(case, K)
      o    <- order(-f$pi)
      z0   <- f$z[, o, drop = FALSE]
      a0   <- t(f$alpha[, o, drop = FALSE])

      # From DirichletMultinomial's posteriors as the starting weights,
      # the same fit, to the precision of its optimizer.
      d   <- mieco:::dmm_core(X, K, init = f$z, cpus = 1L)
      sel <- attr(d, 'selection')
      a   <- attr(d, 'alpha')
      expect_true(rel(sel$nle, f$gof[['NLE']]) < 1e-8, info = info)
      expect_true(sel$nle <= f$gof[['NLE']] + 1e-9 * abs(f$gof[['NLE']]), info = info)
      expect_true(rel(sel$aic, f$gof[['AIC']]) < 1e-8, info = info)
      expect_true(rel(sel$bic, f$gof[['BIC']]) < 1e-8, info = info)
      expect_true(max(abs(a - a0) / a0) < 1e-2, info = info)
      expect_true(median(abs(a - a0) / a0) < 1e-4, info = info)
      expect_equal(attr(d, 'types')$weight, f$pi[o], tolerance = 1e-4, info = info)
      expect_true(max(abs(attr(d, 'posterior') - z0)) < 1e-3, info = info)
      gap <- apply(z0, 1, function (p) if (length(p) > 1) -diff(sort(p, decreasing = TRUE)[1:2]) else 1)
      expect_identical(
        as.integer(d$type)[gap > 1e-3], max.col(z0, 'first')[gap > 1e-3], info = info )

      # For one type, the Laplace approximation is DirichletMultinomial's.
      if (K == 1) {
        expect_true(rel(sel$laplace, f$gof[['Laplace']]) < 1e-6, info = info)
        expect_true(max(abs(a - a0) / a0) < 1e-3, info = info)
      }

      # The criteria agree with the model computed in base R.
      nle <- dmm_nle(X, a, attr(d, 'types')$weight)
      expect_equal(sel$nle, nle, tolerance = 1e-10, info = info)
      expect_equal(
        sel$laplace,
        dmm_laplace(X, a, attr(d, 'types')$weight, attr(d, 'posterior'), sel$nle),
        tolerance = 1e-8, info = info )
      expect_equal(sel$aic, sel$nle + K * ncol(X) + K - 1, tolerance = 1e-12, info = info)
      expect_equal(
        sel$bic, sel$nle + (K * ncol(X) + K - 1) / 2 * log(nrow(X)),
        tolerance = 1e-12, info = info )

      # The fit is a stationary point: the M-step's gradient is ~0 for the
      # final posteriors, up to EM's tolerance.
      for (k in seq_len(K)) {
        ak <- a[k, ]
        A  <- sum(ak)
        zk <- attr(d, 'posterior')[, k]
        J  <- rowSums(X)
        g  <- -ak * (colSums(zk * (digamma(sweep(X, 2, ak, '+')) -
                                   matrix(digamma(ak), nrow(X), ncol(X), byrow = TRUE))) -
                     sum(zk * (digamma(A + J) - digamma(A)))) + 0.1 * ak - 0.1
        expect_true(max(abs(g)) < 1e-2, info = paste(info, k))
      }
    }
  }



  # A known two-type mixture is recovered. ====

  set.seed(2)
  p1 <- c(30, 10, 5, 2, 1, 1, 1)
  p2 <- c(1, 2, 5, 10, 30, 5, 5)
  draw <- function (p, n) t(sapply(seq_len(n), function (i)
    stats::rmultinom(1, sample(300:900, 1), stats::rgamma(length(p), p))[, 1]))
  X2 <- rbind(draw(p1, 70), draw(p2, 40))
  dimnames(X2) <- list(sprintf('s%03d', seq_len(nrow(X2))), paste0('t', 1:7))



  # Threads, table types and invariances. ====

  X3 <- rbind(X2, draw(c(2, 2, 20, 20, 2, 1, 1), 40))
  rownames(X3) <- sprintf('s%03d', seq_len(nrow(X3)))
  d3 <- dmm(X3, 1:4, n_starts = 2L, cpus = 1L)
  for (cpus in 2:max_cpus)
    expect_identical(dmm(X3, 1:4, n_starts = 2L, cpus = cpus), d3, info = cpus)

  # Sparse tables, and samples in columns.
  expect_identical(dmm(Matrix::Matrix(X3, sparse = TRUE), 1:4, n_starts = 2L, cpus = 1L), d3)
  expect_identical(no_mieco(dmm(t(X3), 1:4, n_starts = 2L, margin = 2L, cpus = max_cpus)), no_mieco(d3))

#})
