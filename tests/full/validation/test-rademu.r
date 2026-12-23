# (Validation tier. The build tier's tests/full/build/test-rademu.r has the rest.)

#test_that("rademu", {

  # rademu(): radEmu 2.3.2.0's emuFit() (MIT; data-raw/expected/rademu.r)
  # for each of its null algorithms, designs and options.
  ref   <- readRDS(file.path('..', 'expected', 'rademu.rds'))
  their <- function (r, x, col) x$coef[[col]][match(paste(r$feature, r$covariate), paste(x$coef$feature, x$coef$covariate))]
  rel   <- function (a, b) { ok <- !is.na(b); abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-3) }


  # -----------------------------------------------------------------------
  # Parity. The estimates agree to about 1e-8 (radEmu's smoothed median
  # stops within that), the statistics to about 1e-6. In the constraint
  # sandwich a few differ by up to 1%: its line searches turn on the last
  # bit, and radEmu's own statistics for the same samples in another order
  # differ by as much (plans/rademu.md).
  # -----------------------------------------------------------------------
  args <- list(
    lagrange_subject = list(subjects = 'id'), discrete_subject = list(subjects = 'id'),
    sandwich_subject = list(subjects = 'id'), sandwich_param   = list(constraint_param = 0.5),
    plain            = list(penalize = FALSE), plain_positive  = list(penalize = FALSE) )
  fits <- lapply(stats::setNames(nm = names(ref)), function (nm) {
    x <- ref[[nm]]
    do.call(rademu, c(list(x$Y, x$formula, x$data, cpus = 2), args[[nm]]))
  })
  for (nm in names(ref)) {
    r <- fits[[nm]]
    x <- ref[[nm]]
    expect_true(max(abs(r$estimate - their(r, x, 'estimate'))) < 1e-7, info = nm)
    expect_true(max(abs(attr(r, 'coef') - x$B)) < 1e-6, info = nm)
    expect_true(max(abs(attr(r, 'sample_effects') - x$z)) < 1e-6, info = nm)
    for (col in c('se', 'lower', 'upper'))
      expect_true(max(rel(r[[c(se = 'se', lower = 'ci_lower', upper = 'ci_upper')[[col]]]], their(r, x, col))) < 1e-4, info = paste(nm, col))
    d <- rel(r$statistic, their(r, x, 'stat'))
    expect_true(stats::median(d) < 1e-6, info = nm)
    expect_true(max(d) < if (startsWith(nm, 'sandwich')) 0.01 else 1e-5, info = nm)
    expect_identical(r$zero_comparison, their(r, x, 'zero_comparison'), info = nm)
    expect_true(all(attr(r, 'converged')), info = nm)
  }


  # -----------------------------------------------------------------------
  # One statistic, from the definitions in R: the penalty (half the
  # leverages of the equivalent Poisson model), the null fit by optim() to
  # full precision, and the score statistic from dense matrices. With
  # constraint_param = 0.5, which radEmu's null fits ignore for groups.
  # -----------------------------------------------------------------------
  center <- function (x, d) {
    y <- stats::optimize(function (y) sum(sqrt(1 + ((x - y) / d)^2)), range(x), tol = 1e-10)$minimum
    for (i in 1:20) { w <- 1 / sqrt(1 + ((x - y) / d)^2); y <- y + sum((x - y) * w) / sum(w^3) }
    y
  }
  score_stat <- function (Y, g, d, js) {
    X <- stats::model.matrix(~ g)
    n <- nrow(Y); J <- ncol(Y)
    softmax <- function (B) { e <- exp(X %*% B); e / rowSums(e) }
    B  <- attr(rademu(Y, groups = g, constraint_param = d, score_tests = FALSE, tol = 1e-8, cpus = 1), 'coef')
    m  <- as.vector(t(softmax(B) * rowSums(Y)))
    Z  <- lapply(1:n, function (i) kronecker(diag(J)[, -J], X[i, , drop = FALSE]))
    G  <- cbind(do.call(rbind, Z), diag(n)[rep(1:n, each = J), ])
    h  <- rowSums((G %*% solve(crossprod(G, m * G))) * G)
    YA <- Y + matrix(m * h / 2, n, J, byrow = TRUE)
    TA <- rowSums(YA)
    fr <- matrix(TRUE, 2, J); fr[, J] <- FALSE; fr[2, js] <- FALSE
    mk <- function (th) { B <- matrix(0, 2, J); B[fr] <- th; B[2, js] <- center(B[2, -js], d); B }
    nl <- function (th) { e <- X %*% mk(th); -sum(YA * (e - log(rowSums(exp(e))))) }
    o  <- list(par = (B - B[, J])[fr])
    for (i in 1:3) o <- stats::optim(o$par, nl, method = 'BFGS', control = list(maxit = 2000, reltol = 1e-15))
    B  <- mk(o$par)
    P  <- softmax(B)
    I  <- 0
    for (i in 1:n) { z <- sweep(Z[[i]], 2, colSums(Z[[i]] * P[i, ])); I <- I + TA[[i]] * crossprod(z, P[i, ] * z) }
    S  <- sapply(1:n, function (i) crossprod(Z[[i]], YA[i, ] - TA[[i]] * P[i, ]))
    w3 <- (1 + ((B[2, ] - center(B[2, ], d)) / d)^2)^-1.5
    H  <- rbind(0, w3 / sum(w3) - (1:J == js))
    a  <- drop(crossprod(S, solve(I, as.vector(H[, -J]))))
    sum(a)^2 / sum(a^2) * n / (n - 1)
  }
  D <- ref$discrete
  r <- rademu(D$Y, ~ g, D$data, constraint_param = 0.5, cpus = 1)
  for (js in c(1, 4, 7)) expect_equal(r$statistic[[js]], score_stat(D$Y, D$data$g, 0.5, js), tolerance = 1e-3, info = js)


  # -----------------------------------------------------------------------
  # Error rates without differences: the score tests' near 5%, the Wald
  # tests' above (20 samples, 40 overdispersed features).
  # -----------------------------------------------------------------------
  set.seed(1)
  p <- do.call(rbind, lapply(1:60, function (i) {
    Y <- matrix(rnbinom(800, mu = rep(exp(rnorm(40, 2, 1.5)), each = 20) * exp(rnorm(20, 0, 0.5)), size = 0.5), 20, 40)
    Y <- Y[, colSums(Y > 0) >= 5]
    g <- rep(c('a', 'b'), 10)
    cbind(rademu(Y, groups = g, cpus = 2)$p_value, rademu(Y, groups = g, score_tests = FALSE, cpus = 2)$p_value)
  }))
  expect_true(mean(p[, 1] < 0.05) > 0.03 && mean(p[, 1] < 0.05) < 0.065)
  expect_true(mean(p[, 2] < 0.05) > 0.09)


  # -----------------------------------------------------------------------
  # Threads: identical results, for groups, a covariate and subjects.
  # -----------------------------------------------------------------------
  set.seed(4)
  Y <- matrix(rnbinom(150 * 170, mu = rep(exp(rnorm(170, 1, 1.5)), each = 150), size = 0.8), 150, 170)
  Y <- Y[, colSums(Y) > 0]
  d <- data.frame(g = rep(c('a', 'b', 'c'), 50), x = round(rnorm(150), 2), id = rep(1:75, each = 2))
  few <- data.frame(covariate = rep(c('gb', 'gc'), each = 10), feature = as.character(1:10))
  for (f in c('~ g', '~ g + x')) {
    r1 <- rademu(Y, f, d, score_tests = few, cpus = 1)
    for (cpus in c(2, 4)) expect_identical(no_mieco(rademu(Y, f, d, score_tests = few, cpus = cpus)), no_mieco(r1), info = paste(f, cpus))
  }
  r1 <- rademu(Y, ~ g + x, d, subjects = 'id', score_tests = FALSE, cpus = 1)
  expect_identical(no_mieco(rademu(Y, ~ g + x, d, subjects = 'id', score_tests = FALSE, cpus = 4)), no_mieco(r1))

  # A covariate's shift changes its coefficients and tests no more than the
  # tolerances do.
  s1 <- rademu(ref$sandwich_year$Y, ~ g + year, ref$sandwich_year$data, cpus = 2)
  s2 <- rademu(ref$sandwich_year$Y, ~ g + year, transform(ref$sandwich_year$data, year = year + 3), cpus = 2)
  expect_equal(s2$estimate, s1$estimate, tolerance = 1e-3)
  expect_equal(s2$statistic, s1$statistic, tolerance = 0.02)
#})
