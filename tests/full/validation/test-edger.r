# (Validation tier. The build tier's tests/full/build/test-edger.r has the rest.)

#test_that("edger", {

  # edger(): edgeR 5.0.0 and limma 4.0.0 (data-raw/expected/edger.r) on the
  # cases described there; the exact unit-deviance moments against a sum in
  # R; fitFDistUnequalDF1() and weightedLowess() on designed vectors.

  ref <- readRDS(file.path('..', 'expected', 'edger.rds'))

  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b)) return (Inf)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(is.infinite(a), is.infinite(b))) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }


  # -----------------------------------------------------------------------
  # The exact moments of the NB unit deviance, and their table.
  # -----------------------------------------------------------------------
  ud <- function (y, mu, phi) 2 * (ifelse(y > 0, y * log(y / mu), 0) - (y + 1 / phi) * log1p(phi * (y - mu) / (1 + phi * mu)))
  # The support: doubled until the density is negligible (R 3.6's
  # qnbinom() far in the upper tail is not reliable).
  brute <- function (m, phi) {
    hi <- ceiling(m + 10 * sqrt(m + phi * m^2)) + 100
    while (stats::dnbinom(hi, mu = m, size = 1 / phi) > 1e-22) hi <- 2 * hi
    y <- 0:hi
    p <- stats::dnbinom(y, mu = m, size = 1 / phi); d <- ud(y, m, phi)
    E <- sum(p * d) / sum(p); c(E, sum(p * (d - E)^2) / sum(p)) }
  mom <- function (m, phi, table = FALSE) .Call(mieco:::C_edger_moments, as.double(m), phi, table)
  # R's own dnbinom() is accurate to about 1e-12 here only since R 4.2.
  tol_br <- if (getRversion() >= '4.2.0') 1e-10 else 1e-6
  for (phi in c(1e-4, 0.05, 0.5, 2)) {
    ms <- 10^seq(-4, 5, length.out = 12)
    ex <- mom(ms, phi)
    br <- t(vapply(ms, brute, numeric(2), phi = phi))
    expect_true(maxrel(ex, br) < tol_br, info = paste(phi, maxrel(ex, br)))
    expect_true(maxrel(mom(ms, phi, TRUE), ex) < 1e-11, info = phi)
  }
  expect_true(maxrel(mom(c(3e-6, 2e14), 0.3, TRUE), mom(c(3e-6, 2e14), 0.3)) < 1e-12)   # off the table


  # -----------------------------------------------------------------------
  # A preset dispersion (internal), threads, input types, the wrapper.
  # -----------------------------------------------------------------------


  x  <- ref$b_counts
  m  <- ref$b_meta
  r1 <- edger(x, ~ g + x, m, cpus = 1L)
  expect_identical(edger(x, ~ g + x, m, cpus = 4L), r1)
  expect_identical(no_mieco(edger(t(x), ~ g + x, m, margin = 2L, cpus = 3L)), no_mieco(r1))
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(edger(Matrix::Matrix(x, sparse = TRUE), ~ g + x, m, cpus = 2L), r1)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(edger(slam::as.simple_triplet_matrix(x), ~ g + x, m, cpus = 2L), r1)
  storage.mode(x) <- 'double'
  expect_identical(edger(x, ~ g + x, m, cpus = 1L), r1)

  expect_identical(da_test(x, 'edger', formula = ~ g + x, data = m, cpus = 1L), r1)
  expect_identical(da_test(x, 'edgeR-QL', formula = ~ g + x, data = m, cpus = 1L), r1)

#})
