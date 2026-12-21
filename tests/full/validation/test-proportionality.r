# (Validation tier. The build tier's tests/full/build/test-proportionality.r has the rest.)

#test_that("proportionality", {

  # vlr(), rho_p() and phi_s(): scikit-bio 0.7.4's pairwise_vlr() and vlr()
  # (data-raw/expected/proportionality.py), base-R versions of the published
  # formulas (propr is GPL and could not be installed for fixtures),
  # identities, threading, input types and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'proportionality.rds'))

  plain <- function (d) as.vector(unclass(d))

  # The condensed vector (as `dist` stores it) of f(i, j) over features.
  condensed <- function (D, f) {
    unlist(lapply(seq_len(D - 1L), function (i)
      vapply((i + 1L):D, function (j) f(i, j), numeric(1)) ))
  }

  # The formulas, from the logs and a reference per sample.
  base_vlr <- function (L) condensed(ncol(L), function (i, j) var(L[, i] - L[, j]))
  base_rho <- function (z) condensed(ncol(z), function (i, j)
    1 - var(z[, i] - z[, j]) / (var(z[, i]) + var(z[, j])) )
  base_phi <- function (z) condensed(ncol(z), function (i, j)
    var(z[, i] - z[, j]) / var(z[, i] + z[, j]) )


  # -----------------------------------------------------------------------
  # The formulas, every denominator
  # -----------------------------------------------------------------------

  for (nm in c('small', 'zeros', 'wide', 'prop', 'nearprop')) {
    r  <- ref[[nm]]
    x  <- r$counts
    L  <- log(x + r$pc)
    D  <- ncol(x)
    pc <- r$pc
    tol <- if (nm == 'nearprop') 1e-10 else 1e-12   # rounding in base R's var()

    expect_equal(plain(vlr(x, pseudocount = pc)), base_vlr(L), tolerance = 1e-12, info = nm)

    dens <- list(NULL, 1L, D, c(2L, 4L, 5L), seq_len(D))
    for (den in dens) {
      info <- paste(nm, paste(den, collapse = ' '))
      g    <- if (is.null(den)) rowMeans(L) else rowMeans(L[, den, drop = FALSE])
      z    <- L - g
      keep <- if (length(den) == 1L) -den else seq_len(D)

      rho <- rho_p(x, denominator = den, pseudocount = pc)
      phi <- phi_s(x, denominator = den, pseudocount = pc)
      expect_equal(plain(rho), base_rho(z[, keep]), tolerance = tol, info = info)
      expect_equal(plain(phi), base_phi(z[, keep]), tolerance = tol, info = info)

      # phi_s = (1 - rho_p) / (1 + rho_p); 1 - rho_p = vlr / (v_i + v_j)
      expect_equal(plain(phi), plain((1 - rho) / (1 + rho)), tolerance = 1e-10, info = info)
      vz <- apply(z[, keep], 2, var)
      vv <- condensed(length(vz), function (i, j) vz[i] + vz[j])
      vl <- plain(vlr(x[, keep], pseudocount = pc))
      expect_equal(1 - plain(rho), vl / vv, tolerance = 1e-10, info = info)

      # vlr is the same with any log-ratio transform.
      expect_equal(base_vlr(z[, keep]), base_vlr(L[, keep]), tolerance = 1e-10, info = info)
    }
  }


  # -----------------------------------------------------------------------
  # Exactly proportional features; scale invariance
  # -----------------------------------------------------------------------

  set.seed(1)
  b <- rpois(15, 30) + 1
  x <- cbind(a = b, b2 = 2 * b, b8 = 8 * b, c = rpois(15, 30) + 1, d = rpois(15, 30) + 1)


  # -----------------------------------------------------------------------
  # Threads, input types, orientation
  # -----------------------------------------------------------------------

  set.seed(2)
  big <- matrix(rpois(150 * 300, 0.8), 150, 300,
    dimnames = list(paste0('s', 1:150), paste0('f', 1:300)) )
  big[, 1] <- big[, 1] + 1L
  sp <- Matrix::Matrix(big, sparse = TRUE)
  sl <- slam::as.simple_triplet_matrix(big)
  for (f in c('vlr', 'rho_p', 'phi_s')) {
    fn <- get(f)
    d1 <- fn(big, pseudocount = 0.5, cpus = 1L)
    for (cpus in c(2L, 3L, 4L, 8L))
      expect_identical(fn(big, pseudocount = 0.5, cpus = cpus), d1, info = paste(f, cpus))
    expect_identical(fn(sp, pseudocount = 0.5, cpus = 4L), d1, info = f)
    expect_identical(fn(sl, pseudocount = 0.5, cpus = 2L), d1, info = f)
    expect_identical(no_mieco(fn(t(big), margin = 2L, pseudocount = 0.5, cpus = 2L)), no_mieco(d1), info = f)
    expect_identical(no_mieco(fn(Matrix::t(sp), margin = 2L, pseudocount = 0.5, cpus = 4L)), no_mieco(d1), info = f)
  }
  d1 <- rho_p(big, denominator = 1, pseudocount = 0.5, cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(no_mieco(rho_p(sp, denominator = 'f1', pseudocount = 0.5, cpus = cpus)), no_mieco(d1))


  # -----------------------------------------------------------------------
  # Zeros
  # -----------------------------------------------------------------------

  expect_error(rho_p(sp, pseudocount = 0), 'has zeros')

#})
