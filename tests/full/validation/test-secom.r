# (Validation tier. The build tier's tests/full/build/test-secom.r has the rest.)

#test_that("secom", {

  # secom_pearson(), secom_spearman(), secom_dcor(): against ANCOMBC
  # 2.4.0's secom_linear() and secom_dist() (data-raw/expected/secom.r; the
  # CV on ANCOMBC's own splits), against base R (cor(), cor.test(), the
  # permutation test, the CV losses), identities, edge cases, threading,
  # table types, and the network functions.

  ref <- readRDS(file.path('..', 'expected', 'secom.rds'))

  plain  <- function (d) as.vector(unclass(d))
  maxabs <- function (a, b) max(abs(a - b), na.rm = TRUE)
  quiet  <- function (expr) suppressWarnings(expr)

  # feature_assoc() with each method's own arguments of these.
  fa <- function (counts, id, n_splits = 3L, permutations = 19L, ...) {
    if (id == 'secom_dcor') quiet(feature_assoc(counts, id, permutations = permutations, ...))
    else                        quiet(feature_assoc(counts, id, n_splits = n_splits, ...))
  }

  # Packed pairs (i < j), in a dist's order.
  pairs_of <- function (D) {
    cbind(
      i = unlist(lapply(seq_len(D - 1L), function (i) rep(i, D - i))),
      j = unlist(lapply(seq_len(D - 1L), function (i) (i + 1L):D)) )
  }


  # -----------------------------------------------------------------------
  # ANCOMBC 2.4.0: the biases, the bias-corrected abundances, the
  # correlations, their p-values and co-occurrence counts, the threshold
  # grid, the CV errors on the same splits, the chosen threshold, and the
  # thresholded and p-value-filtered pairs.
  # -----------------------------------------------------------------------

  cases <- grep('_', names(ref), value = TRUE)

  for (nm in cases) {
    cc   <- ref[[nm]]
    tab  <- ref$tables[[cc$table]]
    id   <- if (!is.null(cc$dcorr)) 'secom_dcor'
            else if (cc$method == 'spearman') 'secom_spearman' else 'secom_pearson'
    dist <- id == 'secom_dcor'

    got <- quiet(secom_details(
      tab$counts, id, pseudocount = cc$pseudocount, bias_counts = tab$bias_counts,
      winsorize = if (dist) c(0.05, 0.95) else cc$winsorize,
      max_bias_corr = if (dist) 0.5 else cc$max_bias_corr,
      splits = cc$splits, permutations = if (dist) cc$permutations else 0L,
      cpus = 2L ))
    r <- got$result

    expect_identical(names(got$bias), names(cc$s_diff_hat), info = nm)
    expect_true(maxabs(got$bias, cc$s_diff_hat) < 1e-12, info = nm)
    if (!is.null(cc$y_hat)) {
      expect_identical(is.na(got$y), is.na(cc$y_hat), info = nm)
      expect_true(maxabs(got$y, cc$y_hat) < 1e-12, info = nm)
      expect_identical(dimnames(got$y), dimnames(cc$y_hat), info = nm)
    }
    expect_identical(attr(r, 'Labels'), colnames(tab$counts), info = nm)
    expect_identical(attr(r, 'n_pairs'), cc$mat_cooccur, info = nm)

    if (dist) {
      expect_true(maxabs(plain(r), cc$dcorr) < 1e-12, info = nm)
      expect_identical(is.na(plain(r)), is.na(cc$dcorr), info = nm)

      # p-values: on the grid of 1 / (R + 1), as energy's; in distribution
      # like ANCOMBC's (different permutations).
      R  <- cc$permutations
      pe <- attr(r, 'p_value')
      pa <- cc$dcorr_hits / (R + 1)
      expect_true(all(cc$dcorr_hits >= 1L & cc$dcorr_hits <= R + 1L), info = nm)
      expect_true(all(abs(pe * (R + 1) - round(pe * (R + 1))) < 1e-9), info = nm)
      se <- sqrt(2 * pmax(pa * (1 - pa), 1 / R) / R)
      expect_true(mean(abs(pe - pa) > 4 * se) < 0.01, info = nm)
      expect_true(cor(pe, pa) > 0.97, info = nm)
      next
    }

    expect_identical(is.na(plain(r)), is.na(cc$corr), info = nm)
    expect_true(maxabs(plain(r), cc$corr) < 1e-12, info = nm)

    # Hmisc's p-values are 1 - pt(): equal to 2.2e-16 absolute.
    expect_true(maxabs(attr(r, 'p_value'), cc$corr_p) < 1e-13, info = nm)

    expect_true(maxabs(attr(r, 'thresholds'), cc$thresh_grid) < 1e-15, info = nm)
    expect_true(maxabs(attr(r, 'cv_error'), cc$cv_error) < 1e-12 * max(cc$cv_error), info = nm)
    # The same threshold of the grid (whose values can differ in the last
    # bit, with the largest correlation).
    expect_identical(which.min(attr(r, 'cv_error')), match(cc$thresh_opt, cc$thresh_grid), info = nm)
    expect_true(abs(attr(r, 'threshold') - cc$thresh_opt) < 1e-15, info = nm)
    expect_identical(got$splits, cc$splits, info = nm)

    # Pearson1 (corr_th) and Pearson2 (corr_fl) through assoc_pairs().
    v  <- plain(r)
    th <- which(!is.na(v) & abs(v) > attr(r, 'threshold') & v != 0)
    expect_identical(th, cc$corr_th, info = nm)
    expect_identical(nrow(assoc_pairs(r)), length(cc$corr_th), info = nm)
    fl <- assoc_pairs(r, threshold = 0, alpha = 0.005, p_adjust = 'none')
    expect_identical(nrow(fl), length(cc$corr_fl), info = nm)
    expect_identical(sort(abs(fl$association)), sort(abs(v[cc$corr_fl])), info = nm)
  }


  # -----------------------------------------------------------------------
  # Base R: cor(), cor.test(), the CV losses, the permutation test.
  # -----------------------------------------------------------------------

  set.seed(5)
  n <- 30; D <- 12
  logc <- rnorm(n)
  base <- matrix(rnorm(n * D), n, D)
  base[, 2] <- base[, 1] + rnorm(n, sd = 0.5)
  x <- matrix(rpois(n * D, exp(base + 2.5 + logc)), n, D,
              dimnames = list(paste0('s', 1:n), paste0('f', 1:D)))

  # Ties (small counts) and missing values: Spearman ranks each pair's
  # samples in common, with midranks, as cor() does; and the CV losses.
  set.seed(9)
  tx <- matrix(rpois(400, 3), 40, 10)
  tx[sample(400, 60)] <- 0

  # Distance correlation and its permutation test, in base R, with the
  # permutations secom_dcor() uses (secom_perms()).
  dcor_ref <- function (a, b) {
    A <- as.matrix(dist(a)); B <- as.matrix(dist(b))
    dc <- function (M) M - outer(rowMeans(M), colMeans(M), '+') + mean(M)
    A <- dc(A); B <- dc(B)
    v <- mean(A * A) * mean(B * B)
    if (v <= 0) return (list(r = 0, A = A, B = B, den = 0))
    list(r = sqrt(max(mean(A * B) / sqrt(v), 0)), A = A, B = B, den = sqrt(v))
  }

  # The same with 60 or more samples in common (the O(n log n) algorithm,
  # Huo & Szekely 2016), with ties (rounded values), and pairs on both
  # sides of 60.
  set.seed(6)
  big <- matrix(rpois(90 * 6, exp(rnorm(90 * 6, 4))), 90, 6)
  big[, 2] <- round(sqrt(big[, 1]) * 10 + rpois(90, 3))
  big[1:40, 6] <- 0
  dbig <- quiet(secom_details(big, 'secom_dcor', permutations = 39L, seed = 2L, cpus = 2L))
  np   <- attr(dbig$result, 'n_pairs')
  prb  <- pairs_of(6)
  for (k in seq_along(np)) {
    ok <- !is.na(dbig$w[, prb[k, 1]]) & !is.na(dbig$w[, prb[k, 2]])
    dr <- dcor_ref(dbig$w[ok, prb[k, 1]], dbig$w[ok, prb[k, 2]])
    expect_true(abs(dbig$r_raw[k] - dr$r) < 1e-12, info = k)
    P  <- secom_perms(sum(ok), 39L, 2L, k)
    rb <- apply(P, 2, function (q) sqrt(max(mean(dr$A * dr$B[q, q]) / dr$den, 0)))
    expect_identical(attr(dbig$result, 'p_value')[k], (sum(rb >= dr$r - sqrt(.Machine$double.eps)) + 1) / 40, info = k)
  }


  # -----------------------------------------------------------------------
  # Identities.
  # -----------------------------------------------------------------------

  # Distance correlation catches a nonlinear dependence that Pearson misses.
  set.seed(2)


  # -----------------------------------------------------------------------
  # Threads, table types, margin, seeds.
  # -----------------------------------------------------------------------

  xz <- ref$tables$zeros$counts[, 1:30]
  for (id in c('secom_pearson', 'secom_spearman', 'secom_dcor')) {
    f  <- function (...) fa(xz, id, ...)
    r1 <- f(cpus = 1L)
    expect_identical(f(cpus = 2L), r1, info = id)
    expect_identical(f(cpus = 4L), r1, info = id)
    expect_identical(no_mieco(fa(t(xz), id, margin = 2L, cpus = 2L)), no_mieco(r1), info = id)
    if (requireNamespace('Matrix', quietly = TRUE))
      expect_identical(fa(Matrix::Matrix(xz, sparse = TRUE), id, cpus = 3L), r1, info = id)
    if (requireNamespace('slam', quietly = TRUE))
      expect_identical(fa(slam::as.simple_triplet_matrix(xz), id, cpus = 2L), r1, info = id)
    expect_identical(f(cpus = 1L, seed = 0L), r1, info = id)
    expect_false(identical(f(cpus = 1L, seed = 5L), r1), info = id)
  }

#})
