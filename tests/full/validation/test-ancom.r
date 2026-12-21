# (Validation tier. The build tier's tests/full/build/test-ancom.r has the rest.)

#test_that("ancom", {

  # ancom(): scikit-bio 0.7.4's ancom(), SciPy's f_oneway() and kruskal()
  # statistics and p-values, and SciPy's F and chi-squared tail
  # probabilities (data-raw/expected/ancom.py); base R's oneway.test(),
  # kruskal.test() and p.adjust(); threading, input types and argument
  # checks.

  ref <- readRDS(file.path('..', 'expected', 'ancom.rds'))

  details <- function (...) ancom_details(..., cpus = 1L)
  pc_of   <- function (t) if (t$pc > 0) t$pc
  upper   <- function (m) t(m)[lower.tri(m)]   # packed, row by row (i < j)
  maxrel  <- function (a, b) {
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), 1e-300)))
  }


  # -----------------------------------------------------------------------
  # scikit-bio: W and the decisions, exactly
  # -----------------------------------------------------------------------

  for (k in seq_len(nrow(ref$runs))) {
    r    <- ref$runs[k, ]
    t    <- ref$tables[[r$table]]
    info <- paste(r$table, r$sig_test, r$p_adjust, r$alpha, r$tau, r$theta)
    res  <- ancom(
      t$counts, t$groups, pseudocount = pc_of(t), alpha = r$alpha,
      tau = r$tau, theta = r$theta, p_adjust = r$p_adjust,
      sig_test = r$sig_test, cpus = 1L )
    expect_identical(res$W,      r$W[[1]],      info = info)
    expect_identical(res$reject, r$signif[[1]], info = info)
  }
  t <- ref$tables$doc


  # -----------------------------------------------------------------------
  # SciPy: each pair's statistic and p-value; scikit-bio's adjustment
  # -----------------------------------------------------------------------

  for (nm in names(ref$tables)) {
    t <- ref$tables[[nm]]
    for (st in c('anova', 'kruskal')) {
      info <- paste(nm, st)
      s    <- t[[st]]
      d    <- details(t$counts, t$groups, pseudocount = pc_of(t), sig_test = st, p_adjust = 'none')

      expect_identical(is.nan(d$statistic), is.nan(s$statistic), info = info)
      expect_identical(d$statistic[is.infinite(d$statistic)], s$statistic[is.infinite(s$statistic)], info = info)
      if (st == 'kruskal') {
        # The same operations as SciPy, and the same bits on Windows and on
        # Linux in Docker. But a compiler may fuse a multiply and a
        # subtraction into one FMA (clang on Apple silicon does), and on
        # GitHub's macOS and Ubuntu runners skbio1-3 differed slightly
        # (within all.equal(), with p-values within 1e-13). H = 12 / (N (N +
        # 1)) * ssbn - 3 (N + 1) loses bits to ulp(3 (N + 1)), not to
        # ulp(H), so the error is scaled by max(1, |H|).
        ok  <- is.finite(d$statistic) & is.finite(s$statistic)
        err <- max(c(0, abs(d$statistic - s$statistic)[ok] / pmax(1, abs(s$statistic[ok]))))
        expect_true(err < 1e-12, info = paste(info, 'err', signif(err, 3)))
      } else {
        # SciPy's sums of squares cancel (to 3e-12); mieco's two-pass ones
        # are within 2e-13 of the exact F of the same log ratios.
        expect_true(maxrel(d$statistic, s$statistic) < 1e-11, info = info)
      }

      p <- upper(d$p_value)
      expect_identical(is.nan(p), is.nan(s$p_value), info = info)
      expect_true(max(abs(p - s$p_value), na.rm = TRUE) < 1e-13, info = info)
      expect_equal(p, s$p_value, tolerance = 1e-10, info = info)

      for (a in names(s$adjusted)) {
        e <- unname(details(t$counts, t$groups, pseudocount = pc_of(t), sig_test = st, p_adjust = a)$p_adjusted)
        m <- s$adjusted[[a]]
        diag(e) <- NA
        expect_identical(is.na(e), is.na(m), info = paste(info, a))
        expect_true(max(abs(e - m), na.rm = TRUE) < 1e-13, info = paste(info, a))
      }
    }
  }


  # -----------------------------------------------------------------------
  # Base R: the tests and the adjustment
  # -----------------------------------------------------------------------

  set.seed(3)
  x   <- matrix(rlnorm(25 * 8), 25, 8)


  # -----------------------------------------------------------------------
  # The cutoff
  # -----------------------------------------------------------------------


  # scikit-bio's rule on crafted W, including W on the boundary where
  # numpy.linspace(0.05, 0.25, 5)'s third value, one rounding step above
  # 0.15, decides.
  cf <- ref$cutoff
  for (k in seq_len(nrow(cf))) {
    cut <- ancom_cutoff(cf$W[[k]], cf$D[k], cf$tau[k], cf$theta[k])
    expect_identical(cut$reject, cf$signif[[k]], info = k)
  }


  # -----------------------------------------------------------------------
  # Invariance, threads, input types, orientation
  # -----------------------------------------------------------------------

  t <- ref$tables$three

  set.seed(2)
  big <- matrix(rpois(60 * 150, 2), 60, 150,
    dimnames = list(paste0('s', 1:60), paste0('f', 1:150)) )
  bg  <- rep(c('x', 'y', 'z'), 20)
  big[bg == 'y', 1:10] <- big[bg == 'y', 1:10] * 4L
  sp  <- Matrix::Matrix(big, sparse = TRUE)
  sl  <- slam::as.simple_triplet_matrix(big)
  for (st in c('anova', 'kruskal')) {
    d1 <- ancom_details(big, bg, pseudocount = 0.5, sig_test = st, cpus = 1L)
    for (cpus in c(2L, 3L, 4L, 8L))
      expect_identical(ancom_details(big, bg, pseudocount = 0.5, sig_test = st, cpus = cpus), d1, info = paste(st, cpus))
    expect_identical(ancom_details(sp, bg, pseudocount = 0.5, sig_test = st, cpus = 4L), d1, info = st)
    expect_identical(ancom_details(sl, bg, pseudocount = 0.5, sig_test = st, cpus = 2L), d1, info = st)
    expect_identical(ancom_details(t(big), bg, margin = 2L, pseudocount = 0.5, sig_test = st, cpus = 2L), d1, info = st)
    expect_identical(ancom_details(Matrix::t(sp), bg, margin = 2L, pseudocount = 0.5, sig_test = st, cpus = 4L), d1, info = st)
    expect_true(any(d1$result$reject), info = st)
    expect_identical(
      no_mieco(ancom(big, bg, pseudocount = 0.5, sig_test = st, cpus = 2L)),
      no_mieco(d1$result), info = st )
  }

#})
