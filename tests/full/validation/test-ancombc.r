# (Validation tier. The build tier's tests/full/build/test-ancombc.r has the rest.)

#test_that("ancombc", {

  # ancombc() and ancombc2(): scikit-bio 0.7.4's ancombc() and ancombc2()
  # (data-raw/expected/ancombc.py), including their biases, sampling
  # fractions and fitted quantities, with its EM's M-steps finished
  # (ancombc_exact.py) and as they are; ANCOMBC 2.8.1's on the cases where its
  # EM ends at the same estimate (data-raw/expected/ancombc.r); threading,
  # input types,
  # invariances and argument checks.

  ref   <- readRDS(file.path('..', 'expected', 'ancombc.rds'))
  exact <- readRDS(file.path('..', 'expected', 'ancombc_exact.rds'))

  run <- function (cs, ...) {
    s  <- ref$skbio[[cs]]
    tb <- ref$tables[[s$table]]
    fn <- if (s$method == 'ancombc') ancombc else ancombc2
    args <- list(
      tb$counts, s$formula, tb$data, term = s$groups,
      pseudocount = s$pseudocount, max_iters = s$max_iters, tol = s$tol,
      alpha = s$alpha, p_adjust = s$p_adjust, sensitivity = FALSE, cpus = 1L )
    if (s$method == 'ancombc2') args$var_quantile <- s$var_quantile
    do.call(fn, utils::modifyList(args, list(...)))
  }

  # The result's column as a features x covariates matrix.
  as_mat <- function (res, col) {
    cov <- unique(res$covariate)
    matrix(res[[col]], ncol = length(cov), byrow = TRUE, dimnames = list(NULL, cov))
  }

  # Largest |a - b|, and largest |a - b| / |b|, over finite pairs; and
  # whether the non-finite values agree.
  maxabs <- function (a, b) { ok <- is.finite(a) & is.finite(b); max(c(0, abs(a[ok] - b[ok]))) }
  maxrel <- function (a, b) {
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300)))
  }
  same_na <- function (a, b) identical(is.finite(a), is.finite(b))


  # -----------------------------------------------------------------------
  # scikit-bio: the table, the biases, the sampling fractions and the fit.
  #
  # Its EM's M-steps, by SciPy's Nelder-Mead, stop short of their maximum;
  # mieco's don't. So this is scikit-bio with every M-step finished, by
  # Brent's method (data-raw/expected/ancombc_exact.py), and the results are the
  # same but for rounding: measured, log_fc to 9e-13 and p-values to 7e-12
  # of theirs, and 2e-11 and 7e-10 for the `levels` cases, whose design has a
  # covariate in the tens of thousands.
  # -----------------------------------------------------------------------

  for (cs in names(exact)) {
    s   <- exact[[cs]]
    res <- run(cs)
    cov <- colnames(s$log_fc)        # patsy's order, R's names

    expect_true(is_mieco(res, 'ancombc') && is.data.frame(res), info = cs)
    expect_identical(get_mieco(res, 'kind'), c('ancombc', 'da', 'features'), info = cs)
    expect_identical(sort(unique(res$covariate)), sort(cov), info = cs)

    for (col in c('log_fc', 'se', 'p_value', 'p_adjusted', 'reject')) {
      m <- as_mat(res, col)[, cov, drop = FALSE]
      e <- s[[col]]
      info <- paste(cs, col)
      if (col == 'reject') { expect_identical(unname(m), unname(e), info = info); next }
      expect_true(same_na(m, e), info = info)
      if (col == 'log_fc')     expect_true(maxabs(m, e) < 1e-9, info = info)
      if (col == 'se')         expect_true(maxrel(m, e) < 1e-8, info = info)
      if (col %in% c('p_value', 'p_adjusted'))
                               expect_true(maxrel(m, e) < 1e-7, info = info)
    }

    b <- attr(res, 'bias')[cov, , drop = FALSE]
    expect_true(maxabs(b[, 'delta_em'],  s$bias[, 'delta_em'])  < 1e-9, info = cs)
    expect_true(maxabs(b[, 'delta_wls'], s$bias[, 'delta_wls']) < 1e-9, info = cs)
    expect_true(maxrel(b[, 'var_delta'], s$bias[, 'var_delta']) < 1e-8, info = cs)
    expect_identical(attr(res, 'n_iters')[cov], s$n_iters, info = cs)

    if (!is.null(s$sample_fractions))
      expect_true(maxabs(attr(res, 'sample_fractions'), s$sample_fractions) < 1e-9, info = cs)

    expect_equal(res$w, res$log_fc / res$se, info = cs)

    # The fitted quantities (scikit-bio's _beta_hat, _var_hat, _vcov_hat),
    # stored for a few cases.
    if (!is.null(s$coef)) {
      expect_true(maxabs(attr(res, 'coef')[, cov], s$coef) < 1e-9, info = cs)
      expect_true(maxrel(attr(res, 'var')[, cov], s$var) < 1e-8, info = cs)
      design <- attr(res, 'design')
      gi <- which(attr(design, 'assign') == match(s$groups, attr(design, 'term.labels')))
      expect_true(maxrel(attr(res, 'vcov')[, gi, gi, drop = FALSE], s$vcov) < 1e-8, info = cs)
    }
    if (!is.null(s$groups)) {
      est <- attr(res, 'estimable')
      expect_identical(if (is.null(est)) rep(TRUE, nrow(attr(res, 'coef'))) else unname(apply(est, 1L, all)), s$estimable, info = cs)
      if (s$method == 'ancombc2') expect_identical(unname(attr(res, 'dof')), s$dof, info = cs)
      else                        expect_null(attr(res, 'dof'), info = cs)
    }
  }


  # -----------------------------------------------------------------------
  # scikit-bio as it is. Every M-step's objective is better at the finished
  # answer than at SciPy's, or the same (ancombc_exact.py checks each, in 40
  # digits). SciPy's stops within about 1e-8 of it, which moves log_fc by up
  # to 4e-8; and in some iterations at 0, short of a maximum above it, which
  # moves log_fc by up to 4e-6, and by 6e-5 in the two cases below, whose EMs
  # stop at max_iters.
  # -----------------------------------------------------------------------

  for (cs in names(ref$skbio)) {
    s    <- ref$skbio[[cs]]
    res  <- run(cs)
    cov  <- colnames(s$log_fc)
    far  <- cs %in% c('sim_bc2', 'levels_bc2_ia')
    dist <- function (f, col) f(as_mat(res, col)[, cov], s[[col]])
    expect_true(dist(maxabs, 'log_fc')     < if (far) 1e-4 else 1e-5, info = cs)
    expect_true(dist(maxrel, 'se')         < if (far) 1e-4 else 1e-5, info = cs)
    expect_true(dist(maxrel, 'p_value')    < if (far) 2e-3 else 1e-4, info = cs)
    expect_true(dist(maxrel, 'p_adjusted') < if (far) 2e-3 else 1e-4, info = cs)
    expect_identical(unname(as_mat(res, 'reject')[, cov]), unname(s$reject), info = cs)
  }


  # -----------------------------------------------------------------------
  # ANCOMBC 2.8.1 (whose estimation code is 2.14.0's), on the cases where
  # its bias EM ends at scikit-bio's estimate (data-raw/expected/ancombc.r
  # keeps those): it minimises with nloptr's Nelder-Mead, which stops short
  # too, so the results agree to about 1e-5; to 5e-5 for sim_bc2, where it
  # ends at 0 as SciPy's does (see above).
  # -----------------------------------------------------------------------

  for (cs in names(ref$ancombc)) {
    a   <- ref$ancombc[[cs]]
    res <- run(cs)
    cov <- unique(res$covariate)
    am  <- function (m) { m <- m[, cov, drop = FALSE]; storage.mode(m) <- "double"; unname(m) }
    expect_true(maxabs(as_mat(res, 'log_fc'), am(a$log_fc)) < if (cs == 'sim_bc2') 1e-4 else 1e-5, info = cs)
    expect_true(maxrel(as_mat(res, 'se'), am(a$se)) < 1e-5, info = cs)
    expect_true(maxrel(as_mat(res, 'p_value'), am(a$p_value)) < 1e-3, info = cs)
    expect_identical(unname(as_mat(res, 'reject')), am(a$reject) == 1, info = cs)
    if (!is.null(attr(res, 'sample_fractions')))
      expect_true(maxabs(unname(attr(res, 'sample_fractions')), unname(a$sample_fractions)) < 1e-4, info = cs)
  }


  # -----------------------------------------------------------------------
  # Threads, input types and orientation: identical results
  # -----------------------------------------------------------------------

  tb   <- ref$tables$sim
  x    <- tb$counts
  meta <- tb$data
  sp   <- Matrix::Matrix(x, sparse = TRUE)
  sl   <- slam::as.simple_triplet_matrix(x)

  # Without the records (?mieco), whose histories differ (margin = 2), of
  # the result and of its sensitivity fits.
  no_m <- function (r) {
    r <- no_mieco(r)
    sens <- attr(r, 'sensitivity')
    if (!is.null(sens)) {
      sens$fits <- lapply(sens$fits, no_mieco)
      attr(r, 'sensitivity') <- sens
    }
    r
  }
  for (fn in c('ancombc', 'ancombc2')) {
    f  <- get(fn)
    pc <- if (fn == 'ancombc') 0.5 else 0
    r1 <- f(x, ~ site + ph + smoker, meta, term = 'site', pseudocount = pc, cpus = 1L)
    for (cpus in c(2L, 3L, 8L))
      expect_identical(f(x, ~ site + ph + smoker, meta, term = 'site', pseudocount = pc, cpus = cpus), r1, info = paste(fn, cpus))
    expect_identical(f(sp, ~ site + ph + smoker, meta, term = 'site', pseudocount = pc, cpus = 4L), r1, info = fn)
    expect_identical(f(sl, ~ site + ph + smoker, meta, term = 'site', pseudocount = pc, cpus = 2L), r1, info = fn)
    expect_identical(no_m(f(t(x), ~ site + ph + smoker, meta, term = 'site', margin = 2L, pseudocount = pc, cpus = 2L)), no_m(r1), info = fn)
    expect_identical(no_m(f(Matrix::t(sp), ~ site + ph + smoker, meta, term = 'site', margin = 2L, pseudocount = pc, cpus = 4L)), no_m(r1), info = fn)
    no_f <- function (r) {   # the formula's environment differs
      r <- no_m(r)
      attr(r, 'formula') <- NULL
      sens <- attr(r, 'sensitivity')
      if (!is.null(sens)) {
        sens$fits <- lapply(sens$fits, function (g) { attr(g, 'formula') <- NULL; g })
        attr(r, 'sensitivity') <- sens
      }
      r
    }
    expect_identical(no_f(f(x, 'site + ph + smoker', meta, term = 'site', pseudocount = pc, cpus = 1L)), no_f(r1), info = fn)
    expect_identical(no_f(f(x, '~ site + ph + smoker', meta, term = 'site', pseudocount = pc, cpus = 1L)), no_f(r1), info = fn)
  }

#})
