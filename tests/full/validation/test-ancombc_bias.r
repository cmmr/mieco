# (Validation tier. The build tier's tests/full/build/test-ancombc_bias.r has the rest.)

#test_that("ancombc_bias", {

  # ancombc2(bias_counts =): scikit-bio 0.7.4's ancombc2(aggregator =)
  # (data-raw/expected/ancombc_bias.py), with its EM's M-steps finished
  # (ancombc_exact.py) and as they are, and ANCOMBC 2.16.0's
  # ancombc2(data =, aggregate_data =) with its sensitivity analysis and
  # post-hoc tests (data-raw/expected/ancombc_bias.r); invariances,
  # threading, input types, sample matching and argument checks.

  ref   <- readRDS(file.path('..', 'expected', 'ancombc_bias.rds'))
  exact <- readRDS(file.path('..', 'expected', 'ancombc_bias_exact.rds'))

  as_mat <- function (res, col) {
    cov <- unique(res$covariate)
    matrix(res[[col]], ncol = length(cov), byrow = TRUE,
           dimnames = list(unique(res$feature), cov))
  }
  maxabs <- function (a, b) { ok <- is.finite(a) & is.finite(b); max(c(0, abs(a[ok] - b[ok]))) }
  maxrel <- function (a, b) {
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300)))
  }
  no_m <- function (r) {
    r <- no_mieco(r)
    sens <- attr(r, 'sensitivity')
    if (!is.null(sens)) {
      sens$fits <- lapply(sens$fits, no_mieco)
      attr(r, 'sensitivity') <- sens
    }
    r
  }


  # -----------------------------------------------------------------------
  # scikit-bio: biases and sampling fractions from the ASVs, the fit of
  # their sums by genus. With every M-step of its EM finished, the results
  # are the same but for rounding (measured: log_fc to 9e-13, p-values to
  # 2e-12); as it is, its M-steps stop short (see test-ancombc.r), agg_pc's in
  # an EM that runs to max_iters.
  # -----------------------------------------------------------------------

  for (cs in names(exact)) {
    s   <- ref$skbio[[cs]]
    tb  <- ref$tables[[s$table]]
    res <- ancombc2(
      tb$sums, s$formula, tb$data, term = s$groups, pseudocount = s$pseudocount,
      p_adjust = 'holm', sensitivity = FALSE, bias_counts = tb$asv, cpus = 1L )
    cov <- colnames(s$log_fc)
    expect_true(maxabs(as_mat(res, 'log_fc')[, cov], s$log_fc) < 1e-5, info = cs)
    expect_true(maxrel(as_mat(res, 'p_value')[, cov], s$p_value) < 1e-5, info = cs)
    expect_true(maxrel(as_mat(res, 'se')[, cov], s$se) < 1e-7, info = cs)
    expect_identical(unname(as_mat(res, 'reject')[, cov]), unname(s$reject), info = cs)
    s   <- exact[[cs]]

    expect_identical(unique(res$feature), rownames(s$log_fc), info = cs)
    expect_true(maxabs(as_mat(res, 'log_fc')[, cov], s$log_fc) < 1e-10, info = cs)
    for (col in c('se', 'p_value', 'p_adjusted'))
      expect_true(maxrel(as_mat(res, col)[, cov], s[[col]]) < 1e-9, info = paste(cs, col))
    expect_identical(unname(as_mat(res, 'reject')[, cov]), unname(s$reject), info = cs)

    b <- attr(res, 'bias')[cov, ]
    expect_true(maxabs(b[, 'delta_em'],  s$bias[, 'delta_em'])  < 1e-10, info = cs)
    expect_true(maxabs(b[, 'delta_wls'], s$bias[, 'delta_wls']) < 1e-10, info = cs)
    expect_true(maxrel(b[, 'var_delta'], s$bias[, 'var_delta']) < 1e-9, info = cs)
    expect_identical(attr(res, 'n_iters')[cov], s$n_iters, info = cs)
    expect_true(maxabs(unname(attr(res, 'sample_fractions')), s$sample_fractions) < 1e-10, info = cs)
    expect_identical(names(attr(res, 'sample_fractions')), rownames(tb$sums), info = cs)

    if (is.null(s$groups)) next
    expect_identical(attr(res, 'dof'), s$dof, info = cs)
    g <- ancombc_global(res, cpus = 1L)
    expect_identical(g$feature, s$global$feature, info = cs)
    expect_true(maxrel(g$w, s$global$w) < 1e-9, info = cs)
    expect_true(maxrel(g$p_value, s$global$p) < 1e-9, info = cs)
    expect_identical(g$reject, s$global$reject, info = cs)
    pw <- ancombc_pairwise(res, cpus = 1L)
    expect_identical(pw$feature, s$pairwise$feature, info = cs)
    expect_true(maxabs(pw$log_fc, s$pairwise$log_fc) < 1e-10, info = cs)
    expect_true(maxrel(pw$se, s$pairwise$se) < 1e-9, info = cs)
    expect_true(maxrel(pw$p_value, s$pairwise$p) < 1e-9, info = cs)
    expect_identical(pw$reject, s$pairwise$reject, info = cs)
    tr <- ancombc_trend(res, n_bootstraps = 20L, cpus = 1L)
    expect_true(maxabs(tr$w, s$trend$w) < 1e-5, info = cs)   # a QP solution
  }


  # -----------------------------------------------------------------------
  # ANCOMBC 2.16.0, data = the ASVs, aggregate_data = their genus sums or
  # the prevalent ASVs; its sensitivity analysis adds each pseudocount to
  # both tables, as mieco does. Where its EM converges the results agree
  # to about 1e-8; agg_pc's runs to max_iters on nloptr's path, not
  # SciPy's, and agrees to 1e-5.
  # -----------------------------------------------------------------------

  n_post <- 0L
  for (cs in names(ref$ancombc)) {
    a   <- ref$ancombc[[cs]]
    tb  <- ref$tables[[a$table]]
    res <- ancombc2(
      a$counts, a$formula, tb$data, term = a$groups, pseudocount = a$pseudocount,
      p_adjust = 'holm', sensitivity = a$sensitivity, bias_counts = tb$asv, cpus = 2L )
    cov <- unique(res$covariate)
    f   <- unique(res$feature)
    am  <- function (m) unname(m[f, cov])
    tol <- if (cs == 'agg_pc') 1e-5 else 1e-7

    expect_true(maxabs(as_mat(res, 'log_fc'), am(a$log_fc)) < tol, info = cs)
    expect_true(maxrel(as_mat(res, 'se'), am(a$se)) < tol, info = cs)
    expect_true(maxrel(as_mat(res, 'p_value'), am(a$p_value)) < 100 * tol, info = cs)
    expect_identical(unname(as_mat(res, 'reject')), am(a$reject), info = cs)
    sf <- attr(res, 'sample_fractions')
    expect_true(maxabs(sf, a$sample_fractions[names(sf)]) < tol, info = cs)

    if (a$sensitivity) {
      expect_identical(unname(as_mat(res, 'passed_ss')), am(a$passed_ss), info = cs)
      expect_identical(unname(as_mat(res, 'reject_robust')), am(a$reject_robust), info = cs)
    }

    if (is.null(a$global)) next
    n_post <- n_post + 1L
    g <- ancombc_global(res)
    i <- match(a$global$taxon, g$feature)
    expect_true(maxrel(g$w[i], a$global$W) < 1e-6, info = cs)
    expect_true(maxrel(g$p_value[i], a$global$p_val) < 1e-6, info = cs)
    expect_identical(g$reject[i], a$global$diff_abn, info = cs)
    expect_identical(g$passed_ss[i], a$global$passed_ss, info = cs)

    pw   <- ancombc_pairwise(res)
    cols <- grep('^lfc_', names(a$pairwise), value = TRUE)
    expect_identical(length(cols), length(unique(pw$comparison)), info = cs)
    byrow <- function (pre) as.vector(t(as.matrix(a$pairwise[sub('^lfc_', pre, cols)])))
    expect_identical(pw$feature, rep(a$pairwise$taxon, each = length(cols)), info = cs)
    expect_true(maxabs(pw$log_fc, byrow('lfc_')) < 1e-7, info = cs)
    expect_true(maxrel(pw$p_adjusted, byrow('q_')) < 1e-6, info = cs)
    expect_identical(pw$reject, byrow('diff_'), info = cs)
    expect_identical(pw$passed_ss, byrow('passed_ss_'), info = cs)

    tr <- ancombc_trend(res, n_bootstraps = 20L)
    it <- match(a$trend$taxon, tr$feature)
    expect_true(maxabs(tr$w[it], a$trend$W) < 1e-6, info = cs)
    # The trend test's sensitivity analysis uses the global test's
    # decisions, as ANCOMBC's.
    expect_identical(tr$passed_ss[it], a$trend$passed_ss, info = cs)
  }
  expect_identical(n_post, 2L)


  # -----------------------------------------------------------------------
  # Invariances: the same table as `bias_counts` is the same as none; the
  # biases and sampling fractions are those of the bias table's own fit
  # -----------------------------------------------------------------------

  tb   <- ref$tables$agg
  x    <- tb$asv
  sums <- tb$sums
  meta <- tb$data
  for (pc in c(0, 1)) {
    r0 <- ancombc2(x, ~ site + ph, meta, term = 'site', pseudocount = pc, cpus = 1L)
    r1 <- ancombc2(x, ~ site + ph, meta, term = 'site', pseudocount = pc, bias_counts = x, cpus = 1L)
    expect_identical(no_m(r1), no_m(r0), info = pc)
    rb <- ancombc2(sums, ~ site + ph, meta, term = 'site', pseudocount = pc, sensitivity = FALSE,
                   bias_counts = x, cpus = 1L)
    for (a in c('bias', 'n_iters', 'sample_fractions'))
      expect_identical(attr(rb, a), attr(r0, a), info = paste(pc, a))
  }

  # -----------------------------------------------------------------------
  # Threads, input types and orientation: identical results
  # -----------------------------------------------------------------------

  r1 <- ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = x, cpus = 1L)
  sp <- Matrix::Matrix(x, sparse = TRUE)
  expect_identical(no_m(ancombc2(Matrix::Matrix(sums, sparse = TRUE), ~ site + ph, meta, term = 'site', bias_counts = sp, cpus = 4L)), no_m(r1))
  expect_identical(no_m(ancombc2(slam::as.simple_triplet_matrix(sums), ~ site + ph, meta, term = 'site', bias_counts = sp, cpus = 3L)), no_m(r1))
  expect_identical(no_m(ancombc2(t(sums), ~ site + ph, meta, term = 'site', margin = 2L, bias_counts = Matrix::t(sp), cpus = 2L)), no_m(r1))

#})
