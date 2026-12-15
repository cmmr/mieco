#test_that("ancombc_bias", {

  # ancombc2(bias_counts =): scikit-bio 0.7.4's ancombc2(aggregator =)
  # (data-raw/expected/ancombc_bias.py) and ANCOMBC 2.16.0's
  # ancombc2(data =, aggregate_data =) with its sensitivity analysis and
  # post-hoc tests (data-raw/expected/ancombc_bias.r); invariances,
  # threading, input types, sample matching and argument checks.

  ref <- readRDS(file.path('expected', 'ancombc_bias.rds'))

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
  # their sums by genus
  # -----------------------------------------------------------------------

  expect_identical(length(ref$skbio), 3L)
  for (cs in names(ref$skbio)) {
    s   <- ref$skbio[[cs]]
    tb  <- ref$tables[[s$table]]
    res <- ancombc2(
      tb$sums, s$formula, tb$data, term = s$groups, pseudocount = s$pseudocount,
      p_adjust = 'holm', sensitivity = FALSE, bias_counts = tb$asv, cpus = 1L )
    cov <- colnames(s$log_fc)

    expect_identical(unique(res$feature), rownames(s$log_fc), info = cs)
    expect_true(maxabs(as_mat(res, 'log_fc')[, cov], s$log_fc) < 1e-8, info = cs)
    for (col in c('se', 'p_value', 'p_adjusted'))
      expect_true(maxrel(as_mat(res, col)[, cov], s[[col]]) < 1e-7, info = paste(cs, col))
    expect_identical(unname(as_mat(res, 'reject')[, cov]), unname(s$reject), info = cs)

    b <- attr(res, 'bias')[cov, ]
    expect_true(maxabs(b[, 'delta_em'],  s$bias[, 'delta_em'])  < 1e-8, info = cs)
    expect_true(maxabs(b[, 'delta_wls'], s$bias[, 'delta_wls']) < 1e-8, info = cs)
    expect_true(maxrel(b[, 'var_delta'], s$bias[, 'var_delta']) < 1e-7, info = cs)
    expect_identical(attr(res, 'n_iters')[cov], s$n_iters, info = cs)
    expect_true(maxabs(unname(attr(res, 'sample_fractions')), s$sample_fractions) < 1e-8, info = cs)
    expect_identical(names(attr(res, 'sample_fractions')), rownames(tb$sums), info = cs)

    if (is.null(s$groups)) next
    expect_identical(attr(res, 'dof'), s$dof, info = cs)
    g <- ancombc_global(res, cpus = 1L)
    expect_identical(g$feature, s$global$feature, info = cs)
    expect_true(maxrel(g$w, s$global$w) < 1e-7, info = cs)
    expect_true(maxrel(g$p_value, s$global$p) < 1e-6, info = cs)
    expect_identical(g$reject, s$global$reject, info = cs)
    pw <- ancombc_pairwise(res, cpus = 1L)
    expect_identical(pw$feature, s$pairwise$feature, info = cs)
    expect_true(maxabs(pw$log_fc, s$pairwise$log_fc) < 1e-8, info = cs)
    expect_true(maxrel(pw$se, s$pairwise$se) < 1e-7, info = cs)
    expect_true(maxrel(pw$p_value, s$pairwise$p) < 1e-6, info = cs)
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

  expect_identical(length(ref$ancombc), 4L)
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
  ts <- ref$tables$sparse
  r0 <- ancombc2(ts$asv, ~ trt + age, ts$data, cpus = 1L)
  expect_identical(no_m(ancombc2(ts$asv, ~ trt + age, ts$data, bias_counts = ts$asv, cpus = 1L)), no_m(r0))

  # The fits of the sensitivity analysis are the same calls at each
  # pseudocount, with `bias_counts`.
  rs <- ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = x, cpus = 1L)
  for (k in 1:3) {
    pc <- c(0.1, 0.5, 1)[[k]]
    expect_identical(
      no_mieco(attr(rs, 'sensitivity')$fits[[k]]),
      no_mieco(ancombc2(sums, ~ site + ph, meta, term = 'site', pseudocount = pc,
                        sensitivity = FALSE, bias_counts = x, cpus = 1L)), info = pc )
  }

  # -----------------------------------------------------------------------
  # Threads, input types and orientation: identical results
  # -----------------------------------------------------------------------

  r1 <- ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = x, cpus = 1L)
  for (cpus in c(2L, 3L, 8L))
    expect_identical(ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = x, cpus = cpus), r1, info = cpus)
  sp <- Matrix::Matrix(x, sparse = TRUE)
  sl <- slam::as.simple_triplet_matrix(x)
  expect_identical(no_m(ancombc2(Matrix::Matrix(sums, sparse = TRUE), ~ site + ph, meta, term = 'site', bias_counts = sp, cpus = 4L)), no_m(r1))
  expect_identical(no_m(ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = sl, cpus = 2L)), no_m(r1))
  expect_identical(no_m(ancombc2(slam::as.simple_triplet_matrix(sums), ~ site + ph, meta, term = 'site', bias_counts = sp, cpus = 3L)), no_m(r1))
  expect_identical(no_m(ancombc2(t(sums), ~ site + ph, meta, term = 'site', margin = 2L, bias_counts = t(x), cpus = 2L)), no_m(r1))
  expect_identical(no_m(ancombc2(t(sums), ~ site + ph, meta, term = 'site', margin = 2L, bias_counts = Matrix::t(sp), cpus = 2L)), no_m(r1))


  # -----------------------------------------------------------------------
  # Samples: matched by name (others left out), else by position
  # -----------------------------------------------------------------------

  r1 <- ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = x, cpus = 1L)
  o  <- rev(seq_len(nrow(x)))
  extra <- rbind(x[o, ], X1 = x[1, ] + 1L)
  expect_identical(no_m(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = extra, cpus = 1L)), no_m(r1))
  ux <- unname(x)
  expect_identical(no_m(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = ux, cpus = 1L)), no_m(r1))
  e <- tryCatch(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = x[-2, ], cpus = 1L), error = identity)
  expect_true(inherits(e, 'mieco_match_error'))
  expect_identical(e$arg, 'bias_counts')
  expect_identical(e$samples, rownames(x)[[2]])
  expect_error(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = ux[-2, ], cpus = 1L),
               '`bias_counts` has 29 samples, but `counts` has 30 samples', class = 'mieco_match_error')
  dup <- x; rownames(dup)[2] <- rownames(dup)[1]
  expect_error(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = dup, cpus = 1L),
               'duplicate sample names', class = 'mieco_match_error')

  # Samples left out for a missing value: by name, and by position (the
  # same samples left out of `bias_counts`), sensitivity fits included.
  mna <- meta; mna$ph[c(3, 17)] <- NA
  keep <- -c(3, 17)
  ref1 <- ancombc2(sums[keep, ], ~ site + ph, meta[keep, ], term = 'site', bias_counts = x[keep, ], cpus = 1L)
  r2 <- suppressWarnings(ancombc2(sums, ~ site + ph, mna, term = 'site', bias_counts = x, cpus = 1L))
  expect_identical(no_m(r2), no_m(ref1))
  us <- unname(sums)
  r3 <- suppressWarnings(ancombc2(us, ~ site + ph, mna, term = 'site', bias_counts = ux, cpus = 1L))
  r4 <- ancombc2(us[keep, ], ~ site + ph, meta[keep, ], term = 'site', bias_counts = ux[keep, ], cpus = 1L)
  no_d <- function (r) {   # the design's row names: the samples' names, or none
    r <- no_m(r)
    attr(r, 'design') <- NULL
    sens <- attr(r, 'sensitivity')
    sens$fits <- lapply(sens$fits, function (g) { attr(g, 'design') <- NULL; g })
    attr(r, 'sensitivity') <- sens
    r
  }
  expect_identical(no_d(r3), no_d(r4))
  r5 <- suppressWarnings(ancombc2(t(us), ~ site + ph, mna, term = 'site', margin = 2L, bias_counts = Matrix::t(Matrix::Matrix(ux, sparse = TRUE)), cpus = 1L))
  expect_identical(no_m(r5)[seq_along(r5)], no_m(r3)[seq_along(r3)])
  expect_identical(attr(r5, 'bias'), attr(r3, 'bias'))


  # -----------------------------------------------------------------------
  # Argument checks and interactions
  # -----------------------------------------------------------------------

  expect_false('bias_counts' %in% names(formals(ancombc)))
  expect_null(formals(ancombc2)$bias_counts)

  # `zeros` closes each sample to proportions, on another scale.
  e <- tryCatch(ancombc2(sums, ~ site, meta, zeros = 'multiplicative', bias_counts = x), error = identity)
  expect_true(inherits(e, 'mieco_input_error'))
  expect_identical(e$arg, 'bias_counts')
  expect_true(grepl('`zeros`', conditionMessage(e)))

  chk <- function (b, msg) {
    e <- tryCatch(ancombc2(sums, ~ site, meta, sensitivity = FALSE, bias_counts = b, cpus = 1L), error = identity)
    expect_true(inherits(e, 'mieco_input_error'), info = msg)
    expect_identical(e$arg, 'bias_counts', info = msg)
    expect_true(grepl(msg, conditionMessage(e), fixed = TRUE), info = msg)
  }
  bad <- x; bad[1, 1] <- -1L
  chk(bad, '`bias_counts` must not contain negative values')
  bad <- x * 1; bad[1, 1] <- NA
  chk(bad, '`bias_counts` must not contain NA')
  chk(x[, 1, drop = FALSE], '`bias_counts` must have at least 2 features')
  bad <- x; storage.mode(bad) <- 'character'
  chk(bad, '`bias_counts` must be numeric')
  chk(mean, '`bias_counts` must be a valid numeric matrix')
  # A sample with no counts: an error with zeros as missing values, as for
  # `counts`.
  bad <- x; bad[4, ] <- 0L
  chk(bad, 'A sample has only zeros in `bias_counts`')
  expect_true(all(is.finite(ancombc2(sums, ~ site, meta, pseudocount = 1, sensitivity = FALSE, bias_counts = bad, cpus = 1L)$log_fc)))

  # The default sensitivity pseudocounts are on the scale of counts.
  expect_warning(ancombc2(sums, ~ site, meta, bias_counts = x / rowSums(x), cpus = 1L), '`bias_counts` are not whole numbers')
  expect_silent(ancombc2(sums, ~ site, meta, sensitivity = c(1e-4, 1e-3), bias_counts = x / rowSums(x), cpus = 1L))

  # Through da_test().
  d <- da_test(sums, 'ancombc2', data = meta, formula = ~ site + ph, bias_counts = x, cpus = 1L)
  expect_identical(attr(d, 'bias'), attr(ancombc2(sums, ~ site + ph, meta, bias_counts = x, cpus = 1L), 'bias'))

#})
