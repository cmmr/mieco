# (Validation tier. The build tier's tests/full/build/test-paired_stratified.r has the rest.)

#test_that("paired and stratified two-sample tests", {

  # `subjects` (the signed rank test, the paired t-test) and `strata` (the
  # stratified rank-sum test) on alpha_wilcoxon(), alpha_ttest(),
  # da_wilcoxon() and da_ttest(), and da_wilcoxon()'s generalized fold
  # change: against R 4.6.2's wilcox.test(paired = TRUE) and t.test(paired
  # = TRUE) (data-raw/expected/paired_tests.r), coin's blocked
  # wilcox_test() and SIAMCAT's check.associations()
  # (data-raw/expected/strat_tests.r), and hand computations; threading,
  # the wrappers, edge cases and argument checks.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  walsh <- function (d) { w <- outer(d, d, '+'); sort(w[!lower.tri(w)]) / 2 }

  ref <- readRDS(file.path('..', 'expected', 'paired_tests.rds'))
  lookup <- function (a, b, conf.level = 0.95) {
    a <- unname(a); b <- unname(b)
    for (e in ref$tests)
      if (identical(e$a, a) && identical(e$b, b) && identical(e$conf.level, conf.level))
        return (e)
    stop('No stored paired test for these samples: rerun data-raw/expected/paired_tests.r.')
  }


  #--------------------------------------------------------
  # Single comparisons, against wilcox.test() and t.test().
  #--------------------------------------------------------
  check_pair <- function (a, b, conf.level = 0.95, info = '') {
    e   <- lookup(a, b, conf.level)
    k   <- length(a)
    x   <- c(a, b)
    grp <- rep(c('p', 'q'), each = k)
    sub <- rep(sprintf('s%02d', seq_len(k)), 2)
    r   <- alpha_wilcoxon(x, grp, subjects = sub, conf_level = conf.level, cpus = 1)
    wt  <- e$wt
    d   <- a - b
    expect_identical(r$n_pairs, k, info = info)
    expect_identical(r$v, unname(wt$statistic), info = info)
    expect_true(maxrel(r$p_value, wt$p.value) < 1e-12, info = info)
    expect_identical(r$median_diff, as.double(median(d)), info = info)
    expect_identical(r$pseudo_median, median(walsh(d)), info = info)
    noties <- k < 50 && !anyDuplicated(abs(d)) && all(d != 0)
    if (noties) {
      expect_identical(c(r$pseudo_median, r$ci_lower, r$ci_upper), unname(c(wt$estimate, wt$conf.int)), info = info)
    }
    else {
      # The normal approximation's interval, as order statistics.
      N  <- k * (k + 1) / 2
      tt <- table(d)
      sg <- sqrt(k * (k + 1) * (2 * k + 1) / 24 - sum(tt^3 - tt) / 48)
      q  <- ceiling(N / 2 - qnorm(1 - (1 - conf.level) / 2) * sg - 0.5)
      ci <- if (q < 1) c(-Inf, Inf) else walsh(d)[c(q, N + 1 - q)]
      expect_identical(c(r$ci_lower, r$ci_upper), ci, info = info)
    }
    tr <- alpha_ttest(x, grp, subjects = sub, conf_level = conf.level, cpus = 1)
    expect_identical(tr$n_pairs, k)
    if (is.null(e$tt)) {
      expect_true(all(is.nan(c(tr$t, tr$p_value, tr$ci_lower))), info = info)
    }
    else {
      expect_true(maxrel(
        c(tr$diff, tr$t, tr$dof, tr$p_value, tr$ci_lower, tr$ci_upper),
        unname(c(e$tt$estimate, e$tt$statistic, e$tt$parameter, e$tt$p.value, e$tt$conf.int)) ) < 1e-12, info = info)
      # mean() matches R's to the last bit where R's long double is wider
      # than double; without one (R-hub's nold, valgrind) its refinement step
      # can land one unit in the last place away.
      if (isTRUE(.Machine$longdouble.digits > 53))
        expect_identical(c(tr$mean1, tr$mean2), c(mean(a), mean(b)))
      else
        expect_true(maxrel(c(tr$mean1, tr$mean2), c(mean(a), mean(b))) < 1e-15)
      expect_true(maxrel(tr$cohen_d, mean(d) / sd(d)) < 1e-14)
    }
    invisible(r)
  }

  v <- ref$v
  r <- check_pair(c(1, 2, 3, 4), c(1, 2, 3, 4), info = 'all zero')
  expect_identical(c(r$v, r$p_value, r$pseudo_median), c(0, 1, 0))


  #--------------------------------------------------------
  # Metrics, three groups, pairwise; a subject in one group
  # only; missing values.
  #--------------------------------------------------------
  x    <- ref$x
  g    <- ref$g
  subj <- ref$subj
  meta <- data.frame(row.names = rownames(x), g = g, subj = subj)
  expect_message(
    r <- suppressWarnings(alpha_wilcoxon(x, 'g', meta, pairwise = TRUE, subjects = 'subj', cpus = 1)),
    '1 subject with a sample in only one of "a" and "b" was left out' )
  rt <- suppressMessages(suppressWarnings(
    alpha_ttest(x, 'g', meta, pairwise = TRUE, subjects = 'subj', cpus = 1) ))
  expect_identical(names(rt), c('metric', 'group1', 'group2', 'n_pairs', 'mean1', 'mean2', 'diff',
                                'ci_lower', 'ci_upper', 't', 'dof', 'cohen_d', 'p_value', 'p_adjusted'))
  for (i in seq_len(nrow(r))) {
    s1 <- subj[g == r$group1[i]]; s2 <- subj[g == r$group2[i]]
    s  <- sort(intersect(s1, s2))
    a  <- x[g == r$group1[i], r$metric[i]][match(s, s1)]
    b  <- x[g == r$group2[i], r$metric[i]][match(s, s2)]
    ok <- !is.na(a) & !is.na(b)
    e  <- lookup(a[ok], b[ok])
    expect_identical(r$n_pairs[i], sum(ok), info = i)
    expect_identical(r$v[i], unname(e$wt$statistic), info = i)
    expect_true(maxrel(r$p_value[i], e$wt$p.value) < 1e-12, info = i)
    expect_true(maxrel(c(rt$t[i], rt$p_value[i]), unname(c(e$tt$statistic, e$tt$p.value))) < 1e-12, info = i)
  }
  expect_null(attr(rt, 'var_equal'))


  #--------------------------------------------------------
  # Argument checks.
  #--------------------------------------------------------
  gg <- rep(c('p', 'q'), each = 6)
  # NA subjects: those samples are left out, with a warning.
  expect_warning(
    r <- suppressMessages(alpha_wilcoxon(v, gg, subjects = c(NA, 2:6, 1:6), cpus = 1)),
    'missing value' )


  #--------------------------------------------------------
  # da_wilcoxon() and da_ttest() with `subjects`: the alpha_
  # tests of each feature's normalized values.
  #--------------------------------------------------------
  set.seed(11)
  cnt <- matrix(rpois(16 * 30, 8) * rbinom(16 * 30, 1, 0.8), 16, 30,
                dimnames = list(sprintf('S%02d', 1:16), sprintf('f%02d', 1:30)))
  big_cnt <- matrix(rpois(60 * 400, 5), 60, 400)
  bg <- rep(c('a', 'b'), each = 30)
  bs <- c(1:30, 30:1)
  for (fn in list(da_wilcoxon, da_ttest)) {
    r1 <- fn(big_cnt, bg, subjects = bs, pseudocount = 0.5, cpus = 1)
    for (cpus in c(2, 4)) expect_identical(r1, fn(big_cnt, bg, subjects = bs, pseudocount = 0.5, cpus = cpus))
  }
  ab <- matrix(rnorm(60 * 200), 60, 200)
  r1 <- alpha_wilcoxon(ab, bg, subjects = bs, cpus = 1)
  for (cpus in c(2, 4)) expect_identical(r1, alpha_wilcoxon(ab, bg, subjects = bs, cpus = cpus))

#})
