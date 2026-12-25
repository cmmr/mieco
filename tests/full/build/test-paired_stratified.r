# (Build tier. The validation tier's tests/full/validation/test-paired_stratified.r has the rest.)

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
  # mieco's signed rank distribution (no [pq]signrank()).
  #--------------------------------------------------------
  sd4 <- .Call(C_signrank_dist, c(4L, 0L, 4L))
  V   <- vapply(0:15, function (s) sum(which(bitwAnd(s, 2^(0:3)) > 0)), 0)
  expect_equal(sd4[[1]], as.vector(table(factor(V, 0:10))) / 16, tolerance = 1e-15)
  expect_identical(sd4[[2]], 1)
  expect_identical(sd4[[3]], sd4[[1]])
  expect_error(.Call(C_signrank_dist, 2000L), 'differences')
  # The exact interval's rank: qsignrank()'s, and the next rank where
  # P(V <= q) is the tail itself (n = 4: P(V <= 0) = 1 / 16).
  expect_identical(signrank_ci_rank(0.025, 6L), 1)
  expect_identical(signrank_ci_rank(1 / 16, 4L), 1)
  expect_identical(signrank_ci_rank(0.025, 3L), 0)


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
    if (k < 50 || all(d != 0)) {
      expect_identical(r$v, unname(wt$statistic), info = info)
      expect_true(maxrel(r$p_value, wt$p.value) < 1e-12, info = info)
    }
    else {
      # R 4.6.2 leaves the zeros out before it ranks; mieco ranks them (Pratt
      # 1959; as R-devel, and tests/full/expected/core_wilcoxon.rds).
      nz <- d[d != 0]
      expect_identical(unname(wt$statistic), sum(rank(abs(nz))[nz > 0]), info = info)
      ri <- rank(abs(d)); v0 <- sum(ri[d > 0]); ri <- ri[d != 0]
      expect_identical(r$v, v0, info = info)
      z  <- (abs(v0 - sum(ri) / 2) - 0.5) / sqrt(sum(ri^2) / 4)
      expect_true(maxrel(r$p_value, 2 * pnorm(-z)) < 1e-12, info = info)
    }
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
        # (Held to the size of the values, not of the mean: where they
        # cancel, the core's sum is the exact one and R's plain one isn't.)
        expect_true(all(abs(c(tr$mean1, tr$mean2) - c(mean(a), mean(b))) <= 4e-16 * c(max(abs(a)), max(abs(b)))))
      expect_true(maxrel(tr$cohen_d, mean(d) / sd(d)) < 1e-14)
    }
    invisible(r)
  }

  v <- ref$v
  for (cl in c(0.8, 0.95, 0.99)) check_pair(v[1:6], v[7:12], cl, info = cl)
  r <- check_pair(v[1:3], v[7:9])
  expect_identical(c(r$ci_lower, r$ci_upper), c(-Inf, Inf))
  check_pair(v[1], v[7])
  check_pair(v[1:2], v[7:8])

  # Ties, zeros (Pratt's ranks in the exact test), all zero, ties of
  # opposite sign, ties and zeros.
  check_pair(c(5, 7, 8, 8, 9, 12, 4), c(3, 5, 6, 6, 9, 13, 4), info = 'ties')
  check_pair(c(5, 7, 8, 9, 12, 4, 6), c(5, 5, 8, 6, 10, 4, 7), info = 'zeros')
  check_pair(c(3, 1, 5, 2, 6), c(1, 3, 2, 5, 4), info = 'opposite')
  check_pair(c(2.5, 4, 1, 7, 3, 3), c(1, 4, 2, 5, 3, 1), info = 'both')

  # The normal approximation: its interval is the one wilcox.test() finds
  # by uniroot(), to its tolerance.
  big <- ref$big
  for (cl in c(0.9, 0.95)) {
    r  <- check_pair(big[1:60], big[61:120] - 0.2, cl, info = cl)
    wt <- lookup(big[1:60], big[61:120] - 0.2, cl)$wt
    expect_true(max(abs(c(r$pseudo_median, r$ci_lower, r$ci_upper) - c(wt$estimate, wt$conf.int))) < 1e-3)
  }
  tb <- ref$tb
  check_pair(tb[1:55], tb[56:110], info = 'tb')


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
  # `data` without row names: rows in the samples' order.
  m0 <- meta; rownames(m0) <- NULL
  expect_identical(no_mieco(suppressMessages(suppressWarnings(alpha_ttest(x, 'g', m0, pairwise = TRUE, subjects = 'subj', cpus = 1)))), no_mieco(rt))
  expect_identical(names(r), c('metric', 'group1', 'group2', 'n_pairs', 'v', 'median_diff',
                               'pseudo_median', 'ci_lower', 'ci_upper', 'p_value', 'p_adjusted'))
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
  for (k in colnames(x)) {
    i <- which(r$metric == k)
    expect_identical(r$p_adjusted[i], p.adjust(r$p_value[i], 'holm'))
  }
  expect_true(isTRUE(attr(r, 'paired')))
  expect_null(attr(rt, 'var_equal'))
  expect_true(startsWith(attr(r, '.mieco')$title, 'Wilcoxon Signed-Rank Test of '))
  expect_identical(alpha_table(r)$statistic, r$v)
  expect_identical(attr(alpha_table(r), 'statistic_name'), 'v')

  # A contrast; the same through alpha_test(); the subjects as values.
  r1 <- suppressMessages(suppressWarnings(alpha_wilcoxon(x, 'g', meta, contrast = c('b', 'c'), subjects = 'subj', cpus = 1)))
  expect_identical(no_mieco(r1)[, -11], no_mieco(r1)[, -11])
  r2 <- suppressMessages(suppressWarnings(alpha_test(x, 'wilcoxon', 'g', meta, contrast = c('b', 'c'), subjects = 'subj', cpus = 1)))
  expect_identical(as.data.frame(r1), as.data.frame(r2))
  r3 <- suppressWarnings(alpha_wilcoxon(x, g, contrast = c('b', 'c'), subjects = subj, cpus = 1))
  expect_identical(r3$p_value, r1$p_value)
  expect_identical(r1$v, r$v[r$group1 == 'b'])
  # A contrast against the other groups pooled needs one sample per side.
  expect_error(
    suppressMessages(alpha_wilcoxon(x, g, contrast = c('a', NA), subjects = subj, cpus = 1)),
    'Subject "P01" has more than one sample in the other groups' )


  #--------------------------------------------------------
  # Argument checks.
  #--------------------------------------------------------
  gg <- rep(c('p', 'q'), each = 6)
  ss <- rep(1:6, 2)
  expect_error(alpha_wilcoxon(v, gg, subjects = ss, strata = ss), 'not both')
  expect_error(alpha_wilcoxon(v, gg, strata_method = 'van_elteren'), 'only used with `strata`')
  expect_error(alpha_wilcoxon(v, gg, strata = ss, strata_method = 'x'), 'arg')
  expect_error(alpha_wilcoxon(v, gg, strata = ss, strata_method = 1), 'coin')
  expect_error(alpha_ttest(v, gg, subjects = ss, var_equal = TRUE), 'paired t-test has one')
  expect_error(alpha_wilcoxon(v, gg, subjects = c(1, 1, 2:6, 1:5)), 'Subject "1" has more than one sample in "p"')
  expect_error(alpha_wilcoxon(v, gg, subjects = c(1:6, 7:12)), 'No subject has a sample in both')
  expect_error(da_ttest(abs(cbind(v, v)), gg, subjects = ss, var_equal = TRUE, norm = 'none'), 'paired t-test has one')
  # NA subjects: those samples are left out, with a warning.
  expect_warning(
    r <- suppressMessages(alpha_wilcoxon(v, gg, subjects = c(NA, 2:6, 1:6), cpus = 1)),
    'missing value' )
  expect_identical(r$n_pairs, 5L)


  #--------------------------------------------------------
  # da_wilcoxon() and da_ttest() with `subjects`: the alpha_
  # tests of each feature's normalized values.
  #--------------------------------------------------------
  set.seed(11)
  cnt <- matrix(rpois(16 * 30, 8) * rbinom(16 * 30, 1, 0.8), 16, 30,
                dimnames = list(sprintf('S%02d', 1:16), sprintf('f%02d', 1:30)))
  grp <- rep(c('pre', 'post'), each = 8)
  sbj <- c(1:8, 8:1)
  w   <- suppressWarnings(da_wilcoxon(cnt, grp, subjects = sbj, contrast = c('post', 'pre'), norm = 'percent', cpus = 1))
  pc  <- cnt / rowSums(cnt)
  aw  <- alpha_wilcoxon(pc, grp, contrast = c('post', 'pre'), subjects = sbj, cpus = 1)
  expect_identical(names(w), c('feature', 'v', 'median_diff', 'gfc', 'mean', 'p_value', 'p_adjusted', 'reject'))
  expect_identical(w$v, aw$v)
  expect_identical(w$p_value, aw$p_value)
  expect_identical(w$median_diff, aw$median_diff)
  expect_identical(w$p_adjusted, p.adjust(w$p_value, 'BH'))
  expect_identical(attr(w, 'n'), c(treatment = 8L, reference = 8L))
  expect_true(isTRUE(attr(w, 'paired')))
  expect_identical(attr(w, '.mieco')$title, 'Wilcoxon Signed-Rank Test')
  expect_true(grepl('tested by Wilcoxon Signed-Rank Test', methods_text(w)[[1]], fixed = TRUE))
  # gfc of the paired samples, by hand.
  probs <- seq(0.1, 0.9, 0.05)
  gfc <- function (a, b, p = probs) mean(quantile(a, p) - quantile(b, p))
  hand <- vapply(1:30, function (f) gfc(pc[9:16, f], pc[1:8, f]), 0)
  expect_true(maxrel(w$gfc, hand) < 1e-12)
  expect_true(maxrel(w$mean, colMeans(pc[c(9:16, 1:8), ])) < 1e-12)

  # Ties and zeros of the signed rank test. Samples of one depth give the same
  # result as counts and as shares (whose differences only rounding tells
  # apart), below 50 pairs and from there on; and a feature absent from both of
  # a pair's samples keeps its rank at any number of pairs.
  for (np in c(20L, 49L, 50L, 70L)) {
    cd <- matrix(rpois(2 * np * 12, 5) * rbinom(2 * np * 12, 1, 0.6), 2 * np, 12, dimnames = list(NULL, paste0('f', 1:12)))
    cd <- cbind(cd, rest = 1000 - rowSums(cd), none = rep(c(1, 0), each = np) * c(3, numeric(np - 1L)))
    sd <- rep(seq_len(np), 2); gd <- rep(c('a', 'b'), each = np)
    cd[, 'rest'] <- cd[, 'rest'] - cd[, 'none']
    wn <- da_wilcoxon(cd, gd, subjects = sd, norm = 'none', cpus = 1)
    wp <- da_wilcoxon(cd, gd, subjects = sd, norm = 'percent', cpus = 1)
    expect_identical(wp$v, wn$v, info = np)
    expect_identical(wp$p_value, wn$p_value, info = np)
    d <- cd[1:np, ] - cd[np + 1:np, ]
    expect_true(any(d == 0) && any(apply((cd / 1000)[1:np, ] - (cd / 1000)[np + 1:np, ], 2, function (v) sum(rank(abs(v))[v > 0])) != wp$v))
    expect_identical(wn$v, unname(apply(d, 2, function (v) sum(rank(abs(v))[v > 0]))), info = np)
    # One pair of np differs: its rank is np.
    expect_identical(wn$v[[14]], as.double(np))
    expect_identical(alpha_wilcoxon(cd / 1000, gd, subjects = sd, cpus = 1)$v, wn$v, info = np)
  }
  r <- alpha_wilcoxon(rep(1, 120), rep(c('a', 'b'), each = 60), subjects = rep(1:60, 2), cpus = 1)
  expect_identical(c(r$v, r$p_value), c(0, 1))

  tt <- da_ttest(cnt, grp, subjects = sbj, contrast = c('post', 'pre'), norm = 'percent', cpus = 1)
  at <- alpha_ttest(pc, grp, contrast = c('post', 'pre'), subjects = sbj, cpus = 1)
  expect_identical(names(tt), c('feature', 'diff', 'ci_lower', 'ci_upper', 't', 'dof', 'sd_diff', 'mean',
                                'p_value', 'p_adjusted', 'reject'))
  expect_identical(c(tt$diff, tt$t, tt$p_value), c(at$diff, at$t, at$p_value))
  i <- 9:16; j <- match(sbj[9:16], sbj[1:8])
  expect_true(maxrel(tt$sd_diff, apply(pc[i, ] - pc[j, ], 2, sd)) < 1e-12)
  expect_null(attr(tt, 'var_equal'))

  # With rclr, a pair with a missing value is left out of that feature.
  rr <- da_wilcoxon(cnt, grp, subjects = sbj, norm = 'rclr', cpus = 1)
  rc <- normalize(cnt, 'rclr')
  rc[cnt == 0] <- NA
  ar <- suppressWarnings(alpha_wilcoxon(as.matrix(unclass(rc)), grp, subjects = sbj, cpus = 1))
  expect_true(maxrel(rr$p_value, ar$p_value) < 1e-12)

  # Through da_test(); identical for any number of threads.
  d1 <- da_test(cnt, 'wilcoxon', grp, subjects = sbj, norm = 'percent', cpus = 1)
  expect_identical(as.data.frame(d1), as.data.frame(suppressWarnings(da_wilcoxon(cnt, grp, subjects = sbj, norm = 'percent', cpus = 1))))
  big_cnt <- matrix(rpois(60 * 400, 5), 60, 400)
  bg <- rep(c('a', 'b'), each = 30)
  r1 <- da_wilcoxon(big_cnt, bg, strata = rep(1:3, 20), pseudocount = 0.5, cpus = 1)
  for (cpus in c(2, 4)) expect_identical(r1, da_wilcoxon(big_cnt, bg, strata = rep(1:3, 20), pseudocount = 0.5, cpus = cpus))


  #--------------------------------------------------------
  # Stratified: coin's blocked Wilcoxon test.
  #--------------------------------------------------------
  sref <- readRDS(file.path('..', 'expected', 'strat_tests.rds'))
  for (e in sref$coin) {
    r <- suppressMessages(alpha_wilcoxon(e$y, e$g, strata = e$block, cpus = 1))
    expect_true(maxrel(r$p_value, e$p) < 1e-10)
    expect_true(maxrel(r$z, e$z) < 1e-10)
  }
  expect_identical(names(r), c('metric', 'group1', 'group2', 'n1', 'n2', 'w', 'z', 'auc', 'median_diff', 'p_value'))
  e <- sref$coin[[5]]
  expect_message(alpha_wilcoxon(e$y, e$g, strata = e$block, cpus = 1), '1 stratum with samples of only one of "a" and "b" was left out')

  # One stratum: the unstratified W (van Elteren's: over N + 1) and auc, by
  # every method.
  e  <- sref$coin[[4]]
  r0 <- alpha_wilcoxon(e$y, e$g, cpus = 1)
  for (sm in c('coin', 'within', 'van_elteren')) {
    r <- alpha_wilcoxon(e$y, e$g, strata = e$block, strata_method = sm, cpus = 1)
    w <- if (sm == 'van_elteren') r0$w * (1 / 10) else r0$w
    expect_identical(c(r$w, r$auc, r$median_diff), c(w, r0$auc, r0$median_diff), info = sm)
    expect_true(maxrel(r$p_value, sref$coin[[4]]$p) < 1e-12, info = sm)
  }

  # Blocks, and van Elteren's weights, by hand.
  e  <- sref$coin[[3]]
  y2 <- round(e$y * 2)
  hand <- function (y, g, b, ve) {
    W <- E <- V <- U <- M <- 0
    for (s in unique(b)) {
      i  <- b == s; rk <- rank(y[i]); n1 <- sum(g[i] == 'a'); n2 <- sum(g[i] == 'b'); N <- n1 + n2
      if (!n1 || !n2) next
      tt <- table(rk); u <- sum(rk[g[i] == 'a']) - n1 * (n1 + 1) / 2
      wb <- if (ve) 1 / (N + 1) else 1
      W <- W + wb * u; E <- E + wb * n1 * n2 / 2
      V <- V + wb^2 * n1 * n2 / 12 * ((N + 1) - sum(tt^3 - tt) / (N * (N - 1)))
      U <- U + u; M <- M + n1 * n2
    }
    z <- (W - E) / sqrt(V)
    c(w = W, z = z, auc = U / M, p = 2 * pnorm(-abs(z)))
  }
  for (ve in c(FALSE, TRUE)) {
    r <- alpha_wilcoxon(y2, e$g, strata = e$block, strata_method = if (ve) 'van_elteren' else 'within', cpus = 1)
    expect_true(maxrel(c(r$w, r$z, r$auc, r$p_value), hand(y2, e$g, e$block, ve)) < 1e-12, info = ve)
  }
  expect_identical(attr(r, 'strata_method'), 'van_elteren')
  expect_identical(attr(r, '.mieco')$title, 'van Elteren Test of y2')
  # coin's ranks all the values: with strata at different levels, not the
  # same as ranks within strata.
  r1 <- alpha_wilcoxon(y2, e$g, strata = e$block, cpus = 1)
  r2 <- alpha_wilcoxon(y2, e$g, strata = e$block, strata_method = 'within', cpus = 1)
  expect_identical(r1$w, alpha_wilcoxon(y2, e$g, cpus = 1)$w)
  expect_identical(r1$auc, r2$auc)
  expect_true(abs(r1$z - r2$z) > 0.1)
  expect_identical(attr(r1, 'strata_method'), 'coin')
  expect_null(attr(r, 'conf_level'))
  # Every value tied within each stratum: a p-value of 1.
  for (sm in c('coin', 'within')) {
    r <- alpha_wilcoxon(rep(1, 8), rep(c('a', 'b'), 4), strata = rep(1:2, each = 4), strata_method = sm, cpus = 1)
    expect_identical(c(r$p_value, r$z), c(1, NaN), info = sm)
  }
  expect_error(alpha_wilcoxon(1:8, rep(c('a', 'b'), each = 4), strata = rep(1:2, each = 4)), 'No stratum')

  # da_wilcoxon() with strata: alpha_wilcoxon() of each feature.
  st <- rep(c('x', 'y'), 8)
  ds <- da_wilcoxon(cnt, grp, strata = st, norm = 'percent', strata_method = 'van_elteren', cpus = 1)
  as <- alpha_wilcoxon(pc, grp, contrast = c('post', NA), strata = st, strata_method = 'van_elteren', cpus = 1)
  expect_identical(names(ds), c('feature', 'w', 'z', 'auc', 'median_diff', 'gfc', 'mean', 'p_value', 'p_adjusted', 'reject'))
  expect_identical(c(ds$w, ds$z, ds$p_value), c(as$w, as$z, as$p_value))
  expect_true(maxrel(ds$gfc, vapply(1:30, function (f) gfc(pc[grp == 'post', f], pc[grp == 'pre', f]), 0)) < 1e-12)
  expect_identical(attr(ds, 'strata_method'), 'van_elteren')
  dc <- da_wilcoxon(cnt, grp, strata = st, norm = 'percent', cpus = 1)
  expect_identical(dc$z, alpha_wilcoxon(pc, grp, contrast = c('post', NA), strata = st, cpus = 1)$z)
  expect_identical(
    as.data.frame(da_test(cnt, 'wilcoxon', grp, strata = st, norm = 'percent', strata_method = 'van_elteren', cpus = 1)),
    as.data.frame(ds) )


  #--------------------------------------------------------
  # The generalized fold change: SIAMCAT's, and by hand.
  #--------------------------------------------------------
  sc  <- sref$siamcat
  rel <- t(sc$rel)
  lg  <- log10(rel + 1e-6)
  dw  <- da_wilcoxon(lg, sc$label, contrast = c('case', 'ctrl'), norm = 'none', cpus = 1)
  expect_true(maxrel(dw$gfc, sc$fc) < 1e-12)
  expect_true(maxrel(dw$auc, sc$auc) < 1e-12)
  # Its gfc of norm = 'log' (natural logs of proportions plus 1e-6).
  dl  <- da_wilcoxon(rel, sc$label, contrast = c('case', 'ctrl'), norm = 'log', pseudocount = 1e-6, cpus = 1)
  expect_true(maxrel(dl$gfc / log(10), sc$fc) < 1e-10)
  # SIAMCAT's p-values are the normal approximation's (exact = FALSE).
  expect_true(maxrel(sc$p, vapply(1:6, function (f) wilcox.test(lg[1:10, f], lg[11:20, f], exact = FALSE)$p.value, 0)) < 1e-12)
  # Other quantiles; a constant side.
  dp <- da_wilcoxon(cnt, grp, norm = 'none', gfc_probs = c(0, 0.5, 1), cpus = 1)
  expect_true(maxrel(dp$gfc, vapply(1:30, function (f) gfc(cnt[grp == 'post', f], cnt[grp == 'pre', f], c(0, 0.5, 1)), 0)) < 1e-14)
  expect_identical(attr(dp, 'gfc_probs'), c(0, 0.5, 1))
  expect_error(da_wilcoxon(cnt, grp, gfc_probs = 2), 'gfc_probs')
  expect_error(da_wilcoxon(cnt, grp, gfc_probs = numeric(0)), 'gfc_probs')

#})
