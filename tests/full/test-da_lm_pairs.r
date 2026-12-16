#test_that("da_lm pairs", {

  # da_lm()'s model means and pairs (pairwise, at, trend, mu, alternative;
  # item 130): alpha_lm()'s tables of the transformed values, whose means
  # and pairs are checked against emmeans (test-alpha_emmeans.r,
  # test-alpha_curves.r, test-alpha_slopes.r, test-alpha_lm_statistic.r),
  # with p-values adjusted over the features for each mean or pair; the
  # main table unchanged; refusals; cpus; pairwise_letters() and
  # da_table().

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b) || !identical(is.nan(a), is.nan(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)

  ref    <- readRDS(file.path('expected', 'da_lm.rds'))
  counts <- ref$counts
  meta   <- ref$meta
  # A Latin square of diets over each three subjects' days.
  meta$diet <- rep(c('x', 'y', 'z', 'y', 'z', 'x', 'z', 'x', 'y'), length.out = 30)
  D      <- ncol(counts)
  feats  <- colnames(counts)

  lx  <- log(counts + 0.5)
  clr <- lx - rowMeans(lx)
  lr  <- ifelse(counts > 0, log(counts), NA)
  rcl <- lr - rowMeans(lr, na.rm = TRUE)

  # da_lm()'s table `d` (pairs or means) against alpha_lm()'s `a`: the same
  # columns, `feature` for `metric`, and p_adjusted (over the features, for
  # each mean or pair) and reject in place of a's p_adjusted. (Random slopes
  # are fitted iteratively, from values normalized in C or in R that differ
  # in the last bits: about 1e-9 apart.)
  same <- function (d, a, info, alpha = 0.05, p_adjust = 'BH', tol = 1e-10) {
    expect_true(is.data.frame(d) && is.data.frame(a), info = info)
    names(a)[[1]] <- 'feature'
    a <- a[names(a) != 'p_adjusted']
    expect_identical(names(d), c(names(a), 'p_adjusted', 'reject'), info = info)
    expect_identical(nrow(d), nrow(a), info = info)
    for (k in names(a)) {
      if (is.numeric(a[[k]])) expect_true(maxrel(d[[k]], a[[k]], floor = 1) < tol, info = paste(info, k))
      else expect_identical(d[[k]], a[[k]], info = paste(info, k))
    }
    # The families: a mean or pair (at each `at` value), over the features.
    key <- setdiff(names(a), c('feature', 'estimate', 'se', 'dof', 't', 'z', 'ci_lower',
                               'ci_upper', 'cohen_d', 'p_value'))
    fam <- if (length(key)) interaction(d[key], drop = TRUE, lex.order = TRUE) else factor(rep(1, nrow(d)))
    expect_identical(as.vector(table(fam)), rep(D, nlevels(fam)), info = info)
    padj <- d$p_value
    for (i in split(seq_len(nrow(d)), fam)) {
      ok <- i[!is.nan(d$p_value[i])]
      padj[ok] <- p.adjust(d$p_value[ok], p_adjust)
    }
    expect_identical(d$p_adjusted, padj, info = paste(info, 'p_adjusted'))
    expect_identical(d$reject, !is.nan(padj) & padj <= alpha, info = paste(info, 'reject'))
    # Rows by feature, then mean or pair.
    expect_identical(d$feature, rep(feats, each = nrow(d) / D), info = info)
  }
  pairs_of <- function (r) attr(r, 'pairwise', exact = TRUE)
  means_of <- function (r) attr(r, 'means', exact = TRUE)


  #--------------------------------------------------------
  # Linear models: pairs, at, trend, mu and alternative.
  #--------------------------------------------------------
  calls <- list(
    list(f = ~ diet + group + day, args = list(pairwise = TRUE)),
    list(f = ~ diet + group + day, args = list(pairwise = TRUE, conf_level = 0.9)),
    list(f = ~ diet * day, args = list(pairwise = TRUE)),
    list(f = ~ diet * day, args = list(pairwise = TRUE, at = c(0, 14))),
    list(f = ~ diet * day, args = list(pairwise = TRUE, trend = 'day')),
    list(f = ~ diet * splines::ns(day, 2), args = list(pairwise = TRUE, at = 7, trend = 'day')),
    list(f = ~ diet * day, args = list(at = list(day = c(3, 10)))),
    list(f = ~ diet + day, args = list(pairwise = TRUE, mu = 0.1, alternative = 'greater')),
    list(f = ~ diet + day, args = list(pairwise = TRUE, mu = -0.1, alternative = 'less')),
    list(f = ~ diet + day, args = list(pairwise = TRUE, statistic = 'wald')),
    list(f = ~ diet * day, args = list(pairwise = TRUE, by = 'margin')),
    list(f = ~ diet + group, args = list(pairwise = TRUE, by = 'joint', statistic = 'wald')) )
  for (cl in calls) {
    info <- paste(deparse(cl$f), paste(names(cl$args), cl$args, collapse = ' '))
    d <- do.call(da_lm, c(list(counts, cl$f, meta, term = 'diet', pseudocount = 0.5, cpus = 1), cl$args))
    a <- do.call(alpha_lm, c(list(clr, cl$f, meta, term = 'diet', cpus = 1), cl$args))
    same(means_of(d), means_of(a), paste(info, 'means'))
    if (isTRUE(cl$args$pairwise)) same(pairs_of(d), pairs_of(a), paste(info, 'pairs'))
    else expect_null(pairs_of(d))
    expect_identical(attr(d, 'trend'), cl$args$trend, info = info)
    expect_identical(attr(d, 'mu'), if (!is.null(cl$args$mu)) cl$args$mu, info = info)
    expect_identical(attr(d, 'alternative'), cl$args$alternative, info = info)
    expect_identical(attr(d, 'p_adjust'), 'BH', info = info)
    if (identical(cl$args$statistic, 'wald')) expect_true('z' %in% names(pairs_of(d)) && !'dof' %in% names(pairs_of(d)), info = info)
    # The main table is as without the means and pairs.
    m <- do.call(da_lm, c(list(counts, cl$f, meta, term = 'diet', pseudocount = 0.5, cpus = 1),
                          cl$args[intersect(names(cl$args), c('by', 'statistic', 'conf_level', 'mu', 'alternative'))]))
    keep <- setdiff(names(attributes(d)), c('means', 'pairwise', 'trend', '.mieco'))
    expect_identical(attributes(d)[keep], attributes(m)[keep], info = paste(info, 'attributes'))
    expect_identical(as.data.frame(unclass(d)), as.data.frame(unclass(m)), info = paste(info, 'main'))
  }

  # mu and alternative also test the coefficients (by = 'onedf'), as
  # alpha_lm()'s.
  d <- da_lm(counts, ~ diet + day, meta, mu = 0.1, alternative = 'less', pseudocount = 0.5, cpus = 1)
  a <- alpha_lm(clr, ~ diet + day, meta, by = 'onedf', mu = 0.1, alternative = 'less', cpus = 1)
  expect_true(maxrel(d$t, a$t, floor = 1) < 1e-10)
  expect_true(maxrel(d$p_value, a$p_value, floor = 1) < 1e-10)
  expect_true(all(is.infinite(d$ci_lower)))
  expect_identical(attr(d, 'mu'), 0.1)
  expect_identical(attr(d, 'alternative'), 'less')
  expect_null(means_of(d))

  # Another p_adjust and alpha.
  d <- da_lm(counts, ~ diet + day, meta, term = 'diet', pairwise = TRUE, p_adjust = 'holm', alpha = 0.2,
             pseudocount = 0.5, cpus = 1)
  a <- alpha_lm(clr, ~ diet + day, meta, term = 'diet', pairwise = TRUE, cpus = 1)
  same(pairs_of(d), pairs_of(a), 'holm', alpha = 0.2, p_adjust = 'holm')
  same(means_of(d), means_of(a), 'holm means', alpha = 0.2, p_adjust = 'holm')

  # The groups shorthand: the model ~ groups, its levels compared.
  d1 <- da_lm(counts, groups = 'diet', data = meta, pairwise = TRUE, pseudocount = 0.5, cpus = 1)
  d2 <- da_lm(counts, groups = meta$diet, pairwise = TRUE, pseudocount = 0.5, cpus = 1)
  a  <- alpha_lm(clr, groups = 'diet', data = meta, pairwise = TRUE, cpus = 1)
  same(pairs_of(d1), pairs_of(a), 'groups')
  expect_identical(pairs_of(d1), pairs_of(d2))
  expect_identical(unique(paste(pairs_of(d1)$group1, pairs_of(d1)$group2)), c('x y', 'x z', 'y z'))

  # rclr: each feature's own samples, as alpha_lm() with missing values.
  d <- quiet(da_lm(counts, ~ diet + day, meta, term = 'diet', pairwise = TRUE, norm = 'rclr', cpus = 1))
  a <- quiet(alpha_lm(rcl, ~ diet + day, meta, term = 'diet', pairwise = TRUE, cpus = 1))
  same(pairs_of(d), pairs_of(a), 'rclr')

  # Through da_test(), which passes them on.
  dt <- da_test(counts, 'da_lm', 'diet', meta, given = 'day', pairwise = TRUE, at = NULL,
                pseudocount = 0.5, cpus = 1)
  d  <- da_lm(counts, ~ diet + day, meta, term = 'diet', pairwise = TRUE, pseudocount = 0.5, cpus = 1)
  expect_identical(pairs_of(dt), pairs_of(d))


  #--------------------------------------------------------
  # Mixed models: a random intercept, random slopes.
  #--------------------------------------------------------
  mixed <- list(
    list(f = ~ diet + day + (1 | subject), args = list(pairwise = TRUE)),
    list(f = ~ diet * day + (1 | subject), args = list(pairwise = TRUE, at = c(0, 14))),
    list(f = ~ diet * day + (1 | subject), args = list(pairwise = TRUE, trend = 'day', reml = FALSE)),
    list(f = ~ diet + day + (1 | subject), args = list(pairwise = TRUE, statistic = 'wald', reml = FALSE)),
    list(f = ~ diet + day + (1 | subject), args = list(pairwise = TRUE, by = 'margin', mu = 0.2)),
    list(f = ~ diet + day + (day | subject), args = list(pairwise = TRUE)),
    list(f = ~ diet + day + (day | subject), args = list(pairwise = TRUE, statistic = 'wald')) )
  for (cl in mixed) {
    info <- paste(deparse(cl$f), paste(names(cl$args), cl$args, collapse = ' '))
    d <- quiet(do.call(da_lm, c(list(counts, cl$f, meta, term = 'diet', pseudocount = 0.5, cpus = 1), cl$args)))
    a <- quiet(do.call(alpha_lm, c(list(clr, cl$f, meta, term = 'diet', cpus = 1), cl$args)))
    tol <- if (grepl('day | subject', deparse(cl$f), fixed = TRUE)) 1e-7 else 1e-10
    same(means_of(d), means_of(a), paste(info, 'means'), tol = tol)
    same(pairs_of(d), pairs_of(a), paste(info, 'pairs'), tol = tol)
  }


  #--------------------------------------------------------
  # Identical for any number of threads.
  #--------------------------------------------------------
  for (f in list(~ diet * day, ~ diet + day + (1 | subject), ~ diet + day + (day | subject))) {
    run <- function (cpus) quiet(da_lm(counts, f, meta, term = 'diet', pairwise = TRUE, at = c(0, 7),
                                       pseudocount = 0.5, cpus = cpus))
    r1 <- run(1)
    expect_identical(run(2), r1, info = deparse(f))
    expect_identical(run(4), r1, info = deparse(f))
  }


  #--------------------------------------------------------
  # Refusals, as alpha_lm()'s.
  #--------------------------------------------------------
  expect_error(da_lm(counts, ~ diet + day, meta, term = 'diet', pairwise = TRUE, by = 'margin', statistic = 'lrt'),
               "statistic = 'lrt'` tests whole terms")
  expect_error(da_lm(counts, ~ diet + day, meta, by = 'margin', statistic = 'lrt', trend = 'day'),
               "statistic = 'lrt'` tests whole terms")
  expect_error(da_lm(counts, ~ diet + day, meta, by = 'margin', mu = 1), 'F-tests only')
  expect_error(da_lm(counts, ~ diet + day, meta, by = 'margin', alternative = 'less', statistic = 'wald'),
               'tests of whole terms only')
  expect_error(da_lm(counts, ~ diet + day, meta, pairwise = TRUE), 'needs `groups`')
  expect_error(da_lm(counts, ~ diet + day, meta, term = 'day', pairwise = TRUE), 'numeric')
  expect_error(da_lm(counts, ~ diet + day, meta, term = 'diet', pairwise = NA), '`pairwise` must be TRUE or FALSE')
  expect_error(da_lm(counts, ~ diet + day, meta, term = 'diet', at = 'a'), '`at` must be')
  expect_error(da_lm(counts, ~ diet + day, meta, term = 'diet', trend = 'diet'), 'numeric variable')
  expect_error(da_lm(counts, ~ diet + day, meta, mu = NA), '`mu` must be')
  expect_error(da_lm(counts, ~ diet + day, meta, alternative = 'up'), '`alternative` must be')
  expect_error(da_lm(counts, ~ diet + day + (day | subject), meta, term = 'diet', pairwise = TRUE, reml = FALSE),
               'Kenward')


  #--------------------------------------------------------
  # pairwise_letters(), da_table(), printing.
  #--------------------------------------------------------
  d  <- da_lm(counts, ~ diet + day, meta, term = 'diet', pairwise = TRUE, pseudocount = 0.5, cpus = 1)
  pw <- pairs_of(d)
  pl <- pairwise_letters(d)
  expect_identical(names(pl), c('feature', 'group', 'letters'))
  expect_identical(pl$feature, rep(feats, each = 3))
  expect_identical(attr(pl, 'column'), 'p_adjusted')
  for (f in feats) {
    one <- pairwise_letters(pw[pw$feature == f, c('group1', 'group2', 'p_adjusted')])
    expect_identical(pl$letters[pl$feature == f], one$letters, info = f)
  }
  pr <- pairwise_letters(d, column = 'p_value', alpha = 0.5)
  expect_identical(attr(pr, 'column'), 'p_value')
  da <- da_lm(counts, ~ diet * day, meta, term = 'diet', pairwise = TRUE, at = c(0, 14), pseudocount = 0.5, cpus = 1)
  pa <- pairwise_letters(da)
  expect_identical(names(pa), c('feature', 'day', 'group', 'letters'))
  expect_identical(nrow(pa), D * 2L * 3L)
  expect_error(pairwise_letters(da_lm(counts, ~ diet + day, meta, pseudocount = 0.5, cpus = 1)),
               'run da_lm\\(\\) with `pairwise = TRUE`')

  # da_table() reads the main table, and says so of the pairs and means.
  m <- da_lm(counts, ~ diet + day, meta, term = 'diet', pseudocount = 0.5, cpus = 1)
  expect_identical(da_table(d), da_table(m))
  expect_error(da_table(pw), 'pairwise` or `means` attribute')
  expect_error(da_table(means_of(d)), 'pairwise` or `means` attribute')
  expect_error(da_table(data.frame(a = 1)), 'must be a result of da_test')

  # Plots draw the main table.
  grDevices::pdf(NULL)
  expect_silent(suppressMessages(plot(d)))
  grDevices::dev.off()

  out <- capture.output(print(d))
  expect_true(length(out) > 0)

#})
