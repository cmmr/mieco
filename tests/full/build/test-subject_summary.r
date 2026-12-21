#test_that("subject_summary", {

  # subject_summary(): each measure against base R per subject (mean(),
  # lm(), the trapezoidal rule, differences), input types, missing values,
  # replicates, the columns kept from `data`, and errors.

  set.seed(56)
  meta <- data.frame(
    subject = rep(sprintf('P%02d', 1:8), each = 5),
    group   = rep(c('a', 'b'), each = 20),
    sex     = rep(c('f', 'm', 'm', 'f', 'f', 'm', 'f', 'm'), each = 5),
    day     = rep(c(0, 2, 7, 14, 30), 8),
    site    = sample(c('x', 'y'), 40, TRUE),
    stringsAsFactors = FALSE )
  meta$day <- meta$day + rep(c(0, 0, 1, 0, 0, 2, 0, 0), each = 5) * (meta$day > 0)
  meta <- meta[-c(5, 12, 13, 33), ]                    # unbalanced
  rownames(meta) <- sprintf('S%02d', seq_len(nrow(meta)))
  n <- nrow(meta)
  x <- cbind(
    shannon  = 3 + rnorm(n),
    observed = round(runif(n, 50, 90)) )
  rownames(x) <- rownames(meta)
  subj <- sort(unique(meta$subject))

  ref <- function (measure, k, baseline = NULL) {
    vapply(subj, function (s) {
      i <- meta$subject == s & is.finite(x[, k])
      y <- x[i, k]
      t <- meta$day[i]
      switch(measure,
        mean  = mean(y),
        slope = if (length(unique(t)) < 2) NA_real_ else unname(coef(lm(y ~ t))[2]),
        auc   = {
          a <- aggregate(y, list(t = t), mean)
          if (nrow(a) < 2) NA_real_ else
            sum(diff(a$t) * (head(a$x, -1) + tail(a$x, -1)) / 2) / diff(range(a$t)) },
        change = {
          a <- aggregate(y, list(t = t), mean)
          b <- if (is.null(baseline)) min(a$t) else baseline
          if (!b %in% a$t || max(a$t) == b) NA_real_ else a$x[a$t == max(a$t)] - a$x[a$t == b] })
    }, numeric(1))
  }

  for (measure in c('mean', 'slope', 'auc', 'change')) {
    r <- subject_summary(x, 'subject', 'day', meta, measure = measure)
    expect_identical(rownames(r), subj, info = measure)
    expect_identical(names(r), c('subject', 'group', 'sex', 'n_samples', 'shannon', 'observed'), info = measure)
    expect_identical(r$subject, subj)
    expect_identical(r$group, rep(c('a', 'b'), each = 4))
    expect_identical(r$sex, c('f', 'm', 'm', 'f', 'f', 'm', 'f', 'm'))
    expect_identical(r$n_samples, as.integer(table(meta$subject)[subj]))
    expect_identical(attr(r, 'measure'), measure)
    for (k in colnames(x))
      expect_equal(r[[k]], unname(ref(measure, k)), tolerance = 1e-12, info = paste(measure, k))
  }
  # The average height: a constant curve gives the constant, whatever the
  # times; a straight line gives its value at the middle of the follow-up.
  y <- rep(2.5, n)
  expect_identical(subject_summary(y, 'subject', 'day', meta, 'auc')$y, rep(2.5, 8))
  y <- 1 + 0.1 * meta$day
  r <- subject_summary(y, 'subject', 'day', meta, 'auc')
  mid <- vapply(subj, function (s) mean(range(meta$day[meta$subject == s])), numeric(1))
  expect_equal(r$y, unname(1 + 0.1 * mid), tolerance = 1e-14)
  expect_equal(subject_summary(y, 'subject', 'day', meta, 'slope')$y, rep(0.1, 8), tolerance = 1e-12)

  # A baseline: change from day 2 (P03 and P06 have no sample on day 2).
  r <- suppressWarnings(subject_summary(x, 'subject', 'day', meta, 'change', baseline = 2))
  expect_identical(attr(r, 'baseline'), 2)
  for (k in colnames(x)) expect_equal(r[[k]], unname(ref('change', k, 2)), tolerance = 1e-12)
  expect_true(all(is.na(r$shannon[r$subject %in% c('P03', 'P06')])))

  # 'mean' needs no states.
  expect_identical(subject_summary(x, 'subject', data = meta), subject_summary(x, 'subject', 'day', meta))

  # Input types: a vector, a data frame, values instead of column names,
  # no names (matched by position).
  r  <- subject_summary(x, 'subject', 'day', meta, 'slope')
  sh <- x[, 'shannon']
  rv <- subject_summary(sh, 'subject', 'day', meta, 'slope')
  expect_identical(names(rv), c('subject', 'group', 'sex', 'n_samples', 'sh'))
  expect_identical(rv$sh, r$shannon)
  expect_identical(subject_summary(as.data.frame(x), 'subject', 'day', meta, 'slope'), r)
  rd <- subject_summary(x, meta$subject, meta$day, measure = 'slope')
  expect_identical(names(rd), c('subject', 'n_samples', 'shannon', 'observed'))
  expect_identical(rd$shannon, r$shannon)
  expect_identical(subject_summary(unname(x), meta$subject, meta$day, measure = 'slope')[['1']], r$shannon)
  # Rows of `data` in another order, and extra rows, are matched by name.
  mm <- rbind(meta[n:1, ], data.frame(row.names = 'zz', subject = 'P99', group = 'a', sex = 'f', day = 0, site = 'x'))
  expect_identical(subject_summary(x, 'subject', 'day', mm, 'slope'), r)
  # A factor's levels give the order of the subjects.
  mf <- meta
  mf$subject <- factor(mf$subject, levels = rev(subj))
  rf <- subject_summary(x, 'subject', 'day', mf, 'slope')
  expect_identical(rownames(rf), rev(subj))
  expect_identical(rf$subject, factor(rev(subj), levels = rev(subj)))
  expect_identical(rf$shannon, rev(r$shannon))
  # A subjects column under another name keeps its name.
  mn <- meta
  names(mn)[[1]] <- 'mouse'
  expect_identical(names(subject_summary(x, 'mouse', 'day', mn))[[1]], 'mouse')

  # Replicates at one time point: averaged for 'auc' and 'change', every
  # sample for 'mean' and 'slope'.
  mr <- meta
  mr$day[mr$subject == 'P01'][2] <- mr$day[mr$subject == 'P01'][1]
  for (measure in c('mean', 'slope', 'auc', 'change')) {
    meta0 <- meta
    meta  <- mr
    e <- ref(measure, 'shannon')
    meta  <- meta0
    expect_equal(subject_summary(x, 'subject', 'day', mr, measure)$shannon, unname(e), tolerance = 1e-12, info = measure)
  }

  # Missing values in `x`: left out of their subject's summary, with a
  # warning per metric.
  xm <- x
  xm[c(1, 8, 20, 30), 'shannon'] <- c(NA, NaN, Inf, NA)
  w <- character(0)
  r <- withCallingHandlers(subject_summary(xm, 'subject', 'day', meta, 'slope'),
    warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
  expect_identical(w, 'Metric \'shannon\': 4 samples with a missing or non-finite value (NA, NaN, or Inf) were left out of their subjects\' summary.')
  x0 <- x
  x  <- xm
  expect_equal(r$shannon, unname(ref('slope', 'shannon')), tolerance = 1e-12)
  x  <- x0
  expect_identical(r$observed, subject_summary(x, 'subject', 'day', meta, 'slope')$observed)
  # A subject left with one value: NA, with a warning naming it.
  xm <- x
  xm[meta$subject == 'P01', 'shannon'][-1] <- NA
  w <- character(0)
  r <- withCallingHandlers(subject_summary(xm, 'subject', 'day', meta, 'auc'),
    warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
  expect_identical(length(w), 2L)
  expect_identical(w[[2]], 'Metric \'shannon\': 1 subject has too few values for `measure = \'auc\'` (it needs two or more time points), so its summary is NA: \'P01\'.')
  expect_true(is.na(r$shannon[[1]]) && all(is.finite(r$shannon[-1])))
  expect_warning(subject_summary(xm, 'subject', 'day', meta, 'mean'), 'left out')
  expect_identical(suppressWarnings(subject_summary(xm, 'subject', 'day', meta, 'mean'))$shannon[[1]], x[1, 'shannon'])
  expect_warning(subject_summary(x, 'subject', 'day', meta, 'change', baseline = 2), "2 subjects have too few values for `measure = 'change'`")

  # Missing metadata (?mieco_missing): those samples left out, one warning.
  mna <- meta
  mna$day[[3]] <- NA
  expect_warning(r <- subject_summary(x, 'subject', 'day', mna, 'slope'), class = 'mieco_na_dropped')
  expect_identical(r$n_samples[[1]], 3L)
  expect_identical(r, subject_summary(x[-3, ], 'subject', 'day', meta[-3, ], 'slope'))

  # Columns of `data`: only those with one value per subject (`site`
  # varies), never `states`, and a metric's name takes precedence.
  md <- meta
  md$shannon <- 1
  r <- subject_summary(x, 'subject', 'day', md)
  expect_identical(names(r), c('subject', 'group', 'sex', 'n_samples', 'shannon', 'observed'))
  md <- meta
  md$visit <- 1     # constant: kept
  md$n_samples <- 9
  expect_identical(names(subject_summary(x, 'subject', 'day', md)), c('subject', 'group', 'sex', 'visit', 'n_samples', 'shannon', 'observed'))

  # The summaries feed a test of one value per subject.
  s <- subject_summary(x, 'subject', 'day', meta, 'auc')
  a <- alpha_wilcoxon(s[colnames(x)], 'group', s)
  expect_identical(a$n1, c(4L, 4L))
  expect_equal(a$p_value[[1]], wilcox.test(s$shannon[1:4], s$shannon[5:8])$p.value, tolerance = 1e-12)

  # Errors.
  expect_error(subject_summary(x, 'subject', data = meta, measure = 'slope'), '`states` is required')
  expect_error(subject_summary(x, 'subject', 'day', meta, measure = 'median'), "`measure` must be one of 'mean', 'slope', 'auc', 'change'")
  expect_error(subject_summary(x, 'subject', 'day', meta, baseline = 0), "`baseline` is for `measure = 'change'`")
  expect_error(subject_summary(x, 'subject', 'day', meta, 'change', baseline = 5), 'must be one of the values of `states`')
  expect_error(subject_summary(x, 'subject', 'day', meta, 'change', baseline = c(0, 2)), 'must be one number')
  expect_error(subject_summary(x, 'subject', 'subject', meta, 'slope'), 'must be numeric')
  expect_error(subject_summary(x, 'subject', 'group', meta, 'slope'), 'must be numeric')
  md <- meta
  md$day2 <- md$day
  md$day2[[1]] <- Inf
  expect_error(subject_summary(x, 'subject', 'day2', md, 'slope'), 'finite')
  expect_error(subject_summary(x, data = meta), '`subjects` is required')
  expect_error(subject_summary(x, 'zzz', 'day', meta), 'zzz')
  expect_error(subject_summary(letters[1:n], 'subject', 'day', meta), 'numeric')
  xs <- x
  colnames(xs)[[1]] <- 'subject'
  expect_error(subject_summary(xs, 'subject', 'day', meta), 'has the name of another column')
  colnames(xs)[[1]] <- 'n_samples'
  expect_error(subject_summary(xs, 'subject', 'day', meta), 'has the name of another column')

#})
