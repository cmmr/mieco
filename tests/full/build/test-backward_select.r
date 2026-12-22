# (Build tier. The validation tier's tests/full/validation/test-backward_select.r has the rest.)

#test_that("backward_select", {

  # backward_select(): backward elimination of the terms of alpha_lm()'s
  # models. References (data-raw/expected/backward_select.r): lmerTest's
  # step() (ML and REML fits, a random intercept kept and dropped, random
  # slopes, keep, reduce.random = FALSE, a tie), and loops of drop1(test =
  # 'F'), likelihood ratios, car::Anova() and AIC() / BIC() of lm() and
  # lmer(REML = FALSE) fits, with stats::step()'s AIC and BIC paths.

  ref <- readRDS(file.path('..', 'expected', 'backward_select.rds'))
  dat <- ref$data

  values <- function (data, y) {
    x <- as.matrix(data[y])
    rownames(x) <- rownames(data)
    x
  }
  run <- function (cs, y = cs$y, cpus = 2L)
    do.call(backward_select, c(
      list(x = values(dat[[cs$data]], y), formula = paste('~', cs$formula),
           data = dat[[cs$data]], cpus = cpus),
      cs$args ))

  # Relative and absolute differences where the reference has a value (a
  # linear model's denominator degrees of freedom aren't in step()'s table).
  rel <- function (a, b) {
    ok <- is.finite(b)
    if (!all(is.finite(a[ok]))) return (Inf)
    if (!any(ok)) return (0)
    max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300))
  }
  absd <- function (a, b) {
    ok <- is.finite(b)
    if (!all(is.finite(a[ok]))) return (Inf)
    if (!any(ok)) return (0)
    max(abs(a[ok] - b[ok]))
  }
  # A result's table alone.
  plain <- function (x) {
    x <- as.list(x)
    as.data.frame(x, stringsAsFactors = FALSE)
  }
  rhs <- function (f) sort(gsub(' ', '', attr(stats::terms(f), 'term.labels')))


  #--------------------------------------------------------
  # A result against a reference path: the same terms dropped
  # in the same order, the same terms kept, the same final
  # model, and the statistics. lmerTest's path has columns f,
  # den_df, lrt; a loop's, stat (the test's statistic), crit
  # and delta.
  #--------------------------------------------------------
  check <- function (res, path, final, name, tol_f = 1e-10, tol_p = 1e-12, tol_lrt = 1e-9) {
    r <- as.data.frame(res)
    if (!is.null(path$stat)) {
      r <- r[!grepl('|', r$term, fixed = TRUE), , drop = FALSE]
      sv <- if (!is.null(r$f)) 'f' else if (!is.null(r$chisq)) 'chisq' else 'lrt'
      path[[sv]] <- path$stat
    }
    expect_identical(r$term[r$dropped], path$term[path$dropped], info = name)
    expect_identical(sort(r$term[!r$dropped]), sort(path$term[!path$dropped]), info = name)
    expect_identical(nrow(r), nrow(path), info = name)
    expect_identical(rhs(attr(res, 'final_formula')[[1]]), final, info = name)
    i  <- match(path$term, r$term)
    rr <- r[i, , drop = FALSE]
    expect_identical(rr$df, as.integer(path$df), info = name)
    expect_identical(rr$dropped, path$dropped, info = name)
    for (j in c('f', 'chisq'))
      if (!is.null(path[[j]]) && !is.null(rr[[j]])) expect_true(rel(rr[[j]], path[[j]]) < tol_f, info = paste(name, j))
    if (!is.null(path$den_df) && !is.null(rr$den_df))
      expect_true(rel(rr$den_df, path$den_df) < tol_f, info = paste(name, 'den_df'))
    if (!is.null(path$lrt) && !is.null(rr$lrt))
      expect_true(absd(rr$lrt, path$lrt) < tol_lrt, info = paste(name, 'lrt'))
    expect_true(absd(rr$p_value, path$p_value) < tol_p, info = paste(name, 'p_value'))
    if (!is.null(path$delta) && any(is.finite(path$delta))) {
      cr <- attr(res, 'criterion')
      expect_true(rel(rr[[cr]], path$crit) < 1e-12, info = paste(name, cr))
      expect_true(absd(rr[[paste0('delta_', cr)]], path$delta) < tol_lrt, info = paste(name, 'delta'))
    }
  }


  #--------------------------------------------------------
  # lmerTest's step(): mixed models' F-tests agree to about
  # 1e-7 (lmerTest's Satterthwaite degrees of freedom come from
  # numerical derivatives), Kenward-Roger's with random slopes
  # to about 1e-5 (lme4's fit of random slopes); linear models
  # (the random term dropped) to rounding.
  #--------------------------------------------------------


  # The designs do what their names say.
  res <- run(ref$cases$ml_all)
  expect_true(all(res$dropped))
  expect_identical(deparse(attr(res, 'final_formula')[[1]]), '~1')
  expect_identical(unname(attr(res, 'stop')), 'no terms left')
  res <- run(ref$cases$ml_none)
  expect_false(any(res$dropped))
  expect_identical(unname(attr(res, 'stop')), 'no term above alpha')
  expect_identical(res$step, rep(c(1L, 2L), c(1L, 3L)))
  res <- run(ref$cases$ml_keep)
  expect_true(all(c('x3', 'a:b') %in% res$term[!res$dropped]))
  expect_true(res$p_value[res$term == 'x3'] > 0.05)
  res <- run(ref$cases$ml_norandom)
  expect_identical(res$term[[1]], '(1 | s)')
  expect_true(res$p_value[[1]] > 0.1 && !res$dropped[[1]])
  expect_null(attr(res, 'alpha_random'))
  res <- run(ref$cases$tie)
  tab <- alpha_lm(values(dat$dt, 'y'), ~ g + u + v + (1 | s), dat$dt, by = 'margin', statistic = 'f', reml = FALSE)
  # u and v tie (to rounding: on macOS the p-values differ in the last
  # bits, so not identical()); backward_select() calls p-values within a
  # relative 1e-8 a tie, and gives it to the term listed first.
  expect_equal(tab$p_value[tab$term == 'u'], tab$p_value[tab$term == 'v'], tolerance = 1e-12)
  expect_identical(res$term[res$dropped], c('u', 'v'))
  # In the other order, the tie goes to v, the first.
  res <- backward_select(values(dat$dt, 'y'), ~ g + v + u + (1 | s), dat$dt, reml = FALSE)
  expect_identical(res$term[res$dropped], c('v', 'u'))


  #--------------------------------------------------------
  # A matrix: each column's own step(), and the same as each
  # column alone.
  #--------------------------------------------------------
  cs  <- ref$cases$matrix
  res <- run(cs)
  expect_identical(unique(res$metric), cs$y)
  expect_identical(names(attr(res, 'final')), cs$y)
  for (yv in cs$y) {
    sub <- res[res$metric == yv, ]
    attr(sub, 'final_formula') <- attr(res, 'final_formula')[yv]
    check(sub, cs$paths[[yv]]$path, cs$paths[[yv]]$final, paste('matrix', yv),
          tol_f = 1e-6, tol_p = 1e-7, tol_lrt = 1e-6)
    one <- run(cs, yv)
    a <- plain(one); b <- plain(res)[res$metric == yv, ]
    rownames(a) <- rownames(b) <- NULL
    expect_identical(a, b, info = yv)
    expect_identical(attr(one, 'final')[[yv]]$estimate, attr(res, 'final')[[yv]]$estimate)
  }

  # Identical for any number of threads.
  r1 <- run(cs, cpus = 1L)
  for (cp in c(2L, 4L)) {
    rk <- run(cs, cpus = cp)
    expect_identical(plain(r1), plain(rk))
    expect_identical(lapply(attr(r1, 'final'), plain), lapply(attr(rk, 'final'), plain))
  }


  #--------------------------------------------------------
  # The result's shape and attributes.
  #--------------------------------------------------------
  d   <- dat$d
  y   <- stats::setNames(d$y1, rownames(d))
  res <- backward_select(y, ~ a * b + x1 + x2 + x3 + x4 + (1 | s), d, reml = FALSE)
  expect_stdout(print(res))

  # Columns by statistic and criterion.
  lin <- ~ a * b + x1 + x2 + x3 + x4
  rb <- backward_select(y, lin, d, criterion = 'bic')
  expect_stdout(print(rb))
  rk <- backward_select(y, ~ x1 + x2, d, keep = c('x1', 'x2'))
  expect_false(any(rk$dropped))
  expect_identical(unname(attr(rk, 'stop')), 'only kept terms left')
  expect_identical(rk$term, c('x1', 'x2'))

  # AIC; metadata and values without names; terms never dropped and a
  # random term kept, in print(); each statistic's name there.
  d0 <- d; rownames(d0) <- NULL
  ra <- backward_select(unname(y), ~ x1 + x2 + x3, d0, criterion = 'aic')
  expect_identical(ra$term, backward_select(y, ~ x1 + x2 + x3, d, criterion = 'aic')$term)
  expect_stdout(print(rk), 'Never dropped: x1, x2')
  expect_stdout(print(backward_select(y, ~ x1 + (1 | s), d, alpha_random = NULL)), 'Random term: kept')
  expect_stdout(print(backward_select(y, ~ x1 + (1 | s), d)), 'likelihood ratio test (REML)', fixed = TRUE)
  expect_stdout(print(backward_select(y, ~ x1 + x2, d, statistic = 'lrt')), 'likelihood ratio tests')
  expect_stdout(print(backward_select(y, ~ x1 + x2, d, statistic = 'wald')), 'Wald chi-square tests')
  # Random slopes that aren't needed: a random intercept is left.
  rs <- backward_select(y, ~ x1 + (x1 | s), d, alpha_random = 1e-300)
  expect_true('(1 | s)' %in% rs$term)
  # A term without a p-value goes first; a constant outcome is no error.
  expect_identical(bsel_worst(c(0.2, NA, 0.9)), 2L)
  rc <- suppressWarnings(backward_select(0 * y + 1, ~ x1 + x2, d, criterion = 'aic'))
  expect_true(is_mieco(rc))

  # A random term only: tested, and the intercept left.
  ro <- backward_select(y, ~ 1 + (1 | s), d, reml = FALSE)

  # reml: TRUE by default, as alpha_lm()'s.
  expect_true(formals(backward_select)$reml)
  expect_identical(plain(backward_select(y, ~ x1 + x2 + (1 | s), d)), plain(backward_select(y, ~ x1 + x2 + (1 | s), d, reml = TRUE)))
  expect_true(attr(backward_select(y, ~ x1 + x2 + (1 | s), d), 'reml'))
  expect_identical(ro$term, '(1 | s)')
  expect_identical(unname(attr(ro, 'stop')), 'no terms left')

  # Wald tests with random slopes fitted by ML: the final model's z-tests.
  ds <- dat$ds
  s1 <- stats::setNames(ds$s1, rownames(ds))
  rw <- backward_select(s1, ~ group * day + (day | s), ds, statistic = 'wald')
  expect_true('z' %in% names(attr(rw, 'final')[[1]]))
  expect_identical(rw$term[[1]], 'day in (day | s)')
  # REML: t-tests with Kenward and Roger's degrees of freedom.
  rr <- backward_select(s1, ~ group * day + (day | s), ds, reml = TRUE)
  expect_true('t' %in% names(attr(rr, 'final')[[1]]))


  #--------------------------------------------------------
  # Missing values: samples left out once, before the first
  # step (also when the variable with NA is dropped).
  #--------------------------------------------------------


  # A mieco alpha result names its metric.
  set.seed(1)
  counts <- matrix(rpois(72 * 20, 5), 72, 20, dimnames = list(rownames(d), NULL))
  rs <- backward_select(shannon(counts), ~ x1 + x2, d)
  expect_identical(unique(rs$metric), 'shannon')


  #--------------------------------------------------------
  # Input errors.
  #--------------------------------------------------------
  expect_error(backward_select(y, data = d), '`formula` is required')
  expect_error(backward_select(y, lin), '`data` is required')
  expect_error(backward_select(y, y1 ~ x1, d), 'one-sided')
  expect_error(backward_select(y, 42, d), 'must be a formula')
  expect_error(backward_select(y, ~ 1, d), 'no terms')
  expect_error(backward_select(y, lin, d, keep = 'x9'), '`keep` must name')
  expect_error(backward_select(y, lin, d, keep = 1), '`keep` must be')
  expect_error(backward_select(y, lin, d, criterion = 'aic', statistic = 'f'), '`statistic` chooses')
  expect_error(backward_select(y, lin, d, criterion = 'cp'), '`criterion` must be')
  expect_error(backward_select(y, lin, d, alpha = 0), '`alpha` must be')
  expect_error(backward_select(y, lin, d, alpha_random = 2), '`alpha_random` must be')
  expect_error(backward_select(s1, ~ group * day + (day | s), ds, reml = FALSE), 'need a REML fit')
  set.seed(5)
  yd <- stats::setNames(round(1 + rnorm(10)[as.integer(factor(ds$s))] * ds$day / 8 + rnorm(60) / 2, 4), rownames(ds))
  expect_error(backward_select(yd, ~ group + day + (day || s), ds, reml = TRUE), 'random intercept of')
  # ... unless the random term is kept.
  rk <- backward_select(yd, ~ group + day + (day || s), ds, reml = TRUE, alpha_random = NULL)
  expect_identical(rk$term[1:2], c('(1 | s)', 'day in (0 + day | s)'))

#})
