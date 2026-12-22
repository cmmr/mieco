# (Build tier. The validation tier's tests/full/validation/test-alpha_lm_statistic.r has the rest.)

#test_that("alpha_lm_statistic", {

  # alpha_lm() and da_lm() with `statistic = 'lrt'` (likelihood-ratio tests
  # of fixed terms, of maximum likelihood fits) and `statistic = 'wald'`
  # (Wald chi-square tests of terms; z-tests of coefficients, means and
  # pairs). References (data-raw/expected/alpha_lm_statistic.r): lme4's
  # likelihoods of the models compared (polished to about 1e-8), lme4's own
  # drop1() and anova() tables, car's Anova() and linearHypothesis(),
  # emmeans (asymptotic), and for linear models drop1(test = 'Chisq'),
  # lmtest's lrtest() and coeftest(), anova() of a gaussian glm().

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)
  ns    <- splines::ns

  ref  <- readRDS(file.path('..', 'expected', 'alpha_lm_statistic.rds'))
  base <- readRDS(file.path('..', 'expected', 'alpha_lmm_ml.rds'))
  sets <- base$sets

  fixed <- list(
    main  = ~ group + day + diet,
    int   = ~ group * day + diet,
    curve = ~ group * ns(day, 3),
    noint = ~ 0 + group + day,
    lin   = ~ group * day,
    diag  = ~ group + day,
    spl   = ~ group * day )
  full <- list(
    main  = ~ group + day + diet + (1 | subject),
    int   = ~ group * day + diet + (1 | subject),
    curve = ~ group * ns(day, 3) + (1 | subject),
    noint = ~ 0 + group + day + (1 | subject),
    lin   = ~ group * day + (day | subject),
    diag  = ~ group + day + (day || subject),
    spl   = ~ group * day + (ns(day, 2) | subject) )


  #--------------------------------------------------------
  # Mixed models: likelihood ratios and Wald tests.
  #--------------------------------------------------------


  # The singular ML fit (bal b2): its likelihood ratios are the linear
  # model's (no subject variance either way).
  st <- sets$bal
  sg <- alpha_lm(st$x[, 'b2'], full$main, st$meta, by = 'margin', statistic = 'lrt', reml = FALSE, cpus = 1)
  lm <- alpha_lm(st$x[, 'b2'], fixed$main, st$meta, by = 'margin', statistic = 'lrt', cpus = 1)
  expect_true(ref$fits$bal_main_b2_ml$singular)
  expect_true(max(abs(sg$lrt - lm$lrt), na.rm = TRUE) < 1e-8)


  # A profiled ML deviance with a local minimum inside and a lower value at
  # the boundary (a feature of the elephant case study): the estimate is
  # the boundary, as lme4's.
  bd <- ref$boundary
  fb <- .Call(C_alpha_lmm, bd$X + 0, cbind(bd$y), bd$zoo, FALSE, 1L)
  expect_identical(bd$theta, 0)
  expect_identical(fb$theta, 0)
  expect_identical(fb$deviance, fb$deviance0)
  expect_true(abs(-fb$deviance / 2 - bd$log_lik) < 1e-9)


  #--------------------------------------------------------
  # Linear models.
  #--------------------------------------------------------


  # A one-sided z-test of pairs against mu (summary(null =, side = '>')).
  st <- sets$unbal
  pw <- alpha_lm(st$x[, 'm1'], fixed$main, st$meta, term = 'diet', pairwise = TRUE, mu = 0.1,
                 alternative = 'greater', statistic = 'wald', cpus = 1)
  os <- ref$one_sided
  p  <- attr(pw, 'pairwise')
  expect_true(maxrel(p$z, os$z.ratio) < 1e-10)
  expect_true(maxrel(p$p_value, os$p.value) < 1e-9)
  expect_true(maxrel(p$ci_lower, os$asymp.LCL) < 1e-10)
  expect_identical(p$ci_upper, rep(Inf, 3))


  #--------------------------------------------------------
  # What each statistic refuses, and why.
  #--------------------------------------------------------
  st <- sets$unbal
  y  <- st$x[, 'm1']
  expect_error(alpha_lm(y, full$int, st$meta, statistic = 'chisq', cpus = 1), "`statistic` must be 'f', 'lrt', or 'wald'")
  expect_error(alpha_lm(y, full$int, st$meta, statistic = c('f', 'lrt'), cpus = 1), "`statistic` must be")
  for (a in list(list(by = 'onedf'), list(term = 'diet', pairwise = TRUE), list(term = 'group', at = 7, by = 'margin'),
                 list(trend = 'day', by = 'margin')))
    expect_error(do.call(alpha_lm, c(list(y, full$int, st$meta, statistic = 'lrt', cpus = 1), a)),
                 'has no test of single coefficients', class = 'mieco_input_error', info = paste(names(a), collapse = ' '))
  expect_error(alpha_lm(y, fixed$int, st$meta, by = 'onedf', statistic = 'lrt', cpus = 1), 'has no test of single')
  expect_error(da_lm(abs(st$x[, 1:2]) + 1, full$int, st$meta, statistic = 'lrt', cpus = 1), 'has no test of single')
  expect_error(alpha_lm(y, full$int, st$meta, by = 'random', statistic = 'wald', cpus = 1), 'no Wald test of them')
  expect_error(da_lm(abs(st$x[, 1:2]) + 1, full$int, st$meta, by = 'random', statistic = 'wald', cpus = 1), 'no Wald test')
  expect_error(alpha_lm(y, full$int, st$meta, by = 'terms', statistic = 'wald', cpus = 1), "sequential \\(type I\\) tests")
  expect_error(da_lm(abs(st$x[, 1:2]) + 1, full$int, st$meta, by = 'terms', statistic = 'wald', cpus = 1), 'sequential')
  expect_error(alpha_lm(y, full$int, st$meta, by = 'terms', cpus = 1), "isn't available for mixed")
  expect_error(alpha_lm(y, full$int, st$meta, by = 'overall', cpus = 1), "or 'wald'")
  expect_error(alpha_lm(y, full$int, st$meta, by = 'margin', mu = 1, statistic = 'wald', cpus = 1), 'tests of whole terms only')
  expect_error(alpha_lm(y, ~ 1 + (1 | subject), st$meta, by = 'overall', statistic = 'lrt', cpus = 1), 'no terms to test')
  expect_error(alpha_lm(y, ~ 1 + (1 | subject), st$meta, by = 'overall', statistic = 'wald', cpus = 1), 'no terms to test')
  expect_error(alpha_lm(y, ~ 1 + (1 | subject), st$meta, by = 'terms', statistic = 'lrt', cpus = 1), 'no terms to test')
  # The Wald test of the whole mixed model: every coefficient but the
  # intercept, the margin's tests together.
  wo <- alpha_lm(y, full$main, st$meta, by = 'overall', statistic = 'wald', cpus = 1)
  wj <- alpha_lm(y, full$main, st$meta, by = 'margin', statistic = 'wald', cpus = 1)
  expect_identical(names(wo), c('metric', 'df', 'chisq', 'p_value'))
  expect_identical(wo$df, sum(wj$df))
  # A failed fit's tests are NaN: coefficients missing, contrasts whose
  # variance is singular, or no finite Kenward-Roger df.
  P1 <- array(diag(2), c(2, 2, 1))
  expect_identical(lmm_wald(diag(1), NA_real_, diag(1)), NaN)
  expect_identical(lmm_ftest_kr(diag(2), c(NA, 1), diag(2), diag(2), P1, diag(1)), c(NaN, NaN))
  expect_identical(lmm_ftest_kr(rbind(c(1, 0), c(1, 0)), c(1, 1), diag(2), diag(2), P1, diag(1)), c(NaN, NaN))
  expect_identical(lmm_ftest_kr(diag(2), c(1, 1), diag(2), diag(2), 0 * P1, diag(1)), c(NaN, NaN))
  # Random slopes by ML: F- and t-tests still need REML (Kenward-Roger), the
  # chi-square and z-tests don't.
  expect_error(alpha_lm(y, full$lin, st$meta, by = 'margin', reml = FALSE, cpus = 1), "statistic = 'lrt'` or 'wald'")
  zs <- alpha_lm(y, full$lin, st$meta, term = 'group', pairwise = TRUE, at = 7, statistic = 'wald', reml = FALSE, cpus = 1)
  expect_true(all(is.finite(attr(zs, 'pairwise')$z)))
  # by = 'random' is a likelihood ratio whatever: 'f' and 'lrt' give one table.
  for (f in list(full$int, full$diag)) {
    a <- alpha_lm(st$x, f, st$meta, by = 'random', reml = FALSE, cpus = 1)
    b <- alpha_lm(st$x, f, st$meta, by = 'random', statistic = 'lrt', reml = FALSE, cpus = 1)
    expect_identical(no_mieco(a), no_mieco(b))
    expect_null(attr(b, 'statistic'))
  }
  # The default is 'f', as given or not: no attribute.
  expect_identical(no_mieco(alpha_lm(st$x, full$int, st$meta, cpus = 1)),
                   no_mieco(alpha_lm(st$x, full$int, st$meta, statistic = 'f', cpus = 1)))
  expect_null(attr(alpha_lm(st$x, full$int, st$meta, cpus = 1), 'statistic'))


  #--------------------------------------------------------
  # da_lm(): alpha_lm() of the transformed table, dense and
  # sparse, many features; da_table(), plots, wrappers.
  #--------------------------------------------------------
  st <- sets$bal
  set.seed(41)
  n  <- nrow(st$meta)
  k  <- match(st$meta$subject, unique(st$meta$subject))
  cnt <- matrix(rpois(n * 50, rep(rexp(50, 1 / 20), each = n) * exp(rnorm(10, 0, 0.4)[k])), n, 50,
                dimnames = list(rownames(st$meta), sprintf('F%02d', 1:50)))
  vals <- log(cnt + 1)
  # rclr: each feature on its own samples (missing values), its own refits.
  rc <- quiet(da_lm(cnt, full$int, st$meta, by = 'margin', statistic = 'lrt', norm = 'rclr', reml = FALSE, cpus = 1))
  expect_true(sum(is.finite(rc$lrt)) > 40)
  rcw <- quiet(da_lm(cnt, full$int, st$meta, by = 'margin', statistic = 'wald', norm = 'rclr', reml = FALSE, cpus = 1))
  expect_identical(is.finite(rc$lrt), is.finite(rcw$chisq))

  # Plots of the chi-square tables; the wrappers pass `statistic` on.
  grDevices::pdf(NULL)
  dw <- quiet(da_lm(vals, full$int, st$meta, by = 'margin', statistic = 'wald', norm = 'none', reml = FALSE, cpus = 1))
  dl <- quiet(da_lm(vals, full$int, st$meta, by = 'margin', statistic = 'lrt', norm = 'none', reml = FALSE, cpus = 1))
  for (d in list(dw, dl)) {
    expect_identical(attr(d, '.mieco')$plots, c('volcano', 'ma'))
    expect_identical(suppressMessages(plot_volcano(d)), d)
    expect_identical(suppressMessages(plot_ma(d)), d)
    expect_error(plot_forest(d), class = 'mieco_input_error')
  }
  dt <- quiet(da_test(vals, 'da_lm', formula = full$int, data = st$meta, by = 'margin', statistic = 'wald',
                      norm = 'none', reml = FALSE, cpus = 1))
  expect_identical(no_mieco(dt), no_mieco(dw))
  sb <- sets$unbal
  at <- alpha_test(sb$x, 'alpha_lm', 'diet', sb$meta, formula = full$main, pairwise = TRUE,
                   statistic = 'wald', reml = FALSE, cpus = 1)
  expect_identical(attr(at, 'statistic'), 'wald')
  tb <- alpha_table(at)
  expect_identical(attr(tb, 'statistic_name'), 'chisq')
  ar <- alpha_lm(sb$x[, 'm1'], full$main, sb$meta, term = 'diet', by = 'margin', pairwise = TRUE,
                 statistic = 'wald', reml = FALSE, cpus = 1)
  expect_identical(suppressMessages(plot(ar)), ar)
  expect_identical(suppressMessages(plot_box(ar, letters = TRUE)), ar)
  lt <- pairwise_letters(ar)
  expect_true(length(lt) >= 1)
  al <- alpha_lm(sb$x[, 'm1'], full$main, sb$meta, term = 'diet', by = 'joint', statistic = 'lrt', reml = FALSE, cpus = 1)
  expect_identical(suppressMessages(plot(al)), al)
  expect_identical(alpha_plot_sub(al, 'alpha_lm', al$metric[1]), 'diet: LR = 1.06, p = 0.59')
  expect_true(grepl('^diet: Wald chi-sq = ', alpha_plot_sub(ar, 'alpha_lm', ar$metric[1])))
  grDevices::dev.off()


  #--------------------------------------------------------
  # Threads.
  #--------------------------------------------------------
  st <- sets$unbal
  for (f in list(full$int, full$diag, fixed$int)) for (s in c('lrt', 'wald')) {
    r1 <- quiet(alpha_lm(st$x, f, st$meta, by = 'margin', statistic = s, reml = FALSE, cpus = 1))
    for (cp in c(2L, 4L)) {
      r2 <- quiet(alpha_lm(st$x, f, st$meta, by = 'margin', statistic = s, reml = FALSE, cpus = cp))
      expect_identical(no_mieco(r1), no_mieco(r2), info = paste(deparse(f), s, cp))
    }
  }
  d1 <- quiet(da_lm(cnt, full$int, sets$bal$meta, by = 'terms', statistic = 'lrt', reml = FALSE, cpus = 1))
  d4 <- quiet(da_lm(cnt, full$int, sets$bal$meta, by = 'terms', statistic = 'lrt', reml = FALSE, cpus = 4))
  expect_identical(no_mieco(d1), no_mieco(d4))


  #--------------------------------------------------------
  # Printing.
  #--------------------------------------------------------
  pr <- function (...) capture.output(print(alpha_lm(st$x, ..., cpus = 1)))
  expect_true(any(grepl('Linear Mixed Model (maximum likelihood): likelihood-ratio tests of each term (marginal)',
                        pr(full$int, st$meta, statistic = 'lrt', reml = FALSE), fixed = TRUE)))
  expect_true(any(grepl('likelihood-ratio tests of each term (marginal) (of maximum likelihood refits)',
                        pr(full$int, st$meta, statistic = 'lrt'), fixed = TRUE)))
  expect_true(any(grepl('Linear Model: sequential Wald chi-square tests (type I)',
                        pr(fixed$int, st$meta, by = 'terms', statistic = 'wald'), fixed = TRUE)))
  expect_true(any(grepl('Linear Model: Wald chi-square tests of each term (marginal)',
                        pr(fixed$int, st$meta, statistic = 'wald'), fixed = TRUE)))
  expect_true(any(grepl('coefficients (z-tests)', pr(full$int, st$meta, by = 'onedf', statistic = 'wald'), fixed = TRUE)))
  expect_true(any(grepl('Pairwise contrasts (z-tests)',
                        pr(full$int, st$meta, term = 'diet', pairwise = TRUE, statistic = 'wald'), fixed = TRUE)))
  expect_true(any(grepl('Linear Model: likelihood-ratio test of the model',
                        pr(fixed$int, st$meta, by = 'overall', statistic = 'lrt'), fixed = TRUE)))

#})
