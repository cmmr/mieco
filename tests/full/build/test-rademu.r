# (Build tier. The validation tier's tests/full/validation/test-rademu.r has the rest.)

#test_that("rademu", {

  # rademu(): radEmu 2.3.2.0's emuFit() (MIT; data-raw/expected/rademu.r).

  ref <- readRDS(file.path('..', 'expected', 'rademu.rds'))
  L   <- ref$lagrange_age      # 15 features, ~ g + age
  D   <- ref$discrete          # 24 features, ~ g
  by_cov <- function (r, col, cov) r[[col]][r$covariate == cov]
  # radEmu's column, in the order of r's rows.
  their <- function (r, x, col) x$coef[[col]][match(paste(r$feature, r$covariate), paste(x$coef$feature, x$coef$covariate))]
  quiet <- function (expr) suppressWarnings(expr)
  warned <- function (expr) {
    w <- character()
    withCallingHandlers(expr, warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
    paste(w, collapse = '\n')
  }


  # -----------------------------------------------------------------------
  # Its three null algorithms, against radEmu: 24 features in two groups
  # (Fisher scoring), 15 (the augmented Lagrangian), a numeric covariate
  # (the constraint sandwich).
  # -----------------------------------------------------------------------
  d <- rademu(D$Y, ~ g, D$data, cpus = 1)
  expect_equal(d$estimate,  their(d, D, 'estimate'), tolerance = 1e-6)
  expect_equal(d$se,        their(d, D, 'se'),       tolerance = 1e-6)
  expect_equal(d$ci_lower,  their(d, D, 'lower'),    tolerance = 1e-6)
  expect_equal(d$ci_upper,  their(d, D, 'upper'),    tolerance = 1e-6)
  expect_equal(d$statistic, their(d, D, 'stat'),     tolerance = 1e-5)
  expect_equal(d$p_value,   their(d, D, 'p'),        tolerance = 1e-5)
  expect_equal(unname(attr(d, 'sample_effects')), D$z, tolerance = 1e-6)
  expect_equal(unname(attr(d, 'coef')), D$B, tolerance = 1e-6)

  l <- rademu(ref$lagrange$Y, ~ g, L$data, subjects = 'id', cpus = 1)
  expect_equal(l$statistic, their(l, ref$lagrange_subject, 'stat'), tolerance = 1e-5)
  expect_equal(l$se,        their(l, ref$lagrange_subject, 'se'),   tolerance = 1e-6)

  one <- data.frame(covariate = 'year', feature = ref$sandwich_year$coef$feature[c(5, 10)], stringsAsFactors = FALSE)
  s <- rademu(ref$sandwich_year$Y, ~ g + year, ref$sandwich_year$data, score_tests = one, cpus = 1)
  k <- !is.na(s$statistic)
  expect_identical(sum(k), 2L)
  expect_identical(s$feature[k], one$feature)
  expect_equal(s$statistic[k], their(s, ref$sandwich_year, 'stat')[k], tolerance = 1e-4)
  expect_equal(s$estimate,     their(s, ref$sandwich_year, 'estimate'), tolerance = 1e-6)
  # Taxa with the same counts tie in the order of its pass.
  two <- ref$sandwich_year$Y
  two[, 3] <- two[, 2]
  s <- rademu(two, ~ g + year, ref$sandwich_year$data, score_tests = one[1, ], cpus = 1)
  expect_true(is.finite(s$statistic[!is.na(s$statistic)]))
  est <- s$estimate[s$covariate == 'year']
  expect_equal(est[[3]], est[[2]], tolerance = 1e-10)


  # -----------------------------------------------------------------------
  # The result.
  # -----------------------------------------------------------------------
  expect_true(is_mieco(d, 'rademu') && is_mieco(d, 'da') && is_mieco(d, 'features'))
  expect_identical(get_mieco(d, 'kind'), c('rademu', 'da', 'features'))
  expect_identical(names(d), c('feature', 'covariate', 'estimate', 'se', 'ci_lower', 'ci_upper',
                               'statistic', 'p_value', 'p_adjusted', 'reject', 'zero_comparison'))
  expect_identical(d$feature, colnames(D$Y))
  expect_identical(unique(d$covariate), 'gb')
  expect_equal(d$p_value, stats::pchisq(d$statistic, 1, lower.tail = FALSE), tolerance = 1e-14)
  expect_identical(d$p_adjusted, stats::p.adjust(d$p_value, 'BH'))
  expect_identical(d$reject, d$p_adjusted <= 0.05)
  expect_false(any(d$zero_comparison))
  expect_true(any(rademu(D$Y, ~ g, D$data, alpha = 0.2, cpus = 1)$reject))
  expect_identical(attributes(d)[c('method', 'test', 'p_adjust')], list(method = 'rademu', test = 'score', p_adjust = 'BH'))
  expect_identical(attr(d, 'log_base'), exp(1))
  expect_identical(attr(d, 'conf_level'), 0.95)
  expect_identical(attr(d, 'constraint_param'), 0.1)
  expect_identical(attr(d, 'penalize'), TRUE)
  expect_identical(attr(d, 'subjects'), NULL)
  expect_identical(attr(d, 'n_samples'), 20L)
  expect_identical(attr(d, 'fit_converged'), TRUE)
  expect_identical(attr(d, 'converged'), matrix(TRUE, 24, 1, dimnames = list(colnames(D$Y), 'gb')))
  expect_identical(dimnames(attr(d, 'coef')), list(c('(Intercept)', 'gb'), colnames(D$Y)))
  expect_identical(names(attr(d, 'sample_effects')), rownames(D$Y))
  expect_identical(names(attr(l, 'subjects')), rownames(D$Y))
  expect_equal(unname(attr(d, 'mean')), unname(log10(colMeans(D$Y / rowSums(D$Y)))))
  expect_true(grepl('radEmu', paste(capture.output(print(d)), collapse = '\n'), fixed = TRUE))
  expect_true(grepl('Clausen', paste(methods_text(d), collapse = '\n'), fixed = TRUE))
  expect_identical(names(as.data.frame(d)), names(d))

  # Each row of coefficients has its smoothed median at 0.
  for (b in list(attr(d, 'coef')[1, ], attr(d, 'coef')[2, ]))
    expect_true(abs(sum(b / sqrt(1 + (b / 0.1)^2))) < 1e-10)
  b <- attr(rademu(D$Y, ~ g, D$data, constraint_param = 1000, score_tests = FALSE, cpus = 1), 'coef')
  expect_equal(unname(rowMeans(b)), c(0, 0), tolerance = 1e-5)

  # da_test() runs it, with `given`; da_table() reads it.
  w <- da_test(L$Y, 'rademu', 'g', L$data, given = 'age', score_tests = 'g', cpus = 1)
  expect_identical(get_mieco(w, 'fn'), 'rademu')
  expect_identical(attr(w, 'term'), 'g')
  expect_identical(match_da_test('emuFit')$id, 'rademu')
  expect_identical(match_da_test('radEmu')$base, 'e')
  expect_identical(da_table(w)$effect, w$estimate)
  expect_identical(attr(da_table(w), 'log_base'), exp(1))

  # groups as values, input types and margins.
  v <- rademu(D$Y, groups = D$data$g, cpus = 1)
  expect_identical(v$covariate, rep('groupb', 24))
  expect_identical(v$p_value, d$p_value)
  expect_identical(no_mieco(rademu(t(D$Y), ~ g, D$data, margin = 2L, cpus = 1)), no_mieco(d))
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(no_mieco(rademu(Matrix::Matrix(D$Y, sparse = TRUE), ~ g, D$data, cpus = 1)), no_mieco(d))
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(no_mieco(rademu(slam::as.simple_triplet_matrix(D$Y), ~ g, D$data, cpus = 1)), no_mieco(d))

  # Threads: enough samples and features for every step to start some.
  set.seed(3)
  big  <- matrix(rnbinom(120 * 90, mu = rep(exp(rnorm(90, 1)), each = 120), size = 1), 120, 90)
  bigm <- data.frame(g = rep(c('a', 'b'), 60), x = round(rnorm(120), 2))
  few  <- data.frame(covariate = rep(c('gb', 'x'), each = 8), feature = as.character(1:8))
  expect_identical(
    no_mieco(rademu(big, ~ g + x, bigm, score_tests = few, tol = 0.1, cpus = 2)),
    no_mieco(rademu(big, ~ g + x, bigm, score_tests = few, tol = 0.1, cpus = 1)) )


  # -----------------------------------------------------------------------
  # What to test.
  # -----------------------------------------------------------------------
  n <- rademu(L$Y, ~ g + age, L$data, score_tests = FALSE, cpus = 1)
  expect_identical(attr(n, 'test'), 'wald')
  expect_equal(n$p_value, their(n, L, 'wald_p'), tolerance = 1e-6)
  expect_equal(n$statistic, (n$estimate / n$se)^2)
  expect_true(all(is.na(attr(n, 'converged'))))

  # A covariate, a term, or pairs of both: the same tests, the others NA.
  expect_true(all(is.na(by_cov(w, 'p_value', 'age'))) && !anyNA(by_cov(w, 'p_value', 'gb')))
  expect_false(any(by_cov(w, 'reject', 'age')))
  expect_identical(w$estimate, n$estimate)
  expect_equal(by_cov(w, 'statistic', 'gb'), their(w, L, 'stat')[w$covariate == 'gb'], tolerance = 1e-5)
  p <- rademu(L$Y, ~ g + age, L$data, cpus = 1, score_tests = data.frame(covariate = c('gb', 'g'), feature = c('t3', 't5')))
  expect_identical(p$feature[!is.na(p$p_value)], c('t3', 't5'))
  expect_identical(p$statistic[!is.na(p$p_value)], by_cov(w, 'statistic', 'gb')[c(3, 5)])
  # Adjusted over the tests made.
  expect_equal(p$p_adjusted[!is.na(p$p_value)], stats::p.adjust(p$p_value[!is.na(p$p_value)], 'BH'))


  # -----------------------------------------------------------------------
  # Zero comparisons: features absent from the reference group and another.
  # -----------------------------------------------------------------------
  Z <- ref$zero_comparison
  z <- rademu(Z$Y, ~ g, Z$data, cpus = 1)
  expect_identical(z$zero_comparison, their(z, Z, 'zero_comparison'))
  expect_identical(which(z$zero_comparison), c(41L, 43L))
  expect_equal(z$statistic, their(z, Z, 'stat'), tolerance = 1e-5)
  expect_equal(z$p_value, their(z, Z, 'p'), tolerance = 1e-5)
  # A p-value of 0.01 or less there says nothing.
  X  <- stats::model.matrix(~ g, Z$data)
  zc <- rademu_zero_comparisons(Z$Y, 1L, X, 22L)
  expect_identical(as.vector(t(zc)), z$zero_comparison)
  X2 <- stats::model.matrix(~ poly(x, 2), data.frame(x = 1:21))
  expect_false(any(rademu_zero_comparisons(Z$Y, 1L, X2, 22L)))


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------

  # A sample's depth does not matter to maximum likelihood, whose
  # equations each sample enters by its weight, but for that weight: the
  # estimates of two groups of one composition each stay.
  P1 <- rbind(c(10, 20, 30), c(10, 20, 30), c(30, 20, 10), c(30, 20, 10))
  e1 <- rademu(P1, groups = c('a', 'a', 'b', 'b'), penalize = FALSE, score_tests = FALSE, cpus = 1)$estimate
  e2 <- rademu(P1 * c(1, 5, 2, 9), groups = c('a', 'a', 'b', 'b'), penalize = FALSE, score_tests = FALSE, cpus = 1)$estimate
  expect_equal(e1, e2)
  expect_equal(e1[[1]] - e1[[2]], log(3))

  # Two features; a feature and a name without counts; unnamed ones.
  two <- rademu(D$Y[, 1:2], ~ g, D$data, cpus = 1)
  expect_equal(two$estimate[[1]], -two$estimate[[2]])
  expect_true(all(is.finite(two$p_value)))
  Y0 <- cbind(D$Y[, 1:21], none = 0)
  y0 <- rademu(Y0, ~ g, D$data, cpus = 1)
  expect_identical(y0$feature[[22]], 'none')
  expect_true(all(is.na(unlist(y0[22, c('estimate', 'se', 'statistic', 'p_value', 'p_adjusted')]))) && !y0$reject[[22]])
  expect_true(is.nan(attr(y0, 'mean')[[22]]) && all(is.na(attr(y0, 'coef')[, 22])))
  expect_identical(y0$estimate[1:21], rademu(D$Y[, 1:21], ~ g, D$data, cpus = 1)$estimate)
  expect_identical(rademu(unname(D$Y[, 1:4]), groups = D$data$g, score_tests = FALSE, cpus = 1)$feature, as.character(1:4))

  # Calendar years: centred for the fit, the intercept put back.
  Yr <- ref$sandwich_year
  y1 <- rademu(Yr$Y, ~ g + year, Yr$data, score_tests = FALSE, cpus = 1)
  Yr$data$year <- Yr$data$year + 2003
  y2 <- rademu(Yr$Y, ~ g + year, Yr$data, score_tests = FALSE, cpus = 1)
  expect_equal(y2$estimate, y1$estimate, tolerance = 1e-10)
  expect_equal(y2$se, y1$se, tolerance = 1e-10)
  fitted <- function (r) attr(r, 'design') %*% attr(r, 'coef') + attr(r, 'sample_effects')
  expect_equal(fitted(y2), fitted(y1), tolerance = 1e-8)

  # Unpenalized: radEmu's estimates; a feature absent from a group has no
  # finite one, and no standard error or test, but the others do.
  u <- rademu(ref$plain$Y, ~ g + age, ref$plain$data, penalize = FALSE, score_tests = FALSE, cpus = 1)
  expect_equal(u$estimate, their(u, ref$plain, 'estimate'), tolerance = 1e-5)
  u <- rademu(ref$plain_positive$Y, ~ g, ref$plain$data, penalize = FALSE, cpus = 1)
  expect_equal(u$statistic, their(u, ref$plain_positive, 'stat'), tolerance = 1e-5)
  Ys <- L$Y[, 1:6]
  Ys[1:10, 6] <- 0
  Ys[12, 6]   <- 9
  msg <- warned(u <- rademu(Ys, ~ g + age, L$data, penalize = FALSE, score_tests = FALSE, cpus = 1))
  expect_true(grepl("No finite estimate for 't6'", msg, fixed = TRUE))
  expect_true(is.na(by_cov(u, 'se', 'gb')[[6]]) && all(is.finite(by_cov(u, 'se', 'gb')[1:5])))
  f <- rademu(Ys, ~ g + age, L$data, score_tests = FALSE, cpus = 1)
  expect_true(all(is.finite(f$estimate) & is.finite(f$se)))

  # Not converged.
  expect_true(grepl('did not converge in 1 iterations', fixed = TRUE,
    warned(q <- rademu(L$Y, ~ g + age, L$data, max_iters = 1, score_tests = FALSE, cpus = 1)) ))
  expect_false(attr(q, 'fit_converged'))
  expect_true(grepl('raise it', fixed = TRUE,
    warned(rademu(Ys * 1e5, ~ g + age, L$data, max_abs_coef = 10, score_tests = FALSE, cpus = 1)) ))

  # Null fits that run to their last round, and are fitted again by the
  # augmented Lagrangian; and one that no algorithm settles.
  few <- function (seed, n, J) {
    set.seed(seed)
    matrix(rnbinom(n * J, mu = rep(exp(rnorm(J, 0, 2)), each = n), size = 0.3), n, J)
  }
  q <- rademu(few(23025, 4, 20), groups = c('a', 'b', 'a', 'b'), constraint_param = 0.01, cpus = 1)
  expect_true(all(attr(q, 'converged')) && !anyNA(q$p_value))
  sq <- function (n) data.frame(g = rep(c('a', 'b'), length.out = n), x = (1:n)^2)
  q <- rademu(few(43662, 6, 20), ~ g + x, sq(6), constraint_param = 0.01, score_tests = 'g', cpus = 1)
  expect_true(all(attr(q, 'converged')[, 'gb']) && !anyNA(by_cov(q, 'p_value', 'gb')))
  msg <- warned(q <- rademu(few(1461, 7, 5), ~ g + x, sq(7), constraint_param = 0.01, score_tests = 'g', cpus = 1))
  expect_true(startsWith(rademu_lost_text('F1', 5, 0.1), '1 of the 5 score tests is approximate, as') &&
              grepl("Don't rely on its p-value where close to `alpha` (0.1): 'F1'. In R", rademu_lost_text('F1', 5, 0.1), fixed = TRUE))
  expect_true(startsWith(rademu_lost_text(c('F1', 'F2'), 5, 0.1), '2 of the 5 score tests are approximate, as') &&
              grepl("Don't rely on their p-values where close to `alpha` (0.1): 'F1', 'F2'. In R", rademu_lost_text(c('F1', 'F2'), 5, 0.1), fixed = TRUE))
  lost <- which(!attr(q, 'converged')[, 'gb'])
  expect_true(startsWith(msg, paste(length(lost), 'of the 5 score tests')), info = msg)
  expect_true(grepl("where close to `alpha` (0.05): ", msg, fixed = TRUE), info = msg)
  expect_true(grepl(paste0("'", names(lost)[[1]], " (gb)'"), msg, fixed = TRUE), info = msg)
  expect_false(all(attr(q, 'converged')[, 'gb']))

  # Missing metadata: those samples are left out.
  dna <- L$data
  dna$age[[2]] <- NA
  dna$id[[3]]  <- NA
  expect_warning(m <- rademu(L$Y, ~ g + age, dna, subjects = 'id', score_tests = FALSE, cpus = 1))
  expect_identical(attr(m, 'n_samples'), 18L)


  # -----------------------------------------------------------------------
  # Arguments.
  # -----------------------------------------------------------------------
  expect_true(all(is.finite(rademu(D$Y > 0, ~ g, D$data, score_tests = FALSE, cpus = 1)$estimate)))
  Y <- L$Y[, 1:4]
  g <- L$data$g
  bad <- function (msg, ...) {
    a <- utils::modifyList(list(counts = Y, groups = g, cpus = 1), list(...))
    r <- tryCatch(do.call(rademu, a), error = conditionMessage)
    expect_true(is.character(r) && grepl(msg, r, fixed = TRUE), info = msg)
  }
  bad('must be numeric', counts = matrix('a', 20, 2))
  bad('NA, NaN, or infinite', counts = replace(Y, 1, Inf))
  bad('negative values', counts = replace(Y, 1, -1))
  bad("Every sample needs counts: 's2' has none", counts = replace(Y, cbind(2, 1:4), 0))
  bad("Every sample needs counts: '2', '3' have none", counts = unname(replace(Y, cbind(rep(2:3, 4), rep(1:4, each = 2)), 0)))
  bad('at least two features with counts', counts = cbind(rep(1, 20), 0))
  bad('`penalize` must be TRUE or FALSE', penalize = NA)
  bad('`alpha`', alpha = 1)
  bad('`conf_level`', conf_level = 0)
  bad('`max_iters`', max_iters = 0)
  bad('`tol`', tol = 1e-12)
  bad('`max_abs_coef`', max_abs_coef = 1)
  bad('`constraint_param`', constraint_param = 0)
  bad('`score_tests` must be TRUE, FALSE', score_tests = 3)
  bad("not 'status'", score_tests = 'status')
  bad('features that are not in `counts`: \'nope\'', score_tests = data.frame(covariate = 'groupb', feature = 'nope'))
  bad('at least two different values', subjects = rep('a', 20))
  bad('name the subjects in `subjects`', groups = NULL, formula = ~ g + (1 | id), data = L$data)
  bad('must keep its intercept', groups = NULL, formula = ~ 0 + g, data = L$data)
  bad('at least one term', groups = NULL, formula = ~ 1, data = L$data)
  bad('rank deficient', groups = NULL, formula = ~ g + h, data = data.frame(g = g, h = g))
  bad('at most 64 columns', counts = matrix(1, 70, 2), groups = as.character(c(1:66, 1:4)))


  # -----------------------------------------------------------------------
  # Plots.
  # -----------------------------------------------------------------------
  grDevices::pdf(NULL)
  expect_identical(get_mieco(d, 'plots'), c('forest', 'volcano', 'ma', 'rank'))
  for (type in get_mieco(d, 'plots')) expect_silent(plot(d, type = type), info = type)
  # A covariate without tests: its estimates, but no volcano plot; one of
  # which some features were tested.
  grDevices::dev.control('enable')
  drawn <- function (expr) {
    force(expr)
    unlist(lapply(grDevices::recordPlot()[[1]], function (op) Filter(is.character, as.list(op[[2]])[-1])))
  }
  for (type in c('forest', 'ma', 'rank'))
    expect_true('age: not tested, estimates only' %in% drawn(plot(w, covariate = 'age', type = type)), info = type)
  e <- tryCatch(plot_volcano(w, covariate = 'age'), mieco_input_error = identity)
  expect_identical(e$arg, 'covariate')
  expect_true(grepl("\"age\" was not tested, so it has no p-values to plot; `score_tests` asked for 'gb' only. To test it, run", conditionMessage(e), fixed = TRUE))
  expect_true(any(grepl('1 of 2 tested features|0 of 2 tested features', drawn(plot_volcano(p)))))

  # da_sensitivity() of tests of some covariates only: a covariate not tested
  # has curves, which say so, and no heatmap ("no feature rejected").
  sa <- da_sensitivity(L$Y, 'rademu', groups = 'g', given = 'age', data = L$data, constraint_param = c(0.1, 1), score_tests = 'age', cpus = 1)
  ss <- attr(sa, 'summary')
  expect_true(all(is.na(ss$passed[ss$covariate == 'gb'])) && !anyNA(ss$passed[ss$covariate == 'age']))
  expect_false(any(ss$robust[ss$covariate == 'gb']))
  expect_true(any(grepl('covariate age', drawn(plot_heatmap(sa)), fixed = TRUE)))   # by default, the one tested
  e <- tryCatch(plot_heatmap(sa, covariate = 'gb'), mieco_input_error = identity)
  expect_identical(e$arg, 'covariate')
  expect_true(startsWith(conditionMessage(e), "`covariate` \"gb\" was not tested, so no run has a decision to show; `score_tests` asked for 'age' only. To test it, run"))
  expect_true('Not tested: estimates only' %in% drawn(plot_curve(sa, covariate = 'gb')))
  expect_true('Filled: rejected; bold: the same decision in every run' %in% drawn(plot_curve(sa)))
  # Of some features only: those alone.
  sf <- da_sensitivity(L$Y, 'rademu', groups = 'g', data = L$data, constraint_param = c(0.1, 1), alpha = 1e-9,
                       score_tests = data.frame(covariate = 'gb', feature = c('t3', 't5')), cpus = 1)
  sw <- drawn(plot_heatmap(sf))
  expect_true('No tested feature rejected in any run' %in% sw)
  expect_identical(intersect(paste0('t', 1:12), sw), c('t3', 't5'))
  a <- rademu(L$Y, ~ g + age, L$data, cpus = 1, score_tests = data.frame(covariate = 'age', feature = 't3'))
  expect_true(any(grepl('^age: . of 1 tested features', drawn(plot_volcano(a)))))
  s <- rademu(L$Y, ~ g + age, L$data, cpus = 1, split = rep(c('u', 'v'), length.out = nrow(L$Y)), score_tests = 'g')
  e <- tryCatch(plot_volcano(s, covariate = 'age'), mieco_input_error = identity)
  expect_identical(e$arg, 'covariate')
  texts <- drawn(plot_ma(s, covariate = 'age'))
  expect_true('Not tested' %in% texts && !any(grepl('P-values adjusted', texts, fixed = TRUE)))
  expect_identical(unique(by_cov(s, 'reason', 'age')), 'Not among the tests asked for.')
  expect_false(any(grepl('too little of', utils::capture.output(print(s)))))
  expect_silent(plot_rank(d, numerator = 't1', denominator = 't9'))
  expect_error(plot(w, covariate = 'x'))
  grDevices::dev.off()
#})
