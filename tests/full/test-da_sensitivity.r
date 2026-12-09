#test_that("da_sensitivity", {

  # da_sensitivity(): every run equals the direct call with that setting;
  # the settings come from `...`, else the registry's defaults; ANCOM-BC's
  # pseudocount runs are the fits behind its `passed_ss`; the runs, the
  # table and the summary; threading; errors; plots. And the `zeros`
  # argument of the methods that take a table without zeros.

  set.seed(3)
  n <- 16L; D <- 12L
  x <- matrix(rpois(n * D, 12), n, D, dimnames = list(paste0('S', 1:n), paste0('F', 1:D)))
  x[sample(length(x), 30)] <- 0L
  x[1:8, 1:3] <- x[1:8, 1:3] * 6L
  x[9:16, 4]  <- x[9:16, 4] * 6L
  x[, 5]      <- c(3L, 4L, 2L, 5L, 3L, 2L, 4L, 3L, 0L, 0L, 1L, 0L, 0L, 2L, 0L, 0L)
  meta <- data.frame(
    row.names = rownames(x),
    grp = rep(c('a', 'b'), each = 8),
    age = c(31, 45, 52, 38, 29, 61, 44, 50, 36, 58, 41, 47, 33, 55, 39, 60),
    stringsAsFactors = FALSE )
  xz <- replace_zeros(x, 'mult')
  zs <- list_zero_replacements('id')  # mult first; czm, gbm, sq, bl since item 55

  # The rows of run `k` (non-intercept), as the method gives them.
  rows_of <- function (res, k) res[res$run == k, , drop = FALSE]
  fit_rows <- function (f) if (is.null(f$covariate)) f else f[f$covariate != '(Intercept)', , drop = FALSE]
  same_rows <- function (res, k, f, eff) {
    r <- rows_of(res, k)
    g <- fit_rows(f)
    identical(r$feature, as.character(g$feature)) &&
      identical(r$reject, g$reject) &&
      identical(r$effect, if (is.na(eff)) rep(NA_real_, nrow(g)) else g[[eff]]) &&
      identical(r$p_adjusted, if (is.null(g$p_adjusted)) rep(NA_real_, nrow(g)) else g$p_adjusted)
  }


  # -----------------------------------------------------------------------
  # The methods' `zeros`: the method of replace_zeros()'s table.
  # -----------------------------------------------------------------------

  zf <- list_da_tests()
  zf <- zf$id[zf$zero_free_ok]
  expect_identical(sort(zf), sort(c(
    'ancom', 'ancombc', 'ancombc2', 'da_wilcoxon', 'da_ttest', 'da_lm',
    'fastancom', 'lefse', 'limma', 'linda', 'maaslin2' )))
  for (m in list_da_tests('id')) {
    has <- 'zeros' %in% names(formals(get(m)))
    expect_identical(has, m %in% zf, info = m)
  }
  for (m in zf) {
    a <- list(x, m, 'grp', meta, cpus = 1)
    if (m == 'lefse') a$n_bootstraps <- 5L
    if (m %in% c('ancombc', 'ancombc2')) a$sensitivity <- FALSE
    for (z in c('mult', 'gbm')) {
      r1 <- suppressWarnings(do.call(da_test, c(a, list(zeros = z))))
      a2 <- a
      a2[[1]] <- replace_zeros(x, z)
      r2 <- suppressWarnings(do.call(da_test, a2))
      expect_identical(no_mieco(r1), no_mieco(r2), info = paste(m, z))
      # The history records the replacement, and the norm its step.
      h <- get_mieco(r1, 'history')
      expect_identical(h[[length(h)]]$args$zeros, z, info = m)
      expect_identical(get_mieco(r1, 'norm')[[1]], 'zeros', info = m)
    }
  }
  # Flexible matching; any input orientation.
  expect_identical(
    no_mieco(da_ttest(x, 'grp', meta, zeros = 'multRepl', cpus = 1)),
    no_mieco(da_ttest(x, 'grp', meta, zeros = 'mult', cpus = 1)) )
  expect_identical(
    da_ttest(t(x), 'grp', meta, margin = 2L, zeros = 'gbm', cpus = 1)$diff,
    da_ttest(x, 'grp', meta, zeros = 'gbm', cpus = 1)$diff )
  # A pseudocount too is an error (a NULL one is the default); ANCOM-BC's
  # pseudocount sensitivity analysis is off with `zeros`.
  expect_error(da_ttest(x, 'grp', meta, zeros = 'mult', pseudocount = 1), 'alternative treatments')
  expect_error(ancombc2(x, data = meta, groups = 'grp', zeros = 'mult', pseudocount = 0), 'alternative treatments')
  expect_silent(da_ttest(x, 'grp', meta, zeros = 'mult', pseudocount = NULL, cpus = 1))
  r <- suppressWarnings(ancombc2(x, data = meta, groups = 'grp', zeros = 'mult', cpus = 1))
  expect_null(attr(r, 'sensitivity'))
  expect_null(r$passed_ss)
  expect_error(ancombc2(x, data = meta, groups = 'grp', zeros = 'mult', sensitivity = TRUE), 'which `zeros` replaces')
  expect_error(ancombc(x, data = meta, groups = 'grp', zeros = 'mult', sensitivity = c(1, 2)), 'which `zeros` replaces')
  expect_error(da_ttest(x, 'grp', meta, zeros = c('mult', 'gbm')), '`zeros` must be NULL or the name')
  expect_error(da_ttest(x, 'grp', meta, zeros = 1), '`zeros` must be NULL or the name')
  expect_error(da_ttest(x, 'grp', meta, zeros = 'nonesuch'), 'does not match')


  # -----------------------------------------------------------------------
  # The registry of settings.
  # -----------------------------------------------------------------------

  for (i in seq_len(nrow(DA_SETTINGS))) {
    r <- DA_SETTINGS[i, ]
    expect_true(r$setting %in% names(formals(get(r$id))), info = paste(r$id, r$setting))
    expect_true(r$id %in% list_da_tests('id'), info = r$id)
  }
  expect_false(anyDuplicated(paste(DA_SETTINGS$id, DA_SETTINGS$setting)) > 0L)
  # `zeros` for exactly the methods that take it, with every replacement.
  expect_identical(sort(DA_SETTINGS$id[DA_SETTINGS$setting == 'zeros']), sort(zf))
  for (v in DA_SETTINGS$values[DA_SETTINGS$setting == 'zeros']) expect_identical(v, zs)
  expect_identical(unique(DA_SETTINGS$type[DA_SETTINGS$setting %in% c('pseudocount', 'scale_sd')]), 'number')
  expect_identical(unique(DA_SETTINGS$type[!DA_SETTINGS$setting %in% c('pseudocount', 'scale_sd')]), 'name')
  # Every method but two has a default setting; list_da_tests() lists them.
  li <- list_da_tests()
  expect_identical(li$id[is.na(li$default_settings)], c('indicator_species', 'metagenomeseq_zig'))
  expect_identical(li$settings[li$id == 'da_ttest'], 'pseudocount, zeros, norm')
  expect_identical(li$default_settings[li$id == 'da_ttest'], 'pseudocount, zeros')
  expect_identical(match_da_test('deseq2')$default_settings, 'norm')
  # The values each setting is varied over, in `setting_values`.
  expect_identical(
    li$setting_values[li$id == 'da_ttest'],
    'pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl; norm: clr, rclr, log' )
  expect_identical(
    match_da_test('dirmult_lm')$setting_values,
    'scale_sd: 0, 0.25, 0.5, 1; pseudocount: 0.1, 0.5, 1; scale_model: clr, tss' )
  expect_identical(is.na(li$setting_values), is.na(li$settings))
  for (id in li$id[!is.na(li$settings)]) {
    parts <- strsplit(strsplit(li$setting_values[li$id == id], '; ', fixed = TRUE)[[1]], ': ', fixed = TRUE)
    expect_identical(vapply(parts, `[[`, '', 1L), strsplit(li$settings[li$id == id], ', ', fixed = TRUE)[[1]], info = id)
    expect_identical(
      lapply(parts, function (p) strsplit(p[[2]], ', ', fixed = TRUE)[[1]]),
      unname(lapply(da_settings(id), function (s) as.character(s$values))), info = id )
  }
  expect_identical(names(da_settings('dirmult_lm')), c('scale_sd', 'pseudocount', 'scale_model'))
  expect_identical(da_settings('dirmult_lm')$scale_sd, list(type = 'number', default = TRUE, values = c(0, 0.25, 0.5, 1)))


  # -----------------------------------------------------------------------
  # Each run is the direct call with its setting.
  # -----------------------------------------------------------------------

  pcs <- c(0.1, 0.5, 1)

  # ANCOM (NA: the base run's setting, here no replacement).
  res <- suppressWarnings(da_sensitivity(x, 'ancom', 'grp', meta, pseudocount = TRUE, zeros = c(NA, 'mult'), cpus = 1))
  fits <- attr(res, 'fits')
  expect_identical(length(fits), 5L)
  expect_identical(fits[[1]], suppressWarnings(ancom(x, 'grp', meta, cpus = 1)))
  for (k in 1:3) {
    expect_identical(fits[[k + 1]], ancom(x, 'grp', meta, pseudocount = pcs[[k]], cpus = 1), info = k)
    expect_true(same_rows(res, k, fits[[k + 1]], NA), info = k)
  }
  expect_identical(fits[[5]], ancom(x, 'grp', meta, zeros = 'mult', cpus = 1))
  expect_identical(fits[[5]]$W, ancom(xz, 'grp', meta, cpus = 1)$W)
  expect_true(same_rows(res, 4L, fits[[5]], NA))
  expect_true(all(is.na(res$effect)) && all(is.na(res$p_adjusted)) && all(is.na(res$covariate)))
  expect_identical(attr(res, 'effect_name'), NA_character_)
  expect_null(attr(res, 'covariate'))
  expect_identical(attr(res, 'settings')$zeros, list(values = c(NA, 'mult'), base = NULL))

  # ANCOM-BC2: a model method, with a covariate.
  res <- suppressWarnings(da_sensitivity(
    x, 'ancombc2', 'grp', meta, formula = ~ grp + age, pseudocount = TRUE, zeros = TRUE, cpus = 1 ))
  fits <- attr(res, 'fits')
  expect_identical(length(fits), 4L + length(zs))
  base <- suppressWarnings(ancombc2(x, ~ grp + age, meta, term = 'grp', cpus = 1))
  expect_identical(fits[[1]], base)
  for (k in 1:3) {
    expect_identical(
      fits[[k + 1]],
      ancombc2(x, ~ grp + age, meta, term = 'grp', pseudocount = pcs[[k]], sensitivity = FALSE, cpus = 1),
      info = k )
    expect_true(same_rows(res, k, fits[[k + 1]], 'log_fc'), info = k)
  }
  expect_identical(
    fits[[5]],
    suppressWarnings(ancombc2(x, ~ grp + age, meta, term = 'grp', zeros = 'mult', sensitivity = FALSE, cpus = 1)) )
  expect_true(same_rows(res, 0L, base, 'log_fc'))
  expect_identical(unique(res$covariate), c('grpb', 'age'))
  expect_identical(attr(res, 'covariate'), 'grpb')
  expect_identical(attr(res, 'log_base'), exp(1))
  expect_identical(attr(res, 'alpha'), 0.05)

  # The Dirichlet-multinomial t-test: the prior and the scale model, with
  # the base run's seed in every run.
  res <- da_sensitivity(
    x, 'dirmult_ttest', 'grp', meta, n_draws = 16L, seed = 7L,
    pseudocount = c(0.1, 1), scale_sd = c(0.25, 0.5), cpus = 1 )
  fits <- attr(res, 'fits')
  dt <- function (...) dirmult_ttest(x, 'grp', meta, n_draws = 16L, seed = 7L, cpus = 1, ...)
  expect_identical(fits[[1]], dt())
  expect_identical(fits[[2]], dt(pseudocount = 0.1))
  expect_identical(fits[[3]], dt(pseudocount = 1))
  expect_identical(fits[[4]], dt(scale_sd = 0.25))
  expect_identical(fits[[5]], dt(scale_sd = 0.5))
  for (k in 0:4) expect_true(same_rows(res, k, fits[[k + 1]], 'log2_fc'), info = k)
  expect_identical(attr(res, 'log_base'), 2)
  expect_identical(res$parameter, rep(c('base', 'pseudocount', 'pseudocount', 'scale_sd', 'scale_sd'), each = D))

  # A value equal to the base run's is the base run: dirmult_ttest()'s
  # defaults are pseudocount = 0.5, scale_sd = 0.
  res <- da_sensitivity(
    x, 'dirmult_ttest', 'grp', meta, n_draws = 16L, pseudocount = pcs, scale_sd = c(0, 1), cpus = 1 )
  expect_identical(attr(res, 'runs')$setting, c('base', 'pseudocount = 0.1', 'pseudocount = 1', 'scale_sd = 1'))
  expect_identical(attr(res, 'settings')$pseudocount, list(values = c(0.1, NA, 1), base = 0.5))
  expect_identical(attr(res, 'settings')$scale_sd, list(values = c(NA, 1), base = 0))
  # ... and so is one given to the base run (here with the default settings).
  res <- da_sensitivity(x, 'dirmult_ttest', 'grp', meta, n_draws = 16L, scale_sd = 0.25, cpus = 1)
  expect_identical(attr(res, 'runs')$setting, c('base', 'scale_sd = 0', 'scale_sd = 0.5', 'scale_sd = 1'))
  expect_identical(attr(res, 'fits')[[1]], dirmult_ttest(x, 'grp', meta, n_draws = 16L, scale_sd = 0.25, cpus = 1))

  # The Dirichlet-multinomial linear model: the same, a row per feature and
  # non-intercept covariate.
  fm  <- ~ grp + age
  res <- da_sensitivity(
    x, 'dirmult_lm', 'grp', meta, formula = fm, n_draws = 16L, seed = 7L,
    pseudocount = c(0.1, 1), scale_sd = c(0, 1), cpus = 1 )
  fits <- attr(res, 'fits')
  dl <- function (...) dirmult_lm(x, fm, meta, term = 'grp', n_draws = 16L, seed = 7L, cpus = 1, ...)
  expect_identical(fits[[1]], dl())
  expect_identical(fits[[2]], dl(pseudocount = 0.1))
  expect_identical(fits[[3]], dl(pseudocount = 1))
  expect_identical(fits[[4]], dl(scale_sd = 0))
  expect_identical(fits[[5]], dl(scale_sd = 1))
  for (k in 0:4) expect_true(same_rows(res, k, fits[[k + 1]], 'estimate'), info = k)
  expect_identical(attr(res, 'log_base'), 2)
  expect_identical(attr(res, 'covariate'), 'grpb')
  expect_identical(unique(res$covariate), c('grpb', 'age'))
  expect_error(da_sensitivity(x, 'dirmult_lm', 'grp', meta, zeros = TRUE), 'models counts')
  res <- da_sensitivity(x, 'dirmult_lm', 'grp', meta, n_draws = 16L, scale_model = c('clr', 'tss'), cpus = 1)
  expect_identical(attr(res, 'runs')$setting, c('base', 'scale_model = tss'))
  expect_identical(attr(res, 'fits')[[2]], dirmult_lm(x, data = meta, groups = 'grp', n_draws = 16L, scale_model = 'tss', cpus = 1))

  # MaAsLin 3: its norm only; its prevalence model needs the zeros.
  expect_error(da_sensitivity(x, 'maaslin3', 'grp', meta, pseudocount = TRUE), "can't vary it")
  expect_error(da_sensitivity(x, 'maaslin3', 'grp', meta, zeros = TRUE), 'presence')
  expect_error(da_sensitivity(x, 'maaslin3', 'grp', meta, scale_sd = TRUE), "can't vary it.*dirmult_ttest, dirmult_lm")

  # da_lm, da_ttest, da_wilcoxon (base pseudocount given; the zeros runs
  # drop it).
  res <- da_sensitivity(x, 'da_lm', 'grp', meta, formula = ~ grp + age, pseudocount = 0.5, zeros = c('mult', 'gbm'), cpus = 1)
  fits <- attr(res, 'fits')
  expect_identical(fits[[1]], da_lm(x, ~ grp + age, meta, term = 'grp', pseudocount = 0.5, cpus = 1))
  expect_identical(fits[[2]], da_lm(x, ~ grp + age, meta, term = 'grp', zeros = 'mult', cpus = 1))
  expect_identical(fits[[3]], da_lm(x, ~ grp + age, meta, term = 'grp', zeros = 'gbm', cpus = 1))
  for (k in 0:2) expect_true(same_rows(res, k, fits[[k + 1]], 'estimate'), info = k)

  for (m in c('da_ttest', 'da_wilcoxon')) {
    eff <- list_da_tests('list')[[m]]$effect
    f   <- get(m)
    res <- suppressWarnings(da_sensitivity(x, m, 'grp', meta, norm = 'log', pseudocount = c(0.5, 2), zeros = TRUE, cpus = 1))
    fits <- attr(res, 'fits')
    expect_identical(fits[[1]], suppressWarnings(f(x, 'grp', meta, norm = 'log', cpus = 1)), info = m)
    expect_identical(fits[[2]], f(x, 'grp', meta, pseudocount = 0.5, norm = 'log', cpus = 1), info = m)
    expect_identical(fits[[3]], f(x, 'grp', meta, pseudocount = 2, norm = 'log', cpus = 1), info = m)
    expect_identical(fits[[4]], f(x, 'grp', meta, zeros = 'mult', norm = 'log', cpus = 1), info = m)
    for (k in 0:3) expect_true(same_rows(res, k, fits[[k + 1]], eff), info = paste(m, k))
  }

  # The norm, a name setting.
  res <- da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = 1, norm = c('clr', 'rclr', 'log'), cpus = 1)
  expect_identical(attr(res, 'runs')$setting, c('base', 'norm = rclr', 'norm = log'))
  expect_identical(attr(res, 'fits')[[2]], da_ttest(x, 'grp', meta, pseudocount = 1, norm = 'rclr', cpus = 1))
  expect_identical(attr(res, 'settings')$norm, list(values = c(NA, 'rclr', 'log'), base = 'clr'))

  # linda (pseudocounts with zero_handling = 'pseudocount'; the zeros run
  # gives it proportions without zeros).
  res <- da_sensitivity(x, 'linda', 'grp', meta, formula = fm, zero_handling = 'pseudocount',
                        pseudocount = c(1, 2), zeros = c(NA, 'mult'), cpus = 1)
  fits <- attr(res, 'fits')
  li <- function (...) linda(x, fm, meta, term = 'grp', zero_handling = 'pseudocount', cpus = 1, ...)
  expect_identical(fits[[1]], li())
  expect_identical(fits[[2]], li(pseudocount = 1))
  expect_identical(fits[[3]], li(pseudocount = 2))
  expect_identical(fits[[4]], li(zeros = 'mult'))
  for (k in 0:3) expect_true(same_rows(res, k, fits[[k + 1]], 'log2_fc'), info = k)
  expect_identical(attr(res, 'log_base'), 2)
  expect_identical(attr(res, 'covariate'), 'grpb')
  expect_error(da_sensitivity(x, 'linda', 'grp', meta, zero_handling = 'imputation', pseudocount = TRUE), 'imputation')
  # Its default settings: the zero handling and the zero replacements.
  res <- da_sensitivity(x, 'linda', 'grp', meta, cpus = 1)
  expect_identical(attr(res, 'runs')$setting, c(
    'base', 'zero_handling = pseudocount', 'zero_handling = imputation', paste('zeros =', zs)))
  expect_identical(attr(res, 'fits')[[3]], linda(x, data = meta, groups = 'grp', zero_handling = 'imputation', cpus = 1))

  # lefse (no pseudocount: the zeros runs only; its seed in every run; no
  # log base).
  res <- da_sensitivity(x, 'lefse', 'grp', meta, n_bootstraps = 5L, seed = 4L, zeros = TRUE, cpus = 1)
  fits <- attr(res, 'fits')
  expect_identical(length(fits), 1L + length(zs))
  expect_identical(fits[[1]], lefse(x, 'grp', meta, n_bootstraps = 5L, seed = 4L, cpus = 1))
  for (k in seq_along(zs))
    expect_identical(fits[[k + 1]], lefse(x, 'grp', meta, zeros = zs[[k]], n_bootstraps = 5L, seed = 4L, cpus = 1), info = zs[[k]])
  for (k in seq_along(fits) - 1L) expect_true(same_rows(res, k, fits[[k + 1]], 'lda_score'), info = k)
  expect_identical(attr(res, 'log_base'), NA_real_)
  expect_error(da_sensitivity(x, 'lefse', 'grp', meta, pseudocount = TRUE), "`pseudocount`: `lefse` can't vary it")
  # Its default: the zeros.
  res2 <- da_sensitivity(x, 'lefse', 'grp', meta, n_bootstraps = 5L, seed = 4L, cpus = 1)
  expect_identical(attr(res2, 'fits'), fits)

  # The count models: their size factors.
  for (m in c('deseq2', 'edger')) {
    res <- suppressWarnings(da_sensitivity(x, m, 'grp', meta, cpus = 1))
    nm  <- da_settings(m)$norm$values
    expect_identical(attr(res, 'runs')$norm, c(NA, nm[-1]), info = m)
    expect_identical(
      attr(res, 'fits')[[2]],
      suppressWarnings(get(m)(x, data = meta, groups = 'grp', norm = nm[[2]], cpus = 1)), info = m )
  }
  res <- suppressWarnings(da_sensitivity(x, 'deseq2', 'grp', meta, norm = 'css', fit_type = c('parametric', 'mean'), cpus = 1))
  expect_identical(attr(res, 'runs')$setting, c('base', 'fit_type = mean'))
  expect_identical(attr(res, 'fits')[[2]], deseq2(x, data = meta, groups = 'grp', norm = 'css', fit_type = 'mean', cpus = 1))
  # A numeric norm (DESeq2's size factors) is the base run's, not a setting
  # to vary.
  sf  <- rowSums(x) / exp(mean(log(rowSums(x))))
  res <- suppressWarnings(da_sensitivity(x, 'deseq2', 'grp', meta, norm = sf, fit_type = c('parametric', 'mean'), cpus = 1))
  expect_identical(attr(res, 'fits')[[1]], suppressWarnings(deseq2(x, data = meta, groups = 'grp', norm = sf, cpus = 1)))

  # A partial argument name is completed, so that it is a setting.
  res <- da_sensitivity(x, 'da_ttest', 'grp', meta, pseudo = c(1, 2), zeros = c(NA, 'mult'), cpus = 1)
  expect_identical(attr(res, 'fits')[[2]], da_ttest(x, 'grp', meta, pseudocount = 1, cpus = 1))
  expect_identical(attr(res, 'fits')[[3]], da_ttest(x, 'grp', meta, pseudocount = 2, cpus = 1))

  # Margin 2 (features as rows), with zeros.
  res <- da_sensitivity(t(x), 'da_ttest', 'grp', meta, margin = 2L, pseudocount = 1, zeros = c(NA, 'mult'), cpus = 1)
  expect_identical(attr(res, 'fits')[[2]], da_ttest(t(x), 'grp', meta, margin = 2L, zeros = 'mult', cpus = 1))
  expect_identical(res$effect, da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = 1, zeros = c(NA, 'mult'), cpus = 1)$effect)


  # -----------------------------------------------------------------------
  # The default settings, when the call varies none.
  # -----------------------------------------------------------------------

  r1 <- suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, cpus = 1))
  r2 <- suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = TRUE, zeros = TRUE, cpus = 1))
  expect_identical(no_mieco(r1), no_mieco(r2))
  expect_identical(attr(r1, 'runs')$setting, c('base', paste('pseudocount =', pcs), paste('zeros =', zs)))
  # A norm without logs: the pseudocount would change nothing, so only the
  # zeros are varied; the base run's own settings are kept.
  r3 <- da_sensitivity(x, 'da_ttest', 'grp', meta, norm = 'percent', cpus = 1)
  expect_identical(attr(r3, 'runs')$setting, c('base', paste('zeros =', zs)))
  expect_identical(attr(r3, 'fits')[[2]], da_ttest(x, 'grp', meta, norm = 'percent', zeros = 'mult', cpus = 1))
  r4 <- da_sensitivity(x, 'dirmult_ttest', 'grp', meta, n_draws = 16L, cpus = 1)
  expect_identical(attr(r4, 'runs')$setting, c('base', 'scale_sd = 0.25', 'scale_sd = 0.5', 'scale_sd = 1'))
  # A base run's zero replacement: the pseudocount runs drop it.
  r5 <- da_sensitivity(x, 'da_ttest', 'grp', meta, zeros = 'gbm', cpus = 1)
  expect_identical(attr(r5, 'runs')$setting, c('base', paste('pseudocount =', pcs), paste('zeros =', setdiff(zs, 'gbm'))))
  expect_identical(attr(r5, 'fits')[[1]], da_ttest(x, 'grp', meta, zeros = 'gbm', cpus = 1))
  expect_identical(attr(r5, 'fits')[[2]], da_ttest(x, 'grp', meta, pseudocount = 0.1, cpus = 1))
  # Nothing to vary: an error, which lists the methods that have settings;
  # mieco_schema() doesn't offer them.
  expect_error(da_sensitivity(x, 'indicator_species', 'grp', meta), 'has no settings.*ancom, ancombc')
  expect_error(da_sensitivity(x, 'metagenomeseq_zig', 'grp', meta, css_offset = c(TRUE, FALSE)), 'has no settings')
  tests <- Filter(function (p) p$name == 'test', mieco_schema('da_sensitivity')$params)[[1]]
  ids   <- vapply(tests$choices, `[[`, '', 'id')
  expect_identical(ids, with(list_da_tests(), id[!is.na(settings)]))
  expect_false(any(c('indicator_species', 'metagenomeseq_zig') %in% ids))
  expect_error(mieco_check('da_sensitivity', list(test = 'metagenomeseq_zig')), '`test` must be one of')
  expect_silent(mieco_check('da_sensitivity', list(test = 'deseq2', groups = 'g')))
  # Each choice says the values its settings are varied over.
  expect_identical(tests$choices[[match('deseq2', ids)]]$setting_values, match_da_test('deseq2')$setting_values)
  # The plots' `parameter`: any setting, of which a result has those in
  # the names of its `settings`.
  pa <- Filter(function (p) p$name == 'parameter', mieco_schema('plot_heatmap')$kinds$da_sensitivity$args)[[1]]
  expect_identical(pa$type, 'choice')
  expect_identical(pa$choices, unique(DA_SETTINGS$setting))
  expect_identical(pa$choices_attr, 'settings')
  expect_null(pa$choices_in)
  expect_identical(names(attr(r1, 'settings')), c('pseudocount', 'zeros'))
  expect_true(all(names(attr(r4, 'settings')) %in% pa$choices))


  # -----------------------------------------------------------------------
  # ANCOM-BC's own sensitivity analysis.
  # -----------------------------------------------------------------------

  for (m in c('ancombc', 'ancombc2')) {
    f   <- get(m)
    own <- suppressWarnings(f(x, data = meta, groups = 'grp', sensitivity = pcs, cpus = 1))
    # Reused from the base run (sensitivity = pcs) ...
    r1 <- suppressWarnings(da_sensitivity(x, m, 'grp', meta, sensitivity = pcs, pseudocount = TRUE, cpus = 1))
    # ... or fitted by da_sensitivity() (base without one).
    r2 <- suppressWarnings(da_sensitivity(x, m, 'grp', meta, sensitivity = FALSE, pseudocount = TRUE, cpus = 1))
    expect_identical(attr(r1, 'fits')[-1], attr(own, 'sensitivity')$fits, info = m)
    expect_identical(attr(r2, 'fits')[-1], attr(own, 'sensitivity')$fits, info = m)
    keep <- own$covariate != '(Intercept)'
    expect_identical(attr(r1, 'summary')$passed, own$passed_ss[keep], info = m)
    expect_identical(attr(r2, 'summary')$passed, own$passed_ss[keep], info = m)
    expect_identical(attr(r1, 'summary')$robust, own$reject_robust[keep], info = m)
    # The table's `reject` is the method's own, not reject_robust.
    expect_identical(r1$reject[r1$run == 0L], own$reject[keep], info = m)
  }
  expect_true(any(!attr(r1, 'summary')$passed))  # some decisions change
  # ancombc2()'s defaults (sensitivity = TRUE) and da_sensitivity()'s.
  own <- suppressWarnings(ancombc2(x, data = meta, groups = 'grp', cpus = 1))
  res <- suppressWarnings(da_sensitivity(x, 'ancombc2', 'grp', meta, cpus = 1))
  expect_identical(attr(res, 'runs')$setting, c('base', paste('pseudocount =', pcs)))
  expect_identical(attr(res, 'fits')[-1], attr(own, 'sensitivity')$fits)
  expect_identical(attr(res, 'summary')$passed, own$passed_ss[own$covariate != '(Intercept)'])
  # Runs other than the base have no sensitivity analysis of their own.
  res <- suppressWarnings(da_sensitivity(x, 'ancombc2', 'grp', meta, zeros = c(NA, 'mult'), cpus = 1))
  expect_null(attr(attr(res, 'fits')[[2]], 'sensitivity'))
  expect_false(is.null(attr(attr(res, 'fits')[[1]], 'sensitivity')))


  # -----------------------------------------------------------------------
  # Runs, table and summary.
  # -----------------------------------------------------------------------

  res  <- suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = TRUE, zeros = TRUE, cpus = 1))
  runs <- attr(res, 'runs')
  nz   <- length(zs)
  expect_identical(names(runs), c('run', 'parameter', 'pseudocount', 'zeros', 'setting'))
  expect_identical(nrow(runs), 4L + nz)
  expect_identical(runs$run, 0:(3L + nz))
  expect_identical(runs$parameter, c('base', rep('pseudocount', 3), rep('zeros', nz)))
  expect_identical(runs$setting[1:4], c('base', 'pseudocount = 0.1', 'pseudocount = 0.5', 'pseudocount = 1'))
  expect_identical(runs$zeros[5:(4 + nz)], zs)
  expect_identical(runs$pseudocount, c(NA, pcs, rep(NA, nz)))
  expect_identical(runs$setting[[5]], 'zeros = mult')
  expect_identical(names(res), c('feature', 'covariate', 'run', 'parameter', 'setting', 'effect', 'p_adjusted', 'reject'))
  expect_identical(nrow(res), D * (4L + nz))
  expect_identical(class(res), c('mieco', 'data.frame'))
  expect_identical(get_mieco(res, 'kind'), c('da_sensitivity'))
  expect_identical(attr(res, 'method'), 'da_ttest')
  expect_identical(attr(res, 'effect_name'), 'diff')
  expect_identical(names(attr(res, 'settings')), c('pseudocount', 'zeros'))
  expect_identical(attr(res, 'settings')$pseudocount, list(values = pcs, base = NULL))

  s <- attr(res, 'summary')
  expect_identical(names(s), c('feature', 'covariate', 'n_runs', 'n_reject', 'prop_reject', 'passed', 'robust', 'sign_stable'))
  expect_identical(s$feature, colnames(x))
  nrej <- as.vector(tapply(res$reject, factor(res$feature, colnames(x)), sum))
  expect_identical(s$n_reject, nrej)
  expect_identical(s$n_runs, rep(4L + nz, D))
  expect_identical(s$prop_reject, nrej / (4L + nz))
  expect_identical(s$passed, nrej == 0L | nrej == 4L + nz)
  expect_identical(s$robust, s$passed & res$reject[res$run == 0L])
  sgn <- tapply(res$effect, factor(res$feature, colnames(x)), function (e) length(unique(sign(e[is.finite(e)]))) == 1L)
  expect_identical(s$sign_stable, as.vector(sgn))
  expect_true(any(s$robust))

  # Crossed: the zero treatments (alternatives) x the scale_sds; scale_sd 0
  # is the base run's, so those runs set the pseudocount only.
  res  <- da_sensitivity(
    x, 'dirmult_ttest', 'grp', meta, n_draws = 8L, pseudocount = c(0.2, 0.7),
    scale_sd = c(0, 0.3, 1), crossed = TRUE, cpus = 1 )
  runs <- attr(res, 'runs')
  expect_identical(nrow(runs), 1L + 2L * 3L)
  expect_identical(runs$parameter, c('base', 'pseudocount', 'crossed', 'crossed', 'pseudocount', 'crossed', 'crossed'))
  expect_identical(runs$pseudocount, c(NA, 0.2, 0.2, 0.2, 0.7, 0.7, 0.7))
  expect_identical(runs$scale_sd, c(NA, NA, 0.3, 1, NA, 0.3, 1))
  expect_identical(runs$setting[[3]], 'pseudocount = 0.2, scale_sd = 0.3')
  expect_identical(
    attr(res, 'fits')[[7]],
    dirmult_ttest(x, 'grp', meta, n_draws = 8L, pseudocount = 0.7, scale_sd = 1, cpus = 1) )
  # The base run's value as a level: crossed with it, the other setting
  # alone.
  res  <- da_sensitivity(x, 'dirmult_ttest', 'grp', meta, n_draws = 8L, pseudocount = c(NA, 0.2), scale_sd = c(0.3, 1), crossed = TRUE, cpus = 1)
  expect_identical(attr(res, 'runs')$setting, c(
    'base', 'scale_sd = 0.3', 'scale_sd = 1', 'pseudocount = 0.2, scale_sd = 0.3', 'pseudocount = 0.2, scale_sd = 1'))
  res  <- da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), zeros = c('mult', 'gbm'), crossed = TRUE, cpus = 1)
  expect_identical(attr(res, 'runs')$parameter, c('base', 'pseudocount', 'pseudocount', 'zeros', 'zeros'))
  res  <- da_sensitivity(x, 'dirmult_ttest', 'grp', meta, n_draws = 8L, scale_sd = TRUE, crossed = TRUE, cpus = 1)
  expect_identical(attr(res, 'runs')$scale_sd, c(NA, 0.25, 0.5, 1))
  expect_identical(attr(res, 'runs')$parameter, c('base', rep('scale_sd', 3)))
  # With crossed norms, each must take logs for the pseudocounts.
  res  <- da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), norm = c('clr', 'log'), crossed = TRUE, cpus = 1)
  expect_identical(attr(res, 'runs')$parameter, c('base', 'pseudocount', 'crossed', 'pseudocount', 'crossed'))
  expect_error(
    da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), norm = c('clr', 'rclr'), crossed = TRUE),
    'adds no pseudocount' )
  # One at a time, the pseudocounts are at the base run's norm.
  res  <- da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), norm = c('clr', 'rclr'), cpus = 1)
  expect_identical(attr(res, 'runs')$parameter, c('base', 'pseudocount', 'pseudocount', 'norm'))


  # -----------------------------------------------------------------------
  # Identical for any cpus.
  # -----------------------------------------------------------------------

  for (m in c('ancombc2', 'dirmult_ttest', 'da_lm', 'ancom')) {
    grids <- switch(m,
      dirmult_ttest = list(pseudocount = TRUE, scale_sd = c(0, 1)),
      list(pseudocount = TRUE, zeros = TRUE) )
    run <- function (cpus) suppressWarnings(do.call(
      da_sensitivity,
      c(list(x, m, 'grp', meta, cpus = cpus), if (m == 'dirmult_ttest') list(n_draws = 16L), grids) ))
    r1 <- run(1L)
    expect_identical(run(2L), r1, info = m)
    expect_identical(run(4L), r1, info = m)
  }


  # -----------------------------------------------------------------------
  # Warnings: those of the base run as usual, the others once each.
  # -----------------------------------------------------------------------

  # The base run's "auto" pseudocount is said once, as a message.
  w <- character(0)
  m <- character(0)
  res <- withCallingHandlers(
    da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(1, 2), zeros = c('mult', 'gbm'), cpus = 1),
    warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') },
    mieco_auto = function (e) { m <<- c(m, conditionMessage(e)); invokeRestart('muffleMessage') })
  expect_identical(length(w), 0L)
  expect_identical(m, 'pseudocount = 0.5: half the smallest value above zero.')
  xp <- x / rowSums(x)
  expect_warning(
    da_sensitivity(xp, 'da_ttest', 'grp', meta, pseudocount = TRUE, cpus = 1),
    'not whole numbers' )
  expect_warning(da_sensitivity(xp, 'da_ttest', 'grp', meta, cpus = 1), 'not whole numbers')
  # Not for pseudocounts given.
  expect_silent(da_sensitivity(xp + 0.01, 'da_ttest', 'grp', meta, pseudocount = c(0.001, 0.01), cpus = 1))


  # -----------------------------------------------------------------------
  # Errors.
  # -----------------------------------------------------------------------

  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, scale_sd = TRUE), "can't vary it.*dirmult_ttest")
  expect_error(da_sensitivity(x, 'dirmult_ttest', 'grp', meta, zeros = TRUE), 'models counts')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(-1, 1)), 'positive numbers')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0, 1)), 'positive numbers')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(1, Inf)), 'positive numbers')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(1, 1)), 'repeat')
  expect_error(da_sensitivity(x, 'dirmult_ttest', 'grp', meta, scale_sd = c(-0.5, 1)), 'non-negative')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, zeros = c('mult', 'nonesuch')), 'does not match')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, zeros = c(1, 2)), '`zeros` must be NULL or the name')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, zeros = c('mult', 'multRepl')), 'repeat')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, norm = c('log', 'log')), 'repeat')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(1, 2), crossed = NA), '`crossed`')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, norm = 'rclr', pseudocount = c(1, 2)), 'adds no pseudocount')
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, norm = 'percent', pseudocount = c(1, 2)), 'adds no pseudocount')
  expect_error(da_sensitivity(x, 'dirmult_ttest', 'grp', meta, scale_sd = c(NA, 0)), "every value is the base run's")
  expect_error(da_sensitivity(x, 'dirmult_ttest', 'grp', meta, pseudocount = c(0.5, NA)), "every value is the base run's")
  expect_error(da_sensitivity(x, 'da_ttest', 'grp', meta, zeros = 'mult', pseudocount = 1), 'alternative treatments')
  expect_error(da_sensitivity(x, 'bray', 'grp', meta, pseudocount = c(1, 2)))
  expect_error(
    da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = 1, zeros = c(NA, 'mult'), contrast = c('a', 'zz')),
    'contrast' )
  expect_error(
    suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, norm = c('clr', 'nonesuch'), cpus = 1)),
    'The run with norm = nonesuch failed' )


  # -----------------------------------------------------------------------
  # A value da_sensitivity() chose (by default, or for TRUE) that fails on
  # the data is skipped, with a warning; one the call gave is an error.
  # -----------------------------------------------------------------------

  x1 <- x
  x1[, 6] <- c(7L, rep(0L, n - 1L))   # F6 in one sample: gbm fails
  expect_error(replace_zeros(x1, 'gbm'), 'only one sample')
  w   <- character(0)
  res <- withCallingHandlers(
    da_sensitivity(x1, 'da_ttest', 'grp', meta, cpus = 1),
    warning = function (cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart('muffleWarning') })
  runs <- attr(res, 'runs')
  expect_identical(runs$setting, c('base', paste('pseudocount =', pcs), paste('zeros =', setdiff(zs, 'gbm'))))
  expect_identical(runs$run, 0:7)
  expect_identical(unique(res$run), 0:7)
  expect_identical(length(attr(res, 'fits')), 8L)
  expect_identical(attr(res, 'fits')[[8]], da_ttest(x1, 'grp', meta, zeros = 'bl', cpus = 1))
  expect_true(same_rows(res, 7L, attr(res, 'fits')[[8]], 'diff'))
  expect_identical(attr(res, 'settings')$zeros$values, setdiff(zs, 'gbm'))
  sk <- attr(res, 'skipped')
  expect_identical(names(sk), c('parameter', 'pseudocount', 'zeros', 'setting', 'reason'))
  expect_identical(sk$setting, 'zeros = gbm')
  expect_identical(sk$zeros, 'gbm')
  expect_true(grepl('only one sample', sk$reason))
  expect_identical(sum(grepl('skipped', w)), 1L)
  sw <- w[grepl('skipped', w)]
  expect_true(startsWith(sw, 'da_sensitivity() skipped the run with zeros = gbm, which failed on these data: '))
  expect_true(grepl('only one sample', sw))
  expect_identical(attr(res, 'summary')$n_runs, rep(8L, D))
  # For TRUE too, crossed or not: one warning for each reason.
  res <- suppressWarnings(da_sensitivity(x1, 'da_ttest', 'grp', meta, zeros = TRUE, cpus = 1))
  expect_identical(attr(res, 'skipped')$setting, 'zeros = gbm')
  w   <- character(0)
  res <- withCallingHandlers(
    da_sensitivity(x1, 'da_ttest', 'grp', meta, zeros = TRUE, norm = c('clr', 'log'), crossed = TRUE, cpus = 1),
    warning = function (cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart('muffleWarning') })
  expect_identical(attr(res, 'skipped')$setting, c('zeros = gbm', 'zeros = gbm, norm = log'))
  expect_identical(nrow(attr(res, 'runs')), 9L)
  expect_true(any(grepl('skipped the runs with zeros = gbm; zeros = gbm, norm = log, which', w, fixed = TRUE)))
  # A setting none of whose runs is left is no longer varied.
  rr <- da_sens_runs(list(zeros = c('mult', 'gbm'), norm = c('log')), FALSE)
  pl <- list(grids = list(zeros = c('mult', 'gbm'), norm = 'log'), base = list(zeros = NULL, norm = 'clr'))
  sk <- suppressWarnings(da_sens_skip('da_ttest', rr, c(NA, NA, NA, 'no'), pl))
  expect_identical(names(sk$settings), 'zeros')
  expect_identical(names(sk$runs), c('run', 'parameter', 'zeros', 'setting'))
  expect_identical(sk$settings$zeros, list(values = c('mult', 'gbm'), base = NULL))
  # Values the call gave: an error. Only the base run left: an error.
  expect_error(
    suppressWarnings(da_sensitivity(x1, 'da_ttest', 'grp', meta, zeros = c('mult', 'gbm'), cpus = 1)),
    'The run with zeros = gbm failed: .*only one sample' )
  expect_error(
    da_sens_skip('da_ttest', rr, c(NA, 'boom', 'bang', 'pow'), pl),
    'Only the base run of `da_ttest` could be made.*zeros = mult failed: boom.*norm = log failed: pow' )
  # None skipped: no rows.
  res <- da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), cpus = 1)
  expect_identical(nrow(attr(res, 'skipped')), 0L)
  expect_identical(names(attr(res, 'skipped')), c('parameter', 'pseudocount', 'setting', 'reason'))


  # -----------------------------------------------------------------------
  # Printing and plots.
  # -----------------------------------------------------------------------

  res <- suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), zeros = TRUE, norm = 'log', cpus = 1))
  out <- capture.output(res)
  expect_true(any(grepl('Sensitivity of Welch t-test', out, fixed = TRUE)))
  expect_true(length(out) < 30L)

  expect_identical(da_sens_plot_title(res), 'Sensitivity of Welch t-test')
  grDevices::pdf(NULL)
  expect_identical(withVisible(plot(res)), list(value = res, visible = FALSE))
  expect_silent(plot(res, 'curve'))
  expect_silent(plot(res, 'curve', parameter = 'zeros'))
  expect_silent(plot(res, 'heatmap', parameter = 'zeros', n_features = 2))
  # The two plots, by their functions.
  expect_identical(get_mieco(res, 'plots'), c('heatmap', 'curve'))
  expect_identical(withVisible(plot_heatmap(res)), list(value = res, visible = FALSE))
  expect_identical(withVisible(plot_curve(res, parameter = 'zeros')), list(value = res, visible = FALSE))
  expect_error(plot_volcano(res), 'which has plot_heatmap(), plot_curve().', fixed = TRUE)
  # Statistics in the subtitle, notes in the caption (grey): the texts the
  # plot draws with text() or mtext(), sorted by colour.
  heads <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    out <- list(sub = character(0), caption = character(0))
    for (cl in grDevices::recordPlot()[[1]]) {
      a  <- cl[[2]]
      nm <- a[[1]]$name
      if (!nm %in% c('C_text', 'C_mtext')) next
      lab <- if (nm == 'C_text') a[[3]] else a[[2]]
      col <- if (nm == 'C_text') a[[9]] else a[[10]]
      k   <- if (identical(col, 'grey30')) 'caption' else 'sub'
      if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
    }
    out
  }
  # Heatmap: the features with one decision counted in the subtitle; the
  # colours and what is left out in the caption. Curves: notes only.
  h <- heads(res, n_features = 1)
  expect_true(any(grepl('^[0-9]+ of the [0-9]+ rejected in any run: the same decision in every run$', h$sub)))
  expect_true(any(grepl('^Red / blue: rejected, .*; top 1 of [0-9]+ shown; alpha = 0.05$', h$caption)))
  expect_true('Mine' %in% heads(res, sub = 'Mine')$sub)
  h <- heads(res, 'curve')
  expect_true(any(grepl('^Filled: rejected; bold: the same decision in every run', h$caption)))
  expect_false(any(grepl('^Filled', h$sub)))
  expect_error(plot(res, 'curve', parameter = 'scale_sd'), '`parameter` must be one of')
  expect_error(plot(res, parameter = 'nonesuch'), '`parameter` must be one of')
  expect_error(plot(res, n_features = 0), 'at least 1')

  r2 <- suppressWarnings(da_sensitivity(x, 'ancombc2', 'grp', meta, formula = ~ grp + age, cpus = 1))
  expect_silent(plot(r2))
  expect_silent(plot(r2, 'curve', covariate = 'age'))
  expect_error(plot(r2, covariate = '(Intercept)'), '`covariate` must be one of')

  r3 <- da_sensitivity(x, 'dirmult_ttest', 'grp', meta, n_draws = 8L, pseudocount = c(0.2, 0.7), scale_sd = c(0, 1), crossed = TRUE, cpus = 1)
  expect_silent(plot(r3))
  expect_silent(plot(r3, 'curve'))
  expect_silent(plot(r3, 'curve', parameter = 'scale_sd'))
  # The heatmap of one setting: the base run and the runs that set it,
  # crossed ones too; "crossed" isn't a setting.
  expect_silent(plot(r3, parameter = 'scale_sd'))
  expect_error(plot(r3, parameter = 'crossed'), '`parameter` must be one of')
  # The curve of a name setting (the base run at its own value, the one
  # given) and of one whose base value the method works out (pseudocount
  # NULL: the base run left out).
  r3 <- suppressWarnings(da_sensitivity(x, 'deseq2', 'grp', meta, norm = c('tmm', 'rle_poscounts', 'css'), cpus = 1))
  expect_silent(plot(r3, 'curve'))
  r3 <- suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), cpus = 1))
  expect_silent(plot(r3, 'curve'))

  r4 <- suppressWarnings(da_sensitivity(x, 'ancom', 'grp', meta, pseudocount = TRUE, cpus = 1))
  expect_silent(plot(r4))
  # ANCOM gives no effect sizes: the heatmap only.
  expect_identical(get_mieco(r4, 'plots'), 'heatmap')
  expect_error(
    plot(r4, 'curve'),
    'plot_curve() cannot draw a result of da_sensitivity(), which has plot_heatmap().',
    fixed = TRUE, class = 'mieco_input_error' )
  expect_error(plot_curve(r4), 'plot_curve() cannot draw', fixed = TRUE, class = 'mieco_input_error')
  expect_error(plot_mieco_da_sensitivity(r4, type = 'curve'), 'gives none')
  expect_identical(da_sens_plot_title(r4), 'Sensitivity of Analysis of Composition of Microbiomes')

  # Results that lost their attributes: no runs; no covariate or effect
  # name (the first covariate is plotted); no settings (no base point).
  r0 <- res
  attr(r0, 'runs') <- NULL
  expect_error(plot(r0), 'lost its `runs` or `summary` attribute')
  r5 <- r2
  attr(r5, 'covariate')   <- NULL
  attr(r5, 'effect_name') <- NULL
  expect_silent(plot(r5))
  r5 <- r2
  attr(r5, 'settings') <- NULL
  expect_silent(plot(r5, 'curve'))
  r5 <- res
  attr(r5, 'settings') <- NULL
  expect_silent(plot(r5, 'curve', parameter = 'zeros'))
  # No feature rejected in any run: the curves of the largest effects.
  r6 <- suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, norm = 'log', pseudocount = c(1, 2), alpha = 1e-9, cpus = 1))
  expect_false(any(r6$reject))
  expect_silent(plot(r6))
  expect_silent(plot(r6, 'curve'))
  # Rejected in other runs but not the base: their curves.
  r7 <- da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = 100, zeros = c('mult', 'gbm'), alpha = 1e-3, cpus = 1)
  expect_true(!any(r7$reject[r7$run == 0L]) && any(r7$reject))
  expect_silent(plot(r7, 'curve'))
  # Fewer features shown than rejected; only zero replacements varied; no
  # log base (LEfSe's LDA scores).
  expect_silent(plot(res, n_features = 1))
  expect_silent(plot(res, 'curve', n_features = 1))
  expect_silent(plot(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = 1, zeros = c('mult', 'czm'), cpus = 1), 'curve'))
  expect_silent(plot(da_sensitivity(x, 'lefse', 'grp', meta, n_bootstraps = 5L, seed = 4L, zeros = c('mult', 'gbm'), cpus = 1), 'curve'))
  grDevices::dev.off()

  # Warnings of the other runs are collected and given once, after the
  # base run's own.
  g1 <- c(rep('a', 15), 'b')
  w  <- character(0)
  withCallingHandlers(
    da_sensitivity(x, 'da_ttest', g1, pseudocount = 1, zeros = c('mult', 'gbm'), cpus = 1),
    warning = function (cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart('muffleWarning') })
  expect_identical(length(w), 1L)
  expect_true(grepl('has a single sample', w))

  # A model's covariate of interest: of the term `groups` names, else the
  # first that isn't the intercept, also when the design lost its terms.
  f <- da_lm(x, ~ grp + age, meta, term = 'grp', pseudocount = 1, cpus = 1)
  expect_identical(da_term_covariate(f), 'grpb')
  attr(f, 'groups') <- 'age'
  expect_identical(da_term_covariate(f), 'age')
  des <- attr(f, 'design')
  attr(des, 'term.labels') <- NULL
  attr(f, 'design') <- des
  expect_identical(da_term_covariate(f), 'age')
  attr(f, 'groups') <- NULL
  expect_identical(da_term_covariate(f), 'grpb')
  f$covariate <- '(Intercept)'
  expect_identical(da_term_covariate(f), '(Intercept)')

#})
