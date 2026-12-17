# alpha_gam(): generalized additive models of alpha diversity, with mgcv.
# Fixtures: data-raw/expected/alpha_gam.r (mgcv's gam(), summary(),
# predict() and vcov() called directly, for each case's formula with the
# random effects written as bs = 're' smooths). alpha_gam() itself calls
# mgcv, a recommended package in Suggests: these tests run only when it is
# installed.

if (!requireNamespace('mgcv', quietly = TRUE)) exit_file('mgcv is not installed')

fx <- readRDS(file.path('expected', 'alpha_gam.rds'))
X  <- fx$X
d  <- fx$data

# Relative differences, or absolute ones near zero.
near <- function (a, b, tol = 1e-8)
  length(a) == length(b) && all(abs(unname(a) - unname(b)) <= tol * pmax(1, abs(unname(b))))

# Two results the same but for their formulas' environments and their
# histories.
same_res <- function (a, b) {
  fa <- attr(a, 'formula'); fb <- attr(b, 'formula')
  attr(a, 'formula') <- attr(b, 'formula') <- NULL
  identical(no_mieco(a), no_mieco(b)) && identical(deparse(fa), deparse(fb))
}

gam_args <- function (cs) {
  args <- list(X[, cs$metrics, drop = FALSE], data = d)
  if (!is.null(cs$formula))  args$formula  <- cs$formula
  if (!is.null(cs$groups))   args$groups   <- cs$groups
  for (a in c('term', 'family', 'method', 'select', 'gamma', 'pairwise', 'at'))
    if (!is.null(cs[[a]])) args[[a]] <- cs[[a]]
  args
}


#--------------------------------------------------------
# Parity with mgcv, every case and metric.
#--------------------------------------------------------
for (nm in names(fx$cases)) {
  cs  <- fx$cases[[nm]]
  res <- suppressWarnings(do.call(alpha_gam, gam_args(cs)))
  sm  <- attr(res, 'smooths')
  cv  <- attr(res, 'curves')
  pw  <- attr(res, 'pairwise')
  expect_true(is_mieco(res, 'alpha_gam') && is_mieco(res, 'alpha_test'), info = nm)
  expect_identical(attr(res, 'link'), fx$fits[[nm]][[1]]$link, info = nm)

  for (m in cs$metrics) {
    r   <- fx$fits[[nm]][[m]]
    inf <- paste(nm, m)
    row <- res[res$metric == m, , drop = FALSE]
    pt  <- r$p_table

    # The parametric coefficients, as summary()'s, with intervals from the
    # same t (residual df) or z.
    expect_identical(row$covariate, rownames(pt), info = inf)
    expect_true(near(row$estimate, pt[, 1]), info = inf)
    expect_true(near(row$se, pt[, 2]), info = inf)
    expect_true(near(row$p_value, pt[, 4]), info = inf)
    if (colnames(pt)[[3]] == 't value') {
      expect_true(near(row$t, pt[, 3]), info = inf)
      expect_true(near(row$dof, rep(r$residual_df, nrow(pt))), info = inf)
      q <- qt(0.975, r$residual_df)
      expect_null(row$z, info = inf)
    }
    else {
      expect_true(near(row$z, pt[, 3]), info = inf)
      expect_null(row$dof, info = inf)
      q <- qnorm(0.975)
    }
    expect_true(near(row$ci_lower, pt[, 1] - q * pt[, 2]), info = inf)
    expect_true(near(row$ci_upper, pt[, 1] + q * pt[, 2]), info = inf)

    # The smooth terms.
    st <- r$s_table
    s  <- sm[sm$metric == m, , drop = FALSE]
    expect_identical(s$term, rownames(st), info = inf)
    expect_true(near(s$edf, st[, 1]), info = inf)
    expect_true(near(s$ref_df, st[, 2]), info = inf)
    expect_true(near(s[[if (colnames(st)[[3]] == 'F') 'f' else 'chisq']], st[, 3]), info = inf)
    expect_true(near(s$p_value, st[, 4]), info = inf)

    # The models' statistics.
    expect_identical(attr(res, 'n')[[m]], as.integer(r$n), info = inf)
    expect_true(near(attr(res, 'dev_expl')[[m]], r$dev_expl), info = inf)
    expect_true(near(attr(res, 'adj_r_squared')[[m]], r$r_sq), info = inf)
    expect_true(near(attr(res, 'score')[[m]], r$score), info = inf)
    expect_true(near(attr(res, 'scale')[[m]], r$scale), info = inf)
    expect_true(near(attr(res, 'aic')[[m]], r$aic), info = inf)
    if (!is.null(r$theta)) expect_true(near(attr(res, 'theta')[[m]], r$theta), info = inf)
    f <- attr(res, 'fitted')[, m]
    expect_true(near(f[!is.na(f)], r$fitted), info = inf)

    # The curves: predict.gam(se.fit = TRUE), random effects excluded.
    c1 <- cv[cv$metric == m, , drop = FALSE]
    xv <- if (!is.null(cs$groups)) cs$groups else 'day'
    expect_true(near(c1[[xv]], r$curve_x, 1e-12), info = inf)
    if (!is.null(r$curve_group)) expect_identical(c1$group, r$curve_group, info = inf)
    expect_true(near(c1$link, r$curve_fit), info = inf)
    expect_true(near(c1$se_link, r$curve_se), info = inf)
    expect_true(near(c1$estimate, r$curve_resp), info = inf)

    # The pairs.
    if (!is.null(r$pairs)) {
      p <- pw[pw$metric == m, , drop = FALSE]
      expect_true(near(p$day, r$pairs$at), info = inf)
      expect_identical(p$group1, r$pairs$group1, info = inf)
      expect_identical(p$group2, r$pairs$group2, info = inf)
      expect_true(near(p$estimate, r$pairs$estimate), info = inf)
      expect_true(near(p$se, r$pairs$se), info = inf)
      expect_true(near(p$z, r$pairs$z), info = inf)
      expect_true(near(p$p_value, r$pairs$p_value), info = inf)
      expect_true(near(p$p_adjusted, p.adjust(r$pairs$p_value, 'holm')), info = inf)
    }
  }
}


#--------------------------------------------------------
# The result's shape and attributes.
#--------------------------------------------------------
res <- suppressWarnings(alpha_gam(X[, c('shannon', 'shannon_na')], ~ group + s(day, by = group, k = 6) + (1 | subject),
                                  d, term = 'group', pairwise = TRUE, at = c(7, 14)))
expect_identical(names(res), c('metric', 'covariate', 'estimate', 'se', 't', 'dof', 'ci_lower', 'ci_upper', 'p_value'))
expect_identical(attr(res, 'method'), 'alpha_gam')
expect_identical(attr(res, 'term'), 'group')
expect_identical(attr(res, 'family'), 'gaussian')
expect_identical(attr(res, 'smoothing_method'), 'REML')
expect_null(attr(res, 'select'))
expect_null(attr(res, 'gamma'))
expect_identical(attr(res, 'p_adjust'), 'holm')
expect_identical(attr(res, 'n_samples'), 128L)
expect_identical(names(attr(res, 'n')), c('shannon', 'shannon_na'))
expect_identical(unname(attr(res, 'n')), c(128L, 125L))
expect_identical(deparse(attr(res, 'formula')), '~group + s(day, by = group, k = 6) + s(subject, bs = "re")')
expect_identical(names(attr(res, 'smooths')), c('metric', 'term', 'edf', 'ref_df', 'f', 'p_value'))
expect_identical(names(attr(res, 'curves')), c('metric', 'day', 'group', 'estimate', 'ci_lower', 'ci_upper', 'link', 'se_link'))
expect_identical(nrow(attr(res, 'curves')), 400L)
expect_identical(names(attr(res, 'means')), names(attr(res, 'curves')))
expect_identical(attr(res, 'means')$day, rep(c(7, 7, 14, 14), 2))
expect_identical(names(attr(res, 'pairwise')),
                 c('metric', 'day', 'group1', 'group2', 'estimate', 'se', 'z', 'ci_lower', 'ci_upper', 'p_value', 'p_adjusted'))
# The curves at the `at` values are the means.
cv <- attr(res, 'curves')
mn <- attr(res, 'means')
expect_true(all(mn$ci_lower < mn$estimate & mn$estimate < mn$ci_upper))
expect_identical(dim(attr(res, 'fitted')), c(128L, 2L))
expect_identical(sum(is.na(attr(res, 'fitted'))), 3L)
expect_identical(attr(res, 'values')$along$name, 'day')
expect_identical(attr(res, '.mieco')$plots, c('curve', 'box', 'forest'))

# A non-default select and gamma are recorded; GCV's score.
res <- alpha_gam(X[, 'shannon'], ~ s(day), d, select = TRUE, gamma = 1.4, method = 'GCV.Cp')
expect_true(isTRUE(attr(res, 'select')))
expect_identical(attr(res, 'gamma'), 1.4)
expect_identical(attr(res, 'smoothing_method'), 'GCV.Cp')

# Count families: z-tests, no dof; theta for nb and beta.
res <- alpha_gam(X[, 'observed'], ~ group + s(day, k = 6), d, family = 'nb')
expect_true(all(c('z') %in% names(res)) && !'dof' %in% names(res))
expect_true(attr(res, 'theta') > 0)
expect_identical(names(attr(res, 'smooths'))[[5]], 'chisq')
expect_identical(attr(res, 'link'), 'log')
# Bands stay within a family's range: the inverse link of link +- z se.
res <- alpha_gam(X[, 'evenness'], ~ group + s(day, by = group, k = 6), d, family = 'beta', term = 'group')
cv  <- attr(res, 'curves')
expect_true(all(cv$ci_lower > 0 & cv$ci_upper < 1))
expect_true(near(cv$ci_upper, plogis(cv$link + qnorm(0.975) * cv$se_link)))
res <- alpha_gam(X[, 'evenness'], ~ group + s(day, k = 6), d, family = 'beta', term = 'group', conf_level = 0.9)
cv  <- attr(res, 'curves')
expect_true(near(cv$ci_lower, plogis(cv$link - qnorm(0.95) * cv$se_link)))


#--------------------------------------------------------
# Cross-checks with alpha_lm(): without smooths, the same
# linear model; a Gaussian REML random intercept, lme4's.
#--------------------------------------------------------
g <- alpha_gam(X[, c('shannon', 'evenness')], ~ group + temp, d)
l <- alpha_lm(X[, c('shannon', 'evenness')], ~ group + temp, d, by = 'onedf')
for (col in c('estimate', 'se', 't', 'dof', 'ci_lower', 'ci_upper', 'p_value'))
  expect_true(near(g[[col]], l[[col]], 1e-8), info = col)
expect_null(attr(g, 'smooths'))

g <- alpha_gam(X[, 'shannon'], groups = 'group', data = d)
l <- alpha_lm(X[, 'shannon'], groups = 'group', data = d, by = 'onedf')
expect_true(near(g$estimate, l$estimate) && near(g$p_value, l$p_value))
expect_identical(attr(g, 'term'), 'group')
expect_null(attr(g, 'curves'))

g <- alpha_gam(X[, 'shannon'], ~ group + day + (1 | subject), d)
l <- alpha_lm(X[, 'shannon'], ~ group + day + (1 | subject), d, by = 'onedf')
expect_true(near(g$estimate, l$estimate, 1e-6))
expect_true(near(g$se, l$se, 1e-4))


#--------------------------------------------------------
# Formulas: strings, mgcv::s(), groups shorthand; random
# terms.
#--------------------------------------------------------
a <- alpha_gam(X[, 'shannon'], ~ group + s(day, k = 6), d, term = 'group')
b <- alpha_gam(X[, 'shannon'], '~ group + s(day, k = 6)', d, term = 'group')
e <- alpha_gam(X[, 'shannon'], ~ group + mgcv::s(day, k = 6), d, term = 'group')
expect_true(same_res(a, b))
expect_true(same_res(a, e))
# A two-sided formula's response is ignored, as in alpha_lm().
f <- alpha_gam(X[, 'shannon'], y ~ group + s(day, k = 6), d, term = 'group')
expect_true(same_res(a, f))
# A constant from the formula's environment.
kk <- 6
f <- alpha_gam(X[, 'shannon'], ~ group + s(day, k = kk), d, term = 'group')
attr(f, 'formula') <- attr(a, 'formula')
expect_true(same_res(a, f))

# Samples matched by name: data in another order.
sh <- d[rev(seq_len(nrow(d))), ]
f  <- alpha_gam(X[, 'shannon'], ~ group + s(day, k = 6), sh, term = 'group')
expect_true(same_res(a, f))

# (0 + day | subject): the slope alone; several random terms.
r <- alpha_gam(X[, 'shannon'], ~ s(day, k = 6) + (0 + day | subject), d)
expect_identical(attr(r, 'smooths')$term, c('s(day)', 's(subject,day)'))
d2 <- d
d2$site <- rep(c('x', 'y', 'z', 'w'), 32)
r <- alpha_gam(X[, 'shannon'], ~ s(day, k = 6) + (1 | subject) + (1 | site), d2)
expect_identical(attr(r, 'smooths')$term, c('s(day)', 's(subject)', 's(site)'))
# A numeric grouping becomes a factor.
d2$sid <- as.integer(factor(d2$subject))
r2 <- alpha_gam(X[, 'shannon'], ~ s(day, k = 6) + (1 | sid), d2)
r1 <- alpha_gam(X[, 'shannon'], ~ s(day, k = 6) + (1 | subject), d2)
expect_true(near(r1$estimate, r2$estimate) && near(attr(r1, 'smooths')$edf, attr(r2, 'smooths')$edf))
# A factor smooth: a curve per subject, left out of the curves.
expect_warning(alpha_gam(X[, 'shannon'], ~ group + s(day, k = 5) + s(day, subject, bs = 'fs', k = 4), d, term = 'group'),
               'repeated 1-d smooths')
r <- suppressWarnings(alpha_gam(X[, 'shannon'], ~ group + s(day, k = 5) + s(day, subject, bs = 'fs', k = 4), d, term = 'group'))
expect_identical(nrow(attr(r, 'curves')), 200L)

# groups numeric: ~ s(groups), k below its number of values.
r <- alpha_gam(X[, 'shannon'], groups = d$visit)
expect_identical(attr(r, 'term'), 'group')
expect_identical(deparse(attr(r, 'formula')), '~s(group, k = 7L)')
r <- alpha_gam(X[, 'shannon'], groups = rep(1:5, length.out = 128))
expect_identical(deparse(attr(r, 'formula')), '~s(group, k = 4L)')
expect_error(alpha_gam(X[, 'shannon'], groups = rep(1:3, length.out = 128)), 'too few for a smooth')

# Ordered factors stay ordered: by = differences from the first level.
d2$ogroup <- ordered(d2$group, c('a', 'b'))
r <- alpha_gam(X[, 'shannon'], ~ ogroup + s(day, k = 6) + s(day, by = ogroup, k = 6), d2, term = 'ogroup')
expect_identical(attr(r, 'smooths')$term, c('s(day)', 's(day):ogroupb'))
expect_identical(r$covariate, c('(Intercept)', 'ogroupb'))

# options('contrasts') doesn't change the coding.
old <- options(contrasts = c('contr.sum', 'contr.poly'))
f <- alpha_gam(X[, 'shannon'], ~ group + s(day, k = 6), d, term = 'group')
options(old)
expect_true(same_res(a, f))


#--------------------------------------------------------
# Missing values.
#--------------------------------------------------------
expect_warning(alpha_gam(X[, 'shannon_na', drop = FALSE], ~ s(day), d), 'Metric "shannon_na": 3 samples')
expect_warning(alpha_gam(X[, 'shannon'], ~ s(day) + temp_na, d), 'temp_na')
r <- suppressWarnings(alpha_gam(X[, 'shannon'], ~ s(day) + temp_na, d))
expect_identical(attr(r, 'n_samples'), 125L)


# A metric of one value: NaN rows, no curves, with a warning; the others
# as alone.
xc <- cbind(shannon = X[, 'shannon'], flat = 7, observed = X[, 'observed'])
expect_warning(alpha_gam(xc, ~ group + s(day, by = group, k = 6), d, term = 'group'), 'Metric "flat" has a single value')
r  <- suppressWarnings(alpha_gam(xc, ~ group + s(day, by = group, k = 6), d, term = 'group', pairwise = TRUE))
r1 <- alpha_gam(xc[, c('shannon', 'observed')], ~ group + s(day, by = group, k = 6), d, term = 'group', pairwise = TRUE)
expect_identical(r$covariate, rep(c('(Intercept)', 'groupb'), 3))
expect_true(all(is.nan(r$estimate[r$metric == 'flat'])) && all(is.nan(r$p_value[r$metric == 'flat'])))
for (nm in names(r1)) expect_identical(r[[nm]][r$metric != 'flat'], r1[[nm]], info = nm)
expect_identical(attr(r, 'smooths')$term[attr(r, 'smooths')$metric == 'flat'], c('s(day):groupa', 's(day):groupb'))
expect_true(is.nan(attr(r, 'dev_expl')[['flat']]) && attr(r, 'n')[['flat']] == 128L)
expect_false('flat' %in% attr(r, 'curves')$metric)
expect_identical(attr(r, 'pairwise')[, -ncol(attr(r, 'pairwise'))], attr(r1, 'pairwise')[, -ncol(attr(r1, 'pairwise'))])
r <- suppressWarnings(alpha_gam(xc[, 'flat', drop = FALSE], ~ s(day), d, family = 'poisson'))
expect_identical(names(r), c('metric', 'covariate', 'estimate', 'se', 'z', 'ci_lower', 'ci_upper', 'p_value'))
expect_identical(names(attr(r, 'smooths'))[[5]], 'chisq')
expect_identical(attr(r, 'link'), 'log')
expect_null(attr(r, 'curves'))


#--------------------------------------------------------
# R's random numbers: never changed.
#--------------------------------------------------------
old_kind <- RNGkind()
had_seed <- exists('.Random.seed', envir = globalenv(), inherits = FALSE)
if (had_seed) old_seed <- get('.Random.seed', envir = globalenv())

set.seed(11)
big <- data.frame(x = runif(2500), z = runif(2500))
yb  <- sin(6 * big$x) + cos(4 * big$z) + rnorm(2500, sd = 0.3)

# A seed set.
set.seed(42); s0 <- .Random.seed
r <- alpha_gam(X[, 'shannon'], ~ group + s(day, by = group, k = 6) + (1 | subject), d, term = 'group', pairwise = TRUE)
expect_identical(.Random.seed, s0)
r1 <- alpha_gam(yb, ~ s(x, z), big)
expect_identical(.Random.seed, s0)
expect_identical(RNGkind(), old_kind)

# More than 2000 different values: mgcv subsamples them with its own seed,
# so the fit doesn't depend on R's; without a seed, mgcv creates one, which
# alpha_gam() removes.
rm('.Random.seed', envir = globalenv())
invisible(mgcv::gam(yb ~ s(x, z), data = big))
expect_true(exists('.Random.seed', envir = globalenv(), inherits = FALSE))
rm('.Random.seed', envir = globalenv())
r2 <- alpha_gam(yb, ~ s(x, z), big)
expect_false(exists('.Random.seed', envir = globalenv(), inherits = FALSE))
expect_identical(no_mieco(r1), no_mieco(r2))
r3 <- alpha_gam(X[, 'shannon'], ~ s(day), d)
expect_false(exists('.Random.seed', envir = globalenv(), inherits = FALSE))
expect_identical(RNGkind(), old_kind)

# Another generator.
RNGkind("L'Ecuyer-CMRG"); set.seed(3); s1 <- .Random.seed; k1 <- RNGkind()
r4 <- alpha_gam(yb, ~ s(x, z), big)
expect_identical(.Random.seed, s1)
expect_identical(RNGkind(), k1)
expect_identical(no_mieco(r1), no_mieco(r4))

# cpus changes nothing.
r5 <- alpha_gam(yb, ~ s(x, z), big, cpus = 2)
expect_identical(no_mieco(r1), no_mieco(r5))
expect_error(alpha_gam(yb, ~ s(x, z), big, cpus = 0), 'cpus')

# The guard itself, against a change of generator.
RNGkind('Mersenne-Twister', 'Inversion', 'Rejection'); set.seed(5)
st <- surface_rng_state()
RNGkind('Wichmann-Hill'); set.seed(6)
surface_rng_restore(st)
expect_identical(.Random.seed, st$seed)
expect_identical(RNGkind(), st$kind)
rm('.Random.seed', envir = globalenv())
st <- surface_rng_state()
expect_null(st$seed)
RNGkind('Knuth-TAOCP-2002'); runif(1)
surface_rng_restore(st)
expect_false(exists('.Random.seed', envir = globalenv(), inherits = FALSE))
expect_identical(RNGkind(), st$kind)
# Errors restore it too.
set.seed(8); s2 <- .Random.seed
expect_error(alpha_gam(yb, ~ s(x, z, k = 5000), big), 'mgcv::gam')
expect_identical(.Random.seed, s2)

suppressWarnings(do.call(RNGkind, as.list(old_kind)))
if (had_seed) assign('.Random.seed', old_seed, envir = globalenv()) else
  if (exists('.Random.seed', envir = globalenv(), inherits = FALSE)) rm('.Random.seed', envir = globalenv())


#--------------------------------------------------------
# mgcv is loaded, never attached; smooth constructors work
# in a session that never attached it.
#--------------------------------------------------------
expect_false('package:mgcv' %in% search())
rscript <- file.path(R.home('bin'), 'Rscript')
code <- paste(
  "suppressPackageStartupMessages(library(mieco))",
  "set.seed(1); d <- data.frame(day = rep(0:9, 3), x2 = runif(30), g = rep(c('a', 'b', 'c'), each = 10))",
  "y <- sin(d$day / 3) + rnorm(30) / 5",
  "r <- alpha_gam(y, ~ g + s(day, k = 5) + te(day, x2, k = 3) + (1 | g), d)",
  "cat(is_mieco(r, 'alpha_gam'), nrow(attr(r, 'smooths')), 'package:mgcv' %in% search(), exists('.Random.seed', envir = globalenv()), '\\n')",
  sep = '; ')
out <- suppressWarnings(system2(
  rscript, c('--vanilla', '-e', shQuote(code)), stdout = TRUE, stderr = TRUE,
  env = paste0('R_LIBS=', paste(.libPaths(), collapse = .Platform$path.sep)) ))
expect_identical(trimws(out[length(out)]), 'TRUE 3 FALSE TRUE')
# (The seed in that session is the script's own set.seed(1).)

# mgcv missing: the error names it.
e <- tryCatch(need_package('mgcvNotInstalled', 'alpha_gam'), error = function (e) e)
expect_true(inherits(e, 'mieco_dependency_error'))
expect_true(grepl("alpha_gam() needs the 'mgcvNotInstalled' package", conditionMessage(e), fixed = TRUE))


#--------------------------------------------------------
# alpha_lm() refuses smooth terms, and still fits ns().
#--------------------------------------------------------
for (f in list(~ s(day), ~ group + te(day, temp), ~ ti(day), ~ t2(day, temp), ~ mgcv::s(day), '~ group + s(day)'))
  expect_error(alpha_lm(X[, 'shannon'], f, d), 'alpha_gam\\(\\)', info = deparse(f))
expect_error(alpha_lm(X[, 'shannon'], ~ group + s(day, by = group), d), 'smooth term \\(s\\(day, by = group\\)\\)')
expect_true(is_mieco(alpha_lm(X[, 'shannon'], ~ group + splines::ns(day, 3), d), 'alpha_lm'))
d3 <- d
d3$s <- d$temp
expect_true(is_mieco(alpha_lm(X[, 'shannon'], ~ group + s, d3), 'alpha_lm'))
expect_identical(gam_smooth_calls(~ s + day), character(0))
expect_identical(gam_smooth_calls('~ a + s(day, k = 3)'), 's(day, k = 3)')


#--------------------------------------------------------
# alpha_test(test = 'gam').
#--------------------------------------------------------
expect_identical(match_alpha_test('gam')$id, 'alpha_gam')
expect_identical(match_alpha_test('mgcv')$id, 'alpha_gam')
expect_identical(match_alpha_test('additive model')$id, 'alpha_gam')
w <- alpha_test(X[, c('shannon', 'evenness')], 'gam', 'group', d, formula = ~ group + s(day, by = group, k = 6))
g <- alpha_gam(X[, c('shannon', 'evenness')], ~ group + s(day, by = group, k = 6), d, term = 'group')
expect_true(same_res(w, g))
w <- alpha_test(X[, 'shannon'], 'gam', 'visit', d)
g <- alpha_gam(X[, 'shannon'], groups = 'visit', data = d)
expect_true(same_res(w, g))
w <- alpha_test(X[, 'shannon'], 'gam', 'group', d, given = 'temp')
g <- alpha_gam(X[, 'shannon'], ~ group + temp, d, term = 'group')
expect_true(same_res(w, g))


#--------------------------------------------------------
# Input errors.
#--------------------------------------------------------
x1 <- X[, 'shannon']
expect_error(alpha_gam(x1, ~ s(day), d, family = 'binomial'), "`family` must be 'gaussian'")
expect_error(alpha_gam(x1, ~ s(day), d, method = 'fREML'), "`method` must be 'REML'")
expect_error(alpha_gam(X[, 'observed'], ~ s(day), d, family = 'nb', method = 'GCV.Cp'), 'by REML or ML')
expect_error(alpha_gam(x1, ~ s(day), d, select = 'yes'), '`select` must be TRUE or FALSE')
expect_error(alpha_gam(x1, ~ s(day), d, gamma = 0), '`gamma` must be a single number above 0')
expect_error(alpha_gam(x1, ~ s(day), d, conf_level = 1), '`conf_level`')
expect_error(alpha_gam(x1, ~ s(day) + (day | subject), d), 'independent')
expect_error(alpha_gam(x1, ~ s(day) + (day + temp || subject), d), 'one numeric variable')
expect_error(alpha_gam(x1, ~ s(day) + (1 | subject:group), d), 'one column')
expect_error(alpha_gam(x1, ~ (1 | subject), d), 'at least one term besides')
expect_error(alpha_gam(x1 - 3, ~ s(day), d, family = 'gamma'), 'must be above 0')
expect_error(alpha_gam(x1, ~ s(day), d, family = 'beta'), 'between 0 and 1')
expect_error(alpha_gam(x1, ~ s(day), d, family = 'poisson'), 'whole numbers')
expect_error(alpha_gam(-X[, 'observed'], ~ s(day), d, family = 'nb'), 'whole numbers')
expect_error(alpha_gam(x1, ~ s(day), d, pairwise = TRUE), 'name it with `term`')
expect_error(alpha_gam(x1, ~ s(day) + temp, d, term = 'temp', pairwise = TRUE), '`temp` is numeric')
expect_error(alpha_gam(x1, ~ group + s(day), d, term = 'visit'), '`term` must be a variable of `formula`')
expect_error(alpha_gam(x1, ~ group + s(nothere), d), "Not found in `data`: 'nothere'")
expect_error(alpha_gam(x1, ~ group + s(day), d, p_adjust = 'BH'), '`p_adjust` is only used')
expect_error(alpha_gam(x1, ~ group + s(day), d, term = 'group', pairwise = TRUE, at = list(group = 'a')), 'can\'t fix `group`')
expect_error(alpha_gam(x1, ~ group + s(day), d, term = 'group', at = list(day = 'a')), 'must be numbers')
expect_error(alpha_gam(x1, ~ group, d, term = 'group', at = 3), 'has none')
expect_error(alpha_gam(x1, ~ s(day, k = 200), d), 'Metric "x1": mgcv::gam\\(\\)')
expect_error(alpha_gam(x1, data = d), '`formula` or `groups` is required')
expect_error(alpha_gam(x1, ~ s(day)), '`data` is required')
expect_error(alpha_gam(x1, ~ s(day), d, groups = 'group'), 'With `formula`')
expect_error(alpha_gam(x1, formula = 3, data = d), '`formula` must be a formula')
d4 <- d; d4$one <- 'a'
expect_error(alpha_gam(x1, ~ one + s(day), d4), 'single value')
d4$inf <- d$day; d4$inf[1] <- Inf
expect_error(alpha_gam(x1, ~ s(inf), d4), 'Infinite values')

# `at` as a list: positions along the curve's variable and a level of
# another factor, which is then not averaged over.
r <- alpha_gam(X[, 'shannon'], ~ group + temp + s(day, k = 6), d, term = 'group', pairwise = TRUE,
               at = list(day = c(5, 15), temp = 22))
expect_identical(r$covariate, c('(Intercept)', 'groupb', 'temp'))
expect_identical(attr(r, 'pairwise')$temp, c(22, 22))
expect_identical(attr(r, 'pairwise')$day, c(5, 15))
# Warnings from mgcv name the metric.
expect_warning(
  alpha_gam(cbind(a = x1, b = x1), ~ s(day) + s(day, temp, k = 3), d),
  'Metric "a": mgcv::gam\\(\\)' )


#--------------------------------------------------------
# Plots, printing, alpha_table(), pairwise_letters().
#--------------------------------------------------------
res <- suppressWarnings(alpha_gam(X[, c('shannon', 'shannon_na')], ~ group + s(day, by = group, k = 6) + (1 | subject),
                                  d, term = 'group', pairwise = TRUE, at = c(7, 14)))
grDevices::pdf(NULL)
expect_silent(suppressMessages(plot(res)))
expect_silent(suppressMessages(plot(res, metric = 'shannon_na', col = c('red', 'blue'))))
expect_silent(plot_curve(res, main = 'Curves', caption = ''))
expect_silent(plot_box(res))
expect_silent(plot_forest(res))
expect_error(plot_scatter(res), 'cannot draw a result of alpha_gam')
expect_silent(suppressMessages(plot(alpha_gam(X[, 'shannon'], ~ s(day), d))))
expect_silent(suppressMessages(plot(alpha_gam(X[, 'shannon'], groups = 'visit', data = d), type = 'scatter')))
grDevices::dev.off()

out <- capture.output(print(res))
expect_true(any(grepl('Generalized Additive Model \\(gaussian, identity link\\): parametric coefficients', out)))
expect_true(any(grepl('Smooth terms \\(approximate p-values\\)', out)))
expect_true(any(grepl('Pairwise differences of the curves', out)))

tab <- alpha_table(res)
expect_identical(attr(tab, 'statistic_name'), 't')
expect_identical(attr(tab, 'effect_name'), 'estimate')
lt <- pairwise_letters(res)
expect_true(is.data.frame(lt) || is.list(lt))


#--------------------------------------------------------
# Columns whose names are not syntactic ("Body Site"): the
# same results as with plain names, under the columns' own
# names (mgcv alone fails on them).
#--------------------------------------------------------
d_sp <- d
names(d_sp)[match(c('group', 'day', 'subject'), names(d_sp))] <- c('Body Site', 'Age (yr)', 'Subject ID')
d_sp[['Body.Site']] <- seq_len(nrow(d_sp))      # a column with the stand-in's name
A <- function (x, a) attr(x, a, exact = TRUE)
nums <- function (df) unname(as.list(df[vapply(df, is.numeric, logical(1))]))

r0 <- suppressWarnings(alpha_gam(X[, 'shannon'], ~ group + s(day, by = group, k = 6) + (1 | subject),
                                 d, pairwise = TRUE, at = c(7, 14)))
r1 <- suppressWarnings(alpha_gam(X[, 'shannon'], ~ `Body Site` + s(`Age (yr)`, by = `Body Site`, k = 6) + (1 | `Subject ID`),
                                 d_sp, pairwise = TRUE, at = list('Age (yr)' = c(7, 14))))
expect_equal(nums(as.data.frame(r1)), nums(as.data.frame(r0)))
for (a in c('smooths', 'curves', 'means', 'pairwise'))
  expect_equal(nums(A(r1, a)), nums(A(r0, a)), info = a)
expect_equal(A(r1, 'fitted'), A(r0, 'fitted'))
expect_identical(r1$covariate, gsub('group', '`Body Site`', r0$covariate, fixed = TRUE))
expect_true(all(grepl('^s\\(`Age \\(yr\\)`\\):`Body Site`|^s\\(`Subject ID`\\)', A(r1, 'smooths')$term)))
expect_true('Age (yr)' %in% names(A(r1, 'curves')))
expect_true('Age (yr)' %in% names(A(r1, 'pairwise')))
expect_identical(A(r1, 'values')$name, 'Body Site')
expect_identical(A(r1, 'values')$along$name, 'Age (yr)')
expect_true(all(c('Body Site', 'Age (yr)', 'Subject ID') %in% all.vars(A(r1, 'formula'))))

expect_equal(nums(as.data.frame(alpha_gam(X[, 'shannon'], groups = 'Body Site', data = d_sp))),
             nums(as.data.frame(alpha_gam(X[, 'shannon'], groups = 'group', data = d))))
expect_equal(A(alpha_gam(X[, 'shannon'], groups = 'Age (yr)', data = d_sp), 'fitted'),
             A(alpha_gam(X[, 'shannon'], groups = 'day', data = d), 'fitted'))
expect_identical(A(alpha_gam(X[, 'shannon'], ~ s(`Age (yr)`) + `Body Site`, d_sp, term = 'Body Site'), 'term'), 'Body Site')
grDevices::pdf(NULL)
expect_silent(suppressMessages(plot(r1)))
grDevices::dev.off()
