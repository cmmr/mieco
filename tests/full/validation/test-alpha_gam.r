# (Validation tier. The build tier's tests/full/build/test-alpha_gam.r has the rest.)

# alpha_gam(): generalized additive models of alpha diversity, with mgcv.
# Fixtures: data-raw/expected/alpha_gam.r (the data, the cases, and mgcv's
# gam(), summary(), predict() and vcov() called directly for each case's
# formula, with the random effects written as bs = 're' smooths: the
# build tier compares alpha_gam() with those, run again). alpha_gam()
# itself calls mgcv, a recommended package in Suggests: these tests run
# only when it is installed.

if (!requireNamespace('mgcv', quietly = TRUE)) exit_file('mgcv is not installed')

fx <- readRDS(file.path('..', 'expected', 'alpha_gam.rds'))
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


#--------------------------------------------------------
# mgcv here against the stored fits. The build tier checks
# alpha_gam() against mgcv run on the same machine
# (../alpha_gam_mgcv.r); this checks that mgcv still fits these
# cases as it did when the fixture was made (mgcv 1.9.1, R
# 4.3.3). The criterion (REML, ML or GCV score) is
# flat at its optimum, so it is the same to 1e-8 wherever mgcv
# 1.9 runs; the edf, fitted values and curves move with the
# smoothing parameter, by about 1e-7 between BLAS libraries for
# the `gcv` case, and summary.gam()'s F by up to 1% for the
# `groups` case (see that file), so they are not compared.
# Earlier mgcv (R 3.6 has 1.8-31) is not compared with them.
#--------------------------------------------------------
if (utils::packageVersion('mgcv') >= '1.9') {
  source(file.path('..', 'alpha_gam_mgcv.r'))
  fits <- lapply(fx$cases, alpha_gam_mgcv, values = X, data = d)
  for (nm in names(fx$cases)) for (m in fx$cases[[nm]]$metrics) {
    r   <- fits[[nm]][[m]]
    s   <- fx$fits[[nm]][[m]]
    inf <- paste(nm, m)
    expect_identical(r$n, s$n, info = inf)
    expect_identical(dimnames(r$p_table), dimnames(s$p_table), info = inf)
    expect_identical(dimnames(r$s_table), dimnames(s$s_table), info = inf)
    expect_identical(names(r$score), names(s$score), info = inf)
    expect_true(near(r$score, s$score), info = inf)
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
# (A file and Sys.setenv(): on Windows system2() puts `env` before the
# program's arguments, which only R and make understand.)
src <- tempfile(fileext = '.R')
writeLines(code, src)
libs <- Sys.getenv('R_LIBS', NA)
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
out <- suppressWarnings(system2(rscript, c('--vanilla', shQuote(src)), stdout = TRUE, stderr = TRUE))
if (is.na(libs)) Sys.unsetenv('R_LIBS') else Sys.setenv(R_LIBS = libs)
unlink(src)
expect_identical(trimws(out[length(out)]), 'TRUE 3 FALSE TRUE')
# (The seed in that session is the script's own set.seed(1).)

# mgcv missing: the error names it.
e <- tryCatch(need_package('mgcvNotInstalled', 'alpha_gam'), error = function (e) e)
expect_true(inherits(e, 'mieco_dependency_error'))
expect_true(grepl("alpha_gam() needs the 'mgcvNotInstalled' package", conditionMessage(e), fixed = TRUE))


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
