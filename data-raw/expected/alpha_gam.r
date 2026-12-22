# Writes tests/full/expected/alpha_gam.rds: a longitudinal design and
# mgcv's fits of generalized additive models to it, called directly, for
# test-alpha_gam.r, which fits the same models with alpha_gam().
#
# Run from the package root:
#
#     Rscript data-raw/expected/alpha_gam.r
#
# The data: 16 subjects, 8 in each of two groups, each sampled on 8 visits
# (days 0 to 28, jittered by up to a day), with a temperature per sample
# (`temp`; `temp_na` is the same with three values missing) and four
# metrics:
#
#   shannon     Positive values, with a dip in group b's curve and a
#               subject effect.
#   shannon_na  shannon with three values missing.
#   evenness    Values in (0, 1).
#   observed    Whole-number counts.
#
# Reference (output only: mgcv is GPL; its exported functions are run, its
# code is not read): mgcv (version saved in the .rds). For each case, each
# metric is fitted with mgcv::gam() on the samples where it (and every
# variable of the model) is present, and saved: summary()'s p.table,
# s.table, residual.df, r.sq, dev.expl and scale, the fit's gcv.ubre, n,
# AIC(), the family's theta (beta, nb), fitted values, and predict.gam(fit,
# newdata, se.fit = TRUE, exclude = <random effects>) on the curve's grid
# (100 values over the samples' range; the other numeric variables at their
# mean over the samples of the model; for every level of the term of
# interest; rows by grid value, then level). With pairs, the differences of
# two levels' rows of predict.gam(type = 'lpmatrix', exclude = ...) at the
# `at` values, with vcov() (the Bayesian covariance), as z-tests.
#
# The mieco formula of each case (`formula`) is the one alpha_gam() takes;
# `mgcv` is what it must become (random effects as bs = 're' smooths).
#
# The fits are made by tests/full/alpha_gam_mgcv.r. The build tier's
# test-alpha_gam.r runs it again and compares alpha_gam() with what mgcv
# gives on that machine (mgcv's numbers move between BLAS libraries by
# more than the test's 1e-8: see that file); the validation tier checks
# the stored criterion values against mgcv's.

suppressPackageStartupMessages(library(mgcv))


#--------------------------------------------------------
# The data.
#--------------------------------------------------------
set.seed(9134)
S    <- 16L
V    <- 8L
days <- c(0, 2, 4, 7, 10, 14, 21, 28)
d <- data.frame(
  subject = rep(sprintf('P%02d', seq_len(S)), each = V),
  group   = rep(c('a', 'b'), each = S * V / 2),
  visit   = rep(seq_len(V), S),
  day     = rep(days, S) + round(runif(S * V, -1, 1), 2),
  stringsAsFactors = FALSE )
d$day[d$day < 0] <- 0
d$temp    <- round(20 + 5 * sin(d$day / 9) + rnorm(S * V, sd = 2), 2)
d$temp_na <- d$temp
d$temp_na[c(5, 40, 77)] <- NA

subj <- rnorm(S, sd = 0.25)[match(d$subject, unique(d$subject))]
dip  <- ifelse(d$group == 'b', -1.1 * sin(pi * pmin(d$day, 21) / 21), 0)
mu   <- 3 + dip + subj
X <- cbind(
  shannon    = round(mu + rnorm(S * V, sd = 0.2), 4),
  shannon_na = NA,
  evenness   = round(plogis(0.8 + dip + subj + rnorm(S * V, sd = 0.3)), 4),
  observed   = rpois(S * V, exp(log(40) + 0.4 * dip + subj)) )
X[, 'shannon_na'] <- X[, 'shannon']
X[c(3, 50, 101), 'shannon_na'] <- NA
rownames(X) <- d$sample <- sprintf('S%03d', seq_len(S * V))
rownames(d) <- d$sample


#--------------------------------------------------------
# The cases.
#--------------------------------------------------------
cases <- list(
  one    = list(formula = ~ s(day), mgcv = ~ s(day),
                metrics = c('shannon', 'shannon_na', 'evenness')),
  by     = list(formula = ~ group + s(day, by = group, k = 6), mgcv = ~ group + s(day, by = group, k = 6),
                term = 'group', pairwise = TRUE, at = c(7, 21), metrics = c('shannon', 'shannon_na')),
  re     = list(formula = ~ group + s(day, k = 6) + (1 | subject),
                mgcv = ~ group + s(day, k = 6) + s(subject, bs = 're'),
                term = 'group', pairwise = TRUE, at = 10, metrics = 'shannon'),
  re2    = list(formula = ~ group + s(day, k = 6) + (day || subject),
                mgcv = ~ group + s(day, k = 6) + s(subject, bs = 're') + s(subject, day, bs = 're'),
                term = 'group', metrics = 'shannon'),
  te     = list(formula = ~ te(day, temp, k = 4), mgcv = ~ te(day, temp, k = 4), metrics = 'shannon'),
  na     = list(formula = ~ s(day, k = 6) + temp_na, mgcv = ~ s(day, k = 6) + temp_na,
                metrics = c('shannon', 'shannon_na')),
  gamma  = list(formula = ~ group + s(day, by = group, k = 6), mgcv = ~ group + s(day, by = group, k = 6),
                term = 'group', family = 'gamma', pairwise = TRUE, at = 10, metrics = 'shannon'),
  beta   = list(formula = ~ group + s(day, by = group, k = 6), mgcv = ~ group + s(day, by = group, k = 6),
                term = 'group', family = 'beta', metrics = 'evenness'),
  poisson = list(formula = ~ group + s(day, k = 6), mgcv = ~ group + s(day, k = 6),
                 term = 'group', family = 'poisson', pairwise = TRUE, at = 14, metrics = 'observed'),
  nb     = list(formula = ~ group + s(day, k = 6) + (1 | subject),
                mgcv = ~ group + s(day, k = 6) + s(subject, bs = 're'),
                term = 'group', family = 'nb', metrics = 'observed'),
  select = list(formula = ~ s(day) + s(temp), mgcv = ~ s(day) + s(temp), select = TRUE,
                metrics = c('shannon', 'evenness')),
  gcv    = list(formula = ~ s(day), mgcv = ~ s(day), method = 'GCV.Cp', gamma = 1.4,
                metrics = c('shannon', 'shannon_na')),
  ml     = list(formula = ~ group + s(day), mgcv = ~ group + s(day), method = 'ML',
                term = 'group', metrics = 'shannon'),
  groups = list(groups = 'visit', mgcv = ~ s(visit, k = 7), metrics = c('shannon', 'evenness')) )


#--------------------------------------------------------
# The fits.
#--------------------------------------------------------
# mgcv's fits, by tests/full/alpha_gam_mgcv.r (which test-alpha_gam.r
# also runs, to compare alpha_gam() with mgcv on the machine it runs on).
source(file.path('tests', 'full', 'alpha_gam_mgcv.r'))
d <- d[, c('subject', 'group', 'visit', 'day', 'temp', 'temp_na')]

ref <- list(
  X = X, data = d,
  cases = cases,
  fits = lapply(cases, alpha_gam_mgcv, values = X, data = d),
  versions = list(mgcv = as.character(packageVersion('mgcv')), R = R.version.string) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_gam.rds'), version = 2)
