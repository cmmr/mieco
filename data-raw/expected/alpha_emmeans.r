# Writes tests/full/expected/alpha_emmeans.rds: emmeans' model means,
# slopes and pairs of linear and mixed models, for test-alpha_emmeans.r
# (alpha_lm()'s `pairwise`, `at`, `trend`, `mu`, `alternative` and its
# `cohen_d` column).
#
# Run from the package root, after data-raw/expected/alpha_curves.r:
#
#     Rscript data-raw/expected/alpha_emmeans.r
#
# The data are alpha_curves.rds' (12 subjects in two groups, 4 to 6 visits
# over 28 days; metrics m1 and m2), with two more variables: `diet`, a
# factor of three levels that varies within subjects, and `age`, one value
# per subject.
#
# References (output only; GPL packages run, their code not read): emmeans
# on lm() and on lmerTest's lmer() (REML, `lmer.df = 'satterthwaite'`),
# for each model below, of m1 and of m2:
#
#   int    ~ group * ns(day, 3)       means of each group at the median day
#                                     and at days 7 and 21; their pairs;
#                                     eff_size(); slopes along day at the
#                                     median day and at days 7 and 21, and
#                                     their pairs
#   lin    ~ group * day + age        slopes along day, and their pairs; the
#                                     means at the median day (age at its
#                                     mean)
#   fac    ~ group + diet + age       means (diet averaged over, age at its
#                                     mean) and pairs
#   fix    ~ group * diet + day       means and pairs at diet x and z
#   curve  ~ ns(day, 3) + group       the curve's means and slopes at days 7
#                                     and 21 (group averaged over)
#
# Each mixed model adds `+ (1 | subject)`. Tests against `mu` use
# summary(null = mu, side = ...).
#
# emtrends() takes a forward difference, (f(x + h) - f(x)) / h, which is
# off by about h f''(x) / 2 for a curve; alpha_lm() is exact to rounding.
# So the slopes of a curve are stored twice, with h = 1e-6 and h = -1e-6
# (a backward difference), and the tests compare alpha_lm() with their
# average, a central difference good to about 1e-12.

suppressPackageStartupMessages({ library(lmerTest); library(emmeans) })
library(splines)

base <- readRDS(file.path('tests', 'full', 'expected', 'alpha_curves.rds'))
meta <- base$meta
x    <- base$x[, c('m1', 'm2')]
n    <- nrow(meta)

set.seed(5301)
meta$diet <- rep(c('x', 'y', 'z'), length.out = n)[sample(n)]
subj      <- unique(meta$subject)
meta$age  <- round(runif(length(subj), 20, 60))[match(meta$subject, subj)]
md        <- median(meta$day)

emm_options(msg.interaction = FALSE, msg.nesting = FALSE)


# A summary as a data frame with mieco's column names.
tab <- function (s) {
  d  <- as.data.frame(s)
  nm <- names(d)
  nm[nm %in% c('emmean', 'day.trend', 'estimate', 'effect.size')] <- 'estimate'
  nm[nm == 'SE']       <- 'se'
  nm[nm == 'df']       <- 'dof'
  nm[nm == 't.ratio']  <- 't'
  nm[nm == 'p.value']  <- 'p_value'
  nm[nm == 'lower.CL'] <- 'ci_lower'
  nm[nm == 'upper.CL'] <- 'ci_upper'
  names(d) <- nm
  for (j in seq_along(d)) if (is.factor(d[[j]])) d[[j]] <- as.character(d[[j]])
  attributes(d) <- list(names = names(d), row.names = seq_len(nrow(d)), class = 'data.frame')
  d
}
infer <- function (e, ...) tab(summary(e, infer = TRUE, ...))
prs   <- function (e, ...) tab(summary(pairs(e, adjust = 'none'), infer = TRUE, ...))

models <- list(
  int   = ~ group * ns(day, 3),
  lin   = ~ group * day + age,
  fac   = ~ group + diet + age,
  fix   = ~ group * diet + day,
  curve = ~ ns(day, 3) + group )

out <- list()
for (mixed in c(FALSE, TRUE)) for (k in colnames(x)) for (mn in names(models)) {

  d   <- cbind(meta, y = x[, k])
  rhs <- models[[mn]][[2]]
  if (mixed) {
    fit <- suppressMessages(lmer(stats::as.formula(call('~', quote(y), call('+', rhs, quote((1 | subject))))), d, REML = TRUE))
    sig <- sigma(fit)
    em  <- function (...) emmeans(fit, ..., lmer.df = 'satterthwaite')
    et  <- function (...) emtrends(fit, ..., lmer.df = 'satterthwaite')
  }
  else {
    fit <- lm(stats::as.formula(call('~', quote(y), rhs)), d)
    sig <- sigma(fit)
    em  <- function (...) emmeans(fit, ...)
    et  <- function (...) emtrends(fit, ...)
  }

  r <- list(sigma = sig)
  if (mn == 'int') {
    e_med <- em(~ group, at = list(day = md))
    e_at  <- em(~ group | day, at = list(day = c(7, 21)))
    r$means_med  <- infer(e_med)
    r$pairs_med  <- prs(e_med)
    r$means_at   <- infer(e_at, level = 0.9)
    r$pairs_at   <- prs(e_at, level = 0.9)
    r$means_gt   <- infer(e_at, null = 0.1, side = '>')
    r$pairs_gt   <- prs(e_at, null = 0.1, side = '>')
    r$means_lt   <- infer(e_at, null = 3, side = '<')
    r$pairs_lt   <- prs(e_at, null = 3, side = '<')
    r$eff_at     <- tab(summary(eff_size(e_at, sigma = sig, edf = 50)))
    for (h in c(1e-6, -1e-6)) {
      s <- if (h > 0) 'fwd' else 'bwd'
      t_med <- et(~ group, var = 'day', at = list(day = md), delta.var = h)
      t_at  <- et(~ group | day, var = 'day', at = list(day = c(7, 21)), delta.var = h)
      r[[paste0('trend_med_', s)]]  <- infer(t_med)
      r[[paste0('tpairs_med_', s)]] <- prs(t_med)
      r[[paste0('trend_at_', s)]]   <- infer(t_at)
      r[[paste0('tpairs_at_', s)]]  <- prs(t_at)
    }
  }
  if (mn == 'lin') {
    t_lin <- et(~ group, var = 'day')
    r$trend     <- infer(t_lin)
    r$tpairs    <- prs(t_lin)
    e_med       <- em(~ group, at = list(day = md))
    r$means_med <- infer(e_med)
    r$pairs_med <- prs(e_med)
  }
  if (mn == 'fac') {
    e <- em(~ group)
    r$means    <- infer(e)
    r$pairs    <- prs(e)
    r$means_lt <- infer(e, null = -0.2, side = '<')
    r$pairs_lt <- prs(e, null = -0.2, side = '<')
  }
  if (mn == 'fix') {
    e <- em(~ group | diet, at = list(diet = c('x', 'z')))
    r$means <- infer(e)
    r$pairs <- prs(e)
  }
  if (mn == 'curve') {
    r$means <- infer(em(~ day, at = list(day = c(7, 21))))
    for (h in c(1e-6, -1e-6))
      r[[paste0('trend_', if (h > 0) 'fwd' else 'bwd')]] <-
        infer(et(~ day, var = 'day', at = list(day = c(7, 21)), delta.var = h))
  }
  out[[paste(if (mixed) 'lmm' else 'lm', mn, k, sep = '_')]] <- r
}


ref <- list(
  x        = x,
  meta     = meta,
  fits     = out,
  versions = c(
    R        = as.character(getRversion()),
    lme4     = as.character(packageVersion('lme4')),
    lmerTest = as.character(packageVersion('lmerTest')),
    emmeans  = as.character(packageVersion('emmeans')) ) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_emmeans.rds'), version = 2)
