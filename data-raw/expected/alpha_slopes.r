# Writes tests/full/expected/alpha_slopes.rds: lme4's, lmerTest's,
# pbkrtest's and emmeans' fits of models with random slopes, for
# test-alpha_slopes.r (alpha_lm() and da_lm() with `(day | subject)`,
# `(day || subject)` and `(ns(day, 2) | subject)`, and Kenward-Roger's
# degrees of freedom).
#
# Run from the package root, after data-raw/expected/alpha_curves.r:
#
#     Rscript data-raw/expected/alpha_slopes.r
#
# The data are alpha_curves.rds' (12 subjects in two groups, 4 to 6 visits
# over 28 days; metrics m1 and m2), with a third metric, s1, of subjects
# with slopes of their own (so that its fits aren't on the boundary), and
# the same of 6 of the subjects (3 per group).
#
# References (output only; GPL packages run, their code not read): lme4's
# lmer() (REML), refitted with a tight optimizer (nloptwrap's BOBYQA to
# 1e-12; its default stops near 1e-6) and polished by nlminb() on lme4's
# deviance function (below), so that its estimates are good to about 1e-8;
# its theta, sigma, REMLcrit, fixed effects, vcov(),
# isSingular() and as.data.frame(VarCorr()); pbkrtest's vcovAdj(); and
# with ddf = 'Kenward-Roger', lmerTest's summary() coefficients, its
# marginal anova() and contest() of the group terms, and emmeans' means,
# slopes and pairs (`lmer.df = 'kenward-roger'`). Each fit's REMLcrit
# with lme4's default optimizer is stored too.
#
#   lin    ~ group * day + (day | subject)         pairs at days 7 and 21;
#                                                  slopes along day, and
#                                                  their pairs
#   diag   ~ group * ns(day, 3) + (day || subject) pairs at days 7 and 21
#   curve  ~ group * day + (ns(day, 2) | subject)  pairs at days 7 and 21
#   full   ~ group * ns(day, 3) + (day | subject)  the group terms' joint
#                                                  F-test; pairs
#   six    lin, with 6 subjects

suppressPackageStartupMessages({ library(lmerTest); library(pbkrtest); library(emmeans) })
library(splines)

base <- readRDS(file.path('tests', 'full', 'expected', 'alpha_curves.rds'))
meta <- base$meta
x    <- base$x[, c('m1', 'm2')]
n    <- nrow(meta)

set.seed(6107)
subj <- unique(meta$subject)
k    <- match(meta$subject, subj)
u    <- rnorm(length(subj), 0, 0.5)
s    <- rnorm(length(subj), 0, 0.04)
x    <- cbind(x, s1 = 2.5 + 0.03 * meta$day + u[k] + s[k] * meta$day + rnorm(n, 0, 0.25))

six  <- meta$subject %in% c(subj[meta$group[match(subj, meta$subject)] == 'ctrl'][1:3],
                            subj[meta$group[match(subj, meta$subject)] == 'trt'][1:3])

emm_options(msg.interaction = FALSE, msg.nesting = FALSE)
tight <- lmerControl(optimizer = 'nloptwrap', optCtrl = list(xtol_abs = 1e-12, ftol_abs = 1e-14, maxeval = 1e5),
                     check.conv.singular = 'ignore', check.conv.grad = 'ignore', check.conv.hess = 'ignore')

tab <- function (s) {
  d  <- as.data.frame(s)
  nm <- names(d)
  nm[nm %in% c('emmean', 'day.trend', 'estimate')] <- 'estimate'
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
  lin   = y ~ group * day + (day | subject),
  diag  = y ~ group * ns(day, 3) + (day || subject),
  curve = y ~ group * day + (ns(day, 2) | subject),
  full  = y ~ group * ns(day, 3) + (day | subject),
  six   = y ~ group * day + (day | subject) )

out <- list()
for (mn in names(models)) for (k in colnames(x)) {

  rows <- if (mn == 'six') six else rep(TRUE, n)
  d    <- cbind(meta, y = x[, k])[rows, ]
  f0   <- suppressWarnings(suppressMessages(lmer(models[[mn]], d, REML = TRUE)))
  fit  <- suppressWarnings(suppressMessages(lmer(models[[mn]], d, REML = TRUE, control = tight)))
  # The tight refit from the default's estimate, in case it stopped short.
  fit2 <- suppressWarnings(suppressMessages(lmer(models[[mn]], d, REML = TRUE, control = tight, start = getME(f0, 'theta'))))
  if (REMLcrit(fit2) < REMLcrit(fit)) fit <- fit2
  # On the boundary, lme4 can stop short along a flat valley (by about
  # 1e-7 in the deviance, 1e-4 in theta): base R's nlminb() polishes
  # lme4's deviance function from lme4's estimates and its usual start (1
  # on the diagonal), and lme4 is evaluated at the best (optimizer NULL).
  dfun <- lmer(models[[mn]], d, REML = TRUE, devFunOnly = TRUE)
  lo   <- getME(fit, 'lower')
  best <- list(par = getME(fit, 'theta'), objective = REMLcrit(fit))
  for (st in list(getME(fit, 'theta'), getME(f0, 'theta'), ifelse(lo == 0, 1, 0))) {
    o <- nlminb(st, dfun, lower = lo, control = list(eval.max = 1e5, iter.max = 1e5, rel.tol = 1e-15, x.tol = 1e-15))
    if (o$objective < best$objective) best <- o
  }
  if (best$objective < REMLcrit(fit))
    fit <- suppressWarnings(suppressMessages(lmer(models[[mn]], d, REML = TRUE, start = best$par, control = lmerControl(optimizer = NULL))))
  fl   <- as_lmerModLmerTest(fit)
  X    <- getME(fit, 'X')
  vc   <- as.data.frame(VarCorr(fit))
  vc   <- vc[vc$grp != 'Residual', c('var1', 'var2', 'sdcor')]

  r <- list(
    rows      = which(rows),
    theta     = getME(fit, 'theta'),
    sigma     = sigma(fit),
    remlcrit  = REMLcrit(fit),
    remlcrit_default = REMLcrit(f0),
    singular  = isSingular(fit),
    fixef     = fixef(fit),
    vcov      = as.matrix(vcov(fit)),
    vcov_adj  = as.matrix(vcovAdj(fit)),
    X         = unname(X),
    varcorr   = data.frame(var1 = vc$var1, var2 = vc$var2, sd_cor = vc$sdcor, stringsAsFactors = FALSE) )

  sm <- summary(fl, ddf = 'Kenward-Roger')$coefficients
  r$coef <- data.frame(estimate = sm[, 1], se = sm[, 2], dof = sm[, 3], t = sm[, 4], p_value = sm[, 5], row.names = NULL)
  av <- anova(fl, ddf = 'Kenward-Roger', type = 'marginal')
  r$margin <- data.frame(term = rownames(av), f = av$`F value`, df = av$NumDF, den_df = av$DenDF, p_value = av$`Pr(>F)`, stringsAsFactors = FALSE)

  if (mn == 'full') {
    L  <- diag(ncol(X))[grepl('group', colnames(X)), , drop = FALSE]
    ct <- contest(fl, L, joint = TRUE, ddf = 'Kenward-Roger')
    r$joint_group <- data.frame(f = ct$`F value`, df = ct$NumDF, den_df = ct$DenDF, p_value = ct$`Pr(>F)`)
  }

  e <- emmeans(fit, ~ group | day, at = list(day = c(7, 21)), lmer.df = 'kenward-roger')
  r$means_at <- infer(e)
  r$pairs_at <- prs(e)
  if (mn %in% c('lin', 'six')) {
    t <- emtrends(fit, ~ group, var = 'day', lmer.df = 'kenward-roger')
    r$trend  <- infer(t)
    r$tpairs <- prs(t)
  }
  out[[paste(mn, k, sep = '_')]] <- r
  cat(sprintf('%-6s %-3s singular %-5s REMLcrit tight %.10f default %+.2e\n', mn, k, isSingular(fit), REMLcrit(fit), REMLcrit(f0) - REMLcrit(fit)))
}


ref <- list(
  x        = x,
  meta     = meta,
  six      = six,
  fits     = out,
  versions = c(
    R        = as.character(getRversion()),
    lme4     = as.character(packageVersion('lme4')),
    lmerTest = as.character(packageVersion('lmerTest')),
    pbkrtest = as.character(packageVersion('pbkrtest')),
    emmeans  = as.character(packageVersion('emmeans')) ) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_slopes.rds'), version = 2)
