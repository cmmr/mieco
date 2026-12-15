# Writes tests/full/expected/alpha_lmm_ml.rds: lme4's and lmerTest's fits
# of mixed models by maximum likelihood (REML = FALSE) and by REML, their
# likelihoods (logLik(), AIC(), BIC()) and lmerTest's ranova(), for
# test-alpha_lmm_ml.r (alpha_lm() and da_lm() with `reml`, the likelihood
# attributes, and `by = 'random'`).
#
# Run from the package root, after data-raw/expected/alpha_curves.r and
# data-raw/expected/alpha_slopes.r:
#
#     Rscript data-raw/expected/alpha_lmm_ml.r
#
# with lme4 and lmerTest on the library path.
#
# Two data sets:
#
#   unbal  alpha_slopes.rds' (12 subjects in two groups, 4 to 6 visits
#          over 28 days; m1 with subject intercepts, m2 without any subject
#          effect, s1 with subject slopes), and alpha_curves.rds' m3 (m1
#          with two values missing), with a three-level factor `diet` that
#          varies within subjects.
#   bal    10 subjects in two groups, each on days 0, 3, 7, 14, 21 and 28;
#          b1 with subject intercepts and slopes, b2 with neither (its ML
#          fits are singular).
#
# Models (each by ML and by REML, on every metric; m3 only in `int`):
#
#   int    ~ group * day + diet + (1 | subject)
#   curve  ~ group * ns(day, 3) + (1 | subject)
#   lin    ~ group * day + (day | subject)
#   diag   ~ group + day + (day || subject)
#   spl    ~ group * day + (ns(day, 2) | subject)
#
# and the linear models ~ group * day + diet and ~ group * ns(day, 3).
#
# References (output only; GPL packages run, their code not read): lme4's
# lmer() with a tight optimizer, polished by base R's nlminb() on lme4's
# own deviance function and evaluated there (optimizer NULL), as
# alpha_slopes.r does, so that its estimates are good to about 1e-8: theta,
# sigma, fixef(), vcov(), logLik() (and its 'df'), AIC(), BIC(),
# isSingular(); for the random intercept, lmerTest's summary() coefficients
# (Satterthwaite df) and drop1(); ranova() of lme4's default fit (with its
# own refits of the reduced models), and the reduced models'
# log-likelihoods from polished fits; for
# the linear models, logLik(), AIC() and BIC().

suppressPackageStartupMessages({ library(lme4); library(lmerTest) })
library(splines)

slopes <- readRDS(file.path('tests', 'full', 'expected', 'alpha_slopes.rds'))
curves <- readRDS(file.path('tests', 'full', 'expected', 'alpha_curves.rds'))
meta_u <- slopes$meta
meta_u$diet <- c('lo', 'mid', 'hi')[(seq_len(nrow(meta_u)) * 7) %% 3 + 1]
x_u    <- cbind(slopes$x, m3 = curves$x[, 'm3'])

set.seed(2215)
nb     <- 10
meta_b <- data.frame(
  subject = rep(sprintf('B%02d', seq_len(nb)), each = 6),
  group   = rep(c('ctrl', 'trt'), each = 6 * nb / 2),
  day     = rep(c(0, 3, 7, 14, 21, 28), nb),
  stringsAsFactors = FALSE )
meta_b$diet <- c('lo', 'mid', 'hi')[(seq_len(nrow(meta_b)) * 5) %% 3 + 1]
rownames(meta_b) <- sprintf('C%02d', seq_len(nrow(meta_b)))
k   <- match(meta_b$subject, unique(meta_b$subject))
x_b <- cbind(
  b1 = 3 + 0.02 * meta_b$day + rnorm(nb, 0, 0.5)[k] + rnorm(nb, 0, 0.03)[k] * meta_b$day + rnorm(nrow(meta_b), 0, 0.3),
  b2 = 2 + rnorm(nrow(meta_b), 0, 0.4) )
rownames(x_b) <- rownames(meta_b)

sets <- list(
  unbal = list(meta = meta_u, x = x_u),
  bal   = list(meta = meta_b, x = x_b) )

models <- list(
  int   = y ~ group * day + diet + (1 | subject),
  curve = y ~ group * ns(day, 3) + (1 | subject),
  lin   = y ~ group * day + (day | subject),
  diag  = y ~ group + day + (day || subject),
  spl   = y ~ group * day + (ns(day, 2) | subject) )
reduced <- list(   # ranova's reduced models (lmerTest's rows), as formulas
  lin   = list(y ~ group * day + (1 | subject)),
  diag  = list(y ~ group + day + (0 + day | subject), y ~ group + day + (1 | subject)),
  spl   = list(y ~ group * day + (1 | subject)) )
lms <- list(
  int   = y ~ group * day + diet,
  curve = y ~ group * ns(day, 3) )

tight <- lmerControl(optimizer = 'nloptwrap', optCtrl = list(xtol_abs = 1e-12, ftol_abs = 1e-14, maxeval = 1e5),
                     check.conv.singular = 'ignore', check.conv.grad = 'ignore', check.conv.hess = 'ignore')
quiet <- function (e) suppressWarnings(suppressMessages(e))

# lme4's fit, polished: a tight refit, then nlminb() on lme4's deviance
# function from lme4's estimates and from its usual start, and lme4
# evaluated at the best theta.
polished <- function (f, d, reml) {
  # Every call is built with do.call(), its arguments as values, so that
  # lmerTest can evaluate it again (as_lmerModLmerTest(), ranova()).
  fitw <- function (...) quiet(do.call(lme4::lmer, list(formula = f, data = d, REML = reml, ...)))
  f0   <- fitw()
  fit  <- fitw(control = tight)
  fit2 <- fitw(control = tight, start = getME(f0, 'theta'))
  crit <- function (m) if (reml) REMLcrit(m) else deviance(m)
  if (crit(fit2) < crit(fit)) fit <- fit2
  dfun <- fitw(devFunOnly = TRUE)
  lo   <- getME(fit, 'lower')
  best <- list(par = getME(fit, 'theta'), objective = crit(fit))
  for (st in list(getME(fit, 'theta'), getME(f0, 'theta'), ifelse(lo == 0, 1, 0))) {
    o <- nlminb(st, dfun, lower = lo, control = list(eval.max = 1e5, iter.max = 1e5, rel.tol = 1e-15, x.tol = 1e-15))
    if (o$objective < best$objective) best <- o
  }
  if (best$objective < crit(fit))
    fit <- fitw(start = best$par, control = lmerControl(optimizer = NULL))
  list(fit = quiet(lmerTest::as_lmerModLmerTest(fit)), default = crit(f0),
       plain = quiet(lmerTest::as_lmerModLmerTest(f0)))
}

out <- list()
for (sn in names(sets)) for (mn in names(models)) for (k in colnames(sets[[sn]]$x)) {
  if (k == 'm3' && mn != 'int') next
  for (reml in c(FALSE, TRUE)) {
    y    <- sets[[sn]]$x[, k]
    rows <- which(!is.na(y))
    d    <- cbind(sets[[sn]]$meta, y = y)[rows, ]
    pf   <- polished(models[[mn]], d, reml)
    fit  <- pf$fit
    ll   <- logLik(fit)
    r <- list(
      rows     = rows,
      theta    = getME(fit, 'theta'),
      sigma    = sigma(fit),
      log_lik  = as.numeric(ll),
      n_params = attr(ll, 'df'),
      nobs     = attr(ll, 'nobs'),
      aic      = AIC(fit),
      bic      = BIC(fit),
      crit_default = pf$default,
      singular = isSingular(fit),
      fixef    = fixef(fit),
      vcov     = as.matrix(vcov(fit)),
      X        = unname(getME(fit, 'X')) )

    if (mn %in% c('int', 'curve')) {
      fl <- fit
      sm <- summary(fl)$coefficients
      r$coef <- data.frame(estimate = sm[, 1], se = sm[, 2], dof = sm[, 3], t = sm[, 4], p_value = sm[, 5], row.names = NULL)
      dr <- drop1(fl)
      r$margin <- data.frame(term = rownames(dr), df = dr$NumDF, sum_sq = dr$`Sum Sq`, f = dr$`F value`,
                             den_df = dr$DenDF, p_value = dr$`Pr(>F)`, stringsAsFactors = FALSE)
      if (mn == 'curve') {
        L  <- diag(ncol(r$X))[grepl('group', colnames(getME(fit, 'X'))), , drop = FALSE]
        ct <- contest(fl, L, joint = TRUE)
        r$joint_group <- data.frame(f = ct$`F value`, df = ct$NumDF, den_df = ct$DenDF, p_value = ct$`Pr(>F)`)
      }
      # The reduced model of ranova(): the linear model.
      l0 <- lm(lms[[mn]], d)
      r$reduced_log_lik <- as.numeric(logLik(l0, REML = reml))
    }
    else {
      r$reduced_log_lik <- vapply(reduced[[mn]], function (f) as.numeric(logLik(polished(f, d, reml)$fit)), numeric(1))
    }
    # ranova() refits the reduced models by update(), which a call with
    # `start` breaks: lme4's default fit, whose estimates are within its
    # tolerance of the polished fit's.
    rv <- quiet(ranova(pf$plain))
    r$ranova <- data.frame(term = rownames(rv), n_params = rv$npar, log_lik = rv$logLik, aic = rv$AIC,
                           lrt = rv$LRT, df = rv$Df, p_value = rv$`Pr(>Chisq)`, stringsAsFactors = FALSE)

    out[[paste(sn, mn, k, if (reml) 'reml' else 'ml', sep = '_')]] <- r
    cat(sprintf('%-5s %-5s %-3s %-4s singular %-5s crit %.10f default %+.2e\n', sn, mn, k,
                if (reml) 'REML' else 'ML', isSingular(fit), -2 * r$log_lik, pf$default + 2 * r$log_lik))
  }
}

# Linear models: logLik(), AIC(), BIC().
lm_out <- list()
for (sn in names(sets)) for (mn in names(lms)) for (k in colnames(sets[[sn]]$x)) {
  y  <- sets[[sn]]$x[, k]
  d  <- cbind(sets[[sn]]$meta, y = y)[!is.na(y), ]
  l  <- lm(lms[[mn]], d)
  ll <- logLik(l)
  lm_out[[paste(sn, mn, k, sep = '_')]] <- list(
    log_lik = as.numeric(ll), n_params = attr(ll, 'df'), aic = AIC(l), bic = BIC(l),
    log_lik_reml = as.numeric(logLik(l, REML = TRUE)) )
}

ref <- list(
  sets     = sets,
  fits     = out,
  lm       = lm_out,
  versions = c(
    R        = as.character(getRversion()),
    lme4     = as.character(packageVersion('lme4')),
    lmerTest = as.character(packageVersion('lmerTest')) ) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_lmm_ml.rds'), version = 2)
