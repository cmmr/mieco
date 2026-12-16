# Writes tests/full/expected/alpha_lm_statistic.rds: likelihood-ratio and
# Wald chi-square tests of fixed terms, and z-tests of coefficients and
# contrasts, of linear and mixed models, for test-alpha_lm_statistic.r
# (alpha_lm() and da_lm() with `statistic = 'lrt'` or `'wald'`).
#
# Run from the package root, after data-raw/expected/alpha_lmm_ml.r:
#
#     Rscript data-raw/expected/alpha_lm_statistic.r
#
# with lme4, car, lmtest and emmeans on the library path.
#
# The data sets are alpha_lmm_ml.rds' (`unbal`: 12 subjects, 4 to 6 visits,
# a three-level `diet` within subjects, metric m3 with missing values;
# `bal`: 10 subjects on 6 days, b2 without any subject effect, so its ML
# fits are singular). Models, each by ML and by REML:
#
#   main   ~ group + day + diet + (1 | subject)      (no interaction: every
#                                                     term in car's type II)
#   int    ~ group * day + diet + (1 | subject)
#   curve  ~ group * ns(day, 3) + (1 | subject)
#   noint  ~ 0 + group + day + (1 | subject)          (ML only; a null model
#                                                     without columns)
#   lin    ~ group * day + (day | subject)
#   diag   ~ group + day + (day || subject)
#   spl    ~ group * day + (ns(day, 2) | subject)
#
# and the same fixed parts as linear models (lm()).
#
# References (output only; GPL packages run, their code not read):
#
# * Likelihood ratios, mixed models: the ML log-likelihood of every model
#   the tests compare (drop1()'s reduced models for `by = 'margin'`, the
#   nested models of anova(m0, m1, ..., mk) for 'terms', the model without
#   `group` and its interactions for 'joint', and the null model of
#   'overall'), each fitted as lme4's lmer(REML = FALSE) of the design's
#   columns and polished as alpha_lmm_ml.r does; and lme4's own
#   drop1(test = 'Chisq') and anova(m0, ..., mk) tables of its default fits
#   (of the REML fit too: drop1() and anova() refit it by ML).
# * Wald, mixed models: car's Anova(type = 2) and Anova(type = 3), and
#   linearHypothesis(test = 'Chisq') of group's columns ('joint') and of
#   every column but the intercept ('overall'), of the polished fits;
#   summary()'s t value (a z) and confint(method = 'Wald'); emmeans with
#   `lmer.df = 'asymptotic'` (diet's means and pairs; group's pairs at days
#   7 and 21; group's slopes along day and their pairs).
# * Linear models: drop1(test = 'Chisq'), lmtest's lrtest() (sequential,
#   of the model, and of group with its interactions), anova() of the
#   gaussian glm() (test = 'Chisq'), car's default Anova() method
#   (test.statistic = 'Chisq'), linearHypothesis(test = 'Chisq'),
#   lmtest's coeftest(df = Inf) and confint.default(), emmeans(df = Inf).
# * A boundary case for the random-intercept fit (`boundary`): one feature
#   of the elephant case study's data (downloaded from figshare), whose
#   profiled ML deviance has a local minimum inside and a lower value at
#   theta = 0; lme4's polished fit.

suppressPackageStartupMessages({
  library(lme4); library(car); library(lmtest); library(emmeans)
})
library(splines)

base   <- readRDS(file.path('tests', 'full', 'expected', 'alpha_lmm_ml.rds'))
sets   <- base$sets

fixed <- list(
  main  = ~ group + day + diet,
  int   = ~ group * day + diet,
  curve = ~ group * ns(day, 3),
  noint = ~ 0 + group + day,
  lin   = ~ group * day,
  diag  = ~ group + day,
  spl   = ~ group * day )
rand <- list(
  main = '(1 | subject)', int = '(1 | subject)', curve = '(1 | subject)', noint = '(1 | subject)',
  lin = '(day | subject)', diag = '(day || subject)', spl = '(ns(day, 2) | subject)' )
mixed_f <- function (mn, lhs = 'y') stats::as.formula(paste(lhs, paste(deparse(fixed[[mn]]), collapse = ''), '+', rand[[mn]]))
lm_f    <- function (mn) stats::update(fixed[[mn]], y ~ .)

tight <- lmerControl(optimizer = 'nloptwrap', optCtrl = list(xtol_abs = 1e-12, ftol_abs = 1e-14, maxeval = 1e5),
                     check.conv.singular = 'ignore', check.conv.grad = 'ignore', check.conv.hess = 'ignore',
                     check.rankX = 'ignore')
quiet <- function (e) suppressWarnings(suppressMessages(e))

# lme4's fit of formula f, polished as alpha_lmm_ml.r's: a tight refit, then
# nlminb() on lme4's deviance function from three starts, and lme4
# evaluated at the best theta.
polished <- function (f, d, reml) {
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
    fit <- fitw(start = best$par, control = lmerControl(optimizer = NULL, check.rankX = 'ignore'))
  list(fit = fit, default = f0)
}

# The ML log-likelihood of the model with design columns `cols` of X and
# the random term `rt`.
ml_cols <- function (X, cols, rt, d) {
  d$Xr <- X[, cols, drop = FALSE]
  f <- stats::as.formula(paste('y ~', if (length(cols)) '0 + Xr' else '0', '+', rt))
  as.numeric(logLik(polished(f, d, FALSE)$fit))
}

# The column sets each test compares: list(label, m0, m1) by `by`, from
# the formula's terms and the design's `assign`, as drop1() (drop.scope())
# and anova() (sequential) take them.
col_sets <- function (fx, X) {
  asg <- attr(X, 'assign')
  tl  <- attr(stats::terms(fx), 'term.labels')
  all <- seq_len(ncol(X))
  fm  <- attr(stats::terms(fx), 'factors')
  inner <- fm[, 1] > 0
  tj  <- which(vapply(seq_along(tl), function (j) all(fm[inner, j] > 0), logical(1)))
  list(
    margin  = lapply(match(stats::drop.scope(stats::terms(fx)), tl), function (t)
      list(label = tl[[t]], m0 = all[asg != t], m1 = all)),
    terms   = lapply(seq_along(tl), function (t)
      list(label = tl[[t]], m0 = all[asg < t], m1 = all[asg <= t])),
    joint   = list(list(label = paste(tl[tj], collapse = ' + '), m0 = all[!asg %in% tj], m1 = all)),
    overall = list(list(label = '', m0 = all[asg == 0], m1 = all)) )
}

anova_df <- function (a, stat, p, df = 'Df') {
  data.frame(term = rownames(a), df = as.integer(a[[df]]), chisq = a[[stat]], p_value = a[[p]],
             stringsAsFactors = FALSE)
}


#----------------------------------------------------------------------------
# Mixed models.
#----------------------------------------------------------------------------
out <- list()
for (sn in names(sets)) for (mn in names(fixed)) for (k in colnames(sets[[sn]]$x)) {
  if (k == 'm3' && mn != 'int') next
  for (reml in c(FALSE, TRUE)) {
    if (mn == 'noint' && reml) next
    y    <- sets[[sn]]$x[, k]
    rows <- which(!is.na(y))
    d    <- cbind(sets[[sn]]$meta, y = y)[rows, ]
    fx   <- fixed[[mn]]
    X    <- stats::model.matrix(fx, d)
    pf   <- polished(mixed_f(mn), d, reml)
    fit  <- pf$fit
    r    <- list(rows = rows, X = unname(X), log_lik = as.numeric(logLik(fit)), singular = isSingular(fit))

    # Likelihood ratios, of ML fits (the full model's ML fit too, for a
    # REML fit).
    lfull <- if (reml) as.numeric(logLik(polished(mixed_f(mn), d, FALSE)$fit)) else r$log_lik
    cs    <- col_sets(fx, X)
    r$log_lik_ml <- lfull
    cache <- list()
    ll_of <- function (cols) {
      if (length(cols) == ncol(X)) return (lfull)
      key <- paste0('c', paste(cols, collapse = ','))
      if (is.null(cache[[key]])) cache[[key]] <<- ml_cols(X, cols, rand[[mn]], d)
      cache[[key]]
    }
    r$lr <- lapply(cs, function (ts) do.call(rbind, lapply(ts, function (t) {
      l0 <- ll_of(t$m0); l1 <- ll_of(t$m1)
      data.frame(term = t$label, n_params = NA_integer_, log_lik = l0, lrt = 2 * (l1 - l0),
                 df = length(t$m1) - length(t$m0), stringsAsFactors = FALSE)
    })))
    for (b in names(r$lr)) r$lr[[b]]$p_value <- stats::pchisq(r$lr[[b]]$lrt, r$lr[[b]]$df, lower.tail = FALSE)

    # lme4's own tables, of its default fits (refitted by ML for REML).
    if (mn %in% c('main', 'int', 'curve', 'lin')) {
      dr <- quiet(drop1(pf$default, test = 'Chisq'))
      r$drop1 <- data.frame(term = rownames(dr), aic = dr$AIC, lrt = dr$LRT, df = dr$npar,
                            p_value = dr$`Pr(Chi)`, stringsAsFactors = FALSE)
      tl <- attr(stats::terms(fx), 'term.labels')
      seqf <- lapply(0:length(tl), function (j)
        stats::as.formula(paste('y ~', if (j) paste(tl[seq_len(j)], collapse = ' + ') else '1', '+', rand[[mn]])))
      ms <- lapply(seqf, function (f) quiet(do.call(lme4::lmer, list(formula = f, data = d, REML = reml))))
      an <- quiet(do.call(stats::anova, c(ms, list(model.names = paste0('m', 0:length(tl))))))
      r$anova <- data.frame(n_params = an$npar, log_lik = an$logLik, lrt = an$Chisq, df = an$Df,
                            p_value = an$`Pr(>Chisq)`)
    }

    # Wald, of the polished fit.
    if (mn != 'noint') {
      r$anova2 <- anova_df(Anova(fit, type = 2), 'Chisq', 'Pr(>Chisq)')
      r$anova3 <- anova_df(Anova(fit, type = 3), 'Chisq', 'Pr(>Chisq)')
    }
    # linearHypothesis() with a hypothesis matrix: rows of the identity
    # (coefficient names such as "ns(day, 3)1" don't parse as hypotheses).
    gj  <- attr(X, 'assign') %in% which(grepl('group', attr(stats::terms(fx), 'term.labels')))
    lh  <- function (cols) {
      h <- linearHypothesis(fit, diag(ncol(X))[which(cols), , drop = FALSE], test = 'Chisq')
      data.frame(df = h$Df[2], chisq = h$Chisq[2], p_value = h$`Pr(>Chisq)`[2])
    }
    r$joint   <- lh(gj)
    r$overall <- lh(attr(X, 'assign') > 0)
    sm  <- coef(summary(fit))
    ci  <- confint(fit, method = 'Wald', parm = 'beta_')
    r$coef <- data.frame(estimate = sm[, 1], se = sm[, 2], z = sm[, 3], p_value = 2 * pnorm(-abs(sm[, 3])),
                         ci_lower = ci[, 1], ci_upper = ci[, 2], row.names = NULL)

    # emmeans, asymptotic.
    emm_tab <- function (e, cols = NULL) {
      s <- as.data.frame(summary(e, infer = TRUE))
      s[, c(cols, intersect(names(s), c('estimate', 'emmean', 'day.trend', 'SE', 'z.ratio', 'asymp.LCL', 'asymp.UCL', 'p.value')))]
    }
    if (mn %in% c('main', 'int')) {
      e <- emmeans(fit, ~ diet, lmer.df = 'asymptotic')
      r$emm_means <- emm_tab(e, 'diet')
      r$emm_pairs <- emm_tab(pairs(e, adjust = 'none'), 'contrast')
    }
    if (mn %in% c('curve', 'lin', 'spl')) {
      e <- emmeans(fit, ~ group | day, at = list(day = c(7, 21)), lmer.df = 'asymptotic')
      r$emm_pairs <- emm_tab(pairs(e, adjust = 'none'), c('contrast', 'day'))
    }
    if (mn == 'lin') {
      e <- emtrends(fit, ~ group, var = 'day', lmer.df = 'asymptotic')
      r$emm_trend <- emm_tab(e, 'group')
      r$emm_trend_pairs <- emm_tab(pairs(e, adjust = 'none'), 'contrast')
    }

    out[[paste(sn, mn, k, if (reml) 'reml' else 'ml', sep = '_')]] <- r
    cat(sprintf('%-5s %-5s %-3s %-4s singular %-5s logLik %.10f\n', sn, mn, k,
                if (reml) 'REML' else 'ML', r$singular, r$log_lik))
  }
}


#----------------------------------------------------------------------------
# Linear models.
#----------------------------------------------------------------------------
lm_out <- list()
for (sn in names(sets)) for (mn in c('main', 'int', 'curve', 'noint')) for (k in colnames(sets[[sn]]$x)) {
  if (k == 'm3' && mn != 'int') next
  y  <- sets[[sn]]$x[, k]
  d  <- cbind(sets[[sn]]$meta, y = y)[!is.na(y), ]
  l  <- lm(lm_f(mn), d)
  fx <- fixed[[mn]]
  X  <- stats::model.matrix(fx, d)
  cs <- col_sets(fx, X)
  lmc <- function (cols) { d$Xr <- X[, cols, drop = FALSE]; if (length(cols)) lm(y ~ 0 + Xr, d) else lm(y ~ 0, d) }
  r  <- list(log_lik = as.numeric(logLik(l)))

  dr <- drop1(l, test = 'Chisq')
  r$drop1 <- data.frame(term = rownames(dr), df = dr$Df, aic = dr$AIC, p_value = dr$`Pr(>Chi)`, stringsAsFactors = FALSE)
  sq <- lapply(cs$terms, function (t) lmc(t$m0))
  lr <- do.call(lrtest, c(sq, list(l)))
  r$lrtest_terms <- data.frame(log_lik = lr$LogLik, df = lr$Df, chisq = lr$Chisq, p_value = lr$`Pr(>Chisq)`)
  lj <- lrtest(lmc(cs$joint[[1]]$m0), l)
  r$lrtest_joint <- data.frame(log_lik = lj$LogLik, df = lj$Df, chisq = lj$Chisq, p_value = lj$`Pr(>Chisq)`)
  lo <- lrtest(lmc(cs$overall[[1]]$m0), l)
  r$lrtest_overall <- data.frame(log_lik = lo$LogLik, df = lo$Df, chisq = lo$Chisq, p_value = lo$`Pr(>Chisq)`)

  g  <- glm(lm_f(mn), data = d)
  ag <- anova(g, test = 'Chisq')
  r$glm_terms <- data.frame(term = rownames(ag), df = ag$Df, deviance = ag$Deviance, p_value = ag$`Pr(>Chi)`,
                            dispersion = summary(g)$dispersion, stringsAsFactors = FALSE)
  if (mn != 'noint') r$anova2 <- anova_df(car:::Anova.default(l, test.statistic = 'Chisq', type = 2), 'Chisq', 'Pr(>Chisq)')
  gj <- attr(X, 'assign') %in% which(grepl('group', attr(stats::terms(fx), 'term.labels')))
  lh <- function (cols) {
    h <- linearHypothesis(l, diag(ncol(X))[which(cols), , drop = FALSE], test = 'Chisq')
    data.frame(df = h$Df[2], chisq = h$Chisq[2], p_value = h$`Pr(>Chisq)`[2])
  }
  r$joint   <- lh(gj)
  r$overall <- lh(attr(X, 'assign') > 0)
  ct <- coeftest(l, df = Inf)
  ci <- confint.default(l)
  r$coef <- data.frame(estimate = ct[, 1], se = ct[, 2], z = ct[, 3], p_value = ct[, 4],
                       ci_lower = ci[, 1], ci_upper = ci[, 2], row.names = NULL)
  if (mn %in% c('main', 'int')) {
    e <- emmeans(l, ~ diet, df = Inf)
    s <- as.data.frame(summary(e, infer = TRUE))
    r$emm_means <- s[, c('diet', 'emmean', 'SE', 'z.ratio', 'asymp.LCL', 'asymp.UCL', 'p.value')]
    s <- as.data.frame(summary(pairs(e, adjust = 'none'), infer = TRUE))
    r$emm_pairs <- s[, c('contrast', 'estimate', 'SE', 'z.ratio', 'asymp.LCL', 'asymp.UCL', 'p.value')]
  }
  lm_out[[paste(sn, mn, k, sep = '_')]] <- r
}

# A one-sided z-test against mu (summary(null =, side =)).
st <- sets$unbal
d  <- cbind(st$meta, y = st$x[, 'm1'])
l  <- lm(y ~ group + day + diet, d)
e  <- emmeans(l, ~ diet, df = Inf)
s  <- as.data.frame(summary(pairs(e, adjust = 'none'), infer = TRUE, null = 0.1, side = '>'))
one_sided <- s[, c('contrast', 'estimate', 'SE', 'z.ratio', 'asymp.LCL', 'asymp.UCL', 'p.value')]

# A profiled ML deviance with a local minimum inside and a lower value at
# the boundary (theta = 0): ASV105 of the Asian elephants in the elephant
# case study (Keady et al. 2021; figshare collection 5433837, CC BY 4.0),
# log(proportion + 1) on the paper's 14 variables with zoo random. lme4
# polished from several starts (its estimate is the boundary).
fs   <- 'https://ndownloader.figshare.com/files/'
grab <- function (id) { f <- tempfile(); download.file(paste0(fs, id), f, mode = 'wb', quiet = TRUE); f }
cnt  <- t(as.matrix(read.csv(grab(28081704), row.names = 1, check.names = FALSE)))
tax  <- read.csv(grab(28081734), row.names = 1)
md   <- read.csv(grab(28119000), row.names = 1, encoding = 'UTF-8')
names(md)[grep('^tot\\.T4', names(md))] <- 'tot.T4.ug.dl'
md   <- md[rownames(cnt), ]
keep <- tax$Kingdom %in% 'Bacteria' & !is.na(tax$Phylum) & tax$Phylum != 'Cyanobacteria/Chloroplast'
cnt  <- cnt[md$Species == 'Asian' & md$Block == 'Y', rownames(tax)[keep]]
md   <- md[rownames(cnt), ]
md$BCS_new    <- ifelse(md$BCS %in% c(1, 2), 'less than 3', as.character(md$BCS))
md$NSAID_Anti <- ifelse(md$AntibioSampPd == 'Y' | md$NSAIDSampPd == 'Y', 'Y', 'N')
fb   <- ~ P4.ng.ml + PRL.ng.ml + LH.ng.ml + FSH.ng.ml + Fecal.Cort.day.ng.g + tot.T4.ug.dl +
  tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS_new + GI_6wks + LameStiff_6wks + Age.July.2012 + NSAID_Anti
md$y <- log1p(cnt[, 'ASV105'] / rowSums(cnt))
pb   <- polished(update(fb, y ~ . + (1 | ZooNo)), md, FALSE)$fit
boundary <- list(
  y = unname(md$y), X = unname(stats::model.matrix(fb, md)), zoo = as.integer(factor(md$ZooNo)),
  theta = unname(getME(pb, 'theta')), log_lik = as.numeric(logLik(pb)),
  dev_default = deviance(quiet(lme4::lmer(update(fb, y ~ . + (1 | ZooNo)), md, REML = FALSE))) )
cat('boundary case: theta', boundary$theta, 'logLik', boundary$log_lik, '\n')

ref <- list(
  boundary = boundary,
  fits     = out,
  lm       = lm_out,
  one_sided = one_sided,
  versions = c(
    R       = as.character(getRversion()),
    lme4    = as.character(packageVersion('lme4')),
    car     = as.character(packageVersion('car')),
    lmtest  = as.character(packageVersion('lmtest')),
    emmeans = as.character(packageVersion('emmeans')) ) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_lm_statistic.rds'), version = 2)
