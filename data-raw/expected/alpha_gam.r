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
fam_of <- function (f) switch(f,
  gaussian = gaussian(), gamma = Gamma(link = 'log'), beta = betar(link = 'logit'),
  poisson = poisson(), nb = nb() )

as_fac <- function (df) {
  for (v in c('subject', 'group')) df[[v]] <- factor(df[[v]], levels = sort(unique(df[[v]])))
  df
}

fit_case <- function (cs) {
  family <- if (is.null(cs$family)) 'gaussian' else cs$family
  method <- if (is.null(cs$method)) 'REML' else cs$method
  select <- isTRUE(cs$select)
  gamma  <- if (is.null(cs$gamma)) 1 else cs$gamma
  vars   <- all.vars(cs$mgcv)
  # Samples with every variable of the model.
  keep   <- stats::complete.cases(d[vars])
  dd     <- as_fac(d[keep, ])
  term   <- if (!is.null(cs$term)) cs$term else cs$groups
  xvar   <- if (!is.null(cs$groups)) cs$groups else 'day'
  grid   <- seq(min(dd[[xvar]]), max(dd[[xvar]]), length.out = 100)
  lev    <- if (!is.null(cs$term)) levels(dd[[cs$term]])
  K      <- max(1L, length(lev))
  others <- setdiff(intersect(vars, c('temp', 'temp_na', 'day', 'visit')), xvar)

  newdata <- function (xs) {
    nd <- data.frame(row.names = seq_len(length(xs) * K))
    nd[[xvar]] <- rep(xs, each = K)
    if (!is.null(lev)) nd[[cs$term]] <- factor(rep(lev, length(xs)), levels = lev)
    for (v in others) nd[[v]] <- mean(dd[[v]])
    if ('subject' %in% vars) nd$subject <- factor(levels(dd$subject)[[1]], levels = levels(dd$subject))
    nd
  }

  out <- list()
  for (m in cs$metrics) {
    ok <- !is.na(X[keep, m])
    dm <- dd[ok, ]
    dm$y <- X[keep, m][ok]
    fml <- stats::as.formula(paste('y ~', paste(deparse(cs$mgcv[[2]], width.cutoff = 500L), collapse = ' ')))
    fit <- gam(fml, family = fam_of(family), data = dm, method = method, select = select, gamma = gamma)
    sm  <- summary(fit)
    re  <- vapply(fit$smooth, function (s) inherits(s, 'random.effect'), logical(1))
    ex  <- vapply(fit$smooth, `[[`, '', 'label')[re]
    if (!length(ex)) ex <- NULL
    pr  <- predict(fit, newdata(grid), se.fit = TRUE, exclude = ex)
    r <- list(
      p_table = sm$p.table, s_table = sm$s.table, residual_df = sm$residual.df,
      r_sq = sm$r.sq, dev_expl = sm$dev.expl, scale = sm$scale, n = sm$n,
      score = fit$gcv.ubre, aic = AIC(fit), fitted = unname(fitted(fit)),
      theta = if (family %in% c('beta', 'nb')) fit$family$getTheta(TRUE),
      link = fit$family$link,
      curve_x = rep(grid, each = K), curve_group = if (!is.null(lev)) rep(lev, length(grid)),
      curve_fit = unname(pr$fit), curve_se = unname(pr$se.fit),
      curve_resp = unname(fit$family$linkinv(pr$fit)) )
    if (isTRUE(cs$pairwise)) {
      Xp <- predict(fit, newdata(cs$at), type = 'lpmatrix', exclude = ex)
      b  <- coef(fit); Vp <- vcov(fit)
      rows <- list()
      for (g in seq_along(cs$at)) {
        i <- (g - 1L) * K
        for (a in 1:(K - 1)) for (bb in (a + 1):K) {
          l   <- Xp[i + a, ] - Xp[i + bb, ]
          est <- sum(l * b)
          se  <- sqrt(drop(t(l) %*% Vp %*% l))
          rows[[length(rows) + 1L]] <- data.frame(
            at = cs$at[[g]], group1 = lev[[a]], group2 = lev[[bb]], estimate = est, se = se,
            z = est / se, p_value = 2 * pnorm(-abs(est / se)), stringsAsFactors = FALSE )
        }
      }
      r$pairs <- do.call(rbind, rows)
    }
    out[[m]] <- r
  }
  out
}

ref <- list(
  X = X, data = d[, c('subject', 'group', 'visit', 'day', 'temp', 'temp_na')],
  cases = cases,
  fits = lapply(cases, fit_case),
  versions = list(mgcv = as.character(packageVersion('mgcv')), R = R.version.string) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_gam.rds'), version = 2)
