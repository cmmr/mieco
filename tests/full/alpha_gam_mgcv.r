# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# mgcv's own fits of alpha_gam()'s test cases, called directly: mgcv::gam(),
# summary(), predict() and vcov() for each case's formula with the random
# effects written as bs = 're' smooths. Shared by
# data-raw/expected/alpha_gam.r, which stores them (with the cases and the
# data) in expected/alpha_gam.rds, and tests/full/build/test-alpha_gam.r,
# which fits them again on the machine it runs on and checks that
# alpha_gam() gives the same numbers.
#
# Why again, and not the stored fits: mgcv's results are not the same on
# every machine to the 1e-8 that the test asks of alpha_gam(). Two
# examples, from the R CMD check workflow of 2026-12-21 and reproduced
# here with OpenBLAS:
#  - The `gcv` case, metric shannon_na: mgcv chooses the smoothing
#    parameter by GCV with its own Newton iteration (magic), whose
#    gradient carries rounding noise of about 4e-9; at a curvature of
#    3.5e-3 that leaves log(sp) uncertain by about 1e-6 (OpenBLAS 0.3.20's
#    Zen and Haswell kernels move it by 1.1e-6), and the edf, the fitted
#    values and the curves move with it by about 1e-7. The GCV score, flat
#    at its optimum, agrees to 1e-14. gam.control() has no setting that
#    narrows this for a Gaussian model (mgcv.tol and the outer optimizer
#    leave it unchanged).
#  - The `groups` case: summary.gam()'s F statistic of s(visit, k = 7)
#    differs by 0.4% (shannon) and 1% (evenness) with OpenBLAS's AVX-512
#    kernels and on macOS, with the same edf, Ref.df and p-value.
# R 3.6's mgcv (1.8-31) differs in more places. What alpha_gam() promises
# is mgcv's result, whatever the machine makes of it: that is what the
# build tier checks. The stored fits record what mgcv gave when the
# fixture was made (its version is in `versions`).
#
# `cs` is one of the cases, `values` the metrics (samples x metrics) and
# `data` the sample data, as in expected/alpha_gam.rds. Each metric is fitted on the
# samples where it, and every variable of the model, is present.

alpha_gam_mgcv_family <- function (f) switch(f,
  gaussian = stats::gaussian(), gamma = stats::Gamma(link = 'log'),
  beta = mgcv::betar(link = 'logit'), poisson = stats::poisson(), nb = mgcv::nb() )

alpha_gam_mgcv <- function (cs, values, data) {
  X <- values
  d <- data
  family <- if (is.null(cs$family)) 'gaussian' else cs$family
  method <- if (is.null(cs$method)) 'REML' else cs$method
  select <- isTRUE(cs$select)
  gamma  <- if (is.null(cs$gamma)) 1 else cs$gamma
  vars   <- all.vars(cs$mgcv)
  # Samples with every variable of the model.
  keep   <- stats::complete.cases(d[vars])
  dd     <- d[keep, ]
  for (v in c('subject', 'group')) dd[[v]] <- factor(dd[[v]], levels = sort(unique(dd[[v]])))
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
    fit <- mgcv::gam(fml, family = alpha_gam_mgcv_family(family), data = dm, method = method,
                     select = select, gamma = gamma)
    sm  <- summary(fit)
    re  <- vapply(fit$smooth, function (s) inherits(s, 'random.effect'), logical(1))
    ex  <- vapply(fit$smooth, `[[`, '', 'label')[re]
    if (!length(ex)) ex <- NULL
    pr  <- stats::predict(fit, newdata(grid), se.fit = TRUE, exclude = ex)
    r <- list(
      p_table = sm$p.table, s_table = sm$s.table, residual_df = sm$residual.df,
      r_sq = sm$r.sq, dev_expl = sm$dev.expl, scale = sm$scale, n = sm$n,
      score = fit$gcv.ubre, aic = stats::AIC(fit), fitted = unname(stats::fitted(fit)),
      theta = if (family %in% c('beta', 'nb')) fit$family$getTheta(TRUE),
      link = fit$family$link,
      curve_x = rep(grid, each = K), curve_group = if (!is.null(lev)) rep(lev, length(grid)),
      curve_fit = unname(pr$fit), curve_se = unname(pr$se.fit),
      curve_resp = unname(fit$family$linkinv(pr$fit)) )
    if (isTRUE(cs$pairwise)) {
      Xp <- stats::predict(fit, newdata(cs$at), type = 'lpmatrix', exclude = ex)
      b  <- stats::coef(fit); Vp <- stats::vcov(fit)
      rows <- list()
      for (g in seq_along(cs$at)) {
        i <- (g - 1L) * K
        for (a in 1:(K - 1)) for (bb in (a + 1):K) {
          l   <- Xp[i + a, ] - Xp[i + bb, ]
          est <- sum(l * b)
          se  <- sqrt(drop(t(l) %*% Vp %*% l))
          rows[[length(rows) + 1L]] <- data.frame(
            at = cs$at[[g]], group1 = lev[[a]], group2 = lev[[bb]], estimate = est, se = se,
            z = est / se, p_value = 2 * stats::pnorm(-abs(est / se)), stringsAsFactors = FALSE )
        }
      }
      r$pairs <- do.call(rbind, rows)
    }
    out[[m]] <- r
  }
  out
}
