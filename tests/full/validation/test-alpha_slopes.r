# (Validation tier. The build tier's tests/full/build/test-alpha_slopes.r has the rest.)

#test_that("alpha_slopes", {

  # alpha_lm() and da_lm() with random slopes, `(day | subject)`, `(day ||
  # subject)` and `(ns(day, 2) | subject)`: the C kernel at lme4's theta
  # (its deviance, coefficients, Var(b) and Kenward-Roger's adjusted
  # Var(b)), Kenward-Roger's F-tests and degrees of freedom against
  # lmerTest and emmeans; its own fit against lme4's (as tight as lme4
  # goes: data-raw/expected/alpha_slopes.r); the random effects' table; da_lm()
  # as alpha_lm(); threads; errors.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  ref  <- readRDS(file.path('..', 'expected', 'alpha_slopes.rds'))
  x    <- ref$x
  meta <- ref$meta

  models <- list(
    lin   = list(f = ~ group * day + (day | subject),            fixed = ~ group * day,         z = function (d) cbind(1, d$day),                          diag = FALSE),
    diag  = list(f = ~ group * ns(day, 3) + (day || subject),    fixed = ~ group * ns(day, 3),  z = function (d) cbind(1, d$day),                          diag = TRUE),
    curve = list(f = ~ group * day + (ns(day, 2) | subject),     fixed = ~ group * day,         z = function (d) cbind(1, unname(splines::ns(d$day, 2))),  diag = FALSE),
    full  = list(f = ~ group * ns(day, 3) + (day | subject),     fixed = ~ group * ns(day, 3),  z = function (d) cbind(1, d$day),                          diag = FALSE),
    six   = list(f = ~ group * day + (day | subject),            fixed = ~ group * day,         z = function (d) cbind(1, d$day),                          diag = FALSE) )
  ns <- splines::ns


  #--------------------------------------------------------
  # The kernel at lme4's theta: to rounding.
  #--------------------------------------------------------
  for (mn in names(models)) for (k in colnames(x)) {
    r    <- ref$fits[[paste(mn, k, sep = '_')]]
    md   <- models[[mn]]
    d    <- meta[r$rows, ]
    info <- paste(mn, k)
    X    <- stats::model.matrix(md$fixed, d)
    expect_true(maxrel(X, r$X) < 1e-12, info = info)
    th   <- matrix(r$theta, 1)
    fit  <- .Call(C_alpha_lmm_slopes, unname(X) + 0, cbind(x[r$rows, k]), as.integer(factor(d$subject)),
                  md$z(d) + 0, md$diag, th, TRUE, 1L)
    expect_true(abs(fit$deviance - r$remlcrit) < 1e-9, info = paste(info, 'deviance'))
    expect_true(maxrel(fit$sigma, r$sigma) < 1e-10, info = paste(info, 'sigma'))
    expect_true(maxrel(fit$coef, r$fixef, floor = 1e-6) < 1e-9, info = paste(info, 'coef'))
    expect_true(maxrel(fit$vcov, r$vcov, floor = 1e-10) < 1e-9, info = paste(info, 'vcov'))
    expect_true(maxrel(fit$vcov_adj, r$vcov_adj, floor = 1e-10) < 1e-8, info = paste(info, 'vcov_adj'))
    expect_identical(fit$singular, r$singular, info = info)

    # Kenward-Roger: each coefficient's df, and the marginal F-tests.
    P   <- ncol(X)
    dof <- vapply(seq_len(P), function (j) lmm_kr_df(replace(numeric(P), j, 1), fit), numeric(1))
    expect_true(maxrel(dof, r$coef$dof) < 1e-8, info = paste(info, 'dof'))
    expect_true(maxrel(sqrt(diag(fit$vcov_adj[1, , ])), r$coef$se) < 1e-8, info = paste(info, 'se'))
    asg <- attr(X, 'assign')
    tl  <- attr(stats::terms(md$fixed), 'term.labels')
    for (i in seq_len(nrow(r$margin))) {
      L  <- diag(P)[asg == match(r$margin$term[[i]], tl), , drop = FALSE]
      ft <- lmm_ftest_kr(L, fit$coef[1, ], fit$vcov[1, , ], fit$vcov_adj[1, , ], fit$kr_p[1, , , ], fit$kr_w[1, , ])
      expect_true(maxrel(ft, c(r$margin$f[[i]], r$margin$den_df[[i]])) < 1e-8, info = paste(info, 'margin', i))
    }
    if (!is.null(r$joint_group)) {
      L  <- diag(P)[grepl('group', colnames(X)), , drop = FALSE]
      ft <- lmm_ftest_kr(L, fit$coef[1, ], fit$vcov[1, , ], fit$vcov_adj[1, , ], fit$kr_p[1, , , ], fit$kr_w[1, , ])
      expect_true(maxrel(ft, c(r$joint_group$f, r$joint_group$den_df)) < 1e-8, info = paste(info, 'joint'))
    }

    # Its own fit: at least as low a deviance as lme4's, which it reaches
    # from either start.
    own <- .Call(C_alpha_lmm_slopes, unname(X) + 0, cbind(x[r$rows, k]), as.integer(factor(d$subject)),
                 md$z(d) + 0, md$diag, NULL, TRUE, 1L)
    expect_true(own$deviance - r$remlcrit < 1e-9, info = paste(info, 'own deviance'))
    expect_true(r$remlcrit - own$deviance < 1e-7, info = paste(info, 'own deviance'))
  }

#})
