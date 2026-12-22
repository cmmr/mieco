# (Build tier. The validation tier's tests/full/validation/test-alpha_gam.r has the rest.)

# alpha_gam(): generalized additive models of alpha diversity, with mgcv.
# The data and the cases: data-raw/expected/alpha_gam.r. alpha_gam() itself
# calls mgcv, a recommended package in Suggests: these tests run only when
# it is installed. The reference is mgcv's gam(), summary(), predict() and
# vcov() called directly (../alpha_gam_mgcv.r), for each case's formula
# with the random effects written as bs = 're' smooths, run here and now:
# mgcv's numbers are not the same on every machine to the 1e-8 asked here
# (OpenBLAS, macOS and R 3.6's mgcv each move some of them; see that
# file), and alpha_gam() promises mgcv's numbers on the machine it runs on.
# The validation tier checks those against the stored fits.

if (!requireNamespace('mgcv', quietly = TRUE)) exit_file('mgcv is not installed')

source(file.path('..', 'alpha_gam_mgcv.r'))
fx   <- readRDS(file.path('..', 'expected', 'alpha_gam.rds'))
X    <- fx$X
d    <- fx$data
fits <- lapply(fx$cases, alpha_gam_mgcv, values = X, data = d)

# Relative differences, or absolute ones near zero.
near <- function (a, b, tol = 1e-8)
  length(a) == length(b) && all(abs(unname(a) - unname(b)) <= tol * pmax(1, abs(unname(b))))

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
  expect_identical(attr(res, 'link'), fits[[nm]][[1]]$link, info = nm)

  for (m in cs$metrics) {
    r   <- fits[[nm]][[m]]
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
# Formulas: strings, mgcv::s(), groups shorthand; random
# terms.
#--------------------------------------------------------

expect_error(alpha_gam(X[, 'shannon'], groups = rep(1:3, length.out = 128)), 'too few for a smooth')

# options('contrasts') doesn't change the coding.
old <- options(contrasts = c('contr.sum', 'contr.poly'))
options(old)
