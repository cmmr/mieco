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

# A formula as text, with a constant from its environment.
kk <- 6
a <- alpha_gam(X[, 'shannon'], '~ group + s(day, k = 6)', d, term = 'group')
f <- alpha_gam(X[, 'shannon'], ~ group + s(day, k = kk), d, term = 'group')
attr(f, 'formula') <- attr(a, 'formula')
expect_identical(no_mieco(f), no_mieco(a))
expect_error(alpha_gam(X[, 'shannon'], 'group + (', d), '`formula` must be a formula')

# Random terms: the slope alone; neither; a formula without parentheses
# around them. An ordered factor stays ordered; a logical is a factor.
r <- alpha_gam(X[, 'shannon'], ~ s(day, k = 6) + (0 + day | subject), d)
expect_identical(attr(r, 'smooths')$term, c('s(day)', 's(subject,day)'))
expect_error(alpha_gam(X[, 'shannon'], ~ s(day) + (0 | subject), d), 'neither an intercept nor a slope')
expect_error(alpha_gam(X[, 'shannon'], ~ s(day) + I(1 | subject), d), 'write them as lme4 does')
expect_error(alpha_gam(X[, 'shannon'], ~ s(day) + ((1 | subject) + temp), d), 'write them as lme4 does')
expect_error(alpha_gam(X[, 'shannon'], ~ s(day) + (. | subject), d), 'its left side must be `1`')
d2 <- d
d2$ogroup <- ordered(d2$group, c('a', 'b'))
d2$lg     <- d2$group == 'b'
r <- alpha_gam(X[, 'shannon'], ~ ogroup + s(day, k = 6) + s(day, by = ogroup, k = 6), d2, term = 'ogroup', pairwise = TRUE)
expect_identical(attr(r, 'smooths')$term, c('s(day)', 's(day):ogroupb'))
expect_identical(alpha_gam(X[, 'shannon'], ~ lg + s(day, k = 6), d2)$covariate[[2]], 'lgTRUE')
r <- alpha_gam(X[, 'shannon'], groups = d$visit)
expect_identical(attr(r, 'term'), 'group')

# Metadata without row names, `groups` as values beside it, and a formula
# without an environment.
d0 <- d; rownames(d0) <- NULL
f1 <- structure(quote(~ group + mgcv::s(day, k = 6)), class = 'formula')
r  <- alpha_gam(X[, 'shannon'], f1, d0, term = 'group')
expect_equal(r$estimate, a$estimate)
expect_identical(parent.env(gam_formula_env(NULL)), globalenv())
expect_equal(alpha_gam(X[, 'shannon'], groups = d$group, data = d[, c('day', 'temp')])$estimate,
             alpha_gam(X[, 'shannon'], groups = 'group', data = d)$estimate)
expect_error(alpha_gam(X[, 'shannon'], groups = d$visit, data = d), 'already has a column named "group"')
expect_error(alpha_gam(X[, 'shannon'], groups = list(1), data = d), '`groups` must be the name of a column')
expect_error(alpha_gam(X[, 'shannon'], ~ group + s(day), d, term = d$group), '`term` must name the term of interest')
outside <- d$day
expect_error(alpha_gam(X[, 'shannon'], ~ s(outside), d), 'uses no column of `data`')
expect_error(alpha_gam(X[1:2, 'shannon'], ~ day, d[1:2, ]), 'at least 3 samples')
d2$date <- as.Date('2024-01-01') + d2$day
expect_error(alpha_gam(X[, 'shannon'], ~ date, d2), 'must be numeric or categorical')
d2$.value <- d2$day
expect_equal(alpha_gam(X[, 'shannon'], ~ .value, d2)$estimate, alpha_gam(X[, 'shannon'], ~ day, d2)$estimate)

# Curves and pairs: no numeric variable; a random-effect smooth alone; `at`
# at another factor's levels; names the result has itself.
r <- alpha_gam(X[, 'shannon'], ~ group, d, term = 'group', pairwise = TRUE)
expect_identical(nrow(attr(r, 'pairwise')), 1L)
expect_null(attr(alpha_gam(X[, 'shannon'], ~ group + s(subject, bs = 're'), transform(d, subject = factor(subject)), term = 'group'), 'curves'))
d2$site <- rep(c('x', 'y'), 64)
r <- alpha_gam(X[, 'shannon'], ~ group + site + s(day, k = 6), d2, term = 'group', pairwise = TRUE, at = list(site = 'y', day = 5))
expect_identical(attr(r, 'pairwise')$site, 'y')
r <- alpha_gam(X[, 'shannon'], ~ group + site + s(day, k = 6), d2, term = 'group', pairwise = TRUE)
expect_identical(nrow(attr(r, 'pairwise')), 1L)
expect_error(alpha_gam(X[, 'shannon'], ~ group + site, d2, term = 'group', at = list(site = 'q')), "must be levels of `site` ('x', 'y'); 'q' is not", fixed = TRUE)
expect_error(alpha_gam(X[, 'shannon'], ~ group + day, d2, term = 'group', at = list(temp = 3)), "'temp' is not one", fixed = TRUE)
d2$se <- d2$day
expect_error(alpha_gam(X[, 'shannon'], ~ group + se, d2, term = 'group', at = list(se = 3)), "is named 'se', a column name of the result", fixed = TRUE)

# A metric without values in one group: that group has no curve or pair.
d2$g3 <- rep(c('u', 'v', 'w', 'u'), each = 32)
one <- cbind(full = X[, 'shannon'], half = ifelse(d2$g3 == 'v', NA, X[, 'shannon']))
r <- suppressWarnings(alpha_gam(one, ~ g3 + s(day, k = 6), d2, term = 'g3', pairwise = TRUE))
p <- attr(r, 'pairwise')
expect_identical(is.nan(p$estimate), p$metric == 'half' & (p$group1 == 'v' | p$group2 == 'v'))
grDevices::pdf(NULL)
expect_silent(suppressMessages(plot(r, metric = 'half')))
expect_identical(plot_mieco_alpha_gam(r), r)
expect_error(plot_mieco_alpha_gam(r, letters = 'x'), '`letters` must be TRUE or FALSE')
grDevices::dev.off()

# R's sample.kind before 3.6.0 changes nothing, and is left as it was.
suppressWarnings(RNGkind(sample.kind = 'Rounding'))
r <- alpha_gam(X[, 'shannon'], '~ group + s(day, k = 6)', d, term = 'group')
expect_identical(RNGkind()[[3]], 'Rounding')
RNGkind(sample.kind = 'Rejection')
expect_identical(no_mieco(r), no_mieco(a))

# options('contrasts') doesn't change the coding.
old <- options(contrasts = c('contr.sum', 'contr.poly'))
options(old)


#--------------------------------------------------------
# Missing values.
#--------------------------------------------------------
expect_warning(alpha_gam(X[, 'shannon_na', drop = FALSE], ~ s(day), d), 'Metric "shannon_na": 3 samples')
expect_warning(alpha_gam(X[, 'shannon'], ~ s(day) + temp_na, d), 'temp_na')
r <- suppressWarnings(alpha_gam(X[, 'shannon'], ~ s(day) + temp_na, d))
expect_identical(attr(r, 'n_samples'), 125L)


# A metric without values in one of only two groups: as with three, that
# group's rows are NaN, and the rest is the model of the other group alone.
two  <- cbind(full = X[, 'shannon'], half = ifelse(d$group == 'b', NA, X[, 'shannon']))
ga   <- d$group == 'a'
fit2 <- function (f, x = two, ...) suppressWarnings(alpha_gam(x, f, d, term = 'group', ...))
expect_warning(alpha_gam(two, ~ group + s(day, k = 6), d, term = 'group'),
               "Metric \"half\" has no values where `group` is 'b': what depends on them is NaN")
r  <- fit2(~ group * temp + s(day, by = group, k = 6), pairwise = TRUE)
r1 <- suppressWarnings(alpha_gam(two[ga, 'half'], ~ temp + s(day, k = 6), d[ga, ], at = list(day = stats::median(d$day))))
h  <- r[r$metric == 'half', ]
expect_identical(h$covariate, r$covariate[r$metric == 'full'])
expect_identical(is.nan(h$estimate), h$covariate %in% c('groupb', 'groupb:temp'))
expect_equal(h$estimate[!is.nan(h$estimate)], r1$estimate)
expect_equal(h$p_value[!is.nan(h$p_value)], r1$p_value)
sm <- attr(r, 'smooths'); sm <- sm[sm$metric == 'half', ]
expect_identical(sm$term, c('s(day):groupa', 's(day):groupb'))
expect_equal(sm$p_value, c(attr(r1, 'smooths')$p_value, NaN))
expect_identical(is.nan(attr(r, 'means')$estimate), c(FALSE, FALSE, FALSE, TRUE))
expect_identical(is.nan(attr(r, 'pairwise')$estimate), c(FALSE, TRUE))
expect_identical(attr(r, 'n')[['half']], sum(ga))
# With nothing else in the model, its intercept; an offset stays.
r <- fit2(~ group)
expect_equal(r$estimate[3:4], c(mean(X[ga, 'shannon']), NaN))
r <- fit2(~ group + offset(temp))
expect_equal(r$estimate[3:4], c(mean((X[, 'shannon'] - d$temp)[ga]), NaN))
# Models that need the group's contrast, or a random effect of one level.
d$pair <- d$group
for (f in list(~ 0 + group, ~ group:temp, ~ temp + (1 | pair))) {
  e <- tryCatch(suppressWarnings(alpha_gam(two, f, d)), error = identity)
  expect_true(inherits(e, 'mieco_input_error') && identical(e$arg, 'x'), info = deparse(f))
  expect_true(grepl("Metric \"half\" has values for only one level of '(group|pair)'", conditionMessage(e)), info = deparse(f))
}
expect_warning(alpha_gam(cbind(two, none = NA_real_), ~ group, d), 'Metric "none" has no values')


# A metric of one value: NaN rows, no curves, with a warning; the others
# as alone.
xc <- cbind(shannon = X[, 'shannon'], flat = 7, observed = X[, 'observed'])
expect_warning(alpha_gam(xc, ~ group + s(day, by = group, k = 6), d, term = 'group'), 'Metric "flat" has a single value')
r  <- suppressWarnings(alpha_gam(xc, ~ group + s(day, by = group, k = 6), d, term = 'group', pairwise = TRUE))
r1 <- alpha_gam(xc[, c('shannon', 'observed')], ~ group + s(day, by = group, k = 6), d, term = 'group', pairwise = TRUE)
expect_identical(r$covariate, rep(c('(Intercept)', 'groupb'), 3))
expect_true(all(is.nan(r$estimate[r$metric == 'flat'])) && all(is.nan(r$p_value[r$metric == 'flat'])))
for (nm in names(r1)) expect_identical(r[[nm]][r$metric != 'flat'], r1[[nm]], info = nm)
expect_identical(attr(r, 'smooths')$term[attr(r, 'smooths')$metric == 'flat'], c('s(day):groupa', 's(day):groupb'))
expect_true(is.nan(attr(r, 'dev_expl')[['flat']]) && attr(r, 'n')[['flat']] == 128L)
expect_false('flat' %in% attr(r, 'curves')$metric)
expect_identical(attr(r, 'pairwise')[, -ncol(attr(r, 'pairwise'))], attr(r1, 'pairwise')[, -ncol(attr(r1, 'pairwise'))])
r <- suppressWarnings(alpha_gam(xc[, 'flat', drop = FALSE], ~ s(day), d, family = 'poisson'))
expect_identical(names(r), c('metric', 'covariate', 'estimate', 'se', 'z', 'ci_lower', 'ci_upper', 'p_value'))
expect_identical(names(attr(r, 'smooths'))[[5]], 'chisq')
expect_identical(attr(r, 'link'), 'log')
expect_null(attr(r, 'curves'))


#--------------------------------------------------------
# alpha_lm() refuses smooth terms, and still fits ns().
#--------------------------------------------------------
for (f in list(~ s(day), ~ group + te(day, temp), ~ ti(day), ~ t2(day, temp), ~ mgcv::s(day), '~ group + s(day)'))
  expect_error(alpha_lm(X[, 'shannon'], f, d), 'alpha_gam\\(\\)', info = deparse(f))
expect_error(alpha_lm(X[, 'shannon'], ~ group + s(day, by = group), d), 'smooth term \\(s\\(day, by = group\\)\\)')
expect_true(is_mieco(alpha_lm(X[, 'shannon'], ~ group + splines::ns(day, 3), d), 'alpha_lm'))
d3 <- d
d3$s <- d$temp
expect_true(is_mieco(alpha_lm(X[, 'shannon'], ~ group + s, d3), 'alpha_lm'))
expect_identical(gam_smooth_calls(~ s + day), character(0))
expect_identical(gam_smooth_calls('~ a + s(day, k = 3)'), 's(day, k = 3)')


#--------------------------------------------------------
# Input errors.
#--------------------------------------------------------
x1 <- X[, 'shannon']
expect_error(alpha_gam(x1, ~ s(day), d, family = 'binomial'), "`family` must be 'gaussian'")
expect_error(alpha_gam(x1, ~ s(day), d, method = 'fREML'), "`method` must be 'REML'")
expect_error(alpha_gam(X[, 'observed'], ~ s(day), d, family = 'nb', method = 'GCV.Cp'), 'estimates its theta by REML or ML')
expect_error(alpha_gam(X[, 'evenness'], ~ s(day), d, family = 'beta', method = 'GCV.Cp'), 'estimates its precision by REML or ML')
expect_error(alpha_gam(x1, ~ s(day), d, select = 'yes'), '`select` must be TRUE or FALSE')
expect_error(alpha_gam(x1, ~ s(day), d, gamma = 0), '`gamma` must be a single number above 0')
expect_error(alpha_gam(x1, ~ s(day), d, conf_level = 1), '`conf_level`')
expect_error(alpha_gam(x1, ~ s(day) + (day | subject), d), 'independent')
expect_error(alpha_gam(x1, ~ s(day) + (day + temp || subject), d), 'one numeric variable')
expect_error(alpha_gam(x1, ~ s(day) + (1 | subject:group), d), 'one column')
expect_error(alpha_gam(x1, ~ (1 | subject), d), 'at least one term besides')
expect_error(alpha_gam(x1 - 3, ~ s(day), d, family = 'gamma'), 'must be above 0')
expect_error(alpha_gam(x1, ~ s(day), d, family = 'beta'), 'between 0 and 1')
expect_error(alpha_gam(x1, ~ s(day), d, family = 'poisson'), 'whole numbers')
expect_error(alpha_gam(-X[, 'observed'], ~ s(day), d, family = 'nb'), 'whole numbers')
expect_error(alpha_gam(x1, ~ s(day), d, pairwise = TRUE), 'name it with `term`')
expect_error(alpha_gam(x1, ~ s(day) + temp, d, term = 'temp', pairwise = TRUE), '`temp` is numeric')
expect_error(alpha_gam(x1, ~ group + s(day), d, term = 'visit'), '`term` must be a variable of `formula`')
expect_error(alpha_gam(x1, ~ group + s(nothere), d), "Not found in `data`: 'nothere'")
expect_error(alpha_gam(x1, ~ group + s(day), d, p_adjust = 'BH'), '`p_adjust` is only used')
expect_error(alpha_gam(x1, ~ group + s(day), d, term = 'group', pairwise = TRUE, at = list(group = 'a')), 'can\'t fix `group`')
expect_error(alpha_gam(x1, ~ group + s(day), d, term = 'group', at = list(day = 'a')), 'must be numbers')
expect_error(alpha_gam(x1, ~ group, d, term = 'group', at = 3), 'has none')
expect_error(alpha_gam(x1, ~ s(day, k = 200), d), 'Metric "x1": mgcv::gam\\(\\)')
expect_error(alpha_gam(x1, data = d), '`formula` or `groups` is required')
expect_error(alpha_gam(x1, ~ s(day)), '`data` is required')
expect_error(alpha_gam(x1, ~ s(day), d, groups = 'group'), 'With `formula`')
expect_error(alpha_gam(x1, formula = 3, data = d), '`formula` must be a formula')
d4 <- d; d4$one <- 'a'
expect_error(alpha_gam(x1, ~ one + s(day), d4), 'single value')
d4$inf <- d$day; d4$inf[1] <- Inf
expect_error(alpha_gam(x1, ~ s(inf), d4), 'Infinite values')

# `at` as a list: positions along the curve's variable and a level of
# another factor, which is then not averaged over.
r <- alpha_gam(X[, 'shannon'], ~ group + temp + s(day, k = 6), d, term = 'group', pairwise = TRUE,
               at = list(day = c(5, 15), temp = 22))
expect_identical(r$covariate, c('(Intercept)', 'groupb', 'temp'))
expect_identical(attr(r, 'pairwise')$temp, c(22, 22))
expect_identical(attr(r, 'pairwise')$day, c(5, 15))
# Warnings from mgcv name the metric.
expect_warning(
  alpha_gam(cbind(a = x1, b = x1), ~ s(day) + s(day, temp, k = 3), d),
  'Metric "a": mgcv::gam\\(\\)' )


#--------------------------------------------------------
# Plots, printing, alpha_table(), pairwise_letters().
#--------------------------------------------------------
res <- suppressWarnings(alpha_gam(X[, c('shannon', 'shannon_na')], ~ group + s(day, by = group, k = 6) + (1 | subject),
                                  d, term = 'group', pairwise = TRUE, at = c(7, 14)))
grDevices::pdf(NULL)
expect_silent(suppressMessages(plot(res)))
expect_silent(suppressMessages(plot(res, metric = 'shannon_na', col = c('red', 'blue'))))
expect_silent(plot_curve(res, main = 'Curves', caption = ''))
expect_silent(plot_box(res))
expect_silent(plot_forest(res))
expect_error(plot_scatter(res), 'cannot draw a result of alpha_gam')
expect_silent(suppressMessages(plot(alpha_gam(X[, 'shannon'], ~ s(day), d))))
expect_silent(suppressMessages(plot(alpha_gam(X[, 'shannon'], groups = 'visit', data = d), type = 'scatter')))
grDevices::dev.off()

out <- capture.output(print(res))
expect_true(any(grepl('Generalized Additive Model \\(gaussian, identity link\\): parametric coefficients', out)))
expect_true(any(grepl('Smooth terms \\(approximate p-values\\)', out)))
expect_true(any(grepl('Pairwise differences of the curves', out)))

tab <- alpha_table(res)
expect_identical(attr(tab, 'statistic_name'), 't')
expect_identical(attr(tab, 'effect_name'), 'estimate')
lt <- pairwise_letters(res)
expect_true(is.data.frame(lt) || is.list(lt))


#--------------------------------------------------------
# Columns whose names are not syntactic ("Body Site"): the
# same results as with plain names, under the columns' own
# names (mgcv alone fails on them).
#--------------------------------------------------------
d_sp <- d
names(d_sp)[match(c('group', 'day', 'subject'), names(d_sp))] <- c('Body Site', 'Age (yr)', 'Subject ID')
d_sp[['Body.Site']] <- seq_len(nrow(d_sp))      # a column with the stand-in's name
A <- function (x, a) attr(x, a, exact = TRUE)
nums <- function (df) unname(as.list(df[vapply(df, is.numeric, logical(1))]))

r0 <- suppressWarnings(alpha_gam(X[, 'shannon'], ~ group + s(day, by = group, k = 6) + (1 | subject),
                                 d, pairwise = TRUE, at = c(7, 14)))
r1 <- suppressWarnings(alpha_gam(X[, 'shannon'], ~ `Body Site` + s(`Age (yr)`, by = `Body Site`, k = 6) + (1 | `Subject ID`),
                                 d_sp, pairwise = TRUE, at = list('Age (yr)' = c(7, 14))))
expect_equal(nums(as.data.frame(r1)), nums(as.data.frame(r0)))
for (a in c('smooths', 'curves', 'means', 'pairwise'))
  expect_equal(nums(A(r1, a)), nums(A(r0, a)), info = a)
expect_equal(A(r1, 'fitted'), A(r0, 'fitted'))
expect_identical(r1$covariate, gsub('group', '`Body Site`', r0$covariate, fixed = TRUE))
expect_true(all(grepl('^s\\(`Age \\(yr\\)`\\):`Body Site`|^s\\(`Subject ID`\\)', A(r1, 'smooths')$term)))
expect_true('Age (yr)' %in% names(A(r1, 'curves')))
expect_true('Age (yr)' %in% names(A(r1, 'pairwise')))
expect_identical(A(r1, 'values')$name, 'Body Site')
expect_identical(A(r1, 'values')$along$name, 'Age (yr)')
expect_true(all(c('Body Site', 'Age (yr)', 'Subject ID') %in% all.vars(A(r1, 'formula'))))

expect_equal(nums(as.data.frame(alpha_gam(X[, 'shannon'], groups = 'Body Site', data = d_sp))),
             nums(as.data.frame(alpha_gam(X[, 'shannon'], groups = 'group', data = d))))
expect_equal(A(alpha_gam(X[, 'shannon'], groups = 'Age (yr)', data = d_sp), 'fitted'),
             A(alpha_gam(X[, 'shannon'], groups = 'day', data = d), 'fitted'))
expect_identical(A(alpha_gam(X[, 'shannon'], ~ s(`Age (yr)`) + `Body Site`, d_sp, term = 'Body Site'), 'term'), 'Body Site')
grDevices::pdf(NULL)
expect_silent(suppressMessages(plot(r1)))
grDevices::dev.off()
