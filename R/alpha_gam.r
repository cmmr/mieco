# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Generalized Additive Models of Alpha Diversity
#'
#' Fits a generalized additive model (GAM) to each metric (column) of `x`
#' with the mgcv package's [mgcv::gam()]: smooth curves of alpha diversity
#' over time or along a gradient, whose smoothness is chosen from the data,
#' with parametric terms, random effects and non-Gaussian outcomes. It is
#' [alpha_lm()]'s companion, with the same argument names: the parametric
#' coefficients come in `alpha_lm(by = 'onedf')`'s columns, the smooth
#' terms' tests in a second table, and the fitted curves, with their
#' confidence bands, in a third, which [plot()][alpha_gam_plots] draws.
#' mgcv is one of R's recommended packages: it is in `Suggests`, and
#' `alpha_gam()` loads it (without attaching it) when it is called.
#'
#' @inheritParams alpha_wilcoxon
#'
#' @param formula  The model: a one-sided formula over the columns of
#'        `data` (or the same as a string), with mgcv's smooth terms written
#'        as for [mgcv::gam()]: `s(day)`, `s(day, k = 5, bs = 'cr')`,
#'        `s(day, by = group)` (a curve per level of the factor `group`),
#'        `te(day, temperature)` (a smooth surface of two variables, also
#'        `ti()` and `t2()`), `s(day, subject, bs = 'fs')` (a curve per
#'        subject). Parametric terms as in [alpha_lm()], natural splines
#'        `splines::ns()` included. Random effects in lme4's syntax, as
#'        [alpha_lm()] takes them, become mgcv's random-effect smooths (see
#'        "Random effects" below). `mgcv::s()` may be written for `s()`.
#'        This formula is mgcv's, not one of [mieco_formula]'s: R evaluates
#'        it, so it may also hold `offset()` and any function of R's.
#'        `NULL` (the default) is the model of `groups` alone.
#'
#' @param groups  One variable, as the whole model: the name of a column of
#'        `data`, or a vector with one value per sample. A numeric variable
#'        is the smooth curve `~ s(groups)` (mgcv's thin plate regression
#'        spline with `k = 10`, or one less than the number of different
#'        values when there are fewer); a categorical one, `~ groups`. Not
#'        with `formula`.
#'
#' @param term  With `formula`: the name of its term of interest, a
#'        variable of `data` that `formula` uses, such as `'group'` in `~
#'        group + s(day, by = group)`. Its levels get a curve each, and
#'        `pairwise = TRUE` compares them. `NULL` (the default): the
#'        formula's first parametric term, when it is a variable.
#'
#' @param family  The distribution of the values: `'gaussian'` (the
#'        default; identity link), `'gamma'` (Gamma with a log link, for
#'        positive values such as Shannon diversity or Hill numbers),
#'        `'beta'` (beta regression, [mgcv::betar()], logit link, for values
#'        between 0 and 1 such as evenness), `'poisson'` or `'nb'` (negative
#'        binomial, [mgcv::nb()], its theta estimated; both with a log link)
#'        for richness as whole-number counts.
#'
#' @param method  How the smoothness is chosen, as [mgcv::gam()]'s
#'        `method`: `'REML'` (the default, restricted maximum likelihood, as
#'        mgcv recommends), `'ML'` (maximum likelihood, to compare models
#'        with different fixed effects by their likelihood or AIC), or
#'        `'GCV.Cp'` (generalized cross-validation, or Mallows' Cp for the
#'        families with a known scale: `'poisson'`). `'beta'` and `'nb'`
#'        estimate their extra parameter by REML or ML only.
#'
#' @param select  `TRUE` to let each smooth term be shrunk away entirely
#'        (an extra penalty on the part of a smooth that its own penalty
#'        leaves alone, as [mgcv::gam()]'s `select`): a smooth that isn't
#'        needed then gets an `edf` near 0. Default: `FALSE`.
#'
#' @param gamma  A number above 0 that multiplies the model's degrees of
#'        freedom in the smoothness criterion, as [mgcv::gam()]'s `gamma`:
#'        above 1 gives smoother curves (1.4 is a common choice with
#'        `'GCV.Cp'`). Default: `1`.
#'
#' @param pairwise  If `TRUE`, compare every pair of `term`'s levels: the
#'        difference between their curves at the values `at` gives, each
#'        with a z-test (see "Curves and pairs" below). Their p-values are
#'        adjusted by `p_adjust` over each metric's pairs. Default: `FALSE`.
#'
#' @param at  Where to compare the groups' curves (`pairwise`) and report
#'        their values (the `means` attribute): positions along the curve's
#'        variable, such as `at = c(7, 28)` for days 7 and 28, or a list
#'        naming variables, such as `at = list(day = c(7, 28))`. `NULL` (the
#'        default): with `pairwise`, at the variable's median.
#'
#' @param p_adjust  How to adjust the pairs' p-values (with `pairwise = TRUE`), and
#'        those of the levels (with `split`): any method of [stats::p.adjust()] (`'holm'`, the default;
#'        `'BH'`; `'none'`; ...), over each metric's pairs (at every `at`
#'        value).
#'
#' @param conf_level  The confidence level of the intervals and the curves'
#'        bands. Strictly between 0 and 1. Default: `0.95`.
#'
#' @inheritSection mieco_split Splitting
#'
#' @param cpus  Accepted, as by every test [alpha_test()] runs, and checked;
#'        it changes nothing: mgcv fits each metric's model on one thread
#'        (see "Speed" below). Default: [n_cpus()].
#'
#' @return A data frame of the parametric coefficients, with a row per
#'   metric and coefficient (in the order of `x`'s columns, then of the
#'   model's coefficients, `'(Intercept)'` first), as [alpha_lm()]'s with
#'   `by = 'onedf'`: `metric`, `covariate`, `estimate`, `se`, then `t` and
#'   `dof` (the model's residual degrees of freedom, \eqn{n} minus its
#'   effective degrees of freedom) for the families whose scale is
#'   estimated (`'gaussian'`, `'gamma'`), or `z` for the others, then
#'   `ci_lower`, `ci_upper` and `p_value`. It is a mieco result (see
#'   [mieco]) of kinds `c("alpha_gam", "alpha_test")` (see
#'   [mieco_kinds]), whose plots are those of [alpha_gam_plots].
#'
#'   Attributes: `method` (`"alpha_gam"`), `n_samples`, `formula` (the
#'   model as fitted, random effects as mgcv's smooths), `term`, `family`,
#'   `link`, `smoothing_method` (`method`), `select` and `gamma` (when not
#'   their defaults), `conf_level`, `p_adjust` (with `pairwise`), and:
#'
#'   * `smooths`: a row per metric and smooth term: `metric`, `term`
#'     (mgcv's label, such as `"s(day):groupb"` for `s(day, by = group)`'s
#'     curve of level `b`), `edf` (its effective degrees of freedom: 1 is a
#'     straight line), `ref_df`, `f` (for the families with an estimated
#'     scale) or `chisq`, and `p_value`, as [mgcv::summary.gam()]'s. `NULL`
#'     for a model without smooth terms.
#'   * Per metric, named by metric: `n` (the samples in its model),
#'     `dev_expl` (the proportion of the deviance explained),
#'     `adj_r_squared` (the adjusted R-squared), `score` (the smoothness
#'     criterion at its optimum: with `'REML'` or `'ML'`, minus the
#'     restricted or full log-likelihood, which `summary()` prints as
#'     "-REML" or "-ML"; with `'GCV.Cp'`, the GCV or UBRE score), `scale`
#'     (the scale parameter: for `'gaussian'`, the residual variance),
#'     `aic` ([stats::AIC()]), and for `'beta'` and `'nb'` `theta` (the
#'     beta's precision, or the negative binomial's size).
#'   * `fitted`: the fitted values, a matrix with a row per sample (as
#'     tested) and a column per metric, in the values' units, random effects
#'     included (`fitted(fit)`); `NA` where a metric was missing. The
#'     residuals are `attr(res, 'values')$x - attr(res, 'fitted')`.
#'   * `curves`: the fitted curves along the curve's variable (see "Curves
#'     and pairs"): `metric`, the variable (such as `day`, 100 values over
#'     its range), `group` (each level of `term`, when it is categorical),
#'     `estimate`, `ci_lower` and `ci_upper` (in the values' units), and
#'     `link` and `se_link` (the same on the scale of the link function).
#'     `NULL` for a model without a numeric variable.
#'   * `means` (with `pairwise` or `at`): the same columns at the values
#'     `at` gives.
#'   * `pairwise` (with `pairwise = TRUE`): `metric`, a column per variable
#'     that `at` sets, `group1`, `group2`, `estimate` (`group1`'s curve
#'     minus `group2`'s, on the link scale: in the values' units for
#'     `'gaussian'`, a log ratio for `'gamma'`, `'poisson'` and `'nb'`, a
#'     log odds ratio for `'beta'`), `se`, `z`, `ci_lower`, `ci_upper`,
#'     `p_value`, `p_adjusted`.
#'   * `values`: the values tested, the term of interest's values, and the
#'     curve's variable and its values, for [plot()][alpha_gam_plots].
#'
#' @details
#' **What is fitted.** For each metric, `mgcv::gam(values ~ <formula>,
#' family, data, method, select, gamma)` on the samples where the metric
#' is finite, and [mgcv::summary.gam()]'s tables of it. Each metric is a
#' model of its own, with its own smoothness, as mgcv fits it. Categorical
#' variables are coded as [alpha_lm()] codes them: factors in their own
#' order (an ordered factor stays ordered, for `by =`), character values
#' sorted, `FALSE` before `TRUE`, and treatment contrasts whatever
#' `options('contrasts')` says.
#'
#' **Which to use: `alpha_lm()` or `alpha_gam()`.** [alpha_lm()] with a
#' natural spline, `splines::ns(day, 3)`, fixes the curve's flexibility in
#' advance and gives exact F- and t-tests: best with few time points (say
#' up to 6), and for random slopes with their correlation. `alpha_gam()`
#' chooses the smoothness from the data: best with many time points or a
#' long gradient, or values that are counts or proportions; the p-values of
#' its smooth terms are approximate.
#'
#' **Random effects.** lme4's terms, as [alpha_lm()] takes them, become
#' mgcv's random-effect smooths (`bs = 're'`, [mgcv::smooth.construct.re.smooth.spec()]):
#'
#' * `(1 | subject)`: `s(subject, bs = 're')`, a random intercept per
#'   subject.
#' * `(day || subject)`: `s(subject, bs = 're') + s(subject, day, bs =
#'   're')`, a random intercept and slope per subject, uncorrelated.
#' * `(0 + day | subject)`: the random slope alone.
#' * Several such terms, such as `(1 | site) + (1 | subject)`.
#'
#' `(day | subject)`, with the intercept and slope correlated, is an error:
#' mgcv's random effects are independent of each other. Use `(day ||
#' subject)`, a factor smooth (`s(day, subject, bs = 'fs')`, a curve per
#' subject), or [alpha_lm()]. With `family = 'gaussian'` and `method =
#' 'REML'`, a model of random effects and parametric terms only is lme4's
#' REML fit: [alpha_lm()]'s estimates, to rounding. The curves leave the
#' random effects out (see below). Each random term has a row of the
#' `smooths` table, whose test is mgcv's test that its variance is zero:
#' a likelihood ratio, with the reference distribution for a variance on
#' the boundary of its range (Wood 2013a).
#'
#' **Curves and pairs.** The curves are along one numeric variable: the
#' one `at` names (the first, for a list), else the first numeric variable
#' of the first smooth term that isn't a random effect, else the formula's
#' first numeric variable. Each curve is computed at 100 values over that
#' variable's range in the samples, with mgcv's linear predictor matrix
#' (`predict.gam(type = 'lpmatrix')`, \eqn{X_p}) and the Bayesian
#' covariance of the coefficients (`vcov(fit)`, \eqn{V_p}): `link` is
#' \eqn{X_p \hat\beta}, `se_link` \eqn{\sqrt{\mathrm{diag}(X_p V_p X_p')}},
#' as [mgcv::predict.gam()] gives them with `se.fit = TRUE` (Wood 2017). The other variables are held as [alpha_lm()]'s model means hold
#' them (emmeans' reference grid): numeric ones at their mean over the
#' samples, categorical ones averaged over their levels, each level
#' counting equally (rows of \eqn{X_p} averaged); the random effects and
#' factor smooths are left out (`predict.gam(exclude = )`), so the curves
#' are the population's. `estimate`, `ci_lower` and `ci_upper` are the
#' inverse link of `link` and of `link` \eqn{\pm z} `se_link`, so the bands
#' stay within the family's range.
#'
#' `pairwise = TRUE` compares two groups' curves at each `at` value (by
#' default, the variable's median): the difference \eqn{(x_a - x_b)'
#' \hat\beta} of their rows of \eqn{X_p}, its standard error
#' \eqn{\sqrt{(x_a - x_b)' V_p (x_a - x_b)}}, and a z-test (a normal
#' reference, with no degrees of freedom).
#'
#' **Approximate p-values.** The tests of smooth terms are mgcv's (Wood
#' 2013b; Wood 2013a for random effects), and approximate. Every p-value,
#' and the bands, treat the estimated smoothing parameters as known, so
#' they may be somewhat too small when those are poorly determined (smooths
#' nested in others, strongly correlated variables), as mgcv's
#' documentation says; mgcv finds them best with `method = 'ML'`, then
#' `'REML'`. Marra & Wood (2012) found the Bayesian intervals' coverage
#' across the function close to nominal. The pairs' z-tests also ignore
#' the uncertainty of an estimated scale. Treat
#' p-values near the threshold with care; to ask whether groups' curves
#' differ at all, fit `s(day) + s(day, by = ogroup)` with `ogroup` an
#' ordered factor (`ordered(group)`), whose `by` curves are the
#' differences from the first level, each with its test in `smooths`
#' (Wood 2017). With `select = TRUE`, a smooth term that isn't needed
#' is shrunk to (nearly) zero instead (Marra & Wood 2011).
#'
#' **Missing values.** Samples with a missing value (`NA`) in a variable of
#' the model are left out, with a warning (see [mieco_missing]); a metric's
#' values that are not finite leave that sample out of that metric's
#' model, with a warning; a metric with a single value (after those are
#' left out) has `NaN` results and no curves, with a warning. A metric
#' without a value in one group is modelled in the others, and what
#' depends on that group is `NaN`, with a warning, as [alpha_lm()] does (an
#' error for the few models that can't be fitted when that leaves one group,
#' such as one without an intercept). Values outside a family's range (`'gamma'`: not
#' above 0; `'beta'`: outside \[0, 1\]; `'poisson'`, `'nb'`: not a whole
#' number of 0 or more) are an error naming the metric.
#'
#' **R's random numbers.** mgcv's thin plate splines use a random subset of
#' the values when a smooth has more than 2000 different ones. mgcv uses a
#' fixed seed for it, so the curves don't depend on R's random number
#' generator, and restores the generator's state, except that it creates
#' `.Random.seed` in a session that had none. `alpha_gam()` puts back
#' exactly what was there before (`.Random.seed`, or its absence, and
#' [RNGkind()]) when it returns, so it never changes R's random numbers.
#'
#' **Speed.** mgcv fits one model at a time, on one thread, so `cpus`
#' changes nothing. A model of 500 samples with a curve per group and a
#' random intercept takes about a third of a second per metric, 5,000
#' samples about a second. (Fitting the metrics in forked processes saved
#' about half the time of 20 metrics on 4 cores, too little for the risks
#' of forking an R session that holds threads; mgcv's own threads give
#' results that differ in the last digits from one thread count to
#' another.)
#'
#' **Differences from mgcv.** None in the fits: they are mgcv's. mgcv
#' reads a variable named in `formula` but absent from the data from the
#' formula's environment; here, as in every mieco model, the variables
#' come from `data` (a constant in the formula's environment, such as `k =
#' kk`, is still found). [mgcv::gam()] silently fits `'beta'` and `'nb'` by
#' REML when given `method = 'GCV.Cp'`; here that is an error.
#'
#' **Same names in other packages.** None is masked. mgcv's `gam()`,
#' gratia's and itsadug's functions fit and draw GAMs under other names.
#'
#' @references
#' `r mieco_refs('wood2011', 'wood2013a', 'wood2013b', 'wood2017', 'marra2011', 'marra2012')`
#'
#' @seealso [alpha_lm()] for linear and mixed models with natural splines,
#'   [alpha_test()], [alpha_gam_plots], [mgcv::gam()].
#'
#' @export
#' @examplesIf requireNamespace('mgcv', quietly = TRUE)
#'     # Shannon diversity of 12 subjects in two groups, each sampled on 8
#'     # days: the second group's diversity dips after day 0 and recovers.
#'     set.seed(1)
#'     long <- data.frame(
#'       subject = rep(paste0('P', 1:12), each = 8),
#'       group   = rep(c('ctrl', 'abx'), each = 48),
#'       day     = rep(c(0, 2, 4, 7, 10, 14, 21, 28), 12) )
#'     dip <- ifelse(long$group == 'abx', -1.2 * sin(pi * pmin(long$day, 21) / 21), 0)
#'     long$shannon <- 3 + dip + rnorm(12)[rep(1:12, each = 8)] / 4 + rnorm(96) / 5
#'
#'     # A curve per group, and a random intercept per subject.
#'     res <- alpha_gam(long$shannon, ~ group + s(day, by = group, k = 6) + (1 | subject),
#'                      long, term = 'group')
#'     res
#'     attr(res, 'smooths')
#'     plot(res)
#'
#'     # On which days do the groups differ?
#'     res <- alpha_gam(long$shannon, ~ group + s(day, by = group, k = 6) + (1 | subject),
#'                      long, term = 'group', pairwise = TRUE, at = c(4, 10, 28))
#'     attr(res, 'pairwise')
#'
#'     # Do the curves differ at all? The ordered factor's curve is the
#'     # difference from the control group's.
#'     long$ogroup <- ordered(long$group, c('ctrl', 'abx'))
#'     res <- alpha_gam(long$shannon, ~ ogroup + s(day, k = 6) + s(day, by = ogroup, k = 6) +
#'                      (1 | subject), long, term = 'ogroup')
#'     attr(res, 'smooths')
#'
#'     # The same through alpha_test().
#'     alpha_test(long$shannon, 'gam', 'group', long,
#'                formula = ~ group + s(day, by = group, k = 6) + (1 | subject))
#'
alpha_gam <- function (
    x, formula = NULL, data = NULL, groups = NULL, term = NULL,
    family = 'gaussian', method = 'REML', select = FALSE, gamma = 1,
    pairwise = FALSE, at = NULL, p_adjust = 'holm', conf_level = 0.95,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('alpha_gam')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  groups <- da_term(formula, groups, term)

  p_given <- !missing(p_adjust)
  alpha_gam_fit(environment(), alpha_label(substitute(x)))
}



#' Plots of Generalized Additive Models of Alpha Diversity
#'
#' `plot()` of an [alpha_gam()] result draws one metric: [plot_curve()]
#' (the default, when the model has a numeric variable), the fitted curves
#' with their confidence bands over the samples' values; or, as for
#' [alpha_lm()] ([alpha_test_plots]), [plot_box()] (the values by group),
#' [plot_forest()] (the pairs' differences and intervals, with `pairwise =
#' TRUE`) or [plot_scatter()] (the values against a numeric term of
#' interest). Nothing is refitted: the plot is drawn from the result.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `metric`: which metric to plot, for a result of several: a column name
#'   of the tested `x`, or its number. Default: the first.
#' * `p_max`: [plot_box()] only, as for [alpha_test_plots]. Default: `0.05`.
#' * `letters`: [plot_box()] only, as for [alpha_test_plots]. Default:
#'   `FALSE`.
#' * `...`: passed on to [graphics::plot.default()] (or
#'   [graphics::boxplot()]), such as `main`, `sub`, `xlab`, `ylab`, `col`
#'   (the groups' colours) or `ylim`; they replace the defaults made from
#'   `x`. `caption` adds a note under the plot.
#'
#' @details
#' [plot_curve()]: the samples' values as points (coloured by group when
#' the term of interest is categorical), each group's fitted curve as a
#' line, and its confidence band (the result's `conf_level`) shaded. The
#' subtitle gives the deviance explained and the adjusted R-squared; the
#' caption says what the bands are, and which variables were held fixed or
#' averaged over. Random effects are left out of the curves, so a
#' subject's values may sit above or below them.
#'
#' @return `x`, invisibly.
#'
#' @seealso [alpha_gam()], [alpha_test_plots], [mieco_plots]
#'
#' @name alpha_gam_plots
#' @examplesIf requireNamespace('mgcv', quietly = TRUE)
#'     set.seed(1)
#'     d <- data.frame(day = rep(0:20, 4), group = rep(c('a', 'b'), each = 42))
#'     d$shannon <- 2 + sin(d$day / 4) * (d$group == 'b') + rnorm(84) / 4
#'     res <- alpha_gam(d$shannon, ~ group + s(day, by = group), d, term = 'group')
#'     plot(res)
#'     plot_box(res)
#'
NULL



#------------------------------------------------------------------------------
# alpha_gam()'s work. Everything mgcv does happens between surface_rng_state()
# and its restore (shared with ord_surface()), so R's random number generator is as it was.
#------------------------------------------------------------------------------
alpha_gam_fit <- function (env, xname) {

  need_package('mgcv', 'alpha_gam')
  rng <- surface_rng_state()
  on.exit(surface_rng_restore(rng), add = TRUE)

  # Above 2000 unique values mgcv subsamples with a seed of its own, by the
  # current sample.kind: R's default, 'Rejection', makes it the same
  # everywhere (as ord_surface()).
  if (!identical(rng$kind[[3]], 'Rejection'))
    suppressWarnings(RNGkind(sample.kind = 'Rejection'))

  validate_cpus(env)
  conf_level <- alpha_conf_level(env$conf_level)
  pairwise   <- alpha_flag(env$pairwise, 'pairwise')
  p_method   <- pairwise_method(pairwise, env$p_adjust, env$p_given)
  family     <- gam_family_name(env$family)
  method     <- gam_method(env$method, family)
  select     <- alpha_flag(env$select, 'select')
  gamma      <- env$gamma
  if (!is.numeric(gamma) || length(gamma) != 1L || !is.finite(gamma) || gamma <= 0)
    stop_input('`gamma` must be a single number above 0.', arg = 'gamma')
  at <- lm_emm_args(env$at, NULL, 0, 'two.sided')$at

  na_rule(env, 'x', c('formula', 'groups'))
  vals    <- alpha_values(env$x, xname)
  n       <- nrow(vals$X)
  samples <- vals$samples
  metrics <- vals$metrics


  #--------------------------------------------------------
  # `data` aligned with the samples; `groups` values as its
  # column `group`.
  #--------------------------------------------------------
  formula <- env$formula
  groups  <- env$groups
  if (is.null(formula) && is.null(groups))
    stop_input(
      '`formula` or `groups` is required, such as `formula = ~ group + s(day)` ',
      'or `groups = "day"`.', arg = 'formula' )

  data <- alpha_data(env$data)
  idx  <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(samples, n, dn, nrow(data), ref = '`x`')
  }
  al <- if (!is.null(data)) data[idx, , drop = FALSE]

  if (!is.null(groups)) {
    if (!is.atomic(groups) || !is.null(dim(groups)))
      stop_input(
        '`groups` must be the name of a column of `data`, or a vector with ',
        'one value per sample.', arg = 'groups' )
    is_name <- is.character(groups) && length(groups) == 1L && !is.na(groups) &&
      !is.null(data) && groups %in% names(data)
    if (!is_name) {
      if (!is.null(formula))
        stop_input('`term` must name the term of interest: a column of `data` in `formula`.', arg = 'term')
      if (!is.null(data) && 'group' %in% names(data))
        stop_input(
          '`data` already has a column named "group": give `groups` as the ',
          'name of a column of `data`.', arg = 'data' )
      gv <- per_sample(groups, 'groups', data, idx, samples, n, ref = '`x`')
      if (is.null(al)) al <- data.frame(group = gv, stringsAsFactors = FALSE)
      else             al[['group']] <- gv
      groups <- 'group'
    }
  }
  if (is.null(al))
    stop_input('`data` is required: a data.frame of sample metadata.', arg = 'data')


  #--------------------------------------------------------
  # The model: `groups` alone, or `formula` with its random
  # terms as mgcv's random-effect smooths.
  #--------------------------------------------------------
  term <- if (!is.null(formula)) groups
  if (is.null(formula)) {
    v  <- al[[groups]]
    ok <- !is.na(v)
    if (is.numeric(v) && !is.factor(v)) {
      u <- length(unique(v[ok]))
      if (u < 4L)
        stop_input(
          '`groups` is numeric with ', u, ' different value', if (u != 1L) 's',
          ': too few for a smooth curve (at least 4). Give it as a factor, or ',
          'use alpha_lm().', arg = 'groups' )
      rhs <- call('s', as.name(groups), k = min(10L, u - 1L))
    }
    else rhs <- as.name(groups)
    uenv <- globalenv()
  }
  else {
    pf   <- gam_parse_formula(formula, names(al))
    rhs  <- pf$rhs
    uenv <- pf$env
  }

  # mgcv deparses and re-parses variable names, so a column whose name is
  # not syntactic ("Body Site") fails there: the model is fitted with
  # stand-in names, and the results get the columns' own names back.
  safe <- gam_safe_names(intersect(all.vars(rhs), names(al)), c(names(al), all.vars(rhs)))
  term0 <- term
  if (length(safe)) {
    names(al)[match(names(safe), names(al))] <- safe
    rhs <- do.call(substitute, list(rhs, lapply(safe, as.name)))
    if (!is.null(groups) && groups %in% names(safe)) groups <- safe[[groups]]
    if (!is.null(term)   && term   %in% names(safe)) term   <- safe[[term]]
    if (is.list(at) && !is.null(names(at))) {
      k <- names(at) %in% names(safe)
      names(at)[k] <- safe[names(at)[k]]
    }
  }
  own <- function (v) gam_own_names(v, safe)

  rt   <- gam_random_terms(rhs)
  rhs  <- rt$rhs
  fenv <- gam_formula_env(uenv)
  one_sided <- stats::as.formula(call('~', gam_own_call(rhs, safe)), env = uenv)

  vars <- unique(all.vars(rhs))
  absent <- vars[!vars %in% names(al) & !vapply(vars, exists, logical(1), envir = fenv)]
  if (length(absent))
    stop_input(
      'Not found in `data`: ', name_list(absent),
      backtick_hint(one_sided, gam_own_names(names(al), safe), '.'), arg = 'formula' )
  vars <- vars[vars %in% names(al)]
  if (!length(vars))
    stop_input('`formula` uses no column of `data`.', arg = 'formula')
  if (!is.null(term) && !term %in% vars)
    stop_input('`term` must be a variable of `formula`: ', name_list(term0), ' is not.', arg = 'term')
  if (is.null(term) && is.null(formula)) term <- groups

  vna  <- vars[vapply(al[vars], anyNA, logical(1))]
  miss <- if (length(vna)) !stats::complete.cases(al[vna]) else logical(n)  # nocov: na_rule() has left out the samples with NA
  keep <- alpha_keep(miss, paste0('`data` column', if (length(vna) > 1) 's', ' ', name_list(vna)))  # nocov: as above
  Y    <- vals$X[keep, , drop = FALSE]
  gd   <- gam_model_data(al[keep, vars, drop = FALSE], rt$groups)
  if (nrow(Y) < 3L)
    stop_input('A model needs at least 3 samples; ', nrow(Y), ' are left.', arg = 'x')
  alpha_missing_warning(Y, metrics)

  resp <- '.value'
  while (resp %in% names(gd)) resp <- paste0(resp, '.')
  fml  <- stats::as.formula(call('~', as.name(resp), rhs), env = fenv)
  fam  <- gam_family(family)


  #--------------------------------------------------------
  # What the curves are along, and by.
  #--------------------------------------------------------
  specs <- mgcv::interpret.gam(fml)$smooth.spec
  isnum <- vapply(gd, function (v) is.numeric(v) && !is.factor(v), logical(1))
  pv    <- if (!is.null(term)) term else gam_first_term(rhs, gd)
  pcat  <- !is.null(pv) && !isnum[[pv]]
  xvar  <- gam_curve_var(at, specs, rhs, gd, isnum, pv)
  hide  <- gam_hidden_factors(specs, rhs, gd, isnum, pv)

  if (pairwise && !pcat)
    stop_input(
      '`pairwise = TRUE` compares the levels of a categorical term of ',
      'interest; ', if (is.null(pv)) 'this model has none: name it with `term`.'
      else paste0('`', own(pv), '` is numeric.'), arg = 'pairwise' )
  pts <- gam_at_points(at, pairwise, xvar, gd, isnum, pv)


  #--------------------------------------------------------
  # One model per metric.
  #--------------------------------------------------------
  coef_rows <- list(); smooth_rows <- list()
  curve_rows <- list(); mean_rows <- list(); pair_rows <- list()
  M    <- length(metrics)
  stat <- list(n = integer(M), dev_expl = numeric(M), adj_r_squared = numeric(M),
               score = numeric(M), scale = numeric(M), aic = numeric(M),
               theta = if (family %in% c('beta', 'nb')) numeric(M))
  link <- fam$link
  fitted <- matrix(NA_real_, nrow(Y), M, dimnames = list(
    if (!is.null(samples)) samples[keep], metrics ))

  # mgcv's setup of the model with every sample: its coefficients' and
  # smooths' names.
  setup <- function (m) {
    d <- gd
    d[[resp]] <- if (family %in% c('poisson', 'nb')) 1 else 0.5
    gam_call(m, fml, fam, d, method, select, gamma, fit = FALSE)
  }

  for (j in seq_along(metrics)) {
    m  <- metrics[[j]]
    ok <- !is.na(Y[, j])
    y  <- Y[ok, j]
    gam_family_check(y, family, m)

    # A metric of one value has nothing to model: NaN, as alpha_lm()'s.
    if (length(unique(y)) < 2L) {
      warning('Metric "', m, '" has ', if (length(y)) 'a single value' else 'no values', ': its results are NaN.', call. = FALSE)
      nan <- gam_nan_tables(m, setup(m), family)
      coef_rows[[j]]   <- nan$coef
      smooth_rows[[j]] <- nan$smooths
      stat$n[[j]] <- length(y)
      for (k in setdiff(names(stat), 'n')) if (!is.null(stat[[k]])) stat[[k]][[j]] <- NaN
      next
    }

    # Levels with no value of this metric: what depends on them is NaN.
    dj   <- gam_model_levels(gd[ok, , drop = FALSE])
    lost <- names(gd)[vapply(names(gd), function (v) nlevels(dj[[v]]) < nlevels(gd[[v]]), logical(1))]
    one  <- lost[vapply(dj[lost], nlevels, 1L) < 2L]
    fmlj <- gam_without(fml, one, specs)
    if (is.null(fmlj))
      stop_input(
        'Metric "', m, '" has values for only one level of ', name_list(own(one)),
        ', which `formula` can\'t be fitted to: leave out the metric or the term.', arg = 'x' )
    lost <- setdiff(lost, hide)
    if (length(lost)) {
      gone <- vapply(lost, function (v) paste0(
        '`', own(v), '` is ', name_list(setdiff(levels(gd[[v]]), levels(dj[[v]]))) ), '')
      warning(
        'Metric "', m, '" has no values where ', paste(gone, collapse = ' or '),
        ': what depends on them is NaN.', call. = FALSE )
    }
    dj[[resp]] <- y

    fit <- gam_call(m, fmlj, fam, dj, method, select, gamma)
    sm  <- mgcv::summary.gam(fit)
    fitted[ok, j] <- as.vector(stats::fitted(fit))

    coef_rows[[j]]   <- gam_coef_table(m, sm, conf_level)
    smooth_rows[[j]] <- gam_smooth_table(m, sm)
    if (length(lost)) {
      nan <- gam_nan_tables(m, setup(m), family)
      coef_rows[[j]]     <- gam_fill(coef_rows[[j]], nan$coef, 'covariate')
      coef_rows[[j]]$dof <- coef_rows[[j]]$dof[1L]
      smooth_rows[[j]]   <- gam_fill(smooth_rows[[j]], nan$smooths, 'term')
    }

    stat$n[[j]]             <- as.integer(sm$n)
    stat$dev_expl[[j]]      <- as.double(sm$dev.expl)
    stat$adj_r_squared[[j]] <- as.double(sm$r.sq)
    stat$score[[j]]         <- as.double(fit$gcv.ubre)
    stat$scale[[j]]         <- as.double(sm$scale)
    stat$aic[[j]]           <- as.double(stats::AIC(fit))
    if (family %in% c('beta', 'nb')) stat$theta[[j]] <- as.double(fit$family$getTheta(TRUE))

    if (!is.null(xvar)) {
      grid <- data.frame(seq(min(gd[[xvar]]), max(gd[[xvar]]), length.out = 100L))
      names(grid) <- xvar
      curve_rows[[j]] <- gam_predict(m, fit, dj, gd, grid, pv, pcat, hide, isnum, conf_level)$means
    }
    if (!is.null(pts)) {
      pr <- gam_predict(m, fit, dj, gd, pts, pv, pcat, hide, isnum, conf_level, pairwise)
      mean_rows[[j]] <- pr$means
      pair_rows[[j]] <- pr$pairs
    }
  }

  bind <- function (parts) {
    parts <- Filter(Negate(is.null), parts)
    if (!length(parts)) return (NULL)
    out <- do.call(rbind, parts)
    rownames(out) <- NULL
    alpha_nan(out)
  }
  out     <- bind(coef_rows)
  smooths <- bind(smooth_rows)
  curves  <- bind(curve_rows)
  means   <- bind(mean_rows)
  pw      <- bind(pair_rows)
  if (length(safe)) {
    out$covariate <- gam_own_labels(out$covariate, safe)
    if (!is.null(smooths)) smooths$term <- gam_own_labels(smooths$term, safe)
    if (!is.null(curves))  names(curves) <- own(names(curves))
    if (!is.null(means))   names(means)  <- own(names(means))
    if (!is.null(pw))      names(pw)     <- own(names(pw))
  }
  if (!is.null(pw))
    pw$p_adjusted <- alpha_adjust(pw$p_value, match(pw$metric, metrics), p_method)

  nm <- function (v) if (length(v)) stats::setNames(v, metrics)
  alpha_result(
    out, 'alpha_gam',
    n_samples        = nrow(Y),
    formula          = one_sided,
    term             = if (!is.null(term)) own(term),
    family           = family,
    link             = link,
    smoothing_method = method,
    select           = if (select) TRUE,
    gamma            = if (gamma != 1) as.double(gamma),
    conf_level       = conf_level,
    p_adjust         = p_method,
    smooths          = smooths,
    n                = nm(stat$n),
    dev_expl         = nm(stat$dev_expl),
    adj_r_squared    = nm(stat$adj_r_squared),
    score            = nm(stat$score),
    scale            = nm(stat$scale),
    aic              = nm(stat$aic),
    theta            = nm(stat$theta),
    fitted           = fitted,
    curves           = curves,
    means            = means,
    pairwise         = pw,
    values           = list(
      x      = alpha_x(Y, metrics),
      groups = if (!is.null(pv)) gd[[pv]],
      name   = if (!is.null(pv)) own(pv),
      along  = if (!is.null(xvar)) list(name = own(xvar), values = gd[[xvar]]) ))
}


# Stand-in names for the variables `vars` whose names are not syntactic
# (make.names() changes them), unique among `taken`: a character vector
# named by the columns' own names, empty when every name is syntactic.
gam_safe_names <- function (vars, taken) {
  vars <- vars[make.names(vars) != vars]
  if (!length(vars)) return (character(0))
  new <- make.unique(c(setdiff(taken, vars), make.names(vars)), sep = '.')
  stats::setNames(new[length(new) - rev(seq_along(vars)) + 1L], vars)
}

# The columns' own names for the stand-ins among `v` (exact matches).
gam_own_names <- function (v, safe) {
  k <- match(v, safe)
  v[!is.na(k)] <- names(safe)[k[!is.na(k)]]
  v
}

# A call with the stand-ins as the columns' own names again.
gam_own_call <- function (e, safe) {
  if (!length(safe)) return (e)
  do.call(substitute, list(e, stats::setNames(lapply(names(safe), as.name), safe)))
}

# mgcv's term labels ("Body.Siteoral", "s(Age..yr.):Body.Sitegut") with the
# stand-ins as the columns' own names, in backticks as alpha_lm()'s labels.
gam_own_labels <- function (x, safe) {
  for (i in order(-nchar(safe)))
    x <- gsub(safe[[i]], paste0('`', names(safe)[[i]], '`'), x, fixed = TRUE)
  x
}



# An environment, child of `env` (the formula's), in which mgcv's smooth
# constructors are found without attaching mgcv.
gam_formula_env <- function (env) {
  if (!is.environment(env)) env <- globalenv()
  e  <- new.env(parent = env)
  ns <- asNamespace('mgcv')
  for (f in c('s', 'te', 'ti', 't2')) assign(f, get(f, envir = ns), envir = e)
  e
}


# The smooth terms (calls of s(), te(), ti(), t2(), with or without
# `mgcv::`) of a formula or its string, deparsed; character(0) for none.
gam_smooth_calls <- function (formula) {
  f <- formula
  if (is.character(f) && length(f) == 1L && !is.na(f))
    f <- tryCatch(str2lang(if (grepl('~', f, fixed = TRUE)) f else paste('~', f)), error = function (e) NULL)
  if (!is.language(f)) return (character(0))
  found <- character(0)
  walk  <- function (e) {
    if (!is.call(e)) return ()
    h <- e[[1L]]
    if (is.call(h) && identical(h[[1L]], as.name('::')) && identical(h[[2L]], as.name('mgcv')))
      h <- h[[3L]]
    if (is.name(h) && as.character(h) %in% c('s', 'te', 'ti', 't2')) {
      found <<- c(found, paste(deparse(e, width.cutoff = 500L), collapse = ' '))
      return ()
    }
    for (a in as.list(e)[-1L]) walk(a)
  }
  walk(f)
  found
}


# A formula (or string) as list(rhs, env): its right-hand side, with
# `mgcv::s()` (and te, ti, t2) read as `s()`.
gam_parse_formula <- function (formula, cols = NULL) {
  env <- globalenv()
  f   <- formula
  if (is.character(f) && length(f) == 1L && !is.na(f)) {
    f <- formula_lang(f, cols)
    if (!is.call(f) || !identical(f[[1]], as.name('~')))
      stop_input(
        '`formula` must be a formula, such as `~ group + s(day)`.',
        backtick_hint(formula, cols), arg = 'formula' )
  }
  else if (inherits(f, 'formula')) {
    if (is.environment(environment(f))) env <- environment(f)
  }
  else stop_input('`formula` must be a formula, such as `~ group + s(day)`.', arg = 'formula')

  rhs <- f[[length(f)]]
  strip <- function (e) {
    if (!is.call(e)) return (e)
    h <- e[[1L]]
    if (is.call(h) && identical(h[[1L]], as.name('::')) && identical(h[[2L]], as.name('mgcv')) &&
        as.character(h[[3L]]) %in% c('s', 'te', 'ti', 't2'))
      e[[1L]] <- h[[3L]]
    for (i in seq_along(e)[-1L]) if (!is.null(e[[i]])) e[[i]] <- strip(e[[i]])
    e
  }
  list(rhs = strip(rhs), env = env)
}


# lme4's random terms of `rhs` as mgcv's random-effect smooths:
# list(rhs, groups (the grouping variables, to be made factors)).
gam_random_terms <- function (rhs) {

  split <- function (e)
    if (is.call(e) && identical(e[[1L]], as.name('+')) && length(e) == 3L)
      c(split(e[[2L]]), split(e[[3L]]))
    else list(e)
  parts <- split(rhs)
  bar   <- vapply(parts, function (e) any(all.names(e) %in% c('|', '||')), logical(1))
  if (!any(bar)) return (list(rhs = rhs, groups = character(0)))
  if (all(bar))
    stop_input('`formula` must have at least one term besides its random effects.', arg = 'formula')

  re <- function (...) as.call(c(list(as.name('s')), list(...), list(bs = 're')))
  groups <- character(0)
  new <- list()
  for (e in parts[bar]) {
    txt <- paste(deparse(e, width.cutoff = 500L), collapse = ' ')
    bad <- function (...) stop_input('Random effects `', txt, '`: ', ..., arg = 'formula')
    if (!is.call(e) || !identical(e[[1L]], as.name('(')) || !is.call(e[[2L]]))
      bad('write them as lme4 does, in parentheses: `(1 | subject)` or `(day || subject)`.')
    inner <- e[[2L]]
    op    <- as.character(inner[[1L]])
    if (!op %in% c('|', '||') || length(inner) != 3L)
      bad('write them as lme4 does, in parentheses: `(1 | subject)` or `(day || subject)`.')
    if (!is.name(inner[[3L]]))
      bad('the grouping must be one column of `data`, such as `subject`.')
    g  <- inner[[3L]]
    tt <- tryCatch(stats::terms(stats::as.formula(call('~', inner[[2L]]))), error = function (e) NULL)
    if (is.null(tt)) bad('its left side must be `1`, or one numeric variable.')
    lab <- attr(tt, 'term.labels')
    int <- attr(tt, 'intercept') == 1L
    if (length(lab) > 1L || (length(lab) == 1L && !identical(make.names(lab), lab)))
      bad('mgcv\'s random effects here are a random intercept, `(1 | ', g, ')`, and random ',
          'slopes of one numeric variable, `(day || ', g, ')`. For a curve per ',
          'level, use a factor smooth, such as `s(day, ', g, ', bs = "fs")`.')
    if (!length(lab)) {
      if (!int) bad('it has neither an intercept nor a slope.')
      new <- c(new, list(re(g)))
    }
    else {
      v <- as.name(lab)
      if (int && op == '|')
        bad('mgcv\'s random effects are independent, so an intercept and a slope ',
            'that are correlated can\'t be fitted. Use `(', lab, ' || ', g, ')` for ',
            'uncorrelated ones, a factor smooth (`s(', lab, ', ', g, ', bs = "fs")`, a ',
            'curve per level), or alpha_lm() with `(', lab, ' | ', g, ')`.')
      if (int) new <- c(new, list(re(g)))
      new <- c(new, list(re(g, v)))
    }
    groups <- c(groups, as.character(g))
  }
  rhs <- Reduce(function (a, b) call('+', a, b), c(parts[!bar], new))
  list(rhs = rhs, groups = unique(groups))
}


# The model's columns as mgcv gets them: categorical variables as factors
# (a factor's own levels, sorted values, FALSE before TRUE; an ordered
# factor stays ordered), with treatment contrasts; the random effects'
# grouping variables as factors.
gam_model_data <- function (d, re_groups) {
  for (v in names(d)) {
    x <- d[[v]]
    if (v %in% re_groups && !is.factor(x)) x <- as.character(x)
    if (is.factor(x)) {
      x <- droplevels(x)
    }
    else if (is.logical(x)) {
      x <- factor(x, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% x])
    }
    else if (is.character(x)) {
      x <- factor(x, levels = sort(unique(x), method = 'radix'))
    }
    else if (is.numeric(x)) {
      if (!all(is.finite(x)))
        stop_input('Infinite values in `data` column ', name_list(v), arg = 'data', columns = v)
      d[[v]] <- as.double(x)
      next
    }
    else {
      stop_input('`data` column ', name_list(v), ' must be numeric or categorical.', arg = 'data', columns = v)
    }
    if (nlevels(x) < 2L && !v %in% re_groups)
      stop_input('A categorical variable in `formula` has a single value: ', name_list(v), arg = 'formula')
    stats::contrasts(x) <- 'contr.treatment'
    d[[v]] <- x
  }
  d
}


# A metric's rows of gam_model_data()'s columns, without the levels that
# none of them has.
gam_model_levels <- function (d) {
  for (v in names(d)) {
    x <- d[[v]]
    if (!is.factor(x) || all(levels(x) %in% x)) next
    x <- droplevels(x)
    if (nlevels(x) > 1L) stats::contrasts(x) <- 'contr.treatment'
    d[[v]] <- x
  }
  d
}


# The formula `fml` without the parametric terms of the factors `one`, which
# have one level left (R makes no contrasts of one): each such term is
# then the intercept, or the term without them (`g:day` is `day`), which
# must be in the model too. A smooth may be `by` them, or a factor smooth
# of them, but not a random effect of one level. `specs` are the
# smooths' (mgcv's interpret.gam()). NULL for a model that this doesn't
# give.
gam_without <- function (fml, one, specs) {
  if (!length(one)) return (fml)
  tt <- stats::terms(fml)
  if (attr(tt, 'intercept') != 1L) return (NULL)
  for (s in specs)
    if (any(s$term %in% one) && !inherits(s, 'fs.smooth.spec')) return (NULL)

  f    <- attr(tt, 'factors') > 0
  vars <- lapply(rownames(f), function (v) all.vars(str2lang(v)))
  hit  <- vapply(vars, function (v) length(v) > 0L && all(v %in% one), logical(1))
  sets <- lapply(seq_len(ncol(f)), function (j) which(f[, j]))
  drop <- vapply(sets, function (s) any(hit[s]), logical(1))
  for (s in sets[drop]) {
    rest <- s[!hit[s]]
    if (length(rest) && !any(vapply(sets, function (o) identical(unname(o), unname(rest)), logical(1)))) return (NULL)
  }

  parts <- lapply(attr(tt, 'term.labels')[!drop], str2lang)
  off   <- attr(tt, 'offset')
  if (length(off)) parts <- c(parts, as.list(attr(tt, 'variables'))[off + 1L])
  rhs   <- if (length(parts)) Reduce(function (a, b) call('+', a, b), parts) else 1
  stats::as.formula(call('~', fml[[2L]], rhs), env = environment(fml))
}


# The rows of `nan` (gam_nan_tables()'s) with those of `tab` in their
# places, matched by column `key`.
gam_fill <- function (tab, nan, key) {
  if (is.null(nan) || is.null(tab)) return (nan)
  i <- match(nan[[key]], tab[[key]])
  nan[!is.na(i), names(tab)] <- tab[i[!is.na(i)], ]
  nan
}


# The family's name, checked.
GAM_FAMILIES <- c('gaussian', 'gamma', 'beta', 'poisson', 'nb')
gam_family_name <- function (family) {
  if (!is.character(family) || length(family) != 1L || is.na(family) || !family %in% GAM_FAMILIES)
    stop_input(
      '`family` must be ', paste0("'", GAM_FAMILIES, "'", collapse = ', '), '.',
      arg = 'family' )
  family
}

# mgcv's (or stats') family object for a name.
gam_family <- function (family) {
  switch(family,
    gaussian = stats::gaussian(),
    gamma    = stats::Gamma(link = 'log'),
    beta     = mgcv::betar(link = 'logit'),
    poisson  = stats::poisson(),
    nb       = mgcv::nb() )
}

# `method`, checked against the family.
gam_method <- function (method, family) {
  ok <- c('REML', 'ML', 'GCV.Cp')
  if (!is.character(method) || length(method) != 1L || is.na(method) || !method %in% ok)
    stop_input("`method` must be 'REML', 'ML', or 'GCV.Cp'.", arg = 'method')
  if (method == 'GCV.Cp' && family %in% c('beta', 'nb'))
    stop_input(
      "`family = '", family, "'` estimates its ", if (family == 'nb') 'theta' else 'precision',
      " by REML or ML: use `method = 'REML'` or 'ML' (mgcv would fit it by REML).", arg = 'method' )
  method
}

# A metric's values, checked against the family's range.
gam_family_check <- function (y, family, metric) {
  bad <- switch(family,
    gaussian = NULL,
    gamma    = if (any(y <= 0)) 'must be above 0 for `family = \'gamma\'`',
    beta     = if (any(y < 0 | y > 1)) 'must be between 0 and 1 for `family = \'beta\'`',
    poisson  = ,
    nb       = if (any(y < 0 | y != round(y)))
                 paste0('must be whole numbers of 0 or more (counts) for `family = \'', family,
                        '\'`; for averaged or standardized richness, use \'gaussian\' or \'gamma\'') )
  if (!is.null(bad))
    stop_input('Metric "', metric, '": its values ', bad, '.', arg = 'family')
  invisible(TRUE)
}


# mgcv::gam() for one metric, its errors and warnings prefixed with the
# metric. With `fit = FALSE`, mgcv's model setup only (its coefficients'
# and smooths' names).
gam_call <- function (metric, fml, fam, data, method, select, gamma, fit = TRUE) {
  pre <- paste0('Metric "', metric, '": mgcv::gam(): ')
  withCallingHandlers(
    tryCatch(
      mgcv::gam(fml, family = fam, data = data, method = method, select = select, gamma = gamma, fit = fit),
      error = function (e) stop_input(pre, conditionMessage(e), arg = 'formula') ),
    warning = function (w) {
      warning(pre, conditionMessage(w), call. = FALSE)
      invokeRestart('muffleWarning')
    } )
}


# summary.gam()'s parametric table, as alpha_lm(by = 'onedf')'s rows.
gam_coef_table <- function (metric, sm, conf_level) {
  pt <- sm$p.table
  z  <- !'t value' %in% colnames(pt)
  a  <- (1 - conf_level) / 2
  est <- unname(pt[, 1]); se <- unname(pt[, 2])
  q   <- if (z) stats::qnorm(1 - a) else stats::qt(1 - a, sm$residual.df)
  out <- data.frame(metric = rep(metric, nrow(pt)), covariate = rownames(pt),
                    estimate = est, se = se, stringsAsFactors = FALSE)
  if (z) out$z <- unname(pt[, 3])
  else {
    out$t   <- unname(pt[, 3])
    out$dof <- rep(as.double(sm$residual.df), nrow(pt))
  }
  out$ci_lower <- est - q * se
  out$ci_upper <- est + q * se
  out$p_value  <- unname(pt[, 4])
  out
}


# The tables of a metric that wasn't fitted: NaN, with the coefficients
# and smooths mgcv's setup (`G`) names; t and F for the families whose
# scale is estimated, as summary.gam()'s.
gam_nan_tables <- function (metric, G, family) {
  est  <- family %in% c('gaussian', 'gamma')
  cf   <- G$term.names[seq_len(G$nsdf)]
  nan  <- function (k) rep(NaN, k)
  coef <- data.frame(metric = rep(metric, length(cf)), covariate = cf,
                     estimate = nan(length(cf)), se = nan(length(cf)), stringsAsFactors = FALSE)
  if (est) { coef$t <- nan(length(cf)); coef$dof <- nan(length(cf)) }
  else     coef$z <- nan(length(cf))
  coef$ci_lower <- coef$ci_upper <- coef$p_value <- nan(length(cf))
  coef <- coef[c(setdiff(names(coef), c('ci_lower', 'ci_upper', 'p_value')), 'ci_lower', 'ci_upper', 'p_value')]
  lab  <- vapply(G$smooth, `[[`, '', 'label')
  sm   <- if (length(lab)) {
            out <- data.frame(metric = rep(metric, length(lab)), term = lab, edf = nan(length(lab)),
                              ref_df = nan(length(lab)), stringsAsFactors = FALSE)
            out[[if (est) 'f' else 'chisq']] <- nan(length(lab))
            out$p_value <- nan(length(lab))
            out
          }
  list(coef = coef, smooths = sm)
}


# summary.gam()'s smooth table, or NULL.
gam_smooth_table <- function (metric, sm) {
  st <- sm$s.table
  if (is.null(st) || !nrow(st)) return (NULL)
  out <- data.frame(metric = rep(metric, nrow(st)), term = rownames(st),
                    edf = unname(st[, 1]), ref_df = unname(st[, 2]), stringsAsFactors = FALSE)
  out[[if (colnames(st)[[3]] == 'F') 'f' else 'chisq']] <- unname(st[, 3])
  out$p_value <- unname(st[, 4])
  out
}


# The first parametric term of `rhs`, if it is a variable of `d`.
gam_first_term <- function (rhs, d) {
  parts <- attr(stats::terms(stats::as.formula(call('~', rhs)), specials = c('s', 'te', 'ti', 't2')), 'term.labels')
  parts <- parts[!grepl('^(s|te|ti|t2)\\(', parts)]
  if (length(parts) && parts[[1]] %in% names(d)) parts[[1]]
}


# The variable the curves are along: `at`'s (its first, for a list), else
# the first numeric variable of the first smooth that isn't a random
# effect, else the formula's first numeric variable; NULL for none.
gam_curve_var <- function (at, specs, rhs, d, isnum, pv) {
  if (is.list(at)) {
    v <- names(at)[names(at) %in% names(d)]
    v <- v[isnum[v]]
    if (length(v)) return (v[[1]])
  }
  for (s in specs) {
    if (inherits(s, 're.smooth.spec')) next
    v <- s$term[s$term %in% names(d)]
    v <- v[isnum[v]]
    if (length(v)) return (v[[1]])
  }
  v <- all.vars(rhs)
  v <- v[v %in% names(d)]
  v <- v[isnum[v]]
  if (length(v)) v[[1]]
}


# Factors that enter only random effects and factor smooths (left out of
# the curves): held at one level, not averaged over.
gam_hidden_factors <- function (specs, rhs, d, isnum, pv) {
  hid <- character(0); seen <- character(0)
  for (s in specs) {
    v <- c(s$term, if (!identical(s$by, 'NA')) s$by)
    v <- v[v %in% names(d)]
    if (inherits(s, 're.smooth.spec') || inherits(s, 'fs.smooth.spec')) hid <- c(hid, v[!isnum[v]])
    else seen <- c(seen, v)
  }
  pt <- attr(stats::terms(stats::as.formula(call('~', rhs)), specials = c('s', 'te', 'ti', 't2')), 'term.labels')
  pt <- pt[!grepl('^(s|te|ti|t2)\\(', pt)]
  seen <- c(seen, unlist(lapply(pt, function (p) all.vars(str2lang(p)))))
  setdiff(unique(hid), c(seen, pv))
}


# The points of `means` and `pairwise`: a data frame of the variables `at`
# sets (no columns for one point), or NULL when neither is asked for.
gam_at_points <- function (at, pairwise, xvar, d, isnum, pv) {
  if (is.null(at) && !pairwise) return (NULL)
  if (is.null(at)) {
    if (is.null(xvar)) return (data.frame(row.names = 1L))
    g <- data.frame(stats::median(d[[xvar]]))
    names(g) <- xvar
    return (g)
  }
  if (!is.list(at)) {
    if (is.null(xvar))
      stop_input('`at` gives positions along a numeric variable, but `formula` has none.', arg = 'at')
    at <- stats::setNames(list(at), xvar)
  }
  bad <- setdiff(names(at), names(d))
  if (length(bad))
    stop_input('`at` must name variables of `formula`; ', name_list(bad), ' is not one.', arg = 'at')
  if (!is.null(pv) && pv %in% names(at) && !isnum[[pv]])
    stop_input('`at` can\'t fix `', pv, '`, the term of interest: its levels are the ones compared.', arg = 'at')
  vals <- list()
  for (v in names(at)) {
    a <- at[[v]]
    if (isnum[[v]]) {
      if (!is.numeric(a) || !all(is.finite(a)))
        stop_input('`at$', v, '` must be numbers, as `', v, '` is numeric.', arg = 'at')
      vals[[v]] <- as.double(unique(a))
    }
    else {
      lv  <- levels(d[[v]])
      a   <- unique(as.character(a))
      bad <- setdiff(a, lv)
      if (length(bad))
        stop_input('`at$', v, '` must be levels of `', v, '` (', name_list(lv), '); ', name_list(bad), ' is not.', arg = 'at')
      vals[[v]] <- a
    }
  }
  own <- c('metric', 'group', 'group1', 'group2', 'estimate', 'se', 'z', 'ci_lower',
           'ci_upper', 'link', 'se_link', 'p_value', 'p_adjusted')
  if (length(hit <- intersect(names(vals), own)))
    stop_input(
      'A variable `at` sets is named ', name_list(hit), ', a column name of ',
      'the result: rename that column of `data`.', arg = 'at' )
  expand.grid(vals, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}


#------------------------------------------------------------------------------
# The model's values at the points of `grid` (a data frame of variables it
# sets), for each level of the term of interest `pv` when it is
# categorical: rows of mgcv's linear predictor matrix, averaged over the
# levels of the other categorical variables, other numeric variables at
# their mean over all the samples (`d`), random effects and factor smooths
# left out. With `pairs`, the differences of each pair of levels.
#
# Returns list(means, pairs).
#------------------------------------------------------------------------------
gam_predict <- function (metric, fit, dj, d, grid, pv, pcat, hide, isnum, conf_level, pairs = FALSE) {

  vars <- names(d)
  ng   <- max(1L, nrow(grid))
  lev  <- if (pcat) levels(d[[pv]]) else NULL
  have <- if (pcat) lev %in% as.character(dj[[pv]]) else TRUE
  K    <- if (pcat) length(lev) else 1L
  avg  <- setdiff(vars[!isnum], c(names(grid), if (pcat) pv, hide))
  avl  <- lapply(stats::setNames(avg, avg), function (v) levels(droplevels(dj[[v]])))

  cb <- expand.grid(
    c(list(.g = seq_len(ng), .k = which(have)), avl),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE )
  nd <- data.frame(row.names = seq_len(nrow(cb)))
  for (v in vars) {
    x <- d[[v]]
    nd[[v]] <- if (v %in% names(grid)) {
                 if (isnum[[v]]) grid[[v]][cb$.g] else factor(grid[[v]][cb$.g], levels = levels(x))
               }
               else if (pcat && v == pv) factor(lev[cb$.k], levels = levels(x))
               else if (v %in% avg)      factor(cb[[v]], levels = levels(x))
               else if (isnum[[v]])      rep(mean(x), nrow(cb))
               else                      factor(rep(levels(droplevels(dj[[v]]))[[1]], nrow(cb)), levels = levels(x))
  }
  for (v in vars) if (is.factor(d[[v]]) && is.ordered(d[[v]])) nd[[v]] <- factor(nd[[v]], levels = levels(d[[v]]), ordered = TRUE)

  X <- mgcv::predict.gam(fit, newdata = nd, type = 'lpmatrix')
  for (s in fit$smooth)
    if (inherits(s, 'random.effect') || inherits(s, 'fs.interaction'))
      X[, s$first.para:s$last.para] <- 0
  key <- (cb$.g - 1L) * K + cb$.k
  R   <- rowsum(X, key, reorder = TRUE) / as.vector(table(key))
  attributes(R) <- list(dim = dim(R))
  rows <- sort(unique(key))

  b  <- stats::coef(fit)
  V  <- stats::vcov(fit)
  q  <- stats::qnorm(1 - (1 - conf_level) / 2)
  li <- fit$family$linkinv

  gcols <- function (g, k) if (length(grid)) lapply(grid[rep(g, k), , drop = FALSE], function (v) v)

  parts <- list()
  for (g in seq_len(ng)) {
    eta <- rep(NaN, K); se <- rep(NaN, K)
    for (k in seq_len(K)) {
      r <- match((g - 1L) * K + k, rows)
      if (is.na(r)) next
      eta[[k]] <- sum(R[r, ] * b)
      se[[k]]  <- sqrt(max(0, drop(R[r, , drop = FALSE] %*% V %*% R[r, ])))
    }
    parts[[g]] <- data.frame(
      c(list(metric = rep(metric, K)), gcols(g, K),
        if (pcat) list(group = lev),
        list(estimate = li(eta), ci_lower = li(eta - q * se), ci_upper = li(eta + q * se),
             link = eta, se_link = se)),
      stringsAsFactors = FALSE, check.names = FALSE )
  }
  means <- do.call(rbind, parts)

  pw <- NULL
  if (pairs && K > 1L) {
    combos <- utils::combn(K, 2L)
    parts  <- list()
    for (g in seq_len(ng)) {
      est <- se <- rep(NaN, ncol(combos))
      for (cc in seq_len(ncol(combos))) {
        ra <- match((g - 1L) * K + combos[1, cc], rows)
        rb <- match((g - 1L) * K + combos[2, cc], rows)
        if (is.na(ra) || is.na(rb)) next
        l <- R[ra, ] - R[rb, ]
        est[[cc]] <- sum(l * b)
        se[[cc]]  <- sqrt(max(0, drop(l %*% V %*% l)))
      }
      zv <- est / se
      parts[[g]] <- data.frame(
        c(list(metric = rep(metric, ncol(combos))), gcols(g, ncol(combos)),
          list(group1 = lev[combos[1, ]], group2 = lev[combos[2, ]],
               estimate = est, se = se, z = zv,
               ci_lower = est - q * se, ci_upper = est + q * se,
               p_value = 2 * stats::pnorm(-abs(zv)))),
        stringsAsFactors = FALSE, check.names = FALSE )
    }
    pw <- do.call(rbind, parts)
  }
  rownames(means) <- NULL
  list(means = means, pairs = pw)
}



#------------------------------------------------------------------------------
# Plots (see ?alpha_gam_plots): the curves here; the box, forest and scatter
# plots are alpha_test()'s (R/plot_alpha.r).
#------------------------------------------------------------------------------
plot_mieco_alpha_gam <- function (x, metric = NULL, type = c('curve', 'box', 'forest', 'scatter'), p_max = 0.05, letters = FALSE, ...) {
  if (missing(type)) type <- NULL
  p_max <- check_limits(p_max, 'p_max', 'plot_mieco_alpha_gam')
  if (!isTRUE(letters) && !isFALSE(letters)) stop_input('`letters` must be TRUE or FALSE.', arg = 'letters')
  alpha_plot(x, metric, type, p_max = p_max, letters = letters, ...)
}


# One metric's curves: the samples' values as points, each group's curve
# and its band.
alpha_gam_plot_curve <- function (x, mname, y, title, label, stats, ...) {

  vals  <- attr(x, 'values', exact = TRUE)
  along <- vals$along
  cv    <- attr(x, 'curves', exact = TRUE)
  cv    <- cv[cv$metric == mname, , drop = FALSE]
  xv    <- along$values
  ok    <- !is.na(y)
  g     <- vals$groups
  grp   <- 'group' %in% names(cv)
  lev   <- if (grp) panel_keys(unique(cv$group)) else NULL
  k     <- if (grp) length(lev) else 1L

  args <- list(...)
  cols <- if (!is.null(args$col)) rep_len(args$col, k) else if (grp) plot_palette(k) else PLOT_MUTED
  args$col <- NULL
  pcol <- if (grp && !is.null(g)) grDevices::adjustcolor(cols[match(as.character(g[ok]), lev)], alpha.f = 0.6)
          else grDevices::adjustcolor('black', alpha.f = 0.45)

  conf <- attr(x, 'conf_level', exact = TRUE)
  term <- attr(x, 'term', exact = TRUE)
  cap  <- sprintf('Bands: %g%% confidence intervals', 100 * conf)
  if (!is.null(attr(x, 'formula', exact = TRUE)) &&
      any(grepl('bs = "(re|fs)"', deparse(attr(x, 'formula', exact = TRUE)))))
    cap <- paste0(cap, '; random effects left out')

  yr <- range(c(y[ok], cv$ci_lower, cv$ci_upper), finite = TRUE)
  plot_do(
    graphics::plot.default, c(list(xv[ok], y[ok]), args),
    list(type = 'n', ylim = yr, main = title, sub = stats, caption = cap,
         xlab = along$name, ylab = label, las = 1),
    legend = if (grp) plot_legend_spec('right', lev, col = cols, lty = 1, lwd = 2, title = term) )

  for (i in seq_len(k)) {
    r <- if (grp) which(cv$group == lev[[i]]) else seq_len(nrow(cv))
    r <- r[is.finite(cv$estimate[r])]
    if (length(r) < 2L) next
    xs <- cv[[along$name]][r]
    graphics::polygon(
      c(xs, rev(xs)), c(cv$ci_lower[r], rev(cv$ci_upper[r])),
      col = grDevices::adjustcolor(cols[[i]], alpha.f = 0.2), border = NA )
  }
  graphics::points(xv[ok], y[ok], pch = 16, cex = 0.6, col = pcol)
  for (i in seq_len(k)) {
    r <- if (grp) which(cv$group == lev[[i]]) else seq_len(nrow(cv))
    r <- r[is.finite(cv$estimate[r])]
    if (length(r) < 2L) next
    graphics::lines(cv[[along$name]][r], cv$estimate[r], col = cols[[i]], lwd = 2)
  }
  invisible(x)
}

