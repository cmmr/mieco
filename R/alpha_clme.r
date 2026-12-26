# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Order-Restricted Trend Tests of Alpha Diversity (CLME)
#'
#' Tests whether the means of ordered groups (doses, stages, exposure
#' groups) follow a pattern: rise, fall, peak at one level, or all lie at
#' or above a control. The means are estimated under the pattern's
#' inequality constraints, with covariates and an optional random
#' intercept, and the p-value comes from a residual bootstrap: the
#' constrained linear mixed effects model (CLME) of Farnan, Ivanova &
#' Peddada (2014), the method of the R package CLME (Jelsema & Peddada
#' 2016), for each metric (column) of `x` (see "Differences from CLME").
#'
#' @inheritParams alpha_wilcoxon
#'
#' @param formula  The model: a one-sided formula over the columns of `data`, such as
#'        `~ dose + age`, or the same as a string. It holds the ordered term
#'        (`term`) as a main effect, in no interaction, and any covariates
#'        (factors coded with treatment contrasts, numeric variables, natural
#'        splines, interactions among covariates), and at most one random
#'        intercept, such as `(1 | subject)`, for repeated measures of the
#'        same subjects. See [mieco_formula] for what a formula may hold.
#'        `NULL` (the default) is `~ groups`.
#'
#' @param groups  One ordered variable, as the whole model `~ groups`: the
#'        name of a column of `data`, or a vector with one value per sample.
#'        A factor is tested in the order of its levels (ordered or not); a
#'        numeric variable in the order of its sorted values, each of them a
#'        group: more than 10 are probably not meant as groups, and slow, so
#'        a warning says so before the bootstrap. Character and
#'        logical values have no order, and are an error. Not with
#'        `formula`.
#'
#' @param term  With `formula`: the name of its ordered variable, as
#'        `groups` describes it, such as `'dose'` in `~ dose + age`. `NULL`
#'        (the default): the formula's first term, when it is a variable.
#'
#' @param patterns  The patterns of the levels' means to test, as names,
#'        each against the null hypothesis that all the means are equal:
#'        `'increasing'` and `'decreasing'` (monotone), `'umbrella'` (rises
#'        to a peak at a node, then falls), `'valley'` (falls to a node,
#'        then rises), `'tree'` (every level at least the node, such as
#'        treatments against a control) and `'tree_decreasing'` (every level
#'        at most the node). Or constraint matrices, a column per level in
#'        their order and a row per constraint, each row a 1 for the level
#'        constrained to be larger and a -1 for the smaller (the rest 0), or
#'        a named list of names and matrices. With several patterns (and
#'        nodes), the one with the largest statistic is tested, and each
#'        bootstrap sample takes its own largest, as CLME does (see
#'        "Several patterns"). Default: `c('increasing', 'decreasing')`.
#'
#' @param nodes  The nodes of `'umbrella'`, `'valley'`, `'tree'` and
#'        `'tree_decreasing'`: levels of the term, by name or number (the
#'        umbrella's peak, the valley's lowest level, the tree's root).
#'        Several nodes are several patterns. `NULL` (the default): every
#'        level between the first and the last for umbrellas and valleys
#'        (an unknown peak), the first level for trees.
#'
#' @param statistic  The global statistic: `'williams'` (the default),
#'        Williams' type, the largest constrained difference over its
#'        standard error, or `'lrt'`, CLME's own default, its
#'        likelihood-ratio-type statistic, which is there to reproduce CLME
#'        analyses: it does not hold its false positive rate (see "Which
#'        statistic"). The individual tests of the constraints are always
#'        of Williams' type.
#'
#' @param var_equal  `FALSE` gives each level of the term a residual
#'        variance of its own (CLME's `gfix` set to the term), as Welch's
#'        t-test does for two groups; each level then needs at least two
#'        samples. Default: `TRUE`, one residual variance.
#'
#' @param n_bootstraps  How many bootstrap samples (resamples with
#'        replacement of the residuals, and of the random effects) give the
#'        p-values: a whole number from 1 to 1e5. Default: `1000`, CLME's.
#'        A p-value near 0.05 has a Monte Carlo error of about 0.007 with
#'        1,000 samples: use 10,000 to report one.
#'
#' @param p_adjust  How to adjust the individual tests' p-values, over
#'        each metric's constraints: any method of [stats::p.adjust()]
#'        (`'holm'`, the default; `'BH'`; `'none'`; ...). The global test's
#'        p-value is not adjusted, unless over the levels of a `split`.
#'
#' @param conf_level  The confidence level of the levels' intervals in
#'        the `means` attribute. Strictly between 0 and 1. Default: `0.95`.
#'
#' @param seed  The random seed of the bootstrap: the same seed gives the
#'        same p-values, for any `cpus`. R's own random numbers are not used
#'        or changed. Default: `0`.
#'
#' @inheritSection mieco_split Splitting
#'
#' @param cpus  How many threads to use: the bootstrap samples are spread
#'        over them. Results are identical for any number. Default: all
#'        available CPU cores ([n_cpus()]).
#'
#' @return A data frame with a row per metric (in the order of `x`'s
#'   columns): `metric`, `pattern` (the pattern tested: the one with the
#'   largest statistic, such as `"decreasing"` or `"umbrella (G3)"`), `w`
#'   or `lrt` (the global statistic, by `statistic`) and `p_value` (the share
#'   of bootstrap samples whose statistic is at least as large; 0 means below
#'   1 / `n_bootstraps`, see "P-values of 0"). It is a
#'   mieco result (see [mieco]) of kinds `c("alpha_clme", "alpha_test")`
#'   (see [mieco_kinds]), whose plot is [plot_box()] ([alpha_clme_plots]).
#'   A metric that can't be fitted (a level without values, a single value)
#'   has `NaN` results, with a warning.
#'
#'   `as.data.frame(x, part = )` gives the global tests (`"tests"`, the
#'   default), or the `"means"`, `"constraints"` or `"coef"` table below. The
#'   tests' and constraints' tables have a last column more,
#'   `p_value_bound` (see "P-values of 0"), and the constraints' also
#'   `p_adjusted_bound`.
#'
#'   Attributes: `method` (`"alpha_clme"`), `n_samples`, `formula` (the
#'   model, random intercept included), `term`, `statistic`, `patterns` (a
#'   named list of the constraint matrices of every pattern tried, a column
#'   per level), `n_bootstraps`, `p_value_bound` (1 / `n_bootstraps`),
#'   `seed`, `p_adjust`, `conf_level`, `var_equal` (when `FALSE`), and:
#'
#'   * `means`: a row per metric and level: `metric`, `group` (the level),
#'     `estimate` (the constrained mean, \eqn{\tilde\theta}), `unconstrained`
#'     (the unconstrained estimate, \eqn{\hat\theta}), `null` (the estimate
#'     under the null hypothesis: one mean for every level), `se` (the
#'     unconstrained estimate's standard error), and `ci_lower`, `ci_upper`
#'     (`estimate` plus or minus the normal quantile times `se`, as CLME's
#'     `confint()`). With covariates, the means are the levels' intercepts at
#'     covariates of zero (reference levels for factors), as in CLME.
#'   * `constraints`: the tested pattern's constraints, a row per metric and
#'     constraint: `metric`, `contrast` (`"G2 - G1"`: the level constrained
#'     to be larger, minus the smaller), `estimate` (the constrained
#'     difference, 0 where the levels were pooled), `w` (Williams-type
#'     statistic), `p_value` (bootstrap, unadjusted, as CLME's) and
#'     `p_adjusted` (by `p_adjust`, over the metric's constraints).
#'   * `coef` (with covariates): `metric`, `covariate` (the model matrix's
#'     column), `estimate` (in the constrained fit) and `se`.
#'   * Per metric, named by metric: `n` (samples), `resid_var` (the
#'     residual variance; with `var_equal = FALSE` a matrix, metrics by
#'     levels), `random_var` (with a random intercept: its variance) and
#'     `n_iters` (the iterations of the tested pattern's fit). `random`
#'     names the random intercept's variable.
#'   * `values`: the values tested, the term's values, and (`offset`, with
#'     covariates) what to add to each metric's means to have them at the
#'     covariates' averages, for [plot()][alpha_clme_plots].
#'
#' @details
#' **Which test.** The common "test for trend" across ordered groups gives
#' each group a score (1, 2, 3, ...) and tests the slope of a linear model
#' (`alpha_lm()` with the score as a numeric term): it asks whether the
#' means lie on a straight line's slope. `alpha_clme()` asks whether they
#' are ordered, in any shape: a flat stretch then a jump is a strong
#' increasing order and a weak linear trend. The test is one-sided: a
#' decrease is not evidence of an increase. Give both directions (the
#' default) unless the direction was fixed in advance. Slopes along a
#' numeric variable, such as days, are [alpha_lm()]'s `trend`; Jonckheere's
#' rank test is not in mieco.
#'
#' **The model.** For each metric, \eqn{y = X_1\theta_1 + X_2\theta_2 + U\xi
#' + \epsilon}: \eqn{X_1} a column per level of the term (no intercept, so
#' \eqn{\theta_1} are the levels' means given the covariates), \eqn{X_2} the
#' covariates, \eqn{U} the random intercept's subjects, with \eqn{\xi \sim
#' (0, \tau^2 I)}, and \eqn{\epsilon \sim (0, \Sigma)}, \eqn{\Sigma}
#' diagonal with one variance, or one per level (`var_equal = FALSE`). A
#' pattern is a set of constraints \eqn{\theta_{1b} \ge \theta_{1a}}; the
#' null hypothesis is \eqn{\theta_{11} = \dots = \theta_{1K}}.
#'
#' **The estimator** of Farnan et al. (2014, Algorithm A.1) starts from the
#' ordinary least squares fit, then in turn updates the residual variances,
#' the coefficients and \eqn{\tau^2}, and projects \eqn{\theta_1} onto the
#' pattern, which pools levels that violate it into their weighted mean
#' (Robertson, Wright & Dykstra 1988). `alpha_clme()` gives the point where
#' these updates no longer change anything:
#'
#' * *Without a random intercept*, the least-squares fit among those that
#'   satisfy the pattern, with residual variance \eqn{RSS / n}. With
#'   `var_equal = FALSE`, each level's variance is its own \eqn{RSS_j /
#'   n_j}, and the fit is weighted by their inverses (Hoferkamp & Peddada
#'   2002).
#' * *With a random intercept*, \eqn{\tau^2} and the residual variances have
#'   the largest likelihood given the coefficients (\eqn{\tau^2} can be 0),
#'   and the projection weighs the levels by the diagonal of
#'   \eqn{X_1'\Psi^{-1}X_1}, \eqn{\Psi = \tau^2UU' + \Sigma}. Where the
#'   means already satisfy the pattern, this is the maximum likelihood fit
#'   of the linear mixed model.
#' * *With both a random intercept and `var_equal = FALSE`*, that projection
#'   is not sound: its updates may never settle. There the coefficients are
#'   the paper's alternative (its equation A5), the generalised least
#'   squares fit among those that satisfy the pattern, which is the same
#'   where no levels are pooled.
#'
#' The covariance of \eqn{\hat\theta} is \eqn{(X'\Psi^{-1}X)^{-1}}, and the
#' null estimate puts every level at the weighted mean of
#' \eqn{\tilde\theta_1} (weights: the diagonal of
#' \eqn{X_1'\Psi^{-1}X_1}), the covariates as fitted.
#'
#' **Statistics.** Williams' type (`'williams'`; Williams 1971, 1977) is
#' the largest of \eqn{(\tilde\theta_b - \tilde\theta_a) /
#' \sqrt{\widehat{\mathrm{Var}}(\hat\theta_b - \hat\theta_a)}} over the
#' pattern's widest contrasts: last minus first level for a monotone order,
#' the node against each end for an umbrella or valley, every level against
#' the root for a tree, every row for a matrix. Each constraint has the same
#' ratio as its individual statistic. CLME's likelihood-ratio type
#' (`'lrt'`) is \eqn{T = 2 (\tilde\theta - \tilde\theta_0)'
#' \widehat{\mathrm{Cov}}(\hat\theta) (\tilde\theta - \tilde\theta_0)}. It
#' multiplies by the covariance, not by its inverse, so it is not a
#' likelihood ratio and has no scale: it grows with the fourth power of the
#' values' units, and weighs imprecise means more, and statistics of
#' different metrics are not comparable.
#'
#' **Which statistic.** `'williams'` is the default because it holds its
#' false positive rate. `'lrt'`, CLME's default and the statistic of most
#' published CLME analyses, is for reproducing those: its rate is not the
#' one asked for: having no scale, its distribution depends on the
#' variances, which the bootstrap can only estimate. In data without any
#' difference (four groups of equal size, normal values, both directions
#' tested, 2,000 data sets), p <= 0.05 came out this often (it should be
#' 5%):
#'
#' | Samples | `'lrt'` | `'williams'` | `'lrt'`, random intercept | `'williams'`, random intercept |
#' | ---: | ---: | ---: | ---: | ---: |
#' | 24 | 19% | 5% | 3% | 5% |
#' | 48 | 10% | 5% | 0.6% | 5% |
#' | 96 | 8% | 6% | 0.1% | 5% |
#' | 192 | 6% | 5% | 0.1% | 6% |
#'
#' (The random intercept has the residual's variance, and four samples per
#' subject.)
#'
#' The individual tests are one-sided tests of the pattern that fits best,
#' so with both directions in `patterns` each has twice its nominal false
#' positive rate; with one direction fixed in advance, they hold it. Read
#' them only after a significant global test.
#'
#' **The bootstrap** (Farnan et al. 2014, Algorithm A.2; Jelsema & Peddada
#' 2016, section 3.2): the residuals of the unconstrained generalised least
#' squares fit at \eqn{\tau^2} (MINQUE) and the residual variances of the
#' least-squares fit, and its predicted random effects, are each divided by
#' their standard deviation (the residuals within their variance group),
#' resampled with replacement, rescaled, and added to \eqn{X\tilde\theta_0}:
#' samples under the null hypothesis. Each is refitted, every pattern, and
#' the p-value is the share of samples whose statistic is at least the
#' observed one (to a relative 1e-9): there is no "+1", as in CLME, so a
#' p-value can be 0, meaning below 1 / `n_bootstraps`. The individual tests
#' compare each constraint's statistic with the same samples'. Each metric
#' and sample has its own stream of random numbers (PCG), so results don't
#' depend on `cpus`.
#'
#' **P-values of 0.** A p-value of 0 says that no bootstrap sample's
#' statistic reached the observed one, not that the probability is 0: report
#' it as below 1 / `n_bootstraps` (p < 0.001 with 1,000 samples), or run more
#' samples. The number is kept as CLME gives it (mieco's permutation tests
#' add 1 to both counts instead, so theirs are never 0). [print()] and the
#' plot's subtitle show the bound (`<0.001`), and so does the adjusted
#' p-value of such a constraint, whose bound is the adjusted p-value it
#' would have at 1 / `n_bootstraps`; the plot's line is solid only where that
#' bound is 0.05 or less. For other uses, the bound is the attribute
#' `p_value_bound`, and a column of the tables of `as.data.frame()`.
#'
#' **Several patterns.** With several patterns (or an umbrella of unknown
#' peak, every inner level a pattern), each is fitted and the largest
#' statistic is the tested pattern (the first of equal ones); every
#' bootstrap sample takes its own largest over all of them (Jelsema &
#' Peddada 2016, section 3.1), which pays for the search. The individual
#' tests are those of the tested pattern's constraints. To reproduce CLME's
#' search without constraints, give `patterns = c('increasing',
#' 'decreasing', 'umbrella', 'valley')`.
#'
#' **Pooled levels: p = 1.** When the data contradict the pattern
#' everywhere, every level is pooled into one mean, the constrained
#' estimate is the null estimate and the statistic is exactly 0, whose
#' p-value is 1. CLME computes a statistic of rounding noise there (1e-29),
#' and its p-value counts the bootstrap samples whose noise exceeds it:
#' about 0.8 for the richness of the case study of Lin et al. (2024).
#'
#' **Differences from CLME** (version 2.0-13).
#'
#' * **The fits are run to convergence.** CLME's stopping rule averages the
#'   coefficients' relative changes, dividing each by the previous value
#'   *with its sign*, so a negative coefficient can stop the iteration
#'   early, even after one step, wherever it then is; and its tolerance is
#'   1e-4 otherwise. `alpha_clme()` does not reproduce this. The means
#'   usually differ from CLME's by less than 0.001 of a residual standard
#'   deviation, and by up to 0.08 in simulated data of 40 samples. Run to
#'   convergence (`em.eps = -1e10` and a large `em.iter`), CLME gives the
#'   same estimates, statistics and standard errors, with or without a
#'   random intercept (but for a random intercept with `var_equal = FALSE`
#'   where levels are pooled: see "The estimator").
#' * The default statistic is `'williams'` (`tsf = w.stat` in CLME), not
#'   `'lrt'`.
#' * p = 1 when every level is pooled (above).
#' * The bootstrap draws come from `seed` by PCG, not from R's generator,
#'   so p-values agree to Monte Carlo error only. R's `.Random.seed` is
#'   never read or changed (CLME's `summary(seed = )` calls [set.seed()]).
#' * A factor's levels give the order, whether or not it is an ordered
#'   factor, and the term need not come first in `formula`.
#' * `p_adjusted` is added to the individual tests. (CLME 2.0-13 prints the
#'   global p-value beside each of them; the right ones are in its
#'   `p.value.ind`.)
#' * There is no `all_pair` mode (use [alpha_lm()] with `pairwise = TRUE`),
#'   one random intercept at most, `gfix` for the term's levels only, and
#'   no custom statistics.
#'
#' **Speed.** The fits are in C, and the bootstrap samples are spread over
#' the threads. The default 1,000 samples of two patterns take, per metric
#' of 200 samples on one core, about 0.04 seconds without a random
#' intercept and 0.2 seconds with one (0.15 and 0.6 seconds for 1,000
#' samples). With `var_equal = FALSE`, very small designs with many
#' covariates are the slow ones, a few seconds per metric (18 samples in 6
#' levels with 4 covariates: 2.4 seconds, against 0.8 for 200 samples):
#' when the covariates can fit a level's few samples exactly, that level's
#' residual variance goes to its floor, a millionth of the overall one, and
#' the fits take many more steps. Such a level outweighs all the others, so
#' use `var_equal = TRUE`, or fewer covariates, there. CLME takes seconds
#' to minutes.
#'
#' **Same names in other packages.** None is masked. CLME's `clme()` fits
#' the same models.
#'
#' @references
#' `r mieco_refs('jelsema2016', 'farnan2014', 'hoferkamp2002', 'rao1972', 'robertson1988', 'williams1971', 'williams1977')`
#'
#' @seealso [alpha_lm()] for linear models (and slopes along a numeric
#'   variable, `trend`), [alpha_kruskal()] for differences among groups
#'   without an order, [ancombc_trend()] for ordered patterns of each
#'   feature's abundance, [alpha_test()], [alpha_clme_plots].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Shannon diversity of 60 samples in four ordered exposure groups,
#'     # falling from G2 on, with age as a covariate.
#'     set.seed(1)
#'     meta <- data.frame(
#'       group = factor(rep(c('G1', 'G2', 'G3', 'G4'), each = 15)),
#'       age   = round(runif(60, 20, 60)) )
#'     shannon <- 3 - c(0, 0, 0.3, 0.5)[meta$group] + meta$age / 100 + rnorm(60, 0, 0.4)
#'
#'     res <- alpha_clme(shannon, ~ group + age, meta, term = 'group', n_bootstraps = 500)
#'     res
#'     attr(res, 'constraints')
#'     plot(res)
#'
#'     # One direction, fixed in advance.
#'     alpha_clme(shannon, groups = meta$group, patterns = 'decreasing', n_bootstraps = 500)
#'
#'     # A peak at an unknown level, and the same through alpha_test().
#'     alpha_test(shannon, 'clme', 'group', meta, given = 'age',
#'                patterns = 'umbrella', n_bootstraps = 500)
#'
alpha_clme <- function (
    x, formula = NULL, data = NULL, groups = NULL, term = NULL,
    patterns = c('increasing', 'decreasing'), nodes = NULL,
    statistic = c('williams', 'lrt'), var_equal = TRUE,
    n_bootstraps = 1000L, p_adjust = 'holm', conf_level = 0.95,
    seed = 0L, split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('alpha_clme')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  groups <- da_term(formula, groups, term)

  alpha_clme_fit(environment(), alpha_label(substitute(x)), NULL)
}



#' Plots of Order-Restricted Trend Tests (CLME)
#'
#' `plot()` of an [alpha_clme()] result draws one metric with
#' [plot_box()]: the values of each level of the ordered term as a box, as
#' for the other tests of alpha diversity ([alpha_test_plots]), with the
#' constrained means drawn over the boxes as points joined by a line (with
#' covariates, at the covariates' averages over the samples; the result's
#' `means` are at covariates of zero, as CLME's). A
#' stretch of the line between neighbouring levels is solid where the
#' tested pattern's constraint between them has an (adjusted) p-value of
#' 0.05 or less, and dashed otherwise (and where no constraint joins them,
#' as between a tree's branches). Nothing is refitted.
#'
#' @section Arguments:
#' Given to `plot()` or to `plot_box()`, after `x`:
#'
#' * `metric`: which metric to plot, for a result of several: a column name
#'   of the tested `x`, or its number. Default: the first.
#' * `...`: passed on to [graphics::boxplot()], such as `main`, `sub`,
#'   `xlab`, `ylab` or `ylim`; they replace the defaults made from `x`.
#'   `caption` replaces the note under the plot.
#'
#' @details
#' The subtitle gives the tested pattern, its global statistic and
#' p-value; the caption says what the line shows.
#'
#' @return `x`, invisibly.
#'
#' @seealso [alpha_clme()], [alpha_test_plots], [mieco_plots]
#'
#' @name alpha_clme_plots
#' @examples
#'     set.seed(1)
#'     dose <- factor(rep(c('none', 'low', 'mid', 'high'), each = 10),
#'                    levels = c('none', 'low', 'mid', 'high'))
#'     shannon <- 2 + c(0, 0.1, 0.4, 0.5)[dose] + rnorm(40, 0, 0.3)
#'     res <- alpha_clme(shannon, groups = dose, patterns = 'increasing', n_bootstraps = 200)
#'     plot(res)
#'
NULL



# alpha_clme() with given resampling indices (tests): `boot_index` is a
# (subjects + samples) x n_bootstraps integer matrix, 1-based, for one
# metric without missing values: each sample's draws of the random
# effects, then of the residuals, in place of the PCG draws.
alpha_clme_details <- function (
    x, formula = NULL, data = NULL, groups = NULL, term = NULL,
    patterns = c('increasing', 'decreasing'), nodes = NULL,
    statistic = c('williams', 'lrt'), var_equal = TRUE,
    n_bootstraps = 1000L, p_adjust = 'holm', conf_level = 0.95,
    seed = 0L, cpus = n_cpus(), boot_index = NULL ) {

  groups <- da_term(formula, groups, term)
  alpha_clme_fit(environment(), alpha_label(substitute(x)), boot_index)
}



# A numeric term of more values than this was probably not meant as groups.
CLME_MANY <- 10L


#------------------------------------------------------------------------------
# alpha_clme()'s work: the model, the patterns, the fits and bootstrap in C
# (src/core/alpha_clme.c), the tables.
#------------------------------------------------------------------------------
alpha_clme_fit <- function (env, xname, boot_index) {

  validate_cpus(env)
  validate_seed(env)
  conf_level <- alpha_conf_level(env$conf_level)
  var_equal  <- alpha_flag(env$var_equal, 'var_equal')
  statistic  <- clme_statistic(env$statistic)
  B          <- clme_n_bootstraps(env$n_bootstraps)
  p_method   <- clme_p_adjust(env$p_adjust)

  na_rule(env, 'x', c('formula', 'groups'))
  vals    <- alpha_values(env$x, xname)
  n       <- nrow(vals$X)
  samples <- vals$samples
  metrics <- vals$metrics


  #--------------------------------------------------------
  # `data` aligned with the samples; `groups` values as its
  # column `group`.
  #--------------------------------------------------------
  rnd     <- clme_random(env$formula)
  formula <- rnd$fixed
  groups  <- env$groups
  if (is.null(formula) && is.null(groups))
    stop_input(
      '`formula` or `groups` is required, such as `formula = ~ dose + age` ',
      'or `groups = "dose"`.', arg = 'formula' )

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
    if (is.null(formula))
      formula <- text_formula(paste('~', name_code(groups)))
  }
  if (is.null(al))
    stop_input('`data` is required: a data.frame of sample metadata.', arg = 'data')

  # The formula's variables; the term of interest (`term`, else the first
  # term when it is a variable).
  first <- is.null(groups)
  tm    <- formula_model_or_null(formula, al)
  tl    <- tm$labels
  fvars <- tm$columns
  if (is.null(groups)) {
    if (is.null(tm)) formula_model(formula, al)   # Its error.
    if (length(tl) && label_name(tl[[1]]) %in% names(al)) groups <- label_name(tl[[1]])
    else
      stop_input(
        '`term` is required: the variable of `formula` whose levels are ',
        'ordered, such as `term = "dose"`.', arg = 'term' )
  }
  if (!is.null(tm) && !groups %in% fvars)
    stop_input('`term` must be a variable of `formula`: `', groups, '` is not.', arg = 'term')
  tcode <- name_code(groups)
  if (!is.null(tm) && !tcode %in% tl)
    stop_input('`', groups, '` must be a main effect of `formula`, as `~ ', tcode, ' + ...`.', arg = 'formula')
  if (!is.null(tm) && sum(tm$factors[match(tcode, tm$rows), ] > 0) > 1L)
    stop_input(
      '`', groups, '` must not be in an interaction: its levels\' means are ',
      'what the order constrains. For an order within groups, combine the ',
      'variables into one factor and give `patterns` as a matrix.', arg = 'formula' )

  vars <- intersect(unique(c(fvars, rnd$random)), names(al))
  # (na_rule() has left out the samples with NA in them.)
  if (anyNA(al[vars]))
    stop_input('Missing values (NA) in the variables of `formula`.', arg = 'data', class = 'mieco_na_error')  # nocov

  Y  <- vals$X
  rownames(al) <- samples


  #--------------------------------------------------------
  # The ordered term: its levels in order. Then the
  # covariates' columns (da_design()'s treatment coding),
  # without the term's and the intercept.
  #--------------------------------------------------------
  tv  <- al[[groups]]
  lev <- clme_levels(tv, groups)
  al[[groups]] <- factor(as.character(tv), levels = lev)
  K   <- length(lev)
  if (K < 2L)
    stop_input('`', groups, '` needs at least two levels; it has ', K, '.', arg = 'term')
  code <- as.integer(al[[groups]])
  empty <- lev[tabulate(code, K) == 0L]
  if (length(empty))
    stop_input(
      'Level', if (length(empty) > 1) 's', ' ', name_list(empty), ' of `', groups,
      '` ha', if (length(empty) > 1) 've' else 's', ' no samples: every level of the ',
      'order needs some. Drop unused levels (droplevels()) first.', arg = 'term' )
  mieco_step_levels(groups, lev)
  # (Said at once, and not when the bootstrap is over.)
  if (is.numeric(tv) && K > CLME_MANY)
    warning(
      '`', groups, '` has ', K, ' different values, and each of them is a group to put in order, which makes the bootstrap slow.',
      if (first) ' It was taken as the first term of `formula`: name the variable whose groups have an order with `term`.',
      ' For the trend of a number, use alpha_lm(); for fewer groups, cut().', call. = FALSE, immediate. = TRUE )

  # Its warning of a rank deficient design is an error here, below.
  des <- withCallingHandlers(
    da_design(formula, al, groups, samples, n, 'An order-restricted test'),
    warning = function (w)
      if (grepl('rank deficient', conditionMessage(w), fixed = TRUE)) invokeRestart('muffleWarning') )
  asg <- attr(des$X, 'assign')
  ti  <- match(tcode, attr(des$X, 'term.labels'))
  X2  <- des$X[, asg != 0L & asg != ti, drop = FALSE]
  cov_names <- colnames(X2)
  X2  <- unname(X2)
  attributes(X2) <- list(dim = dim(X2))
  storage.mode(X2) <- 'double'
  X1  <- outer(code, seq_len(K), '==') + 0
  if (la_rank(cbind(X1, X2)) < K + ncol(X2))
    stop_input(
      'The model\'s columns are not independent: a covariate is confounded ',
      'with `', groups, '`, or with another covariate.', arg = 'formula' )


  #--------------------------------------------------------
  # The random intercept; the residual variance groups.
  #--------------------------------------------------------
  sub <- NULL
  Q   <- 0L
  if (!is.null(rnd$random)) {
    if (!rnd$random %in% names(al))
      stop_input('Not found in `data`: ', name_list(rnd$random), arg = 'formula')
    sv  <- al[[rnd$random]]
    sub <- as.integer(sorted_factor(sv)) - 1L
    Q   <- max(sub) + 1L
    if (Q < 2L || !any(tabulate(sub + 1L, Q) > 1L))
      stop_input(
        'The random intercept `(1 | ', rnd$random, ')` needs at least two ',
        'subjects, and a subject with more than one sample.', arg = 'formula' )
  }
  vg <- if (!var_equal) code - 1L
  if (!var_equal && any(tabulate(code, K) < 2L))
    stop_input(
      'With `var_equal = FALSE`, every level of `', groups, '` needs at least ',
      'two samples, to estimate its own residual variance.', arg = 'var_equal' )


  #--------------------------------------------------------
  # The patterns.
  #--------------------------------------------------------
  pt <- clme_patterns(env$patterns, env$nodes, lev)


  #--------------------------------------------------------
  # Which metrics can be fitted: every level with a value
  # (two with var_equal = FALSE), more values than
  # coefficients, independent columns.
  #--------------------------------------------------------
  alpha_missing_warning(Y, metrics)
  P     <- K + ncol(X2)
  valid <- vapply(seq_along(metrics), function (j) {
    ok <- !is.na(Y[, j])
    tb <- tabulate(code[ok], K)
    good <- all(tb >= if (var_equal) 1L else 2L) && sum(ok) > P &&
      la_rank(cbind(X1, X2)[ok, , drop = FALSE]) == P &&
      length(unique(Y[ok, j])) > 1L
    if (good && Q > 0L) {
      st <- tabulate(sub[ok] + 1L, Q)
      good <- sum(st > 0L) >= 2L && any(st > 1L)
    }
    if (!good)
      warning(
        'Metric "', metrics[[j]], '" can\'t be fitted (too few samples left ',
        'in a level, or a single value): its results are NaN.', call. = FALSE )
    good
  }, logical(1))

  if (!is.null(boot_index)) {
    storage.mode(boot_index) <- 'integer'
    stopifnot(length(metrics) == 1L, !anyNA(Y), ncol(boot_index) == B, nrow(boot_index) == Q + n)
  }


  #--------------------------------------------------------
  # The fits and the bootstrap.
  #--------------------------------------------------------
  res <- .Call(
    C_alpha_clme, Y, code - 1L, X2, sub, vg, c(K, Q, if (var_equal) 1L else K),
    lapply(pt$list, function (p) list(A = p$A - 1L, B = p$B - 1L)),
    if (statistic == 'lrt') 0L else 1L, B, env$seed, boot_index, valid, env$cpus )
  valid <- valid & res$ok


  #--------------------------------------------------------
  # The tables.
  #--------------------------------------------------------
  M    <- length(metrics)
  win  <- res$winner
  stat <- vapply(seq_len(M), function (j) if (valid[[j]]) res$stat[j, win[[j]]] else NaN, 0)
  tol  <- function (v) v - 1e-9 * abs(v)
  pval <- vapply(seq_len(M), function (j) {
    if (!valid[[j]]) return (NaN)
    clme_share(res$boot_stat[j, ] >= tol(stat[[j]]))
  }, 0)

  out <- data.frame(
    metric  = metrics,
    pattern = ifelse(valid, pt$labels[ifelse(valid, win, 1L)], NA_character_),
    stat    = stat,
    p_value = pval,
    stringsAsFactors = FALSE )
  names(out)[[3]] <- if (statistic == 'lrt') 'lrt' else 'w'

  # The levels' means.
  z  <- core_qnorm(1 - (1 - conf_level) / 2)
  mi <- rep(seq_len(M), each = K)
  li <- rep(seq_len(K), M)
  ix <- cbind(mi, li)
  means <- data.frame(
    metric        = metrics[mi],
    group         = lev[li],
    estimate      = res$theta[ix],
    unconstrained = res$unconstrained[ix],
    null          = res$null[ix],
    se            = res$se[ix],
    ci_lower      = res$theta[ix] - z * res$se[ix],
    ci_upper      = res$theta[ix] + z * res$se[ix],
    stringsAsFactors = FALSE )

  # The winning pattern's individual tests.
  cons <- do.call(rbind, lapply(seq_len(M), function (j) {
    p <- pt$list[[if (valid[[j]]) win[[j]] else 1L]]
    r <- nrow(p$A)
    w <- if (valid[[j]]) res$ind[j, seq_len(r)] else rep(NaN, r)
    pv <- if (valid[[j]]) vapply(seq_len(r), function (i)
      clme_share(res$boot_ind[j, , i] >= tol(w[[i]])), 0) else rep(NaN, r)
    data.frame(
      metric   = rep(metrics[[j]], r),
      contrast = paste(lev[p$A[, 2]], '-', lev[p$A[, 1]]),
      estimate = res$theta[j, p$A[, 2]] - res$theta[j, p$A[, 1]],
      w        = w,
      p_value  = pv,
      stringsAsFactors = FALSE )
  }))
  cons$p_adjusted <- alpha_adjust(cons$p_value, match(cons$metric, metrics), p_method)
  rownames(cons) <- NULL

  # The covariates' estimates; what they add to the means at the
  # covariates' averages, where the plot draws them.
  coef   <- NULL
  offset <- NULL
  if (length(cov_names)) {
    p2 <- length(cov_names)
    mi <- rep(seq_len(M), each = p2)
    ci <- rep(K + seq_len(p2), M)
    coef <- data.frame(
      metric    = metrics[mi],
      covariate = rep(cov_names, M),
      estimate  = res$theta[cbind(mi, ci)],
      se        = res$se[cbind(mi, ci)],
      stringsAsFactors = FALSE )
    offset <- vapply(seq_len(M), function (j)
      core_sum(core_col_means(X2[!is.na(Y[, j]), , drop = FALSE]) * res$theta[j, K + seq_len(p2)]), 0)
  }

  nm <- function (v) stats::setNames(v, metrics)
  rv <- if (var_equal) nm(res$ssq[, 1]) else {
    m <- res$ssq
    dimnames(m) <- list(metrics, lev)
    m
  }
  nj <- colSums(!is.na(Y))
  for (a in c('means', 'cons', 'coef'))
    if (!is.null(get(a))) assign(a, alpha_nan(get(a)))

  alpha_result(
    out, 'alpha_clme',
    n_samples    = n,
    formula      = if (!is.null(rnd$random)) formula_with_random(des$formula, rnd$random) else des$formula,
    term         = groups,
    statistic    = statistic,
    patterns     = pt$matrices,
    n_bootstraps = B,
    p_value_bound = 1 / B,
    seed         = env$seed,
    p_adjust     = p_method,
    conf_level   = conf_level,
    var_equal    = if (!var_equal) FALSE,
    means        = means,
    constraints  = cons,
    coef         = coef,
    n            = nm(as.integer(nj)),
    resid_var    = rv,
    random       = rnd$random,
    random_var   = if (Q > 0L) nm(res$tsq),
    n_iters      = nm(res$iterations),
    values       = list(
      x      = alpha_x(Y, metrics),
      groups = al[[groups]],
      name   = groups,
      offset = if (!is.null(offset)) nm(offset) ))
}


# How many of the bootstrap's comparisons are TRUE, of those that can be made.
clme_share <- function (hit) sum(hit, na.rm = TRUE) / sum(!is.na(hit))


# `formula`'s random intercept: at most one, `(1 | subject)`.
clme_random <- function (formula) formula_random(formula, slopes = FALSE)


# `statistic`: 'williams' (the default) or 'lrt'.
clme_statistic <- function (v) {
  if (is.character(v) && identical(v, c('williams', 'lrt'))) return ('williams')
  if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% c('williams', 'lrt'))
    stop_input("`statistic` must be 'williams' or 'lrt'.", arg = 'statistic')
  v
}


clme_n_bootstraps <- function (v) {
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || v %% 1 != 0 || v < 1 || v > 1e5)
    stop_input('`n_bootstraps` must be a whole number from 1 to 1e5.', arg = 'n_bootstraps')
  as.integer(v)
}


clme_p_adjust <- function (v) {
  opts <- stats::p.adjust.methods
  m <- if (is.character(v) && length(v) == 1L && !is.na(v)) pmatch(v, opts) else NA_integer_
  if (is.na(m))
    stop_input(
      '`p_adjust` must be one of ', paste0("'", opts, "'", collapse = ', '),
      ' (see stats::p.adjust()).', arg = 'p_adjust' )
  opts[[m]]
}


# The ordered levels of the term: a factor's levels (in their order), or a
# numeric variable's sorted values. Character and logical values have no
# order to test.
clme_levels <- function (v, name) {
  if (is.factor(v)) return (levels(v))
  if (is.numeric(v)) return (as.character(sort(unique(v))))
  stop_input(
    '`', name, '` must be a factor, whose levels are in the order to test, or ',
    'numeric; it is ', class(v)[[1]], '. Make it a factor with its levels in ',
    'order, such as `factor(dose, levels = c("none", "low", "high"))`.', arg = 'term' )
}

#------------------------------------------------------------------------------
# The patterns: names, constraint matrices, or a list of either. Returns
# list(list (each list(A, B): r x 2 and b x 2 1-based level indices,
# lesser then greater), labels, matrices (each r x K, rows of C theta >= 0,
# named by label)).
#
# Names: 'increasing', 'decreasing', 'umbrella' (the node the peak),
# 'valley' (the node the lowest), 'tree' (every level at least the node),
# 'tree_decreasing' (every level at most the node). The nodal patterns
# take `nodes` (level names or indices); NULL is every inner level for
# umbrellas and valleys, the first level for trees.
#------------------------------------------------------------------------------
CLME_PATTERNS <- c('increasing', 'decreasing', 'umbrella', 'valley', 'tree', 'tree_decreasing')

clme_patterns <- function (patterns, nodes, lev) {

  K <- length(lev)
  bad <- function ()
    stop_input(
      '`patterns` must be names (', paste0('"', CLME_PATTERNS, '"', collapse = ', '),
      '), a constraint matrix with a column per level of the term, or a list ',
      'of these.', arg = 'patterns' )
  if (is.null(patterns) || !length(patterns)) bad()
  items <- if (is.matrix(patterns)) list(patterns)
           else if (is.character(patterns)) as.list(patterns)
           else if (is.list(patterns)) patterns
           else bad()
  inames <- names(items)
  if (is.null(inames)) inames <- rep('', length(items))

  # Nodes, as level indices.
  node_idx <- NULL
  if (!is.null(nodes)) {
    node_idx <- if (is.character(nodes)) match(nodes, lev)
                else if (is.numeric(nodes) && all(nodes %% 1 == 0, na.rm = TRUE)) as.integer(nodes)
                else NA_integer_
    if (!length(nodes) || anyNA(node_idx) || any(node_idx < 1L | node_idx > K))
      stop_input(
        '`nodes` must be levels of the term (', name_list(lev), ') or their ',
        'numbers, 1 to ', K, '.', arg = 'nodes' )
    node_idx <- unique(node_idx)
  }

  # `nodes` with patterns that have none is a mistake.
  nodal <- vapply(items, function (p) is.character(p) && any(p %in% CLME_PATTERNS[-(1:2)]), logical(1))
  if (!is.null(nodes) && !any(nodal))
    stop_input(
      '`nodes` is only used with the patterns "umbrella", "valley", "tree" ',
      'and "tree_decreasing".', arg = 'nodes' )

  out <- list(); labels <- character(0)
  add <- function (A, B, label) {
    out[[length(out) + 1L]] <<- list(A = A, B = B)
    labels <<- c(labels, label)
  }
  for (i in seq_along(items)) {
    p <- items[[i]]
    if (is.character(p) && length(p) == 1L && !is.na(p)) {
      if (!p %in% CLME_PATTERNS) bad()
      if (p %in% c('increasing', 'decreasing')) {
        A <- cbind(seq_len(K - 1L), 2:K)
        B <- cbind(1L, K)
        if (p == 'decreasing') { A <- A[, 2:1, drop = FALSE]; B <- B[, 2:1, drop = FALSE] }
        add(A, B, if (nzchar(inames[[i]])) inames[[i]] else p)
        next
      }
      umb <- p %in% c('umbrella', 'valley')
      nd  <- if (!is.null(node_idx)) node_idx else if (umb) seq_len(K)[-c(1L, K)] else 1L
      if (!length(nd))
        stop_input(
          'An umbrella or valley needs a level between the first and the ',
          'last: the term has ', K, ' levels. Give `nodes`, or use ',
          '"increasing" or "decreasing".', arg = 'patterns' )
      for (c0 in nd) {
        if (umb) {
          # Rises to the node, then falls (an umbrella).
          A <- rbind(
            if (c0 > 1L) cbind(seq_len(c0 - 1L), 2:c0),
            if (c0 < K) cbind((c0 + 1L):K, c0:(K - 1L)) )
          B <- rbind(if (c0 > 1L) c(1L, c0), if (c0 < K) c(K, c0))
          if (p == 'valley') { A <- A[, 2:1, drop = FALSE]; B <- B[, 2:1, drop = FALSE] }
        }
        else {
          others <- seq_len(K)[-c0]
          A <- cbind(c0, others)
          if (p == 'tree_decreasing') A <- A[, 2:1, drop = FALSE]
          B <- A
        }
        storage.mode(A) <- 'integer'; storage.mode(B) <- 'integer'
        lab <- if (nzchar(inames[[i]])) inames[[i]] else paste0(p, ' (', lev[[c0]], ')')
        if (nzchar(inames[[i]]) && length(nd) > 1L) lab <- paste0(lab, ' (', lev[[c0]], ')')
        add(A, B, lab)
      }
      next
    }
    if (is.numeric(p) && is.matrix(p)) {
      if (!is.null(colnames(p)) && setequal(colnames(p), lev) && ncol(p) == K)
        p <- p[, lev, drop = FALSE]
      ok <- ncol(p) == K && nrow(p) >= 1L && all(is.finite(p)) &&
        all(apply(p, 1, function (r) sum(r == 1) == 1L && sum(r == -1) == 1L && sum(r != 0) == 2L))
      if (!ok)
        stop_input(
          'A pattern given as a matrix needs a column per level of the term (',
          K, '), in its order, and rows that each hold one 1 (the level ',
          'constrained to be larger) and one -1 (the smaller), the rest 0.', arg = 'patterns' )
      A <- cbind(apply(p, 1, function (r) which(r == -1)), apply(p, 1, function (r) which(r == 1)))
      storage.mode(A) <- 'integer'
      add(A, A, if (nzchar(inames[[i]])) inames[[i]] else paste0('pattern', i))
      next
    }
    bad()
  }
  labels <- make.unique(labels, sep = ' ')
  names(out) <- labels

  matrices <- lapply(out, function (p) {
    C <- matrix(0, nrow(p$A), K, dimnames = list(NULL, lev))
    C[cbind(seq_len(nrow(p$A)), p$A[, 1])] <- -1
    C[cbind(seq_len(nrow(p$A)), p$A[, 2])] <- 1
    C
  })
  list(list = out, labels = labels, matrices = matrices)
}


# as.data.frame(x, part = ): the global tests, and the tables beside them.
# Those with p-values say below what a p-value of 0 is.
as_data_frame_mieco_alpha_clme <- function (x, part = 'tests', ...) {
  if (part %in% c('means', 'coef')) return (attr(x, part, exact = TRUE))
  df <- if (part == 'constraints') attr(x, part, exact = TRUE) else {
    df <- x
    attributes(df) <- attributes(df)[c('names', 'row.names')]
    class(df) <- 'data.frame'
    df
  }
  bounds <- clme_p_bounds(x, df)
  for (nm in names(bounds)) df[[paste0(nm, '_bound')]] <- bounds[[nm]]
  df
}

# What the p-values of a table of the result are below, when they are 0:
# list(p_value, p_adjusted (of the constraints)), a value per row. The
# adjusted ones' are what `p_adjust` makes of p-values of 1 / n_bootstraps
# in place of 0; of a split result, over the levels too (a level's fit from
# split_fit() has those as a column). NULL for another test's result, or one
# that lost its attributes.
clme_p_bounds <- function (x, df) {
  B <- attr(x, 'n_bootstraps', exact = TRUE)
  if (!identical(attr(x, 'method', exact = TRUE), 'alpha_clme') || is.null(B)) return (NULL)
  b   <- 1 / B
  out <- list(p_value = rep(b, nrow(df)))
  if (!is.null(df$p_adjusted_bound)) return (c(out, list(p_adjusted = df$p_adjusted_bound)))
  if (is_mieco(x, 'split')) {
    info <- split_info(x)
    by   <- split_families(df, c('metric', if (info$adjust == 'level') info$column))
    out$p_adjusted <- alpha_adjust(pmax(df$p_value, b), by, info$p_adjust)
    return (out)
  }
  if (!is.null(df$p_adjusted))
    out$p_adjusted <- alpha_adjust(pmax(df$p_value, b), match(df$metric, unique(df$metric)), attr(x, 'p_adjust', exact = TRUE))
  out
}

has_parts_mieco_alpha_clme <- function (x, part)
  part == 'tests' || is.data.frame(attr(x, part, exact = TRUE))


#------------------------------------------------------------------------------
# Plots (see ?alpha_clme_plots): alpha_test()'s box plot (R/plot_alpha.r),
# with the constrained means over the boxes.
#------------------------------------------------------------------------------
plot_mieco_alpha_clme <- function (x, metric = NULL, type = 'box', ...) {
  args <- list(...)
  vals <- attr(x, 'values', exact = TRUE)
  mets <- colnames(vals$x)
  pa   <- attr(x, 'p_adjust', exact = TRUE)
  if (!'caption' %in% names(args))
    args$caption <- paste0(
      'Line: the constrained means', if (!is.null(vals$offset)) " at the covariates' averages",
      '; solid where the constraint between ',
      'neighbouring levels has p <= 0.05',
      if (!is.null(pa) && pa != 'none') paste0(' (', p_adjust_name(pa), ')'), ', dashed where not' )
  do.call(alpha_plot, c(list(x, metric, type), args))

  # The metric alpha_plot() drew (it has checked `metric`).
  j  <- if (is.null(metric)) 1L else if (is.character(metric)) match(metric, mets) else as.integer(metric)
  mn <- attr(x, 'means', exact = TRUE)
  mn <- mn[mn$metric == mets[[j]], , drop = FALSE]
  if (!nrow(mn) || !all(is.finite(mn$estimate))) return (invisible(x))
  cs  <- attr(x, 'constraints', exact = TRUE)
  cs  <- cs[cs$metric == mets[[j]], , drop = FALSE]
  # A p-value of 0 is below its bound: solid only if that is.
  p   <- ifelse(cs$p_value %in% 0, clme_p_bounds(x, cs)$p_adjusted, cs$p_adjusted)
  lev <- mn$group
  est <- mn$estimate + if (is.null(vals$offset)) 0 else vals$offset[[j]]
  col <- '#B2182B'
  at  <- if (is.null(xk <- PANEL$seen$places)) seq_along(lev) else match(lev, PANEL$now$places %||% xk)
  for (k in seq_len(length(lev) - 1L)) {
    hit <- cs$contrast %in% c(paste(lev[[k + 1L]], '-', lev[[k]]), paste(lev[[k]], '-', lev[[k + 1L]]))
    sig <- any(hit) && any(!is.na(p[hit]) & p[hit] <= 0.05 + 1e-12)
    graphics::segments(at[[k]], est[[k]], at[[k + 1L]], est[[k + 1L]],
                       col = col, lwd = 2, lty = if (sig) 1 else 2)
  }
  graphics::points(at, est, pch = 18, cex = 1.4, col = col)
  invisible(x)
}
