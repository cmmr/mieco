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
  native_fn('alpha_clme')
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
#' * `...`: graphical parameters, such as `main`, `sub`, `col`, `border`,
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
plot_mieco_alpha_clme <- function (x, metric = NULL, type = 'box', ...) drawn_by_core()
