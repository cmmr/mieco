# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The draws of permanova_power() and alpha_power() follow scikit-bio 0.7.4's
# subsample_power() (skbio/stats/power.py: subsample_power(),
# _compare_distributions(), _calculate_power()), and alpha_power()'s effect
# sizes follow Evident 0.4.0's stats.py (calculate_pooled_stdev(),
# calculate_cohens_d(), calculate_cohens_f()) and data_handler.py,
# restructured for mieco. micropower (GPL-2) was used through its
# documentation and outputs only. scikit-bio and Evident are covered by
# these licenses:
#
#   Copyright (c) 2013--, scikit-bio development team.
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without modification,
#   are permitted provided that the following conditions are met:
#
#   * Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above copyright notice, this
#     list of conditions and the following disclaimer in the documentation and/or
#     other materials provided with the distribution.
#
#   * Neither the names scikit-bio, skbio, or biocore nor the names of its
#     contributors may be used to endorse or promote products derived from
#     this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
#   ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
#   WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
#   ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
#   (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
#   LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
#   ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
#   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
#   Copyright (c) 2022, Gibs
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are met:
#
#   1. Redistributions of source code must retain the above copyright notice, this
#      list of conditions and the following disclaimer.
#
#   2. Redistributions in binary form must reproduce the above copyright notice,
#      this list of conditions and the following disclaimer in the documentation
#      and/or other materials provided with the distribution.
#
#   3. Neither the name of the copyright holder nor the names of its
#      contributors may be used to endorse or promote products derived from
#      this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
#   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
#   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#   FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#   SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
#   CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
#   OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
#   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


#' Power and Sample Size for PERMANOVA
#'
#' How many subjects per group does a study need for PERMANOVA to detect
#' the differences seen in a pilot study? `permanova_power()` draws studies
#' of each size from a pilot distance matrix with known groups, runs a
#' PERMANOVA on each, and reports the share of them that are significant:
#' the power at that size (Kelly et al. 2015). It does this in parallel C,
#' with [permanova()]'s own kernel.
#'
#' @inheritParams permanova
#' @inheritParams documentation
#'
#' @param groups  The groups of the pilot study: a vector or factor with
#'        one value per sample, or the name of a column of `data`.
#'        Categories (factor, character, or logical).
#'
#' @param sizes  The study sizes to evaluate: the number of subjects drawn
#'        from **each** group. A vector of whole numbers gives the same
#'        number in every group; a matrix with one column per group (named
#'        by the groups' levels, or in their order) gives unequal designs,
#'        one row per study size. `"auto"` (the default) uses 10 evenly
#'        spaced whole numbers from 3 (or 2) to one less than the size of
#'        the smallest group (a study of the whole group would be the pilot
#'        itself; twice its size with `replace = TRUE`), and says which (see
#'        [mieco_conditions]); `NULL` is the same. There is no such default
#'        for a smallest group of 2 samples or fewer without `replace =
#'        TRUE`, which isn't chosen for you because it overstates power (see
#'        `replace`).
#'
#' @param n_draws  The number of studies drawn at each size. Default:
#'        `500`.
#'
#' @param alpha  The significance level: a study is significant when its
#'        PERMANOVA p-value is below `alpha`. Default: `0.05`.
#'
#' @param permutations  The number of permutations of each study's
#'        PERMANOVA. Default: `999`. 199 are usually enough for `alpha =
#'        0.05`, and five times faster.
#'
#' @param replace  How subjects are drawn from each pilot group:
#'
#'   * `FALSE` (the default): without replacement, as scikit-bio's
#'     `subsample_power()`. A size can't exceed its group.
#'   * `TRUE`: with replacement, a bootstrap, as micropower's `bootDM()`.
#'     A subject drawn twice is at distance 0 from its copy, which makes
#'     groups look tighter than they are, so power is overestimated.
#'
#' @param conf_level  The confidence level of the interval around each
#'        power estimate. Default: `0.95`.
#'
#' @param seed  An integer seed for the draws and the permutations.
#'        Default: `0`.
#'
#' @param split  To estimate the power separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Each level's samples are a pilot of
#'        their own, with their own effect size and group sizes. The plot has
#'        a panel per level. See "Splitting other analyses" below, and
#'        [mieco_split]. `NULL` (the default) for one analysis of all the
#'        samples.
#'
#' @return A data frame, a mieco result (see [mieco]) of kind `power`
#'   (its plot: [power_plots]), with
#'   one row per study size:
#'
#'   * `size`: The subjects per group; with unequal sizes, one column
#'     `n_<group>` per group instead.
#'   * `n_total`: The subjects in all.
#'   * `power`: The share of the studies with a p-value below `alpha`.
#'   * `lower`, `upper`: Wilson's interval for the power, at `conf_level`.
#'   * `statistic`, `r_squared`, `omega_squared`: The mean pseudo-\eqn{F},
#'     \eqn{R^2} and \eqn{\omega^2} of the studies.
#'
#'   Attributes: `method` (`"permanova_power"`); `alpha`, `n_draws`,
#'   `permutations`, `replace` and `conf_level`, which qualify the power;
#'   and the pilot's own `statistic` (pseudo-\eqn{F}), `r_squared` and
#'   `omega_squared`.
#'
#' @details
#'
#' **Method**
#'
#' At each size, `n_draws` studies are drawn from the pilot: `sizes`
#' subjects from each group, without replacement (or with it, for
#' `replace = TRUE`). Each study's distances are those of its subjects in
#' `dm`. A one-way PERMANOVA of each study gives a p-value from
#' `permutations` permutations, \eqn{(1 + \#\{F_{perm} \ge F\}) / (1 +
#' permutations)}, exactly as [permanova()] computes it. The power is the
#' share of the studies with \eqn{p < \alpha} (scikit-bio's strict
#' inequality), with Wilson's score interval at `conf_level`.
#'
#'
#' **The pilot's effect size**
#'
#' The attributes give the effect the pilot shows: its pseudo-\eqn{F}, its
#' \eqn{R^2} (the share of the total sum of squares between groups), and
#' Kelly et al.'s \eqn{\omega^2}, which corrects \eqn{R^2} for the
#' between-group variation expected by chance:
#' \deqn{\omega^2 = \frac{SS_A - (a - 1) SS_W / (N - a)}{SS_T + SS_W / (N - a)}}
#' with \eqn{SS_T = \frac{1}{N}\sum_{i<j} d_{ij}^2}, \eqn{SS_W =
#' \sum_g \frac{1}{n_g}\sum_{i<j \in g} d_{ij}^2}, \eqn{SS_A = SS_T -
#' SS_W}, \eqn{a} groups and \eqn{N} subjects. The mean \eqn{\omega^2} of
#' the drawn studies, in the result, is close to the pilot's.
#'
#'
#' **Reading the curve**
#'
#' Power rises with the study size, towards 1 when the groups differ and
#' staying at about `alpha` when they don't. The smallest size whose power
#' reaches the target (often 0.8) is the size to plan for. Power from a pilot
#' is optimistic: the pilot's effect is estimated with error, and a pilot
#' chosen because it looked promising overstates it. Planning for a
#' somewhat larger study than the curve suggests is prudent, all the more
#' when the pilot is small. Sizes larger than the pilot's groups need
#' `replace = TRUE`, whose power is inflated further by the duplicated
#' subjects (IMPACTT investigators 2022).
#'
#'
#' **Speed**
#'
#' The work is about `n_draws * (permutations + 1) * n_total^2 / 2` for
#' each size: 10 sizes of up to 60 subjects, with 500 draws and 999
#' permutations, is about \eqn{10^{10}} steps. Each study's PERMANOVA runs
#' on one thread; studies run in parallel.
#'
#'
#' **Reproducibility**
#'
#' Each study draws its subjects and its permutations from a random number
#' stream of its own, seeded from `seed` and the study's number, so results
#' are identical from run to run and for any number of `cpus`, and
#' `set.seed()` has no effect.
#'
#'
#' **Differences from scikit-bio and micropower**
#'
#' * scikit-bio's `subsample_power()` repeats `num_iter` draws `num_runs`
#'   times and reports the spread over the runs (`confidence_bound()`).
#'   `permanova_power()` makes one run of `n_draws` draws and gives Wilson's
#'   interval for it. The studies' p-values are not kept.
#' * scikit-bio's grid of sizes, `np.arange(min_counts, max_counts,
#'   counts_interval)`, leaves out its upper end; the default `sizes`
#'   includes it.
#' * micropower's `bootPower()` draws with replacement (`replace = TRUE`
#'   here) from simulated distance matrices; simulating distance matrices
#'   without a pilot is not offered (yet).
#' * The random draws differ from both packages', so the power agrees with
#'   theirs only up to Monte Carlo error.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('kelly2015', 'impactt2022')`
#'
#' @seealso [mieco_seed], on seeds and random numbers; [permanova()],
#'   [alpha_power()], [composition_power()],
#'   [power_plots]
#'
#' @export
#' @examples
#'     # A pilot study: 12 samples in each of two groups, with a modest
#'     # difference in their first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 20, 10), 24, 20)
#'     counts[13:24, 1:5] <- counts[13:24, 1:5] + 4
#'     dm  <- bray(counts)
#'     grp <- rep(c('control', 'treated'), each = 12)
#'
#'     # Power at 3 to 12 subjects per group (few draws, for speed).
#'     pwr <- permanova_power(dm, grp, n_draws = 50, permutations = 199)
#'     pwr
#'     plot(pwr)
#'
#'     # Unequal groups: twice as many treated as control subjects.
#'     sizes <- cbind(control = 3:6, treated = 2 * (3:6))
#'     permanova_power(dm, grp, sizes = sizes, n_draws = 50, permutations = 199)
#'
permanova_power <- function (
    dm, groups, data = NULL, sizes = 'auto', n_draws = 500L, alpha = 0.05,
    permutations = 999L, replace = FALSE, conf_level = 0.95, seed = 0L,
    split = NULL, cpus = n_cpus() ) {
  native_fn('permanova_power')
}


#' Power and Sample Size for Tests of Alpha Diversity
#'
#' How many samples per group does a study need to detect a difference in
#' alpha diversity? `alpha_power()` answers for the tests of
#' [alpha_test()]: in closed form for the t-test and one-way ANOVA, from the
#' effect size of a pilot study (as Evident does) or one you give; and by
#' resampling the pilot's values for any of the tests, rank tests included
#' (as scikit-bio's `subsample_power()` does).
#'
#' @inheritParams alpha_wilcoxon
#' @inheritParams permanova_power
#'
#' @param x  The pilot study's alpha diversity values: a numeric vector,
#'        or a matrix or data frame with one column per metric, as
#'        [alpha_test()] takes. Or `NULL` to plan from an `effect_size`
#'        alone (the analytic route only).
#'
#' @param groups  The pilot's groups: a vector with one value per sample,
#'        or the name of a column of `data`. Without `x`: the number of
#'        groups (default 2).
#'
#' @param data  Sample metadata, holding the column named in `groups`.
#'        Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param test  The test to plan for: an id or alias of [alpha_test()]'s
#'        tests (see [list_alpha_tests()]). Supported: `"alpha_ttest"`,
#'        `"alpha_wilcoxon"` (two groups), `"alpha_kruskal"` and a one-way
#'        `"alpha_lm"` (any number of groups). `"auto"` chooses as Evident
#'        does: the t-test for two groups and the one-way ANOVA
#'        (`"alpha_lm"`) for more. A message says which (see
#'        [mieco_conditions]); `NULL` is the same. Default: `"auto"`.
#'
#' @param effect_size  For the analytic route: Cohen's \eqn{d} (two groups)
#'        or \eqn{f} (one-way ANOVA). Default: estimated from `x` (see
#'        **Effect sizes**).
#'
#' @param sizes  The study sizes to evaluate: the number of samples in
#'        **each** group. A vector gives the same number in every group; a
#'        matrix with one column per group gives unequal designs, one row
#'        per study size. `"auto"` (the default) uses 10 evenly spaced whole
#'        numbers, from 3 (or 2) to one less than the smallest group's size
#'        when resampling (which needs groups of 3 or more), and from 2 to
#'        the size that reaches a power of 0.95 (or `power`) in closed form,
#'        and says which (see [mieco_conditions]); `NULL` is the same.
#'
#' @param power  A target power, such as `0.8`: also solve for the smallest
#'        number of samples per group (equal groups) whose power reaches
#'        it. Analytic route only. Default: `NULL`.
#'
#' @param analytic  `NULL` (the default): in closed form when the test has
#'        one (the t-test and one-way ANOVA), else by resampling. `TRUE`: in
#'        closed form, or an error. `FALSE`: by resampling.
#'
#' @param n_draws  When resampling: the number of studies drawn at each
#'        size. Default: `1000`.
#'
#' @param alpha  The significance level. Default: `0.05`.
#'
#' @param seed  When resampling: an integer seed for the draws. Default:
#'        `0`.
#'
#' @param split  To estimate the power separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Each level's samples are a pilot of
#'        their own, with their own effect size; it needs `x`. The plot has a
#'        panel per level. See "Splitting other analyses" below, and
#'        [mieco_split]. `NULL` (the default) for one analysis of all the
#'        samples.
#'
#' @return A data frame, a mieco result (see [mieco]) of kind `power`
#'   (its plot: [power_plots]), with
#'   one row per study size (and metric, when `x` has several: a leading
#'   `metric` column): `size` (or one `n_<group>` column per group, for
#'   unequal sizes), `n_total`, `power`, and Wilson's interval `lower`,
#'   `upper` (`NA` in closed form).
#'
#'   Attributes: `method` (`"alpha_power"`), `test`, `analytic`, `alpha`,
#'   `n_draws` (`NA` in closed form), `conf_level`; the effect size,
#'   `effect_size` (one per metric) and `effect_type` (`"cohen_d"` or
#'   `"cohen_f"`); and with `power`, `power_target` and `size_required` (one
#'   per metric).
#'
#' @details
#'
#' **Effect sizes**
#'
#' As in Evident, from the pilot's values: for two groups, Cohen's
#' \eqn{d = |\bar{x}_1 - \bar{x}_2| / s_p}; for more, Cohen's \eqn{f =
#' \sqrt{\sum_g (n_g / N)(\bar{x}_g - \bar{x})^2} / s_p}; with the pooled
#' standard deviation \eqn{s_p^2 = \sum_g (n_g - 1) s_g^2 / (N - k)}.
#' Conventionally, \eqn{d} = 0.2, 0.5, 0.8 and \eqn{f} = 0.1, 0.25, 0.4 are
#' small, medium and large effects (Cohen 1988).
#'
#'
#' **Closed form**
#'
#' * Two groups (`alpha_ttest`): the power of Student's two-sided t-test,
#'   with both tails, \eqn{df = n_1 + n_2 - 2} and noncentrality \eqn{d
#'   \sqrt{n_1 n_2 / (n_1 + n_2)}}: `power.t.test(strict = TRUE)` and
#'   statsmodels' `TTestIndPower`. `alpha_ttest()` itself defaults to
#'   Welch's test, which has no exact power formula; with equal group
#'   sizes the two hardly differ.
#' * More groups (`alpha_lm`): the one-way ANOVA's F test, with \eqn{k - 1}
#'   and \eqn{N - k} degrees of freedom and noncentrality \eqn{f^2 N}:
#'   `power.anova.test()` and statsmodels' `FTestAnovaPower`.
#' * With `power`, the per-group size is solved for (by Brent's method),
#'   rounded up, and checked: `size_required` is the smallest whole number
#'   whose power reaches `power`.
#'
#'
#' **Resampling**
#'
#' At each size, `n_draws` studies are drawn from the pilot's values,
#' `sizes` from each group without replacement (scikit-bio's "ind" mode),
#' and each is tested as [alpha_test()] would: Welch's t-test, the Wilcoxon
#' rank-sum test (exact p-values for small groups), Kruskal-Wallis, or the
#' linear model's F test. Each draw is tested by the same C code as those
#' functions, all draws of a size at once. The power is the share of draws
#' with \eqn{p < \alpha}, with Wilson's interval. The draws come from
#' `seed`, one random number stream per study, so results are identical for
#' any `cpus`.
#'
#'
#' **Reading the curve**
#'
#' Power rises with the number of samples. Power from a pilot is
#' optimistic: the pilot's effect is estimated with error, more so when
#' the pilot is small. Resampling can't go beyond the pilot's group sizes;
#' the closed form can, under its assumptions (normal values, equal
#' variances).
#'
#'
#' **Differences from Evident and scikit-bio**
#'
#' * Evident solves for the total number of observations; `alpha_power()`
#'   solves for the number per group (equal groups) and reports both. For
#'   two groups Evident's total is `2 * ceiling(n)`, as here; for more
#'   groups it is not rounded.
#' * Evident tabulates power over `alpha` and the total; `alpha_power()`
#'   gives a power curve over the sizes, and solves only for the size.
#' * scikit-bio repeats its draws `num_runs` times; `alpha_power()` makes
#'   one run of `n_draws` draws, with Wilson's interval. Its grid of sizes
#'   leaves out its upper end; the default `sizes` includes it.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('cohen1988', 'rahman2023')`
#'
#' @seealso [mieco_seed], on seeds and random numbers; [alpha_test()],
#'   [permanova_power()], [power_plots]
#'
#' @export
#' @examples
#'     # A pilot study: Shannon diversity of 20 samples in two diets.
#'     set.seed(1)
#'     meta <- data.frame(diet = rep(c('A', 'B'), each = 10))
#'     shannon <- c(rnorm(10, 3.0, 0.4), rnorm(10, 3.4, 0.4))
#'
#'     # Power of the t-test from the pilot's effect size, and the samples
#'     # per group for 80% power.
#'     pwr <- alpha_power(shannon, 'diet', meta, power = 0.8)
#'     pwr
#'     attr(pwr, 'size_required')
#'     plot(pwr)
#'
#'     # The Wilcoxon test, by resampling the pilot.
#'     alpha_power(shannon, 'diet', meta, test = 'wilcoxon', n_draws = 200)
#'
#'     # Planning with no pilot: a medium effect (d = 0.5).
#'     alpha_power(effect_size = 0.5, power = 0.8)
#'
#'     # Three groups, one-way ANOVA, f = 0.25.
#'     alpha_power(effect_size = 0.25, groups = 3, sizes = c(10, 20, 40, 60))
#'
alpha_power <- function (
    x = NULL, groups = NULL, data = NULL, test = 'auto', effect_size = NULL,
    sizes = 'auto', power = NULL, alpha = 0.05, analytic = NULL,
    n_draws = 1000L, conf_level = 0.95, seed = 0L,
    split = NULL, cpus = n_cpus() ) {
  native_fn('alpha_power')
}


#------------------------------------------------------------------------------
# Shared by the power functions.
#------------------------------------------------------------------------------

# A probability strictly between 0 and 1.
power_level <- function (v, arg) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v <= 0 || v >= 1)
    stop_input('`', arg, '` must be a single number between 0 and 1.', arg = arg)
  as.double(v)
}

power_n_draws <- function (v) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 1 || v %% 1 != 0 || v > 1e7)
    stop_input('`n_draws` must be a whole number from 1 to 1e7.', arg = 'n_draws')
  as.integer(v)
}


# The pilot's groups as a factor of at least two groups.
power_groups <- function (g) {
  if (!(is.factor(g) || is.character(g) || is.logical(g)))
    stop_input('`groups` must be categorical: a factor, character, or logical vector.', arg = 'groups')
  g <- droplevels(sorted_factor(g, exclude = NULL))
  if (nlevels(g) < 2L)
    stop_input('`groups` must have at least two different values.', arg = 'groups')
  g
}


# Checks `sizes`, or for "auto" makes the default grid: 10 evenly spaced
# whole numbers from 3 (or fewer) to `top`, said with say_auto() (`why`
# says where they stop). `ng`: each group's size, to check against when
# `replace` is FALSE (NULL: no limit); `need_df`: each study must have more
# samples than groups. Returns list(sizes (an integer matrix, one column
# per group), equal, lev).
power_sizes <- function (sizes, lev, ng, top, replace, need_df = TRUE, why = NULL) {

  G <- length(lev)

  if (is_auto(sizes)) {
    if (top < 2) {
      small <- lev[which.min(ng)]
      stop_input(
        'Group "', small, '" has only ', min(ng), ' sample', if (min(ng) != 1) 's',
        ': the default `sizes` draw at least 2, and fewer than a group has. Give `sizes`, or `replace = TRUE`.',
        arg = 'sizes' )
    }
    sizes <- unique(round(seq(min(3, top), top, length.out = 10)))
    say_auto('sizes', sizes, auto_line('sizes', sizes, why))
  }

  if (!is.numeric(sizes) || length(sizes) == 0 || anyNA(sizes) || any(!is.finite(sizes)) ||
      any(sizes < 1) || any(sizes %% 1 != 0) || any(sizes > 1e6))
    stop_input('`sizes` must be whole numbers of at least 1.', arg = 'sizes')

  if (is.matrix(sizes)) {
    if (ncol(sizes) != G)
      stop_input('A `sizes` matrix must have one column per group (', G, ').')
    if (!is.null(colnames(sizes))) {
      i <- match(lev, colnames(sizes))
      if (anyNA(i))
        stop_input('The columns of `sizes` must be named by the groups: ', name_list(lev), '.')
      sizes <- sizes[, i, drop = FALSE]
    }
    m     <- matrix(as.integer(sizes), nrow(sizes), G)
    equal <- FALSE
  }
  else {
    m     <- matrix(as.integer(sizes), length(sizes), G)
    equal <- TRUE
  }

  if (need_df && any(rowSums(m) <= G))
    stop_input('Each study needs more samples in all than groups (', G, '), to leave residual degrees of freedom.', arg = 'sizes')

  if (!replace && !is.null(ng)) {
    over <- which(apply(m, 2L, max) > ng)
    if (length(over))
      stop_input(
        'Group "', lev[[over[[1]]]], '" has ', ng[[over[[1]]]], ' samples, ',
        'fewer than the ', max(m[, over[[1]]]), ' in `sizes`: draw with ',
        '`replace = TRUE`, or give smaller `sizes`.', arg = 'sizes' )
  }

  colnames(m) <- lev
  list(sizes = m, equal = equal, lev = lev)
}


# The size columns of a power table, then power (hits / n_draws, or `hits`
# itself when n_draws is NA: closed form) with Wilson's interval.
power_table <- function (sz, hits, n_draws, conf_level) {

  m   <- sz$sizes
  out <- if (sz$equal) data.frame(size = unname(m[, 1L]))
         else stats::setNames(as.data.frame(m), paste0('n_', sz$lev))
  out$n_total <- as.integer(rowSums(m))

  if (is.na(n_draws)) {
    out$power <- as.double(hits)
    out$lower <- NA_real_
    out$upper <- NA_real_
  }
  else {
    ci <- power_wilson(hits, n_draws, conf_level)
    out$power <- hits / n_draws
    out$lower <- ci$lower
    out$upper <- ci$upper
  }
  out
}


# Wilson's score interval for x successes in n, as prop.test(correct =
# FALSE).
power_wilson <- function (x, n, conf_level) {
  z  <- core_qnorm(1 - (1 - conf_level) / 2)
  p  <- x / n
  z2 <- z * z
  ce <- (p + z2 / (2 * n)) / (1 + z2 / n)
  hw <- z * sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / (1 + z2 / n)
  list(lower = pmax(0, ce - hw), upper = pmin(1, ce + hw))
}


# The result: a data frame, a mieco result of kind power, with its
# attributes.
power_result <- function (out, method, ..., title) {
  attrs <- list(...)
  attr(out, 'method') <- method
  for (nm in names(attrs)) attr(out, nm) <- attrs[[nm]]
  new_mieco(out, 'power', base = 'data.frame', title = title)
}


# print()'s header: the title, then the level and the pilot's effect size.
power_label <- function (x) {
  title <- mieco_title(x)
  if (is.null(title)) title <- 'Power'
  alpha <- attr(x, 'alpha', exact = TRUE)
  bits  <- if (is.numeric(alpha)) paste0('alpha = ', plot_num(alpha)) else NULL
  bits  <- c(bits, power_effect_label(x))
  if (length(bits)) paste0(title, ' (', paste(bits, collapse = '; '), ')') else title
}


# "pilot omega^2 = 0.08", "d = 0.45" (one metric), or NULL.
power_effect_label <- function (x) {
  w2 <- attr(x, 'omega_squared', exact = TRUE)
  if (is.numeric(w2) && length(w2) == 1)
    return (paste0('pilot omega^2 = ', plot_num(w2)))
  es <- attr(x, 'effect_size', exact = TRUE)
  ty <- attr(x, 'effect_type', exact = TRUE)
  if (is.numeric(es) && length(es) == 1 && is.character(ty))
    return (paste0(if (ty == 'cohen_d') 'd' else 'f', ' = ', plot_num(es)))
  x2 <- attr(x, 'phi', exact = TRUE)
  if (is.numeric(x2) && length(x2) == 1)
    return (paste0('pilot modified Cramer\'s phi = ', plot_num(x2)))
  NULL
}


print_mieco_power <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  print_table_result(x, n = n, width = width, digits = digits, ...)
}


#' Plots of Power
#'
#' `plot()` of a [permanova_power()], [alpha_power()] or
#' [composition_power()] result draws [plot_curve()]: the power against
#' the number of samples per group (or in all, for unequal sizes), one line
#' per metric, with the confidence band of simulated power, a dashed line
#' at `alpha` (the power when there is no effect), and, when a target
#' `power` was given, a line at it with the required size marked.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_curve()], after `x`:
#'
#' * `legend`: where to put the legend of metrics, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `col`: colours of the lines, one per metric. Default: the Okabe-Ito
#'   palette (see [mieco_plots]).
#' * `...`: passed on to [graphics::plot.default()], such as `main`,
#'   `sub`, `xlab` or `ylim`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [permanova_power()], [alpha_power()], [composition_power()],
#'   [mieco_plots]
#'
#' @name power_plots
#' @examples
#'     pwr <- alpha_power(effect_size = 0.5, power = 0.8)
#'     plot(pwr)
#'     plot_curve(pwr, legend = NULL)
#'
NULL


# Draws a power result (see ?power_plots).
plot_mieco_power <- function (x, legend = 'right', col = NULL, ...) drawn_by_core()
