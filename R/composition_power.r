# composition_power(): a port of the Monte Carlo power of HMP 2.0.1's
# generalized Wald-type test of mean compositions (MC.Xmcupo.statistics(),
# Xmcupo.statistics.Hnull.Ha(), Xmcupo.statistics(), Xmcupo.sevsample(),
# Xmcupo.effectsize(), weirMoM(), DM.MoM()), modified for mieco: the
# simulation runs in C (src/core/composition_power.c) on PCG, and the parameters
# and results are checked and returned as mieco's other power functions
# do. HMP is covered by this license:
#
#   Copyright 2019 Patricio S. La Rosa, Elena Deych, Sharina Carter,
#   Berkley Shands, Dake Yang, William D. Shannon
#
#   Licensed under the Apache License, Version 2.0 (the "License");
#   you may not use this file except in compliance with the License.
#   You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
#   implied. See the License for the specific language governing
#   permissions and limitations under the License.
#
# Changes Copyright 2026 mieco authors, under the same license.



#' Power and Sample Size for Comparing Mean Compositions
#'
#' How many samples per group does a study need to show that groups differ
#' in their mean taxa composition? `composition_power()` simulates studies
#' of read counts from a Dirichlet-multinomial distribution for each group,
#' with the mean proportions and overdispersion of a pilot study (or ones
#' you give), tests each with the generalized Wald-type statistic of La Rosa
#' et al. (2012), and reports the share that reject: the power. It ports the
#' power calculation of the HMP package (`MC.Xmcupo.statistics()`), in
#' parallel C.
#'
#' @inheritParams permanova_power
#' @inheritParams documentation
#'
#' @param counts  The pilot study's counts: a matrix of samples (rows) by
#'        taxa, or a sparse matrix, phyloseq, rbiom or moxi object, as [dirmult_ttest()]
#'        takes (see `margin`). Or
#'        `NULL`, with `pi` and `theta`.
#'
#' @param groups  The pilot's groups: a vector with one value per sample,
#'        or the name of a column of `data`.
#'
#' @param data  Sample metadata, holding the column named in `groups`.
#'        Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param pi  Instead of `counts`: each group's mean proportions, a matrix
#'        with one row per group (row names are the groups' names) and one
#'        column per taxon. Each row is scaled to sum to 1.
#'
#' @param theta  With `pi`: each group's overdispersion, between 0 (a
#'        multinomial: no more variation between samples than sampling
#'        gives) and 1. One value for all groups, or one per group.
#'
#' @param depths  The number of reads of each simulated sample. One
#'        number, or a vector that each group's samples cycle through, or a
#'        list with such a vector per group. Default, with `counts`: each
#'        group's pilot depths, in turn.
#'
#' @param sizes  The study sizes to evaluate: the number of samples in
#'        **each** group (a vector), or a matrix with one column per group
#'        for unequal designs. `"auto"` (the default), with `counts`, uses
#'        10 evenly spaced whole numbers from 2 to twice the largest pilot
#'        group, and says which (see [mieco_conditions]); `NULL` is the
#'        same. Required with `pi`.
#'
#' @param n_draws  The number of studies simulated at each size. Default:
#'        `1000` (HMP suggests at least 1,000).
#'
#' @param df  The degrees of freedom of the \eqn{\chi^2} critical value:
#'
#'   * `'hmp'` (the default): \eqn{K(J - 1)}, for \eqn{K} groups and
#'     \eqn{J} taxa, as HMP's `MC.Xmcupo.statistics()` uses. Conservative:
#'     its power is lower.
#'   * `'test'`: \eqn{(K - 1)(J - 1)}, the test's own (HMP's
#'     `Xmcupo.sevsample()`).
#'
#' @param alpha  The significance level of each simulated study's test.
#'        Default: `0.05`.
#'
#' @param seed  An integer seed for the simulation. Default: `0`.
#'
#' @param margin  When `counts` is a matrix: `1` if samples are rows
#'        (the default), `2` if samples are columns.
#'
#' @return A data frame, a mieco result (see [mieco]) of kind `power`
#'   (its plot: [power_plots]), with
#'   one row per study size: `size` (or one `n_<group>` column per group,
#'   for unequal sizes), `n_total`, `power` (the share of studies whose
#'   statistic exceeds the critical value), and Wilson's interval `lower`,
#'   `upper`.
#'
#'   Attributes: `method` (`"composition_power"`); `alpha`, `n_draws`, `df`
#'   (the degrees of freedom used) and `conf_level`; the parameters
#'   simulated, `pi` (groups by taxa) and `theta`; and with `counts`, the
#'   pilot's own `statistic` (its \eqn{X_{mcupo}}) and `phi` (HMP's modified
#'   Cramér's \eqn{\phi}, the pilot's effect size, from 0 to 1).
#'
#' @details
#'
#' **Method**
#'
#' Each group's mean proportions \eqn{\pi_g} are its pooled proportions in
#' the pilot (the sum of each taxon's reads over all reads), and its
#' overdispersion \eqn{\theta_g} is Weir & Hill's moment estimate, as HMP's
#' `DM.MoM()`. Taxa with no reads in the pilot are left out.
#'
#' Each simulated sample draws its composition from a Dirichlet distribution
#' with shape \eqn{\pi_g (1 - \theta_g) / \theta_g}, then its reads from a
#' multinomial. For each study, \eqn{\pi_g} and \eqn{\theta_g} are estimated
#' again (taxa with no reads in a group get a share \eqn{1 / (2(N_g + 1))},
#' taken evenly from the others, for \eqn{N_g} the group's reads), and
#' \deqn{X_{mcupo} = \sum_g \sum_j \frac{(\hat\pi_{gj} - \hat\pi_{0j})^2}{\hat\pi_{0j}\, x_g}}
#' with \eqn{x_g = (\hat\theta_g (\sum_i N_i^2 - \sum_i N_i) + \sum_i N_i) /
#' (\sum_i N_i)^2} over the group's samples and \eqn{\hat\pi_0} the
#' \eqn{1/x_g}-weighted mean of the \eqn{\hat\pi_g}. The power is the share
#' of studies with \eqn{X_{mcupo}} above the \eqn{1 - \alpha} quantile of
#' \eqn{\chi^2_{df}}, with Wilson's interval at `conf_level`.
#'
#'
#' **Reading the result**
#'
#' A pilot whose groups differ little has a small `phi`, and needs many
#' samples. Power from a pilot is optimistic, as its differences are
#' estimated with error. The simulation assumes each group's samples follow
#' one Dirichlet-multinomial: real communities that form clusters vary more,
#' which this power doesn't account for.
#'
#'
#' **Reproducibility**
#'
#' Each simulated study has a random number stream of its own, seeded from
#' `seed` and the study's number, so results are identical from run to run
#' and for any number of `cpus`; `set.seed()` has no effect.
#'
#'
#' **Differences from HMP**
#'
#' * HMP returns \eqn{(\#\{X > q\} + 1) / (numMC + 1)} and calls it a
#'   p-value; `composition_power()` returns the share \eqn{\#\{X > q\} /
#'   n\_draws}, with an interval, at each of `sizes`.
#' * HMP takes the parameters and the depths of every sample;
#'   `composition_power()` also estimates them from pilot counts.
#' * `df = 'test'` uses the test's own degrees of freedom, which HMP's
#'   power calculation doesn't.
#' * \eqn{\theta = 0} simulates a multinomial (HMP divides by 0); a negative
#'   pilot estimate (less variation than a multinomial) is set to 0, with a
#'   warning.
#' * The random draws differ from HMP's (which uses R's generator), so the
#'   power agrees with HMP's only up to Monte Carlo error.
#'
#' @references
#' `r mieco_refs('larosa2012', 'weir2002')`
#'
#' @seealso [permanova_power()], [alpha_power()], [power_plots]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # A pilot study: 8 samples in each of two groups, 10 taxa.
#'     set.seed(1)
#'     counts <- matrix(rpois(16 * 10, 50), 16, 10)
#'     counts[9:16, 1:2] <- counts[9:16, 1:2] + 15
#'     grp <- rep(c('A', 'B'), each = 8)
#'
#'     pwr <- composition_power(counts, grp, sizes = c(2, 4, 6, 8), n_draws = 200)
#'     pwr
#'     plot(pwr)
#'
#'     # From given parameters, as HMP's MC.Xmcupo.statistics().
#'     pi <- rbind(A = c(0.4, 0.3, 0.2, 0.1), B = c(0.3, 0.3, 0.2, 0.2))
#'     composition_power(pi = pi, theta = 0.01, depths = 1000,
#'                       sizes = c(5, 10, 20), n_draws = 200)
#'
composition_power <- function (
    counts = NULL, groups = NULL, data = NULL, pi = NULL, theta = NULL,
    depths = NULL, sizes = 'auto', n_draws = 1000L, alpha = 0.05,
    df = 'hmp', margin = 1L, conf_level = 0.95, seed = 0L,
    cpus = n_cpus() ) {
  native_fn('composition_power')
}


