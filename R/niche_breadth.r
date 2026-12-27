# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# niche_breadth(), niche_breadth_test() and niche_breadth_community():
# Levins' niche breadth and its relatives (Levins 1968; Hurlbert 1978;
# Feinsinger et al. 1981), the generalist / specialist classification by a
# null model (as EcolUtils' spec.gen() does it), and the community mean,
# with src/core/niche_breadth.c and the count null models of src/null_models.c.
#
# The indices (B, its standardized form B_A, Shannon breadth), states as
# groups of samples with their values averaged, and the abundance-weighted
# community mean follow EcoNiche 1.0.3's niche_width_calc(),
# levins_calc_binned() and levins_calc_group() (Shuotao Zhou; notice
# below), restructured for mieco, see plans/niche_breadth.md: samples are
# normalized by `norm` (EcoNiche: none in niche_width_calc(), relative
# abundances in levins_calc_binned()), features are not filtered (EcoNiche
# drops those below min_occ and min_abund), and states come from `groups`
# rather than bins of an axis. spaa, MicroNiche, EcolUtils (no licence) and
# vegan were used only through their documentation and outputs.
#
# EcoNiche's notice (its LICENSE file, with the MIT licence it refers to):
#
#   YEAR: 202
#   COPYRIGHT HOLDER: Shuotao Zhou
#
#   Permission is hereby granted, free of charge, to any person obtaining a
#   copy of this software and associated documentation files (the
#   "Software"), to deal in the Software without restriction, including
#   without limitation the rights to use, copy, modify, merge, publish,
#   distribute, sublicense, and/or sell copies of the Software, and to
#   permit persons to whom the Software is furnished to do so, subject to
#   the following conditions:
#
#   The above copyright notice and this permission notice shall be included
#   in all copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
#   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
#   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
#   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.


# The indices, in the order of src/core/niche_breadth.c's codes, with display
# names.
NICHE_INDICES <- c(
  levins     = "Levins' B",
  levins_std = "Standardized Levins' B (B_A)",
  shannon    = 'Shannon breadth (H)',
  hurlbert   = "Hurlbert's B'",
  feinsinger = "Feinsinger's PS",
  occurrence = 'Occurrence' )


#' Niche Breadth, and Generalists and Specialists
#'
#' How evenly each feature spreads over **states** (samples, or groups of
#' samples): Levins' niche breadth and its relatives (`niche_breadth()`);
#' each feature classed as a **habitat generalist**, **specialist** or
#' neither by comparing its breadth with null tables that keep the margins
#' (`niche_breadth_test()`, as EcolUtils' `spec.gen()`); and each sample's
#' community-level breadth, the mean breadth of its features
#' (`niche_breadth_community()`).
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts or other non-negative values (samples
#'        \eqn{\times} features), or any of the objects listed under
#'        **Input Types**. `niche_breadth_test()` needs whole numbers: its
#'        null tables move individual reads. Samples with no counts are left
#'        out, with a warning.
#'
#' @param index  Which index to compute: `"levins_std"` (the default),
#'        `"levins"`, `"shannon"`, `"hurlbert"`, `"feinsinger"` or
#'        `"occurrence"`; see Details. `niche_breadth()` takes several and
#'        returns a column for each; `niche_breadth_test()` and
#'        `niche_breadth_community()` take one.
#'
#' @param groups  Optional: states are groups of samples (habitats, sites,
#'        bins of a gradient) instead of single samples, and a feature's
#'        value in a state is the **mean** of its (normalized) values over
#'        the group's samples. One value per sample, matched to the samples
#'        by name when both are named, else in the samples' order; or, with
#'        `data`, the name of one of its columns. Samples whose group is
#'        `NA` are left out. Default: `NULL`, each sample is a state.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be
#'        in the same order as the samples. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param resources  Optional: how much of the resource (or habitat) each
#'        state offers, \eqn{q_j}, for `"hurlbert"` and `"feinsinger"`. One
#'        positive number per state (per group with `groups`, else per
#'        sample), matched by name when named, else in order (the groups'
#'        levels, or the samples' order); rescaled to sum to 1. Default:
#'        `NULL`, every state offers the same, \eqn{q_j = 1/K}.
#'
#' @param norm  How each sample's values are normalized before states are
#'        compared: `"percent"` (the default: relative abundances, so that
#'        a deeply sequenced sample doesn't count for more than a shallow
#'        one), `"none"` (the values as given, as spaa, MicroNiche and
#'        EcolUtils use them), `"hellinger"` (square roots of relative
#'        abundances), `"chord"` (each sample scaled to unit length) or
#'        `"binary"` (presence / absence).
#'
#' @param null_model  How null tables are made: `"quasiswap_count"` (the
#'        default; also `"quasiswap"`, as EcolUtils' `perm.method` names it)
#'        keeps every sample's depth, every feature's total and the
#'        table's number of non-zero cells; `"r2dtable"` keeps the depths
#'        and totals only. See "The null models".
#'
#' @param n_draws  The number of null tables. Default: `1000`, as
#'        EcolUtils.
#'
#' @param conf_level  The central share of each feature's null values
#'        between `lower` and `upper`: a number strictly between 0 and 1.
#'        Default: `0.95`, EcolUtils' `probs = c(0.025, 0.975)`.
#'
#' @param seed   An integer seed for the null tables. The same `seed` gives
#'        identical results, for any number of `cpus`. Default: `0`
#'
#' @param breadth  For `niche_breadth_community()`: each feature's breadth,
#'        as a `niche_breadth()` result (its `index` column is used) or a
#'        numeric vector, matched to the features of `counts` by name when
#'        both are named, else in order. Features with an `NA` breadth (or
#'        missing from a named vector) are left out. Default: `NULL`,
#'        `niche_breadth(counts, index)`.
#'
#' @param weighted  For `niche_breadth_community()`: weight each feature's
#'        breadth by its relative abundance in the sample (`TRUE`, the
#'        default, as EcoNiche's `levins_calc_group()`) or average the
#'        breadths of the features present (`FALSE`).
#'
#' @return
#' `niche_breadth()`: a data frame, a mieco result (see [mieco]) of kinds
#' `c("niche_breadth", "features")` that [plot_breadth()] draws (see
#' [niche_breadth_plots]), one row per feature, with
#' columns `feature`, `total` (the sum of its state values: its normalized
#' values, averaged within groups), `occurrence` (the number of states it
#' is present in) and one column per `index`. A feature absent from every
#' state has `NA` indices. Attributes: `method` (`"niche_breadth"`),
#' `n_states` (\eqn{K}), `norm` (the units of `total`), and `resources`
#' (the \eqn{q_j} used, named by state) when `index` includes `"hurlbert"`
#' or `"feinsinger"`.
#'
#' `niche_breadth_test()`: a data frame, a mieco result of kinds
#' `c("niche_breadth_test", "features")` that [plot_occurrence()] and
#' [plot_breadth()] draw, one row per feature, with columns:
#' \describe{
#'   \item{`feature`, `total`, `occurrence`}{As in `niche_breadth()`.}
#'   \item{`obs`}{The feature's `index`.}
#'   \item{`null_mean`, `null_sd`}{The mean and standard deviation of its
#'     null values.}
#'   \item{`lower`, `upper`}{The \eqn{(1 - }`conf_level`\eqn{)/2} and
#'     \eqn{(1 + }`conf_level`\eqn{)/2} quantiles of its null values
#'     ([stats::quantile()]'s default type 7, as EcolUtils).}
#'   \item{`z`}{\eqn{(}`obs`\eqn{ - }`null_mean`\eqn{) / }`null_sd`
#'     (`NA` when the null values are all equal, to within rounding).}
#'   \item{`p_value`}{The two-sided permutation p-value: twice the smaller of
#'     the shares of null values at or above `obs` and at or below it,
#'     counting `obs` itself among them, at most 1. A null value within a
#'     relative \eqn{10^{-12}} of `obs` counts as equal.}
#'   \item{`class`}{A factor: `"specialist"` (`obs < lower`), `"generalist"`
#'     (`obs > upper`) or `"neutral"`; a difference must exceed a relative
#'     \eqn{10^{-12}}, so that rounding doesn't decide at the interval's
#'     ends.}
#' }
#' Attributes: `method` (`"niche_breadth_test"`), `index`, `null_model`,
#' `n_draws`, `conf_level`, `n_states`, `norm`, and `resources` as above.
#'
#' `niche_breadth_community()`: a numeric vector, one value per sample
#' (named by sample): the mean breadth of the features present in it
#' (weighted by their relative abundances with `weighted = TRUE`). `NA` for
#' a sample with no feature that has a breadth.
#'
#' @details
#' **The indices.** With \eqn{p_{j}} the share of a feature's abundance
#' found in state \eqn{j} (\eqn{j = 1, \ldots, K}):
#' * `levins`: Levins' (1968) \eqn{B = 1 / \sum_j p_j^2}, the inverse
#'   Simpson index taken across states: from 1 (in one state only) to
#'   \eqn{K} (equally abundant in every state).
#' * `levins_std`: Hurlbert's (1978) standardized
#'   \eqn{B_A = (B - 1)/(K - 1)}, from 0 to 1 (EcoNiche's `levins_Bstd`,
#'   and the "B" of most microbiome papers' figures). `NA` when \eqn{K = 1}.
#'   MicroNiche's `levins.Bn()` reports \eqn{B / K} instead.
#' * `shannon`: \eqn{H = -\sum_j p_j \log p_j} (natural log), from 0 to
#'   \eqn{\log K} (spaa's and EcoNiche's Shannon breadth).
#' * `hurlbert`: Hurlbert's (1978) \eqn{B' = 1 / \sum_j (p_j^2 / q_j)},
#'   breadth relative to how much of each state is available (`resources`
#'   \eqn{q_j}): 1 when the feature tracks the resources exactly. With
#'   equal resources, \eqn{B' = B / K}.
#' * `feinsinger`: Feinsinger et al.'s (1981) proportional similarity
#'   \eqn{PS = 1 - \frac{1}{2}\sum_j |p_j - q_j| = \sum_j \min(p_j, q_j)},
#'   from \eqn{\min_j q_j} to 1.
#' * `occurrence`: the number of states the feature is present in
#'   (EcolUtils' third option).
#'
#' **Niche breadth across samples** is habitat breadth: how widely a feature
#' is spread over the sampled environments, not which resources it uses.
#' States should be comparable: with `norm = "none"`, a sample sequenced
#' ten times deeper weighs ten times more, so the default normalizes each
#' sample to relative abundances first (`groups` then averages them).
#'
#' **Generalists and specialists.** Microbial ecologists call features with
#' a broad niche habitat generalists and those with a narrow one
#' specialists (Pandit et al. 2009; Logares et al. 2013), usually by
#' comparing each feature's observed breadth with its breadth in tables
#' randomized by a null model (EcolUtils' `spec.gen()`, Salazar 2015):
#' above the null values' upper quantile, a generalist; below the lower
#' one, a specialist. The classes depend on the null model, and on rare
#' features: a feature seen in two samples can't be called a generalist,
#' and its null values hardly vary. Filtering rare features first (as
#' EcolUtils' example does) also makes the test faster. Classes are often
#' compared further, e.g. by subsetting `counts` to each class's features
#' and running [neutral_model()] or [assembly_processes()] on each.
#'
#' **The null models.** Null table \eqn{r} is drawn from PCG stream
#' \eqn{r} of `seed`, independently of the others.
#' * `"r2dtable"`: a random table with the same sample depths and feature
#'   totals, uniform over the ways of dealing the reads to the samples
#'   (the multiple hypergeometric distribution, as R's [stats::r2dtable()],
#'   Patefield 1981): each feature's reads are dealt in turn, by conditional
#'   hypergeometric draws (NumPy's sampler) or one read at a time.
#' * `"quasiswap_count"`: such a table, whose number of non-zero cells (the
#'   fill) is then brought back to the observed one by moves on random 2
#'   \eqn{\times} 2 submatrices that keep both margins (Miklós & Podani
#'   2004's quasiswap idea for counts; vegan's `quasiswap_count`, which
#'   EcolUtils uses): a move takes the smaller of the two values on one
#'   diagonal from both of them and adds it to the other diagonal, emptying
#'   a cell; it is made if it
#'   doesn't take the fill further from the observed one (so moves that
#'   keep the fill are made too), choosing at
#'   random when both diagonals qualify. A random table spreads each
#'   feature's reads far more evenly than real (aggregated) data do, so
#'   restoring the fill matters: with `"r2dtable"` most features look like
#'   specialists. The tables keep both margins and the fill, but are not
#'   uniform over such tables (nor are vegan's). Their cost grows with the
#'   number of cells and with how far the random table's fill is from the
#'   observed one: about 0.6 s per table for 500 samples \eqn{\times}
#'   3,700 features at 10\% fill on one thread.
#'
#' With `groups`, null tables are drawn over the samples that have a group,
#' and averaged within groups as the observed table is.
#'
#' @section Differences from EcolUtils, spaa, MicroNiche and EcoNiche:
#' * `norm = "percent"` by default; spaa, MicroNiche, EcolUtils and
#'   EcoNiche's `niche_width_calc()` use the values as given (`norm =
#'   "none"`).
#' * The null tables are drawn by mieco's own code, from PCG streams
#'   instead of R's random numbers: the same in distribution as vegan's
#'   `quasiswap_count` (whose moves were settled on its outputs, as its
#'   documentation doesn't give them all), not the same draws. vegan's
#'   moves can't raise the fill of some tables (they can't fill a last
#'   empty cell), so vegan and EcolUtils never finish on tables with no
#'   zeros, or with very few; when the fill must rise and no move has
#'   changed it in a long run, mieco moves one read at a time instead.
#' * Features absent from every state are kept, with `NA` indices
#'   (EcolUtils expects them removed first; EcoNiche drops features below
#'   `min_occ = 3` and `min_abund = 5`).
#' * EcolUtils' `sign` is the `class` column here, with levels
#'   `"specialist"`, `"neutral"` and `"generalist"`.
#' * MicroNiche sums each group's counts; `groups` averages each group's
#'   (normalized) values, as EcoNiche's `agg_fun = "mean"` does. They agree
#'   for groups of equal size with `norm = "none"`. MicroNiche's
#'   `levins.Bn()` is `levins` divided by \eqn{K}.
#'
#' @section Same names in other packages:
#' None known. spaa's `niche.width()`, EcolUtils' `spec.gen()`,
#' MicroNiche's `levins.Bn()`, `hurlberts.Bn()` and `feinsingers.PS()`, and
#' EcoNiche's `niche_width_calc()` and `levins_calc_group()` compute the
#' same quantities.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('levins1968', 'hurlbert1978', 'feinsinger1981', 'pandit2009', 'logares2013', 'miklos2004', 'patefield1981', 'finn2020', 'salazar2015')`
#'
#' @seealso [niche_breadth_plots], [neutral_model()],
#'   [assembly_processes()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 samples along a gradient: 20 features occur everywhere, 20 in
#'     # a few neighbouring samples each.
#'     set.seed(1)
#'     counts <- cbind(
#'       matrix(rpois(30 * 20, 20), 30, 20),
#'       sapply(1:20, function (j) rpois(30, 100 * (abs(1:30 - 1.5 * j) < 3))) )
#'     dimnames(counts) <- list(paste0('S', 1:30), paste0('F', 1:40))
#'
#'     niche_breadth(counts, index = c('levins', 'levins_std', 'shannon'))
#'
#'     # States as groups of samples
#'     niche_breadth(counts, groups = rep(1:5, each = 6))
#'
#'     res <- niche_breadth_test(counts, n_draws = 99)
#'     res
#'     plot(res)
#'
#'     # Each sample's community breadth
#'     niche_breadth_community(counts)
#'
niche_breadth <- function (
    counts, index = 'levins_std', groups = NULL, data = NULL, resources = NULL,
    norm = 'percent', margin = 1L, cpus = n_cpus() ) {
  native_fn('niche_breadth')
}


#' @rdname niche_breadth
#' @export
niche_breadth_test <- function (
    counts, index = 'levins_std', groups = NULL, data = NULL, resources = NULL,
    norm = 'percent', null_model = 'quasiswap_count', n_draws = 1000L,
    conf_level = 0.95, margin = 1L, seed = 0L, cpus = n_cpus() ) {
  native_fn('niche_breadth_test')
}


#' @rdname niche_breadth
#' @export
niche_breadth_community <- function (
    counts, breadth = NULL, weighted = TRUE, index = 'levins_std',
    margin = 1L, cpus = n_cpus() ) {
  native_fn('niche_breadth_community')
}


#------------------------------------------------------------------------------
# print(): the header lines.
#------------------------------------------------------------------------------
niche_breadth_label <- function (x) {
  K <- attr(x, 'n_states', exact = TRUE)
  if (is.null(K)) return ('Niche breadth')
  sprintf('Niche breadth across %d states', K)
}

niche_breadth_test_label <- function (x) {
  ix <- attr(x, 'index', exact = TRUE)
  if (is.null(ix)) return ('Niche breadth null model test')
  tab <- table(factor(x$class, levels = c('generalist', 'neutral', 'specialist')))
  c(
    'Niche breadth null model test',
    sprintf(
      '%s; %s null model, %d draws, %s%% interval',
      NICHE_INDICES[[ix]], attr(x, 'null_model', exact = TRUE),
      attr(x, 'n_draws', exact = TRUE), format(100 * attr(x, 'conf_level', exact = TRUE)) ),
    sprintf(
      '%d generalist%s, %d neutral, %d specialist%s',
      tab[['generalist']], if (tab[['generalist']] == 1) '' else 's',
      tab[['neutral']], tab[['specialist']], if (tab[['specialist']] == 1) '' else 's' ) )
}


#' Plots of Niche Breadth
#'
#' `plot()` of a [niche_breadth()] result draws [plot_breadth()]: each
#' feature's breadth against its mean abundance over the states (log
#' scale). `plot()` of a [niche_breadth_test()] result draws
#' [plot_occurrence()] by default, each feature's occurrence (the share of
#' states it is present in) against its mean abundance, coloured by class
#' (generalist, neutral, specialist), as EcolUtils' `spec.gen()` example
#' does; [plot_breadth()] draws its breadth (its `obs`) instead.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `index`: for a [niche_breadth()] result with several indices, which
#'   one to draw. Default: `NULL`, the first.
#' * `legend`: for a [niche_breadth_test()] result: where the legend goes,
#'   outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: passed on to [graphics::plot()], such as `main`, `pch`, `cex`
#'   or `xlim`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [niche_breadth()], [niche_breadth_test()], [mieco_plots]
#'
#' @name niche_breadth_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rnbinom(30 * 40, mu = 20, size = 0.3), 30, 40)
#'
#'     plot(niche_breadth(counts))
#'     res <- niche_breadth_test(counts, n_draws = 99)
#'     plot(res)
#'     plot_breadth(res)
#'
NULL


# Draws a niche_breadth() result (see ?niche_breadth_plots).
plot_mieco_niche_breadth <- function (x, index = NULL, ...) drawn_by_core()


# Draws a niche_breadth_test() result (see ?niche_breadth_plots).
plot_mieco_niche_breadth_test <- function (
    x, type = c('occurrence', 'breadth'), legend = 'right', ...) drawn_by_core()
