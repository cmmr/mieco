# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# core_occupancy(): abundance-occupancy core prioritization (Shade &
# Stopnisek 2019), with src/core/core_occupancy.c for the Bray-Curtis curve and
# core_features()' kernel (src/core/feature_prevalence.c) for occupancy and mean
# abundance. Ported from ShadeLab's script/Core_prioritizing_script.R
# (PAPER_Shade_CurrOpinMicro, commit 5d221ff), restructured for mieco (see
# plans/core_occupancy.md):
#
#  * occupancy and mean relative abundance of each OTU; with a grouping,
#    the ranking index (sumF + sumG) / nS, sumF the sum of the OTU's
#    occupancies within the groups and sumG the number of groups it
#    occupies fully (here nS is twice the number of groups, as in the
#    script's genotype and site examples; its time example divides by the
#    number of groups, which ranks the same);
#  * OTUs ranked by it (stable: ties keep the table's order, as dplyr's
#    arrange()), and for the top k, k = 1 .. 500, the mean over the pairs
#    of samples of their Bray-Curtis dissimilarity on those OTUs with the
#    samples' full depth as denominator, as a share of the whole table's;
#  * the core: the top k at the last increase of at least 2% (lastCall),
#    or at the elbow, the largest first-order difference (fo_difference,
#    after https://pommevilla.github.io/random/elbows.html).
#
# Here the curve is one running sum over the ranked features of each
# feature's sum of absolute differences over the pairs (no prefix is
# recomputed), at unequal depths of relative abundances, and the core at no
# increase after rank 1 is the top feature (the script's lastCall is
# missing there). The script's sncm.fit.R (Burns et al.'s unlicensed code)
# is not ported: neutral_model() takes its place, and plot() draws its fit.
#
# ShadeLab's notice:
#
#   MIT License
#
#   Copyright (c) 2019 ShadeLab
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



#' Abundance-Occupancy Core (Shade & Stopnisek)
#'
#' Ranks the features by how consistently they occur, then finds how many
#' of the top-ranked features it takes to account for the community's
#' Bray-Curtis dissimilarity (Shade & Stopnisek 2019): the **core** is the
#' top \eqn{k} at the last rank where adding a feature still raises the
#' mean Bray-Curtis dissimilarity by at least 2%, or at the elbow of that
#' curve. A port of ShadeLab's script.
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts, **rarefied to equal depth** (see
#'        [rarefy()]), samples \eqn{\times}{x} features, or any of the
#'        objects listed under **Input Types**. Other tables are accepted:
#'        with unequal depths, Bray-Curtis is computed on relative
#'        abundances, with a warning (see **Depth**). Samples whose values
#'        are all 0 are left out, with a warning.
#'
#' @param groups  Optional: time points, sites, genotypes, or any other
#'        grouping of the samples, to rank features by their occupancy
#'        **within** each group and by the number of groups they occupy
#'        fully (see **Ranking**). One value per sample, matched to the
#'        samples by name when both are named, else in the samples' order;
#'        or, with `data`, the name of one of its columns. Samples whose
#'        group is `NA` are left out. Default: `NULL`, rank by occupancy.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be in
#'        the same order as the samples. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param max_rank  How many of the ranked features the Bray-Curtis curve
#'        adds, one at a time: the core is chosen among the top `max_rank`.
#'        Default: `500`, as the script (which says it "can be set to the
#'        entire length"); `Inf`, or any number above the number of
#'        features, adds them all.
#'
#' @param rule  Which cut-off makes the core (the `core` column):
#'        `"last_increase"` (default), the last rank whose feature raises
#'        the mean Bray-Curtis dissimilarity by at least `increase`; or
#'        `"elbow"`, the rank of the curve's largest first-order difference.
#'        Both are reported either way.
#'
#' @param increase  The ratio of the mean Bray-Curtis dissimilarity at rank
#'        \eqn{k} to that at \eqn{k - 1} that counts as an increase, at
#'        least (`>=`). Default: `1.02`, an increase of 2%.
#'
#' @param split  To rank the features and find the core separately within each level
#'        of a column of `data` (each body site, say), on that level's samples
#'        alone: its name, or one value per sample. The plots have a panel per
#'        level. See "Splitting other analyses" below, and [mieco_split].
#'        `NULL` (the default) for one analysis of all the samples.
#'
#' @return A data frame, a mieco result (see [mieco]) of kinds
#'   `c("core_occupancy", "features")` (its plots:
#'   [core_occupancy_plots]), with one row per feature, in rank order.
#'   Columns:
#'   \describe{
#'     \item{`feature`}{The feature's name (its index if it has none).}
#'     \item{`occupancy`}{The share of the samples it is present (non-zero)
#'       in.}
#'     \item{`mean_abundance`}{The mean over the samples of its relative
#'       abundance (each sample divided by its total), zeros included.}
#'     \item{`index`}{With `groups` only: the ranking index,
#'       \eqn{(\sum_g F_g + \sum_g [F_g = 1]) / 2G}, between 0 and 1 (see
#'       **Ranking**).}
#'     \item{`rank`}{Its rank: by `index` with `groups`, else by
#'       `occupancy`, highest first; ties keep the table's order.}
#'     \item{`core`}{`TRUE` for the core: rank at most `last_increase` (or
#'       `elbow`, by `rule`).}
#'   }
#'   Attributes:
#'   \describe{
#'     \item{`method`}{`"core_occupancy"`.}
#'     \item{`curve`}{A data frame, one row per rank \eqn{k} up to
#'       `max_rank` (or the number of features): `rank`; `mean_bc`, the
#'       mean over the pairs of samples of their Bray-Curtis dissimilarity
#'       on the top \eqn{k} features, with the samples' totals as
#'       denominators; `proportion_bc`, its share of `total_bc`;
#'       `increase`, `mean_bc` over that at the rank before (`NA` at rank
#'       1); `fo_diff`, the first-order difference that finds the elbow
#'       (`NA` at the last rank). Also `as.data.frame(x, part = "curve")`.}
#'     \item{`last_increase`, `elbow`}{The two cut-offs, ranks: the last
#'       rank whose `increase` is at least `increase` (1 if none is), and
#'       the rank of the largest `fo_diff`.}
#'     \item{`rule`, `increase`}{As used.}
#'     \item{`total_bc`}{The mean Bray-Curtis dissimilarity of the whole
#'       table, over the pairs of samples.}
#'     \item{`depth`}{The samples' common total, or `NA` when they differ
#'       (and relative abundances were used).}
#'     \item{`n_samples`}{The samples used (with `groups`, a named integer
#'       per group).}
#'     \item{`n_left_out`}{The samples left out: those whose values are all
#'       0, and with `groups`, those whose group is `NA`.}
#'   }
#'
#' @details
#' **Ranking.** Without `groups`, features are ranked by occupancy. With
#' `groups` (\eqn{G} of them), by Shade & Stopnisek's index, which rewards
#' features that occur in every group and in every sample of a group:
#' \deqn{I = \frac{\sum_g F_g + \sum_g [F_g = 1]}{2G},}{I = (sum_g F_g +
#' sum_g [F_g = 1]) / (2 G),} \eqn{F_g} the feature's occupancy within
#' group \eqn{g}. \eqn{I = 1} for a feature present in every sample. Ties
#' keep the table's order of the features, as the script's (stable) sort
#' does, so they decide the order of equally ranked features (common
#' without `groups`, where occupancy takes only \eqn{n + 1} values).
#'
#' **The curve.** For the top \eqn{k} features, each pair of samples
#' \eqn{i, j} has the Bray-Curtis dissimilarity of those features with the
#' samples' totals \eqn{N} as denominator,
#' \eqn{\sum_{f \le k} |x_{if} - x_{jf}| / 2N}{sum_{f <= k} |x_if - x_jf|
#' / (2 N)}, which reaches the samples' Bray-Curtis dissimilarity at the
#' last feature; `mean_bc` is its mean over the pairs. The core is the top
#' `last_increase` features: past that rank, no feature adds 2% to the
#' mean dissimilarity. The elbow is the rank \eqn{k} that maximizes
#' \eqn{(B_k - B_1) / k - (B_K - B_k) / (K - k)}, \eqn{B} the curve and
#' \eqn{K} its last rank, which depends on `max_rank`.
#'
#' **Depth.** The script divides by its one rarefaction depth. When the
#' samples' totals differ (beyond rounding), mieco computes each pair's
#' dissimilarity from relative abundances,
#' \eqn{\sum |p_{if} - p_{jf}| / 2}{sum |p_if - p_jf| / 2}, which equals
#' the script's value at equal depth, and warns, as [neutral_model()] does;
#' occupancy still depends on depth, so rarefy first ([rarefy()]).
#'
#' **The neutral model.** Shade & Stopnisek then compare the core with
#' Sloan's neutral model: core features above the model's prediction are
#' more frequent than dispersal alone explains, and so likely selected by
#' the host or environment. Fit it with [neutral_model()] and give the
#' result to `plot(x, neutral = )` (see [core_occupancy_plots]), or match
#' its `partition` column by `feature`.
#'
#' The curve's sums are threaded over features, keep sparse tables sparse,
#' and take \eqn{O(\textrm{nnz} \log n)}{O(nnz log n)} time (the script's
#' loop takes \eqn{O(n^2 k^2)}); results are the same for any `cpus`.
#'
#' @section Differences from the script:
#' * The script's index divides by the number of groups in its time
#'   example and by twice that in its genotype and site examples; mieco's
#'   is the latter, between 0 and 1. The ranking is the same.
#' * Without `groups`, the script has no ranking (its examples all have
#'   one); mieco ranks by occupancy, as the paper describes.
#' * The script's `IncreaseBC` is 0 at rank 1; mieco's `increase` is `NA`.
#'   When no rank after the first has an increase of 2%, the script's
#'   `lastCall` is missing (and its next steps fail); mieco's
#'   `last_increase` is 1.
#' * The script assumes equal depths (it is given one, `nReads`); see
#'   **Depth**. It needs at least 500 features; mieco takes `max_rank` and
#'   any number of features.
#' * The script's `fo_diffs` are those of `MeanBC`, as mieco's `fo_diff`;
#'   its last is `NaN`, here `NA`.
#' * The script fits the neutral model with Burns et al.'s `sncm.fit()`;
#'   mieco leaves it to [neutral_model()].
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('shade2019', 'stopnisek2021', 'burns2016')`
#'
#' @seealso [core_occupancy_plots], [core_features()], [neutral_model()],
#'   [rarefy()]
#'
#' @export
#' @examples
#'     # Counts rarefied to equal depth, as the method expects.
#'     set.seed(1)
#'     p <- rgamma(80, 0.3); p <- p / sum(p)
#'     counts <- t(replicate(24, as.vector(rmultinom(1, 2000, rgamma(80, 20 * p)))))
#'     colnames(counts) <- sprintf('ASV%02d', 1:80)
#'     time <- rep(c('June', 'July', 'August'), each = 8)
#'
#'     res <- core_occupancy(counts, time)
#'     res
#'     res$feature[res$core]
#'     plot(res, 'curve')
#'
#'     # The core against Sloan's neutral model: core features above its
#'     # prediction are likely selected by the environment.
#'     nm <- neutral_model(counts)
#'     plot(res, neutral = nm)
#'     merge(res[res$core, c('feature', 'rank')], nm[, c('feature', 'partition')])
#'
core_occupancy <- function (
    counts, groups = NULL, data = NULL, max_rank = 500L,
    rule = 'last_increase', increase = 1.02, margin = 1L,
    split = NULL, cpus = n_cpus() ) {
  mieco_begin('core_occupancy')
  if (!is.null(split)) return (split_run(environment()))

  # core_input() checks the table, groups and samples as core_features()
  # does; it reads these two, which here are fixed.
  detection  <- 0
  prevalence <- 0.5
  info <- core_input(grids = FALSE)

  if (!is.numeric(max_rank) || length(max_rank) != 1 || is.na(max_rank) ||
      max_rank < 1 || (is.finite(max_rank) && max_rank != round(max_rank)))
    stop_input('`max_rank` must be a whole number of 1 or more (or Inf).', arg = 'max_rank')

  k <- if (is.character(rule) && length(rule) == 1 && !is.na(rule))
         pmatch(tolower(rule), c('last_increase', 'elbow'))
  if (is.null(k) || is.na(k))
    stop_input('`rule` must be "last_increase" or "elbow".', arg = 'rule')
  rule <- c('last_increase', 'elbow')[[k]]

  if (!is.numeric(increase) || length(increase) != 1 || !is.finite(increase) || increase < 1)
    stop_input('`increase` must be a single number of 1 or more, such as 1.02 (2%).', arg = 'increase')

  co_compute(info, max_rank, rule, as.double(increase))
}



#------------------------------------------------------------------------------
# The result, from core_input()'s list.
#------------------------------------------------------------------------------
co_compute <- function (info, max_rank, rule, increase) {

  use <- info$code >= 0L
  n   <- sum(use)
  # (core_input() refuses a table with no sample left.)
  if (n < 2L) stop_input('core_occupancy() needs at least 2 samples, but there is 1.')

  # Occupancy and mean relative abundance (core_features()' kernel: values
  # above 0, per group).
  G  <- max(1L, length(info$lev))
  st <- .Call(
    C_feature_prevalence, info$counts, info$margin, NORM_PERCENT,
    as.integer(info$code), G, 0, numeric(0), info$cpus )
  n_g <- st$n_samples
  np  <- matrix(st$n_present[, , 1L], G)                 # G x D
  occupancy <- colSums(np) / n
  mean_ab   <- core_col_sums(matrix(st$sum, G)) / n

  # The ranking: by Shade & Stopnisek's index over the groups that have
  # samples (summed in the groups' order, as the script's dplyr summarise()
  # does), else by occupancy. Stable: ties keep the table's order.
  index <- NULL
  if (info$grouped) {
    keep  <- n_g > 0L
    Fg    <- np[keep, , drop = FALSE] / n_g[keep]
    index <- (core_col_sums(Fg) + colSums(Fg == 1)) / (2 * sum(keep))
  }
  key  <- if (is.null(index)) occupancy else index
  ord  <- order(key, decreasing = TRUE, method = 'radix')
  D    <- info$D
  K    <- as.integer(min(max_rank, D))

  # Each feature's sum over the pairs of |x_i - x_j|: of the counts at
  # equal depth (the script's numerator, exact for whole counts), else of
  # relative abundances.
  depth <- .Call(C_occupancy_depths, info$counts, info$margin)[use]
  equal <- all(depth == depth[[1]])
  if (!equal && max(depth) / min(depth) - 1 > 1e-9)
    warning(
      'core_occupancy() assumes equal depths (see rarefy()), but the samples ',
      'have different totals; Bray-Curtis is computed on relative abundances.',
      call. = FALSE )
  d <- .Call(
    C_occupancy_bc, info$counts, info$margin, if (equal) NORM_NONE else NORM_PERCENT,
    as.integer(ifelse(use, 0L, -1L)), info$cpus )
  pairs <- n * (n - 1) / 2
  denom <- 2 * pairs * (if (equal) depth[[1]] else 1)

  bc    <- core_cumsum(d[ord[seq_len(K)]]) / denom
  total <- core_sum(d) / denom
  inc   <- c(NA_real_, bc[-1L] / bc[-K])
  pos   <- seq_len(K)
  fo    <- (bc - bc[[1]]) / pos - (bc[[K]] - bc) / (K - pos)
  fo[[K]] <- NA_real_

  up    <- which(inc >= increase)
  last  <- if (length(up)) max(up) else 1L
  elbow <- if (K > 1L) which.max(fo) else 1L
  cut   <- if (rule == 'last_increase') last else elbow

  res <- data.frame(
    feature        = info$features[ord],
    occupancy      = occupancy[ord],
    mean_abundance = mean_ab[ord],
    stringsAsFactors = FALSE )
  if (!is.null(index)) res$index <- index[ord]
  res$rank <- seq_len(D)
  res$core <- res$rank <= cut

  n_samples <- as.integer(n_g)
  if (info$grouped) names(n_samples) <- info$lev

  attr(res, 'method')        <- 'core_occupancy'
  attr(res, 'curve')         <- data.frame(
    rank = pos, mean_bc = bc, proportion_bc = bc / total, increase = inc, fo_diff = fo )
  attr(res, 'last_increase') <- as.integer(last)
  attr(res, 'elbow')         <- as.integer(elbow)
  attr(res, 'rule')          <- rule
  attr(res, 'increase')      <- increase
  attr(res, 'total_bc')      <- total
  attr(res, 'depth')         <- if (equal) depth[[1]] else NA_real_
  attr(res, 'n_samples')     <- n_samples
  attr(res, 'n_left_out')    <- sum(!use) + info$n_na
  new_mieco(
    res, c('core_occupancy', 'features'), base = 'data.frame',
    title = 'Abundance-Occupancy Core', norm = 'percent' )
}



#------------------------------------------------------------------------------
# print(): the header's lines, e.g. "Abundance-Occupancy Core: 34 of 706
# features (last 2% increase; elbow at 12)", then how they were ranked.
#------------------------------------------------------------------------------
core_occupancy_label <- function (x) {

  title <- plot_title(x, 'Abundance-Occupancy Core')
  last  <- attr(x, 'last_increase', exact = TRUE)
  elbow <- attr(x, 'elbow',         exact = TRUE)
  rule  <- attr(x, 'rule',          exact = TRUE)
  ns    <- attr(x, 'n_samples',     exact = TRUE)
  if (is.null(last) || is.null(elbow) || is.null(rule) || is.null(ns) || !'core' %in% names(x))
    return (title)

  inc <- attr(x, 'increase', exact = TRUE)
  c(
    sprintf(
      '%s: %d of %d features (%s); %s at %d',
      title, sum(x$core), nrow(x), co_rule_text(rule, inc),
      if (rule == 'elbow') 'last increase' else 'elbow',
      if (rule == 'elbow') last else elbow ),
    paste0('  ', co_rank_text(x)) )
}


# "last 5% increase" or "elbow".
co_rule_text <- function (rule, increase) {
  if (rule == 'elbow') return ('elbow')
  sprintf('last %s increase', core_pct(increase - 1))
}


# How the features were ranked, and on how many samples: "ranked by
# occupancy in 24 samples" or "ranked by index over 3 groups of 24
# samples".
co_rank_text <- function (x) {
  ns <- attr(x, 'n_samples', exact = TRUE)
  n  <- sum(ns)
  # (A panel's number of samples isn't the other panels'.)
  if (panel_is_one()) if ('index' %in% names(x)) 'ranked by index over groups' else 'ranked by occupancy'
  else if ('index' %in% names(x))
    sprintf('ranked by index over %d groups of %d samples', sum(ns > 0), n)
  else
    sprintf('ranked by occupancy in %d samples', n)
}

print_mieco_core_occupancy <- function (x, ...) print_table_result(x, ...)


as_data_frame_mieco_core_occupancy <- function (x, part = 'features', ...) {
  if (part == 'curve') return (attr(x, 'curve', exact = TRUE))
  df <- x
  attributes(df) <- attributes(df)[c('names', 'row.names')]
  class(df) <- 'data.frame'
  df
}

has_parts_mieco_core_occupancy <- function (x, part) {
  part == 'features' || is.data.frame(attr(x, 'curve', exact = TRUE))
}



#' Plots of an Abundance-Occupancy Core
#'
#' `plot()` of a [core_occupancy()] result draws [plot_occurrence()] by
#' default; [plot_curve()] is also available:
#'
#' * [plot_occurrence()]: the abundance-occupancy plot, each feature's
#'   occupancy against its mean relative abundance (log scale), the core
#'   filled. With `neutral`, a [neutral_model()] fit of the same samples,
#'   the model's curve and its band are drawn too, and the core is
#'   coloured by the model's partition (above, within or below the band),
#'   as Shade & Stopnisek's figure. Features absent from every sample are
#'   not drawn.
#' * [plot_curve()]: the share of the whole table's mean Bray-Curtis
#'   dissimilarity that the top \eqn{k} features account for, against
#'   \eqn{k}, with dashed lines at the last increase of `increase` and at
#'   the elbow.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `neutral`: for [plot_occurrence()]: a [neutral_model()] result made
#'   without `groups`, or `NULL` (the default) for none.
#' * `legend`: where the legend goes, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: passed on to [graphics::plot()], such as `main`, `pch`, `cex`
#'   or `xlim` (for [plot_curve()], `xlim = c(1, 100)` shows the first 100
#'   ranks, as the script's figure).
#'
#' @return `x`, invisibly.
#'
#' @seealso [core_occupancy()], [mieco_plots]
#'
#' @name core_occupancy_plots
#' @examples
#'     set.seed(1)
#'     p <- rgamma(80, 0.3); p <- p / sum(p)
#'     counts <- t(replicate(24, as.vector(rmultinom(1, 2000, rgamma(80, 20 * p)))))
#'     colnames(counts) <- sprintf('ASV%02d', 1:80)
#'
#'     res <- core_occupancy(counts)
#'     plot(res)
#'     plot_curve(res)
#'     plot(res, neutral = neutral_model(counts))
#'
NULL


# Draws a core_occupancy() result (see ?core_occupancy_plots).
plot_mieco_core_occupancy <- function (
    x, type = c('occurrence', 'curve'), neutral = NULL, legend = 'right', ...) {

  type <- match.arg(type)
  pos  <- plot_legend_pos(legend)
  args <- list(...)
  crv  <- attr(x, 'curve', exact = TRUE)
  ns   <- attr(x, 'n_samples', exact = TRUE)
  if (!is.data.frame(crv) || is.null(ns) || !all(c('occupancy', 'mean_abundance', 'core') %in% names(x)))
    stop_input(
      '`x` has lost the attributes its plots read (rows taken with `[` drop ',
      'them): plot the whole core_occupancy() result.', arg = 'x' )

  last  <- attr(x, 'last_increase', exact = TRUE)
  elbow <- attr(x, 'elbow', exact = TRUE)
  rule  <- attr(x, 'rule', exact = TRUE)
  inc   <- attr(x, 'increase', exact = TRUE)
  title <- plot_title(x, 'Abundance-Occupancy Core')
  sub   <- sprintf(
    'Core: %d feature%s (%s)', sum(x$core), if (sum(x$core) == 1) '' else 's',
    co_rule_text(rule, inc) )

  if (type == 'curve')
    co_plot_curve(x, crv, last, elbow, inc, title, sub, pos, args)
  else
    co_plot_occurrence(x, neutral, title, sub, pos, args)

  invisible(x)
}


co_plot_curve <- function (x, crv, last, elbow, inc, title, sub, pos, args) {

  cols <- c(last = PLOT_HIGHLIGHT, elbow = plot_palette(4L)[[4]])
  one  <- panel_is_one()  # its numbers are in its subtitle
  leg  <- plot_legend_spec(
    pos, if (one) c(sprintf('Last %s increase', core_pct(inc - 1)), 'Elbow')
         else c(sprintf('Last %s increase (%d)', core_pct(inc - 1), last), sprintf('Elbow (%d)', elbow)),
    col = cols, lty = c(2, 3), lwd = 2 )
  cap <- plot_capitalise(co_rank_text(x))
  if (!one) cap <- paste0(cap, '; the top ', nrow(crv), ' of ', nrow(x), ' features')

  plot_do(
    graphics::plot.default, c(list(crv$rank, crv$proportion_bc), args),
    list(
      main = title, sub = sub, caption = cap, las = 1, pch = 16, cex = 0.7,
      type = if (nrow(crv) > 1) 'b' else 'p', ylim = c(0, max(1, crv$proportion_bc, na.rm = TRUE)),
      xlab = 'Features added, by rank', ylab = 'Share of Bray-Curtis dissimilarity' ),
    legend = leg )
  graphics::abline(v = last,  lty = 2, lwd = 2, col = cols[['last']])
  graphics::abline(v = elbow, lty = 3, lwd = 2, col = cols[['elbow']])
}


co_plot_occurrence <- function (x, neutral, title, sub, pos, args) {

  ranked <- co_rank_text(x)
  seen <- x$mean_abundance > 0
  if (!any(seen)) stop_input('`x` has no features to plot.', arg = 'x')   # nocov: core_input() refuses empty tables
  n_absent <- sum(!seen)
  x <- x[seen, , drop = FALSE]

  # The neutral model's fit, its partition of the core features.
  fit <- NULL
  if (!is.null(neutral)) {
    if (!is_mieco(neutral, 'neutral_model') || is.null(attr(neutral, 'm', exact = TRUE)))
      stop_input('`neutral` must be a neutral_model() result.', arg = 'neutral')
    if ('group' %in% names(neutral))
      stop_input('`neutral` must be a neutral_model() result made without `groups`.', arg = 'neutral')
    fit <- neutral
  }

  muted <- 'grey60'
  if (is.null(fit)) {
    cls  <- ifelse(x$core, 'core', 'other')
    cols <- c(core = PLOT_HIGHLIGHT, other = muted)
    labs <- c(core = 'Core', other = 'Other')
  }
  else {
    part <- as.character(fit$partition[match(x$feature, fit$feature)])
    cls  <- ifelse(!x$core, 'other', ifelse(is.na(part), 'unfitted', part))
    pal  <- plot_palette(2L)
    cols <- c(above = pal[[1]], neutral = 'grey25', below = pal[[2]], unfitted = 'black', other = muted)
    labs <- c(above = 'Core, above', neutral = 'Core, neutral', below = 'Core, below',
              unfitted = 'Core, not fitted', other = 'Other')
  }
  lv  <- names(cols)[names(cols) %in% cls]
  tab <- table(factor(cls, levels = lv))

  leg <- NULL
  if (!is.null(pos)) {
    lab <- if (panel_is_one()) labs[lv] else sprintf('%s (%d)', labs[lv], as.integer(tab))
    if (is.null(fit)) {
      leg <- plot_legend_spec(pos, lab, col = cols[lv], pch = ifelse(lv == 'other', 1, 16))
    }
    else {
      leg <- plot_legend_spec(
        pos, c(lab, 'Neutral model'), col = c(cols[lv], 'black'),
        pch = c(ifelse(lv == 'other', 1, 16), NA), lty = c(rep(NA, length(lv)), 1),
        lwd = c(rep(NA, length(lv)), 2) )
    }
  }

  cap <- paste(c(
    ranked,
    if (n_absent && !panel_is_one()) sprintf('%d absent feature%s not drawn', n_absent, if (n_absent == 1) '' else 's'),
    if (!is.null(fit)) sprintf('neutral model: m = %s, band at %s',
                               plot_num(attr(fit, 'm', exact = TRUE), 3L),
                               core_pct(attr(fit, 'conf_level', exact = TRUE))) ),
    collapse = '; ' )

  xr <- range(x$mean_abundance)
  if (!is.null(fit)) {
    grid  <- 10 ^ seq(log10(min(fit$mean_abundance, xr[[1]]) / 10), 0, length.out = 400L)
    curve <- neutral_curve(grid, attr(fit, 'n_individuals', exact = TRUE), attr(fit, 'm', exact = TRUE))
    band  <- neutral_wilson(curve, attr(fit, 'n_samples', exact = TRUE), attr(fit, 'conf_level', exact = TRUE))
    xr    <- range(grid)
  }

  plot_do(
    graphics::plot, c(list(x$mean_abundance, x$occupancy), args),
    list(
      main = title, sub = sub, caption = plot_capitalise(cap), log = 'x', type = 'n', las = 1,
      xlim = xr, ylim = c(0, 1),
      xlab = 'Mean relative abundance', ylab = 'Occupancy (share of samples)' ),
    legend = leg )
  if (!is.null(fit)) {
    graphics::polygon(c(grid, rev(grid)), c(band$lower, rev(band$upper)), col = 'grey92', border = NA)
    graphics::lines(grid, band$lower, lty = 2, col = 'grey40')
    graphics::lines(grid, band$upper, lty = 2, col = 'grey40')
    graphics::lines(grid, curve, lwd = 2, col = 'black')
  }
  o <- order(cls != 'other')   # the core on top
  graphics::points(
    x$mean_abundance[o], x$occupancy[o], pch = ifelse(cls[o] == 'other', 1, 16),
    cex = plot_arg(args, 'cex', 1), col = cols[cls[o]] )
}
