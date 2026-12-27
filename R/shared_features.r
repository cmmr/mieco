# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# shared_features(): the features each group of samples has, and how many
# are in each exclusive combination of groups, drawn as a Venn diagram or an
# UpSet plot. A feature is in a group by the rule of filter_features() and
# core_features() (R/feature_rule.r; the owner's request of 2026-12-17, see
# plans/feature_selection_api.md), applied to the group's samples
# (src/core/feature_prevalence.c does the one pass over the table). The counting is mieco's own (see plans/shared_features.md). The
# UpSet plot follows the layout and defaults of UpSetR (MIT; Conway, Lex &
# Gehlenborg 2017), ComplexUpset (MIT) and UpSetPlot (BSD-3): bars of the
# intersections' sizes above a matrix of dots, the groups' set sizes as bars
# to the left, the 40 largest intersections ordered by size or by degree, and
# empty ones not drawn. Those are layout ideas restated, not code: no code was
# copied from them. The Venn shapes are those of plot_mieco_varpart()
# (R/plot_varpart.r), with a new five-set layout.



#' Shared Features of Groups (Venn and UpSet)
#'
#' Which features (taxa, ASVs, genes) each group of samples has, and how
#' many are shared by each combination of groups: the counts that a Venn
#' diagram or an UpSet plot of shared features shows. A feature is **in** a
#' group when it reaches `detection` in at least `prevalence` of the
#' group's samples: by default, when it is non-zero in any of them.
#' `detection` and `prevalence` mean what they mean in [filter_features()]
#' and [core_features()], fractions or counts. The result has one row for
#' each combination of groups that some features are in exactly, which its
#' [plot()][shared_features_plots] draws.
#'
#' @inheritParams core_features
#' @inheritParams documentation
#'
#' @param groups  The group of each sample (a body site, a treatment, a
#'        host, ...): one value per sample, matched to the samples by name
#'        when both are named, else in the samples' order; or, with `data`,
#'        the name of one of its columns. At least 2 groups are needed.
#'        Groups are in the order of a factor's levels, else sorted. Samples
#'        whose group is `NA` are left out.
#'
#' @param detection  How abundant a feature must be in a sample for the
#'        sample to have it, **at least** (`>=`): a fraction (above 0 and
#'        below 1) is a share of the sample's total (`0.001` is 0.1%); 1 or
#'        more is in the table's own units, such as reads (exactly `1` is
#'        one read); `0` is any non-zero value (`> 0`). Default: `0`.
#'
#' @param prevalence  In how many of a group's samples a feature must be for
#'        it to be in the group, **at least** (`>=`): a fraction (above 0
#'        and below 1) is a share of the group's samples; a whole number of
#'        1 or more is a number of samples (exactly `1` is one sample); `Inf`
#'        is every sample of each group; `0`
#'        puts every feature in every group. Default: `1`, any one of the
#'        group's samples (see **Details**).
#'
#' @return A data frame, a mieco result (see [mieco]) of kind
#'   `shared_features` (its plots: [shared_features_plots]), with one row for each **exclusive** intersection that is not empty: each
#'   combination of groups that some features are in, and in no other group.
#'   These are the regions of a Venn diagram and the bars of an UpSet plot.
#'   Rows are ordered by `n_features` (descending), then by `degree`, then by
#'   the groups' order (combinations with earlier groups first). Columns:
#'   \describe{
#'     \item{`groups`}{The groups of the intersection, joined by `" & "`.}
#'     \item{`degree`}{Their number.}
#'     \item{`n_features`}{The number of features in exactly these groups.}
#'     \item{`share_features`}{`n_features` over the number of features in
#'       any group.}
#'     \item{`n_inclusive`}{The number of features in all of these groups,
#'       whether or not they are also in others (ComplexUpset's "inclusive
#'       intersection", ComplexHeatmap's `mode = "intersect"`).}
#'     \item{`mean_abundance`}{The sum, over the intersection's features, of
#'       each feature's abundance: its mean relative abundance (each sample
#'       divided by its total) in the samples of each group it is in, summed
#'       over those groups and divided by the number of groups, so that each
#'       group counts equally whatever its number of samples, and a
#'       feature's values in groups it is not in don't count. This is the
#'       value of MicEco's `ps_venn(weight = TRUE)` (see **Details**).}
#'     \item{`share_abundance`}{`mean_abundance` over its sum over all the
#'       rows.}
#'   }
#'   Attributes:
#'   \describe{
#'     \item{`method`}{`"shared_features"`.}
#'     \item{`detection`, `prevalence`}{As used.}
#'     \item{`n_samples`}{The samples in each group (a named integer).}
#'     \item{`set_sizes`}{The number of features in each group (a named
#'       integer).}
#'     \item{`patterns`}{A logical matrix, one row per row of the result and
#'       one column per group: the groups of each intersection.}
#'     \item{`members`}{A list with the names of the features of each row
#'       (their indices if they have none), named by `groups`.}
#'     \item{`presence`}{A logical matrix of every feature (rows, named)
#'       \eqn{\times}{x} group: whether the feature is in the group.}
#'     \item{`n_absent`}{The number of features in no group, which no row
#'       counts.}
#'     \item{`n_left_out`}{The samples left out: those whose group is `NA`,
#'       and those whose values are all 0.}
#'   }
#'
#'   When no feature is in any group, a table with no rows, with a warning.
#'
#' @details
#' **What "in a group" means.** Most papers, and MicEco's `ps_venn()` by
#' default, count a feature as in a group when it has any reads in any of
#' the group's samples: here `detection = 0` and `prevalence = 1`, the
#' defaults. A group's set then grows with its number of samples and their
#' depth, so groups of unequal size or depth give misleading diagrams (Shade
#' & Handelsman 2012): a larger group "has" more features just by being
#' sampled more. Compare groups with equal numbers of samples, rarefied to
#' the same depth ([rarefy()]), or ask for a feature in a share of the
#' group's samples: `prevalence = 0.5` makes each group's set its core, as
#' [core_features()] with `groups` finds it. A `detection` above 0 (a share
#' such as `0.001`, 0.1%, or a number of reads) ignores features too rare
#' to be detected in every sample.
#'
#' **The rule** is [filter_features()]' and [core_features()]': both
#' thresholds are inclusive, each a fraction when it is above 0 and below 1
#' and a count when it is 1 or more. A feature is in a group of \eqn{n}
#' samples when it is at least `detection` (non-zero, for `0`) in at least
#' \eqn{\lceil p \, n \rceil}{ceiling(p n)} of them for a fraction
#' \eqn{p} (at least 1, with \eqn{p \, n}{p n} rounded to remove
#' floating-point error), or in at least `prevalence` of them for a number.
#' Exactly `1` is one sample: every sample of each group, whatever the
#' groups' sizes, is `prevalence = Inf`. Samples whose values are all 0 are
#' left out, so \eqn{n} counts only the others (as in [core_features()];
#' [filter_features()] keeps every sample).
#'
#' **Features present in at least one group.** The rows of `presence` with
#' any `TRUE` are the features that pass the rule in some group: `counts[,
#' rowSums(attr(x, "presence")) > 0]` filters a table so ("present in at
#' least 20% of the samples of at least one group"), which
#' [filter_features()], whose rule takes no groups, doesn't.
#'
#' **Exclusive intersections.** Each row counts the features in exactly its
#' groups: a feature in groups A, B and C is counted in the row `A & B & C`
#' only, not in `A & B`. These are the numbers in a Venn diagram's regions
#' and on the bars of UpSetR's, ComplexUpset's (`mode = "distinct"`) and
#' UpSetPlot's plots. A group's set size is the sum of the `n_features` of
#' the rows that include it; `n_inclusive` gives the features shared by the
#' groups of a row whatever else they are in.
#'
#' **MicEco.** `prevalence` is MicEco's `fraction` (both inclusive; MicEco
#' has no detection limit, so keep `detection = 0`): the regions of
#' `ps_venn(ps, group, fraction = p, plot = FALSE)` are the `members` of
#' `shared_features(counts, group, prevalence = p)` for `p` above 0 and
#' below 1; its `fraction = 0` is `prevalence = 1` (one sample), and its
#' `fraction = 1` (every sample) a fraction just below 1. The values of its
#' `weight = TRUE` diagram (with `relative = TRUE`, its default) are
#' `mean_abundance`.
#'
#' **ampvis2.** `amp_venn(data, group_by, cut_a, cut_f)` (at most 3 groups)
#' puts an OTU in a group when its abundance is strictly above `cut_a`% in
#' at least `cut_f`% of the group's samples: `detection = cut_a / 100` (the
#' same but for a share exactly at `cut_a`%) and `prevalence = cut_f / 100`,
#' with `prevalence = 0` for `cut_f = 0` (every OTU in every group, as
#' ampvis2 does) and a fraction just below 1 for `cut_f = 100`. Its
#' percentages differ from `share_abundance`: they are
#' each region's share of the features' abundances averaged over all the
#' groups (not only those a feature is in), with the features in no group
#' ("Non-core") in the total.
#'
#' **Feature lists.** `attr(x, "members")` lists the features of each row,
#' as MicEco's `ps_venn(plot = FALSE)` does, and `attr(x, "presence")` says
#' which groups each feature is in.
#'
#' The one pass over the table is threaded over features and keeps sparse
#' tables sparse; the result is the same for any `cpus`.
#'
#' @section Same names in other packages:
#' MicEco has `ps_venn()`, ampvis2 `amp_venn()`, UpSetR and ComplexUpset
#' `upset()`, and gplots `venn()`. None is masked.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('lex2014', 'conway2017', 'shade2012')`
#'
#' @seealso [shared_features_plots]; [core_features()] for the
#'   features most samples share; [indicator_species()] for features
#'   associated with a group; [da_test()] for differences in abundance.
#'
#' @export
#' @examples
#'     # ex_counts has 4 samples: Saliva, Gums, Nose and Stool.
#'     res <- shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'))
#'     res
#'     attr(res, 'members')
#'     plot(res)
#'
#'     # At least 1% relative abundance.
#'     res <- shared_features(ex_counts, 1:4, detection = 0.01)
#'     res
#'     plot(res)
#'     plot(res, 'venn')
#'
#'     # At least 100 reads in each sample of the group (groups of 2, 1, 1).
#'     shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'),
#'                     detection = 100, prevalence = Inf)
#'
#'     # The features in at least one group: a filter within groups.
#'     res <- shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'), prevalence = 0.5)
#'     ex_counts[, rowSums(attr(res, 'presence')) > 0]
#'
shared_features <- function (
    counts, groups, data = NULL, detection = 0, prevalence = 1,
    margin = 1L, cpus = n_cpus() ) {
  mieco_begin('shared_features')

  if (missing(groups) || is.null(groups))
    stop_input('`groups` is required: the group of each sample.', arg = 'groups')

  info <- core_input(grids = FALSE)
  shared_compute(info)
}



#------------------------------------------------------------------------------
# shared_features() from core_input()'s list.
#------------------------------------------------------------------------------
shared_compute <- function (info) {

  lev <- info$lev
  G   <- length(lev)

  # The samples at or above `detection` (above 0, for 0), in its units; the
  # sums of relative abundances (R/core_features.r).
  st <- core_kernel(info, info$detection)

  n_g <- stats::setNames(as.integer(st$n_samples), lev)
  if (sum(n_g > 0) < 2)
    stop_input(
      'shared_features() needs at least 2 groups with samples; `groups` has ',
      if (G == 1) paste('only', name_list(lev)) else
        paste0(sum(n_g > 0), ' (', name_list(lev[n_g > 0]), ')'),
      '.', arg = 'groups' )

  # Each feature is in each group, or not (features x groups).
  np       <- matrix(st$n_present[, , 1L], G)
  presence <- t(np >= fr_need(info$prevalence, n_g))
  dimnames(presence) <- list(info$features, lev)

  in_any <- rowSums(presence) > 0
  # Each feature's abundance, as MicEco's ps_venn(weight = TRUE): its mean
  # value in each group it is in, summed, over the number of groups (with
  # samples). Each group counts equally, whatever its number of samples.
  has   <- n_g > 0
  gm    <- st$sum / ifelse(has, n_g, 1)
  abund <- core_col_sums(gm * t(presence)) / sum(has)
  P      <- presence[in_any, , drop = FALSE]

  # Each feature's pattern as a number (exact in a double up to 52 groups),
  # else as a string of 0s and 1s.
  if (G <= 52L) {
    key <- numeric(nrow(P))
    for (g in seq_len(G)) key <- key + P[, g] * 2 ^ (g - 1L)
  }
  else {
    key <- do.call(paste0, lapply(seq_len(G), function (g) as.integer(P[, g])))
  }
  u   <- unique(key)
  idx <- match(key, u)
  n   <- tabulate(idx, length(u))
  M   <- P[!duplicated(idx), , drop = FALSE]
  dimnames(M) <- list(NULL, lev)
  deg <- as.integer(rowSums(M))
  f   <- factor(idx, levels = seq_along(u))
  ab  <- vapply(split(abund[in_any], f), core_sum, numeric(1), USE.NAMES = FALSE)
  mem <- split(info$features[in_any], f)

  # Largest first, then by degree, then combinations of earlier groups first.
  o <- do.call(order, c(
    list(-n, deg), lapply(seq_len(G), function (g) !M[, g]), list(method = 'radix') ))
  M   <- M[o, , drop = FALSE]
  nm  <- apply(M, 1L, function (r) paste(lev[r], collapse = ' & '))
  if (length(nm) == 0) nm <- character(0)
  n   <- n[o]
  tot <- core_sum(abund[in_any])

  res <- data.frame(
    groups          = nm,
    degree          = deg[o],
    n_features      = n,
    share_features  = n / max(sum(n), 1L),
    n_inclusive     = shared_inclusive(M, n),
    mean_abundance  = ab[o],
    share_abundance = if (tot > 0) ab[o] / tot else ab[o],
    stringsAsFactors = FALSE )

  if (nrow(res) == 0)
    fr_empty_warning(
      'No feature is in any group, so no row is returned',
      shared_rule(info$detection, info$prevalence), stored_values(info$counts),
      info$detection >= 1 )

  attr(res, 'method')     <- 'shared_features'
  attr(res, 'detection')  <- info$detection
  attr(res, 'prevalence') <- info$prevalence
  attr(res, 'n_samples')  <- n_g
  attr(res, 'set_sizes')  <- stats::setNames(as.integer(colSums(presence)), lev)
  attr(res, 'patterns')   <- M
  attr(res, 'members')    <- stats::setNames(unname(mem[o]), nm)
  attr(res, 'presence')   <- presence
  attr(res, 'n_absent')   <- sum(!in_any)
  attr(res, 'n_left_out') <- sum(info$code < 0L) + info$n_na
  # A Venn diagram first for up to 3 groups, else the UpSet plot; no Venn
  # diagram for more than 5. `mean_abundance` is of relative abundances.
  new_mieco(
    res, 'shared_features', base = 'data.frame', title = 'Shared features',
    plots = if (G <= 3L) c('venn', 'upset') else if (G <= 5L) c('upset', 'venn') else 'upset',
    norm  = 'percent' )
}



#------------------------------------------------------------------------------
# The inclusive size of each exclusive intersection: for row r of the
# logical matrix M (intersections x groups) with n[r] features, the sum of
# n[s] over the rows s whose groups include all of row r's. A superset-sum
# (zeta) transform over all 2^G combinations when that is cheaper than
# comparing every pair of rows, which it is only for few groups.
#------------------------------------------------------------------------------
shared_inclusive <- function (M, n, zeta = ncol(M) <= 20L && nrow(M)^2 > 2^ncol(M)) {

  R <- nrow(M)
  G <- ncol(M)
  if (R == 0) return (integer(0))

  if (zeta) {
    code <- integer(R)
    for (g in seq_len(G)) code <- code + M[, g] * 2L ^ (g - 1L)
    f   <- numeric(2 ^ G)
    f[code + 1] <- n
    all <- seq_len(2 ^ G) - 1L
    for (g in seq_len(G)) {
      lo <- all[bitwAnd(all, 2L ^ (g - 1L)) == 0L]
      f[lo + 1] <- f[lo + 1] + f[lo + 2 ^ (g - 1L) + 1]
    }
    return (as.integer(f[code + 1]))
  }

  vapply(seq_len(R), function (r) {
    s <- M[r, ]
    as.integer(sum(n[rowSums(M[, s, drop = FALSE]) == sum(s)]))
  }, integer(1))
}



# The rule for "in a group", in words, as filter_features() and
# core_features() word it: "> 0 in >= 1 sample", ">= 0.1% of the sample in
# >= 50% of samples".
shared_rule <- function (detection, prevalence) fr_text(detection, prevalence)



#------------------------------------------------------------------------------
# print(): the header, e.g. "Shared features of 3 groups: 412 features in
# any group, 57 in all".
#------------------------------------------------------------------------------
shared_features_label <- function (x) {

  title <- plot_title(x, 'Shared features')
  ss    <- attr(x, 'set_sizes', exact = TRUE)
  if (is.null(ss) || !is.matrix(attr(x, 'presence', exact = TRUE))) return (title)

  # From `presence`, which still counts every feature after rows are taken
  # with `[`.
  pr <- attr(x, 'presence', exact = TRUE)
  k  <- rowSums(pr)
  c(
    sprintf(
      '%s of %d groups: %d features in any group, %d in all', title,
      length(ss), sum(k > 0), sum(k == length(ss)) ),
    sprintf(
      'Present in a group: %s', shared_rule(
        attr(x, 'detection', exact = TRUE), attr(x, 'prevalence', exact = TRUE) )) )
}



#' Plots of Shared Features
#'
#' `plot()` of a [shared_features()] result draws, by default, a Venn
#' diagram ([plot_venn()]) for 2 or 3 groups, or an UpSet plot
#' ([plot_upset()]) for 4 or more: the number of features in each exclusive
#' combination of groups. Both are available for up to 5 groups, and the
#' UpSet plot alone for more.
#'
#' * [plot_venn()]: a Venn diagram, for 2 to 5 groups: circles for 2 and
#'   3, ellipses for 4 and 5. Each region shows its number of features,
#'   with its share of all the features in any group below (for 5 groups,
#'   the number only). The regions are all drawn about the same size,
#'   whatever their counts: the diagram is not to scale, unless
#'   `layout = "proportional"` (below). The features in no group are counted
#'   in the corner.
#' * [plot_upset()]: an UpSet plot (Lex et al. 2014), for any number of
#'   groups. A bar for each intersection (its number of features above it),
#'   and below it a matrix with a row per group, a dark dot where the
#'   intersection includes the group, joined by a line; to the left, each
#'   group's number of features. Groups are in their order in `x`.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `weighted`: `TRUE` to weight the intersections by abundance (as
#'   MicEco's `weight`): a Venn region's percentage, and an UpSet bar's
#'   height, are then its `share_abundance`, the share of the features'
#'   mean relative abundance. Default: `FALSE`, shares of the number of
#'   features.
#' * `n_intersections`: for [plot_upset()]: the most intersections to draw,
#'   the largest first. Default: `40`, as UpSetR's `nintersects`.
#' * `order_by`: for [plot_upset()]: the order of the bars. `"size"` (the
#'   default, as UpSetR's `order.by = "freq"` and ComplexUpset's
#'   `"cardinality"`): largest first, ties by degree; `"degree"` (as
#'   UpSetPlot's default): intersections of fewer groups first, then the
#'   largest. Remaining ties go by the groups' order.
#' * `col`: the groups' colours, one per group: the Venn diagram's shapes,
#'   or the UpSet plot's set-size bars. Default: `NULL`,
#'   the Okabe-Ito palette (see [mieco_plots]) for the Venn diagram
#'   and dark grey for the UpSet plot.
#' * `layout`: for [plot_venn()]: `"fixed"` (the default) draws the same diagram whatever
#'   the values, with every region about the same size; `"proportional"`
#'   sizes the regions to their numbers of features
#'   (with `weighted = TRUE`, to their share of the abundance), as nearly as `shape` allows
#'   (an area-proportional Euler diagram: see below).
#' * `shape`: for `layout = "proportional"`: `"circle"` (the default) or
#'   `"ellipse"`, which fits more closely, and often exactly for three sets,
#'   but whose sizes are harder to judge by eye.
#' * `loss`: for `layout = "proportional"`: what the fit makes as small as
#'   it can, between the regions' areas and their values.
#'   `"sum_squared"` (the default): the sum of the squared differences, which
#'   the largest regions decide. `"sum_absolute"`: of the absolute
#'   differences. `"sum_squared_region_error"` and
#'   `"sum_absolute_region_error"`: the same, of shares of the total.
#'   `"stress"`: the sum of squares left by the best scaling of the values.
#'   `"log_sum_absolute"`: the absolute differences of the logarithms (of 1
#'   more), which counts small regions for more.
#' * `...`: passed on to [graphics::plot.default()], such as `main`, `sub`
#'   (a subtitle; none by default), `caption` (replaces the caption under
#'   the plot: the rule for presence, what the percentages are of, what was
#'   left out) or `cex`.
#'
#' @section Areas in proportion:
#' `plot_venn(x, layout = "proportional")` fits circles or ellipses whose
#' regions have areas in proportion to the values, as eunoia (Larsson & Lee
#' 2026) does: circles of the groups' sizes are placed so that each pair
#' overlaps as it should, and then every position and size is adjusted to
#' bring all the regions' areas as near to the values as can be. The fit
#' starts over from many places, always the same ones, so a figure is the
#' same every time.
#'
#' Two groups can always be drawn exactly; three seldom can with circles,
#' and often can with ellipses; more can't, as a rule. The caption says how
#' near the figure is, unless it is exact: the largest error, a region's
#' share of the figure's area less its share of the values (eulerAPE's
#' `diagError`; Micallef & Rodgers 2014), and `stress` (Wilkinson 2012),
#' the part of the areas' sum of squares that the values don't explain,
#' from 0 (exact) to 1. It also names the regions that the fit leaves no
#' room for, with their values, and the overlaps that are drawn although
#' nothing is in them, where these are too small to be marked `0`. Read a
#' figure whose caption reports large errors by its numbers, or
#' draw a [plot_upset()] instead.
#'
#' Groups that share nothing are drawn apart, and a group whose features are
#' all in another, inside it. A region too small for its number has it
#' outside, at the end of a line, and the percentages are left out where there
#' is no room.
#'
#' @return `x`, invisibly. With `layout = "proportional"`, invisibly, a data
#'   frame with a row per region: `region` (the groups it is in), `size` (its
#'   value), `area` (its area in the figure, in the values' units),
#'   `residual` (`size - area`, with 0 for a negative size), `region_error`
#'   (the difference of their shares of the total) and `drawn` (`FALSE` for a
#'   region the figure has no room for); with the attributes `stress`,
#'   `diag_error` (the largest `region_error`), `shape`, `loss` and `shapes`
#'   (each set's centre `x` and `y`, semi-axes `a` and `b`, and `angle` in
#'   degrees).
#'
#' @references
#' `r mieco_refs('larsson2026')`
#'
#' `r mieco_refs('micallef2014')`
#'
#' `r mieco_refs('wilkinson2012')`
#'
#' Lex, A., Gehlenborg, N., Strobelt, H., Vuillemot, R., & Pfister, H.
#' (2014). UpSet: visualization of intersecting sets. *IEEE Transactions on
#' Visualization and Computer Graphics*, 20, 1983-1992.
#' \doi{10.1109/TVCG.2014.2346248}
#'
#' @seealso [shared_features()], [mieco_plots]
#'
#' @name shared_features_plots
#' @examples
#'     groups <- c('oral', 'oral', 'skin', 'gut')
#'     res <- shared_features(ex_counts, groups)
#'     plot(res)
#'     plot(res, weighted = TRUE)
#'     plot(res, 'upset')
#'     plot_upset(res, order_by = 'degree')
#'
#'     # Areas in proportion to the numbers of features.
#'     fit <- plot_venn(res, layout = 'proportional')
#'     fit
#'     attr(fit, 'stress')
#'     plot_venn(res, layout = 'proportional', shape = 'ellipse')
#'
NULL


# Draws a shared_features() result (see ?shared_features_plots).
plot_mieco_shared_features <- function (
    x, type = c('venn', 'upset'), weighted = FALSE,
    n_intersections = 40L, order_by = c('size', 'degree'), col = NULL,
    layout = c('fixed', 'proportional'), shape = c('circle', 'ellipse'), loss = c(
      'sum_squared', 'sum_absolute', 'sum_squared_region_error',
      'sum_absolute_region_error', 'stress', 'log_sum_absolute' ), ... ) drawn_by_core()
