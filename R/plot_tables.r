# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of Fitted Variables
#'
#' `plot()` of an [envfit()] result draws [plot_envfit()]: the variables
#' that [envfit()] fitted onto an ordination, an arrow for each numeric
#' variable (or feature), pointing the way it increases, with a length
#' proportional to \eqn{\sqrt{r^2}}, and a label at the centroid of each
#' factor level. With `add = TRUE`, they go on top of an ordination plot,
#' such as `plot(ord)`.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_envfit()], after `x`:
#'
#' * `add`: Whether to add to the current plot, such as `plot(ord)` of the
#'   ordination that `x` was fitted to (`TRUE`), or start a new one
#'   (`FALSE`, the default). For a split result, to each panel of the split
#'   ordination.
#' * `axes`: Which two of `x`'s axes to draw, by number among them. Default
#'   `c(1, 2)`.
#' * `p_max`: Draw only the variables with a `p_value` at most `p_max` (of a
#'   split result, [mieco_split], a `p_adjusted`).
#'   Default `1`: all of them (including those with no p-value).
#' * `col`: The colour of the arrows and labels.
#' * `...`: With `add = FALSE`, passed on to [graphics::plot.default()],
#'   such as `main`, `xlab`, `xlim` or `asp`.
#'
#' @details
#' The arrows are scaled to fit the plot: with `add = TRUE`, the longest
#' reaches 80% of the way from the origin to the nearest edge of the
#' plot; with `add = FALSE`, 80% of the way to the furthest centroid (or
#' they keep their own lengths, \eqn{\sqrt{r^2}} at most 1, when there are
#' no centroids). Only their directions and relative lengths have meaning,
#' as in any biplot. The centroids are in the ordination's units, so they are
#' drawn where they are. Factor levels are labelled with the level, or with
#' the row name (the variable and the level pasted together) when two
#' variables share a level's name.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name envfit_plots
#' @examples
#'     ord <- pcoa(bray(iris[, 1:4]))
#'     fit <- envfit(ord, iris, permutations = 99)
#'
#'     plot(ord, 'Species', iris)
#'     plot(fit, add = TRUE)
#'
#'     # On their own.
#'     plot_envfit(fit)
NULL


# A level of a split result whose ordination has fewer axes than are drawn.
split_args_mieco_envfit <- function (x, levels, args) {
  info <- split_info(x)
  nms  <- split_names(info)
  fits <- attr(x, 'fits', exact = TRUE)
  k    <- vapply(seq_along(nms), function (i) if (i %in% levels && !is.null(f <- fits[[nms[[i]]]])) length(envfit_axes(f)) else NA_integer_, 0L)
  list(args = args, each = list(), skip = split_few_axes(k, info, args$axes))
}

# The names of an envfit() result's columns that are axes.
envfit_axes <- function (x) setdiff(names(x), c('variable', 'level', 'r2', 'p_value', 'p_adjusted', 'z'))


# The plot of envfit() results (?envfit_plots).
plot_mieco_envfit <- function (
    x, add = FALSE, axes = c(1, 2), p_max = 1, col = 'blue3', ... ) drawn_by_core()


#' Plots of SIMPER Results
#'
#' `plot()` of a [simper()] result calls [plot_dotchart()]: a dot chart of
#' the taxa that contribute most to the Bray-Curtis dissimilarity between
#' each pair of groups, each taxon's average contribution, largest first,
#' in one panel per pair. Filled points mark the taxa whose adjusted
#' permutation p-value is at most `alpha`.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_dotchart()], after `x`:
#'
#' * `n_taxa`: How many taxa to show for each pair, those with the largest
#'   average contributions. Default `10`; `Inf` for all.
#' * `pairs`: Which pairs of groups to show, by name (such as
#'   `"setosa-virginica"`). Default: all of them.
#'
#' When neither `n_taxa` nor `pairs` is given, the chart is fitted to the
#' figure: fewer taxa for each pair (down to 5) when all of them don't fit,
#' then only the first pairs, as the caption says.
#' * `alpha`: Taxa with a `p_adjusted` at most `alpha` are drawn with filled
#'   points. Default `0.05`.
#' * `...`: Passed on to [graphics::dotchart()], such as `main`, `xlab`,
#'   `cex` or `col` (its `color`); and `sub` or `caption`, which replace the
#'   subtitle (none) and the caption (what filled points mean).
#'
#' @details
#' Each pair's label gives its mean between-group Bray-Curtis dissimilarity
#' (the `overall` attribute), which the contributions of all its taxa add up
#' to. Without permutations (`permutations = 0`), all points are open.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name simper_plots
#' @examples
#'     res <- simper(round(iris[, 1:4] * 10), 'Species', iris, permutations = 99)
#'     plot(res)
#'     plot_dotchart(res, pairs = 'setosa-virginica')
NULL


# The plot of simper() results (?simper_plots).
plot_mieco_simper <- function (x, n_taxa = 10, pairs = NULL, alpha = 0.05, ...) drawn_by_core()


#' Plots of Dirichlet-multinomial t-tests
#'
#' `plot()` of a [dirmult_ttest()] result draws [plot_volcano()] by default;
#' [plot_effect()], [plot_ma()], [plot_forest()] and [plot_rank()] are also
#' available (see [da_plots] for what they share). Each feature is a point
#' (or a row), with the features that differ (`reject = TRUE`) highlighted
#' and the most significant of them named:
#'
#' * [plot_volcano()]: the log2 fold change against the adjusted p-value.
#' * [plot_effect()]: the log2 fold change against the pooled within-group
#'   standard deviation (Gloor et al. 2016; ALDEx2's `"MW"` plot).
#' * [plot_ma()]: the log2 fold change against the mean clr abundance
#'   (ALDEx2's `"MA"` plot).
#' * [plot_forest()]: the log2 fold changes and their intervals of the
#'   `n_features` most significant features, largest at the top.
#' * [plot_rank()]: every feature's log2 fold change, sorted (see **Rank
#'   plots**).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano, effect and MA plots), those with the smallest adjusted
#'   p-values. In the rank plot, the highlighted features with the largest
#'   effects. Default `10`; `0` for none.
#' * `n_features`: For the forest plot: how many features to show, those
#'   with the smallest adjusted p-values (ties in the table's order).
#'   Default `30`; `Inf` for all.
#' * `numerator`, `denominator`: For the rank plot: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio
#'   (see [da_plots]).
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`,
#'   `xlab`, `xlim` or `cex`.
#'
#' @inheritSection da_ttest_plots Rank plots
#'
#' @details
#' **Volcano plot.** The y axis is \eqn{-\log_{10}} of `p_adjusted` (an
#' adjusted p-value of 0 is drawn at the smallest positive double). The
#' dashed line marks `alpha`; a feature also needs its interval for the
#' log2 fold change to exclude 0 to count as differentially abundant, so
#' some features above the line may not be highlighted. Gloor et al.
#' (2016) argue that volcano plots mislead: with many samples, tiny
#' differences reach small p-values, so read them with the effect plot.
#'
#' **Effect plot.** Each feature's difference between the groups (y,
#' `log2_fc`) against its dispersion within them (x, `pooled_sd`), both in
#' log2 units. The dashed lines are \eqn{y = \pm x}: features beyond them
#' differ between the groups by more than they vary within them (an
#' average `effect` of about 1 or more). Features near the y axis vary
#' little, so a small difference can be significant; features far to the
#' right need a large difference. This is ALDEx2's `aldex.plot(type =
#' "MW")`, with ALDEx3's pooled standard deviation in place of ALDEx2's
#' `diff.win` (see [dirmult_ttest()]'s **Effect sizes**).
#'
#' **MA plot.** The log2 fold change against the feature's mean clr value
#' (`mean`): how the differences depend on abundance. Rare features (on
#' the left) vary most, from sampling alone.
#'
#' **Forest plot.** A point at each feature's `log2_fc` and a bar from
#' `ci_lower` to `ci_upper`, which are the envelope of the draws'
#' intervals (the lowest lower and highest upper bound), not an interval
#' of one draw: wider than a single confidence interval.
#'
#' Features whose value is `NaN` are left out of each plot. The subtitle
#' names the contrast and counts the features rejected; the forest plot's
#' caption says what its bars are, and how many features it shows.
#'
#' @return `x`, invisibly.
#'
#' @references
#' `r mieco_refs('gloor2016')`
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name dirmult_ttest_plots
#' @examples
#'     res <- dirmult_ttest(round(iris[, 1:4] * 10), 'Species', iris)
#'     plot(res)
#'     plot(res, 'effect')
#'     plot_ma(res)
#'     plot_forest(res)
#'     plot_rank(res, numerator = 'Petal.Width', denominator = 'Sepal.Width')
NULL


# The plots of dirmult_ttest() results (?dirmult_ttest_plots).
plot_mieco_dirmult_ttest <- function (
    x, type = c('volcano', 'effect', 'ma', 'forest', 'rank'), labels = 10,
    n_features = 30, numerator = NULL, denominator = NULL, ... ) drawn_by_core()


# "Log2 fold change", "Log fold change" (natural logs) or "Log10 fold
# change", from a DA result's `log_base` attribute, for axis labels.
# Without one (or for another base), "Log fold change", with the base when
# it is known.
lfc_label <- function (x) {
  b <- attr(x, 'log_base', exact = TRUE)
  if (!is.numeric(b) || length(b) != 1L || !is.finite(b) || b <= 0 || b == 1)
    return('Log fold change')
  if (abs(b - exp(1)) < 1e-12) return('Log fold change')
  if (b %in% c(2, 10))         return(sprintf('Log%g fold change', b))
  sprintf('Log fold change (base %g)', b)
}


# "95%", from a confidence level.
plot_pct <- function (level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level)) return ('')
  paste0(format(100 * level, digits = 6), '%')
}


# A model term or coefficient as R names it, for a plot's text: a backticked
# variable name is shown as it is written, and its level after " = "
# ("`Body Site`Saliva" is "Body Site = Saliva", "`Body Site`" is "Body
# Site"). So is any other variable's level, where `levels` (a model's
# `xlevels`: each categorical variable's levels) tells which it is: "dietfibre"
# is "diet = fibre". Tables keep R's names, which `covariate` takes.
term_label <- function (x, levels = NULL) {
  if (!is.character(x)) return (x)
  if (length(levels) && length(x) == 1L && !grepl('`', x, fixed = TRUE)) {
    known <- unlist(lapply(names(levels), function (v) stats::setNames(paste(v, '=', levels[[v]]), paste0(v, levels[[v]]))))
    parts <- strsplit(x, ':', fixed = TRUE)[[1L]]
    x     <- paste(ifelse(parts %in% names(known), known[parts], parts), collapse = ':')
  }
  x <- gsub('(^|:)`([^`]+)`(?=[^`:])', '\\1\\2 = ', x, perl = TRUE)
  gsub('`', '', x, fixed = TRUE)
}


#' Plots of ANCOM Results
#'
#' `plot()` of an [ancom()] result calls [plot_dotchart()]: a dot chart of the
#' \eqn{W} statistic for the features with the largest, with the features
#' declared differentially abundant (`reject = TRUE`) highlighted, and a
#' line at the cutoff that separates them.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_dotchart()], after `x`:
#'
#' * `n_features`: How many features to show, those with the largest
#'   \eqn{W}. Default `30`; `Inf` for all.
#' * `...`: Passed on to [graphics::dotchart()], such as `main`, `xlab`,
#'   `cex` or `col` (its `color`, replacing the highlighting); and `sub` or
#'   `caption`, which replace the subtitle (the count of features rejected)
#'   and the caption (how many are shown).
#'
#' @details
#' A feature's \eqn{W} is the number of other features whose log ratio with
#' it differs significantly between the groups, out of \eqn{D - 1} for
#' \eqn{D} features. ANCOM rejects the features with \eqn{W} above
#' `cutoff` \eqn{\times D} (the dashed line). There is no line when the
#' largest \eqn{W} was below `theta`, so that nothing was rejected.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name ancom_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(200, 20), nrow = 10)
#'     counts[1:5, 1:3] <- counts[1:5, 1:3] * 8
#'     colnames(counts) <- paste0('F', 1:20)
#'     res <- ancom(counts, rep(c('a', 'b'), each = 5))
#'     plot(res)
#'     plot_dotchart(res, n_features = 10)
NULL


# The plot of ancom() results (?ancom_plots).
plot_mieco_ancom <- function (x, n_features = 30, ...) drawn_by_core()


#' Plots of BIO-ENV Results
#'
#' `plot()` of a [bioenv()] result calls [plot_curve()]: the correlation
#' of the best subset of variables of each size with the distances, with
#' the best subset overall circled and named in the subtitle.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_curve()], after `x`:
#'
#' * `...`: Passed on to [graphics::plot.default()], such as `main`,
#'   `ylab`, `ylim` or `col`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name bioenv_plots
#' @examples
#'     res <- bioenv(bray(iris[, 1:4]), iris[, 1:4])
#'     plot(res)
NULL


# The plot of bioenv() results (?bioenv_plots).
plot_mieco_bioenv <- function (x, ...) drawn_by_core()


#' Plots of Forward Selections
#'
#' `plot()` of a [forward_select()] result calls [plot_curve()]: the
#' cumulative adjusted \eqn{R^2} as [forward_select()] added each variable,
#' with a dashed line at that of the global model (all candidates
#' together), and the next best variable, which was not added, as an open
#' point.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_curve()], after `x`:
#'
#' * `...`: Passed on to [graphics::plot.default()], such as `main`,
#'   `ylab`, `ylim` or `col`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name forward_select_plots
#' @examples
#'     fs <- forward_select(
#'       iris[, 3:4], ~ Species + Sepal.Length + Sepal.Width, iris,
#'       norm = 'hellinger', permutations = 99 )
#'     plot(fs)
NULL


# The plot of forward_select() results (?forward_select_plots).
plot_mieco_forward_select <- function (x, ...) drawn_by_core()
