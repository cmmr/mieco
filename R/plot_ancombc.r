# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of ANCOM-BC Results
#'
#' `plot()` of an [ancombc()] or [ancombc2()] result draws [plot_volcano()]
#' by default; [plot_effect()], [plot_ma()], [plot_forest()] and
#' [plot_rank()] are also available (see [da_plots] for what they share).
#' `plot()` of an [ancombc_pairwise()] or [ancombc_dunnett()] result draws
#' [plot_heatmap()], and of an [ancombc_global()] or [ancombc_trend()]
#' result [plot_dotchart()]:
#'
#' * [ancombc()], [ancombc2()]: one covariate's bias-corrected log fold
#'   changes, against their adjusted p-values ([plot_volcano()]); against
#'   each feature's residual standard deviation ([plot_effect()], Gloor et
#'   al. 2016; ALDEx2's `"MW"` plot), for a two-level comparison; against
#'   each feature's mean clr abundance ([plot_ma()], ALDEx2's `"MA"` plot);
#'   with their confidence intervals, for the `n_features` most significant
#'   features ([plot_forest()]); or all of them sorted by their log fold
#'   change ([plot_rank()], see **Rank plots**).
#' * [ancombc_pairwise()], [ancombc_dunnett()]: a heatmap of the log fold
#'   change of each feature (rows) in each comparison (columns), with the
#'   significant ones in bold.
#' * [ancombc_global()], [ancombc_trend()]: a dot chart of each feature's
#'   test statistic \eqn{W}, largest first. A trend whose p-value of 0 comes
#'   from too few bootstrap samples to say that it is significant is hollow.
#'
#' Features declared differentially abundant (`reject = TRUE`) are
#' highlighted in all of them. When the fit was made with a sensitivity
#' analysis (`sensitivity`, see [ancombc()]), the robust decisions
#' (`reject_robust`) are drawn filled (in bold in the heatmap) and named,
#' and the others that are significant hollow (in italics).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: For [ancombc()] and [ancombc2()]: which covariate's log
#'   fold changes to plot, as named in the result's `covariate` column (such
#'   as `"statusmoderate"` or `"age"`). Defaults to the first covariate that
#'   isn't the intercept.
#' * `labels`: For [ancombc()] and [ancombc2()]: how many of the
#'   differentially abundant features to name (in the volcano, effect and MA
#'   plots), those with the smallest adjusted p-values. In the rank plot,
#'   the highlighted features with the largest effects. Default `10`; `0`
#'   for none.
#' * `n_features`: How many features to show: for the forest plot, those
#'   with the smallest adjusted p-value (ties in the table's order); for the
#'   heatmap, those with the smallest adjusted p-value in any comparison;
#'   for the dot chart, those with the largest statistic. Default `30`;
#'   `Inf` for all.
#' * `conf_level`: For the forest plot: the confidence level of the
#'   intervals. Default `0.95`.
#' * `numerator`, `denominator`: For the rank plot: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio
#'   (see [da_plots]).
#' * `digits`: For the heatmap: the number of decimal places of the log fold
#'   changes written in its cells. Default `2`.
#' * `col`: For the heatmap: its scale, from most negative to most
#'   positive: a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours. Default:
#'   the diverging `"bluered"`.
#' * `...`: Passed on to [graphics::plot.default()] for the volcano, effect,
#'   MA and forest plots, [graphics::image()] for the heatmap (where `col`
#'   is the colour scale, from most negative to most positive), and
#'   [graphics::dotchart()] for the dot chart (`col` as its `color`), such
#'   as `main`, `sub`, `xlab` or `cex`.
#'
#' @inheritSection da_ttest_plots Rank plots
#'
#' @details
#' Log fold changes are natural logs, as ANCOM-BC estimates them; the axis
#' label and the heatmap's caption say so from the result's `log_base`
#' attribute. Coefficients that couldn't be estimated (`NaN`) are left out.
#'
#' * **Volcano plot.** The y axis is \eqn{-\log_{10}} of `p_adjusted`,
#'   with a dashed line at `alpha`.
#' * **Effect plot.** The x axis is the feature's residual standard
#'   deviation (the `resid_sd` attribute, natural logs); the dashed lines
#'   are \eqn{y = \pm x}, so features beyond them differ by more than they
#'   vary within the groups. Only for a covariate whose design column is 0
#'   or 1 (a factor's level against its reference): for a model of that
#'   factor alone, `resid_sd` is the pooled within-group standard
#'   deviation; with other covariates, it is the spread left after them.
#' * **MA plot.** The x axis is the feature's mean clr abundance (the `mean`
#'   attribute; the rclr with zeros as missing values).
#' * **Forest plot.** Bars over Wald intervals, \eqn{\mathrm{log\_fc} \pm
#'   q\,\mathrm{se}}, with \eqn{q} the \eqn{(1 + }`conf_level`\eqn{)/2}
#'   quantile of the standard normal (`ancombc()`) or of the t distribution
#'   with the feature's `dof` (`ancombc2()`), as the p-values; they aren't
#'   adjusted for testing many features, so a bar can miss 0 while the
#'   feature isn't rejected. The ANCOM-BC2 vignette's bar charts of log
#'   fold changes and standard errors show the same.
#'
#' In the heatmap, red cells are increases and blue cells
#' decreases, on a scale symmetric about 0, and the value of each cell is
#' written in it, in bold when that comparison is significant for that
#' feature. For [ancombc_trend()], each feature's label gives the pattern
#' with the largest statistic.
#'
#' @return `x`, invisibly.
#'
#' @references
#' Gloor, G. B., Macklaim, J. M., & Fernandes, A. D. (2016). Displaying
#' variation in large datasets: plotting a visual summary of effect sizes.
#' *Journal of Computational and Graphical Statistics*, 25, 971-979.
#' \doi{10.1080/10618600.2015.1131161}
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name ancombc_plots
#' @examples
#'     x <- rbind(
#'       c(1, 10, 16, 0, 0, 12, 0, 7), c(0, 10, 45, 2, 1, 25, 1, 9),
#'       c(4,  8, 22, 1, 5, 14, 1, 5), c(1, 11, 22, 1, 4, 14, 1, 3),
#'       c(4,  7, 36, 0, 0, 19, 0, 9), c(2, 30, 26, 0, 0, 12, 1, 0),
#'       c(1, 36, 10, 1, 5, 15, 2, 9), c(1, 25, 11, 2, 2,  8, 0, 5),
#'       c(1, 36, 23, 0, 2, 11, 1, 2), c(3, 60, 33, 3, 4, 14, 1, 6),
#'       c(3, 57, 30, 3, 1,  3, 0, 4), c(0, 65, 23, 0, 2,  2, 0, 8),
#'       c(2, 46, 19, 0, 1,  2, 0, 1), c(0, 41, 26, 0, 2,  0, 0, 3),
#'       c(3, 46, 20, 0, 0,  3, 0, 0) )
#'     dimnames(x) <- list(paste0('S', 1:15), paste0('F', 1:8))
#'     meta <- data.frame(
#'       status = rep(c('mild', 'moderate', 'severe'), each = 5),
#'       age    = c(25, 48, 23, 35, 52, 51, 18, 29, 40, 29, 44, 39, 26, 37, 46),
#'       row.names = rownames(x) )
#'     fit <- ancombc2(x, ~ status + age, meta, term = 'status')
#'
#'     # Moderate against mild, then age.
#'     plot(fit)
#'     plot(fit, 'age')
#'
#'     # Each feature's difference against its spread, its abundance, and
#'     # with its interval.
#'     plot(fit, type = 'effect')
#'     plot_ma(fit)
#'     plot_forest(fit, 'age')
#'
#'     # The features ranked, with the two at each end as a log ratio.
#'     sel <- log_ratio_features(fit, n = 2)
#'     plot_rank(fit, numerator = sel$numerator, denominator = sel$denominator)
#'     plot(do.call(log_ratio, c(list(x), sel)), 'status', meta)
#'
#'     # Every pair of groups.
#'     plot(ancombc_pairwise(fit))
#'
#'     # Any difference between the groups.
#'     plot_dotchart(ancombc_global(fit))
NULL


# The plots of ancombc() and ancombc2() results (?ancombc_plots).
plot_mieco_ancombc <- function (
    x, covariate = NULL, type = c('volcano', 'effect', 'ma', 'forest', 'rank'),
    labels = 10, n_features = 30, conf_level = 0.95, numerator = NULL,
    denominator = NULL, ... ) drawn_by_core()


# The heatmaps of ancombc_pairwise() and ancombc_dunnett() results, and
# the W statistics of ancombc_global() and ancombc_trend() results
# (?ancombc_plots).
plot_mieco_ancombc_pairwise <- function (x, n_features = 30, digits = 2L, col = NULL, ...) drawn_by_core()


plot_mieco_ancombc_dunnett <- function (x, n_features = 30, digits = 2L, col = NULL, ...) drawn_by_core()


plot_mieco_ancombc_global <- function (x, n_features = 30, ...) drawn_by_core()


plot_mieco_ancombc_trend <- function (x, n_features = 30, ...) drawn_by_core()


# "ANCOM-BC" or "ANCOM-BC2", from the result's `method` attribute.
ancombc_plot_name <- function (x) {
  m <- attr(x, 'method', exact = TRUE)
  switch(paste0('', m), ancombc = 'ANCOM-BC', ancombc2 = 'ANCOM-BC2', toupper(paste0('', m)))
}
