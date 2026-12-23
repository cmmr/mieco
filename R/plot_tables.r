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
    x, add = FALSE, axes = c(1, 2), p_max = 1, col = 'blue3', ... ) {

  if (!isTRUE(add) && !isFALSE(add))
    stop_input('`add` must be TRUE or FALSE.', arg = 'add')
  p_max <- check_limits(p_max, 'p_max', 'plot_mieco_envfit')

  cols <- envfit_axes(x)
  if (length(cols) < 2)
    stop_input('`x` has only one axis: there is nothing to draw in two dimensions.', arg = 'x')
  cols <- cols[plot_axes(axes, length(cols))]

  # (A level of a split result has p-values adjusted over the levels.)
  p    <- x$p_adjusted %||% x$p_value
  if (p_max < 1) panel_shows_p()
  keep <- if (p_max >= 1) rep(TRUE, nrow(x)) else !is.na(p) & p <= p_max
  df   <- x[keep, , drop = FALSE]

  is_vec <- is.na(df$level)

  arr <- as.matrix(df[is_vec, cols, drop = FALSE]) * sqrt(df$r2[is_vec])
  rownames(arr) <- rownames(df)[is_vec]
  attributes(arr) <- list(dim = dim(arr), dimnames = list(rownames(df)[is_vec], cols))

  cen <- as.matrix(df[!is_vec, cols, drop = FALSE])
  lev <- df$level[!is_vec]
  attributes(cen) <- list(dim = dim(cen), dimnames = list(
    if (anyDuplicated(x$level[!is.na(x$level)])) term_label(rownames(df)[!is_vec]) else lev, cols ))

  if (!add) {
    # Arrows to 80% of the furthest centroid, or their own lengths.
    ext <- rep(if (nrow(cen)) max(abs(cen)) else 1.25, 2)
    mul <- if (nrow(arr) && nrow(cen)) plot_arrow_mul(arr, ext) else 1
    lim <- range(0, arr * mul * 1.15, cen, finite = TRUE)
    # (Room for the names in a small panel.)
    if (plot_in_panel()) lim <- lim + c(-0.08, 0.08) * diff(lim)
    plot_do(
      graphics::plot.default, c(list(NA, NA), list(...)),
      list(
        type = 'n', asp = 1, xlim = lim, ylim = lim,
        xlab = cols[[1]], ylab = cols[[2]],
        main = plot_title(x, 'Fitted variables'),
        caption = sprintf('%d permutations', attr(x, 'n_perm', exact = TRUE)) ))
    graphics::abline(h = 0, v = 0, lty = 3, col = 'grey70')
  }
  else {
    # Arrows to 80% of the way to the plot's nearest edge.
    usr <- graphics::par('usr')
    ext <- c(
      if (usr[1] < 0 && usr[2] > 0) min(-usr[1], usr[2]) else diff(usr[1:2]) / 2,
      if (usr[3] < 0 && usr[4] > 0) min(-usr[3], usr[4]) else diff(usr[3:4]) / 2 )
    mul <- if (nrow(arr)) plot_arrow_mul(arr, ext) else 1
  }

  pl <- if (nrow(cen)) plot_place_labels(cen[, 1], cen[, 2], rownames(cen), font = 2)

  if (nrow(arr))
    plot_arrows(arr * mul, col = col, taken = if (nrow(cen)) rbind(pl$boxes, plot_mark_boxes(cen[, 1], cen[, 2])))

  if (nrow(cen)) {
    graphics::points(cen[, 1], cen[, 2], pch = 3, col = col, cex = 1.2, lwd = 2)
    plot_draw_placed(pl, col)
  }

  invisible(x)
}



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
plot_mieco_simper <- function (x, n_taxa = 10, pairs = NULL, alpha = 0.05, ...) {

  fit    <- missing(n_taxa) && is.null(pairs)
  n_taxa <- plot_count(n_taxa, 'n_taxa')
  args   <- list(...)
  if (n_taxa < 1)
    stop_input('`n_taxa` must be at least 1.', arg = 'n_taxa')
  alpha  <- check_limits(alpha, 'alpha', 'plot_mieco_simper')

  all_pairs <- unique(x$pair)
  if (is.null(pairs)) pairs <- all_pairs
  if (!is.character(pairs) || length(pairs) == 0 || !all(pairs %in% all_pairs))
    stop_input('`pairs` must be among ', name_list(all_pairs), '.', arg = 'pairs')
  pairs <- all_pairs[all_pairs %in% pairs]

  # Neither chosen: as many rows as the figure has room for, at fewer taxa
  # per pair (down to 5), then fewer pairs.
  shown <- NULL
  if (fit) {
    f      <- simper_plot_fit(table(x$pair)[pairs], n_taxa, args$cex)
    n_taxa <- f$n_taxa
    if (f$n_pairs < length(pairs)) {
      shown <- sprintf('first %d of %d pairs shown (choose with `pairs`)', f$n_pairs, length(pairs))
      pairs <- pairs[seq_len(f$n_pairs)]
    }
  }

  overall <- attr(x, 'overall', exact = TRUE)
  rows    <- simper_plot_rows(x$pair, pairs, n_taxa)
  idx     <- rows$idx
  grp     <- rows$groups
  levels(grp) <- sprintf('%s (%s)', pairs, vapply(pairs, function (p) plot_num(overall[[p]]), ''))

  sig <- !is.na(x$p_adjusted[idx]) & x$p_adjusted[idx] <= alpha
  cap <- plot_join_notes(c(
    if (any(!is.na(x$p_adjusted))) sprintf('filled: adjusted p <= %s', format(alpha)),
    shown ))

  plot_do(
    graphics::dotchart,
    c(list(x$average[idx]), plot_dot_args(args), args[intersect('sub', names(args))]),
    list(
      labels = x$feature[idx], groups = grp, pch = ifelse(sig, 19, 1),
      xlim = c(0, max(x$average[idx], na.rm = TRUE)),
      main = plot_title(x, 'SIMPER'), xlab = 'Average contribution to Bray-Curtis dissimilarity',
      caption = cap ))

  invisible(x)
}



# How many taxa of each pair (`n_taxa`, else fewer, down to 5) and how many
# of the pairs (with `sizes` taxa each) a dot chart at `cex` has room for
# in the current figure: each row of dotchart() at least a line of text
# high, and each pair two more rows (its label and a gap). Returns
# list(n_taxa, n_pairs).
simper_plot_fit <- function (sizes, n_taxa, cex = NULL) {
  if (!is.numeric(cex) || length(cex) != 1L || !(cex > 0)) cex <- graphics::par('cex')
  # The rows' height: the figure less its title, axis and caption.
  h     <- graphics::par('fin')[[2]] - 6 * plot_line_h(1)
  avail <- floor(max(h, 0) / (0.95 * plot_line_h(cex)))
  rows  <- function (n, k) sum(pmin(sizes[seq_len(k)], n)) + 2 * k
  K     <- length(sizes)
  for (n in c(n_taxa, if (n_taxa > 5) seq(min(n_taxa - 1, 9), 5)))
    if (rows(n, K) <= avail) return (list(n_taxa = n, n_pairs = K))
  n <- min(n_taxa, 5)
  k <- K
  while (k > 1L && rows(n, k) > avail) k <- k - 1L
  list(n_taxa = n, n_pairs = k)
}


# The rows of a simper() result to plot (the first n of each pair, which has
# its taxa largest first) in the order dotchart() wants them, and their
# pairs, a factor with levels `pairs`. dotchart() draws each group's values
# from the bottom up, so each pair's rows are reversed to put its largest at
# the top. It also sorts the rows by group, last group first, and before R
# 3.6.2 didn't sort `pch` with them; so the pairs are given in that order
# already, and the sort leaves them in place. Returns list(idx, groups).
simper_plot_rows <- function (pair, pairs, n) {
  rows <- lapply(rev(pairs), function (p) rev(utils::head(which(pair == p), n)))
  list(
    idx    = unlist(rows),
    groups = factor(rep(rev(pairs), lengths(rows)), levels = pairs) )
}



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
    n_features = 30, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'effect', 'ma', 'forest', 'rank'))
  da_plot_need(x, type, c(effect = 'pooled_sd', ma = 'mean'), column = TRUE)

  conf <- attr(x, 'conf_level', exact = TRUE)
  da_plot(
    x, type, labels, n_features, list(...),
    est = x$log2_fc, p = x$p_adjusted, reject = x$reject, feature = x$feature,
    sd = x$pooled_sd, mean = x$mean, lo = x$ci_lower, hi = x$ci_upper,
    what     = da_plot_contrast(x),
    est_lab  = lfc_label(x),
    sd_lab   = 'Pooled within-group standard deviation (log2)',
    mean_lab = 'Mean clr abundance (log2)',
    interval = sprintf("envelope of the draws' %s intervals", plot_pct(conf)),
    num = numerator, den = denominator )

  invisible(x)
}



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


# The subtitle of a DA plot: the comparison `what` (or NULL), the number of
# features rejected out of all of them, and with a sensitivity analysis
# (`robust`) the number robust to the pseudocount. `tested`: which features
# had a test, when some may not have (NULL: all).
# In a panel of a split result's figure (of the result `x`), the count alone:
# the figure's subtitle has the comparison.
da_plot_sub <- function (what, reject, robust = NULL, x = NULL, tested = NULL) {
  # Of a model whose tests were of some features only, or of none.
  none <- !is.null(tested) && !any(tested)
  some <- !is.null(tested) && !none && !all(tested)
  if (some) reject <- reject[tested]
  # (maaslin3()'s ends in the part of the model, ", abundance".)
  part <- if (is.character(what) && !is.null(x[['covariate']])) regmatches(what, regexpr(', (abundance|prevalence)$', what))
  if (length(part)) what <- substr(what, 1L, nchar(what) - nchar(part))
  what <- term_label(what, attr(attr(x, 'design', exact = TRUE), 'xlevels', exact = TRUE))
  if (length(part)) what <- paste0(what, part)
  if (plot_in_panel() && PANEL$now$pass != 'plain') {
    ct <- attr(x, 'contrast', exact = TRUE)
    # (A contrast's own label has the level's numbers of samples.)
    if (is.null(x[['covariate']]) && length(ct) == 2L)
      what <- paste(ct[[1L]], 'vs', if (is.na(ct[[2L]])) 'all others' else ct[[2L]])
    panel_about(what)
    if (none) return ('Not tested')
    return (paste0(sum(reject %in% TRUE), ' of ', length(reject), ' significant',
                   if (!is.null(robust)) paste0(', ', sum(robust %in% TRUE), ' robust')))
  }
  s <- if (none) 'not tested, estimates only'
       else sprintf('%d of %d %sfeatures differentially abundant', sum(reject %in% TRUE),
                    length(reject), if (some) 'tested ' else '')
  if (!is.null(robust))
    s <- sprintf('%s, %d robust to the pseudocount', s, sum(robust %in% TRUE))
  paste(c(if (length(what)) paste0(what, ':'), s), collapse = ' ')
}


# The caption of a DA plot: with a sensitivity analysis (`robust`), what
# filled points mean; then the notes `extra` (what was left out, a model's
# settings); NULL when there are none.
da_plot_caption <- function (robust = NULL, extra = NULL) {
  plot_join_notes(c(if (!is.null(robust)) 'filled: robust to the pseudocount', extra))
}


# The highlighting of DA plots: colours from `reject`; with a sensitivity
# analysis (`robust`), the robust decisions filled and the others that are
# significant hollow; and which features to name (robust ones only, then).
# Returns list(col, pch, named).
da_plot_marks <- function (reject, robust, pch = 16) {
  rej <- reject %in% TRUE
  col <- ifelse(rej, PLOT_HIGHLIGHT, PLOT_MUTED)
  if (is.null(robust)) return (list(col = col, pch = pch, named = rej))
  rob <- robust %in% TRUE
  list(col = col, pch = ifelse(rej & !rob, 1, pch), named = rob)
}


# Names the `labels` features with the smallest `p` among `named`, at
# (x, y).
da_plot_labels <- function (x, y, p, feature, named, labels) {
  if (labels > 0 && any(named)) {
    i <- which(named)
    i <- i[order(p[i])]
    if (plot_in_panel() && PANEL$now$pass != 'plain')
      return (panel_point_labels(x[i], y[i], feature[i], labels))
    i <- utils::head(i, labels)
    graphics::text(x[i], y[i], feature[i], pos = 3, cex = 0.75, xpd = NA)
  }
}


# The names of up to `n` points of a panel, the first ones that have room:
# each above its point, within the plot region, cut short when it is wider
# than it, and clear of the names before it.
panel_point_labels <- function (x, y, name, n, cex = 0.75) {
  usr  <- graphics::par('usr')
  pin  <- graphics::par('pin')
  px   <- diff(usr[1:2]) / pin[[1L]]
  py   <- diff(usr[3:4]) / pin[[2L]]
  h    <- plot_line_h(cex) * py
  used <- NULL
  for (i in seq_along(x)) {
    if (n < 1 || !is.finite(x[[i]]) || !is.finite(y[[i]])) next
    s  <- plot_ellipsize(name[[i]], 0.9 * pin[[1L]], cex)
    w  <- plot_text_w(s, cex) * px
    x0 <- min(max(x[[i]] - w / 2, usr[[1L]] + 0.03 * px), usr[[2L]] - w - 0.03 * px)
    # (Below the point, when there is no room above it.)
    y0 <- y[[i]] + 0.05 * py
    if (y0 + h > usr[[4L]]) y0 <- y[[i]] - 0.05 * py - h
    if (any(used[, 1L] < x0 + w & used[, 2L] > x0 & used[, 3L] < y0 + h & used[, 4L] > y0)) next
    # (With a white edge, to be read over other points.)
    for (a in seq(0, 2 * pi, length.out = 9L)[-1L])
      graphics::text(x0 + 0.012 * px * cos(a), y0 + 0.012 * py * sin(a), s, adj = c(0, 0), cex = cex, col = 'white')
    graphics::text(x0, y0, s, adj = c(0, 0), cex = cex)
    used <- rbind(used, c(x0, x0 + w, y0, y0 + h))
    n    <- n - 1
  }
  invisible()
}


# A volcano plot: log fold changes `lfc` against -log10 of the adjusted
# p-values `p`, with the features that `reject` highlighted, the `labels`
# most significant of them named, and dashed lines at `alpha` and 0. `args`
# are the user's arguments for graphics::plot.default(). `sub` is the
# subtitle (da_plot_sub()), `caption` the caption (da_plot_caption()).
draw_volcano <- function (
    lfc, p, reject, feature, alpha, labels, args, main, xlab, sub,
    robust = NULL, caption = NULL ) {

  y  <- -log10(pmax(p, .Machine$double.xmin))
  mk <- da_plot_marks(reject, robust)

  # The most significant features are named above their points, at the
  # top of the plot: room for a line of names there, clear of the
  # subtitle.
  panel_shows_p()
  # (In a panel, the line at `alpha` is always in view.)
  ylim <- range(0, y, if (plot_in_panel() && length(alpha)) -log10(alpha), finite = TRUE)
  if (labels > 0 && any(mk$named)) ylim[[2]] <- ylim[[2]] + 0.12 * diff(ylim)

  plot_do(
    graphics::plot.default, c(list(lfc, y), args),
    list(
      col  = mk$col, pch = mk$pch, las = 1,
      ylim = ylim, main = main, xlab = xlab, sub = sub,
      caption = caption,
      ylab = if (plot_in_panel()) '-log10(adjusted p)' else expression(-log[10] ~ (adjusted ~ italic(p))) ))

  graphics::abline(v = 0, lty = 3, col = 'grey70')
  if (length(alpha) && is.finite(alpha) && alpha > 0)
    graphics::abline(h = -log10(alpha), lty = 2, col = 'grey40')

  da_plot_labels(lfc, y, p, feature, mk$named, labels)

  invisible()
}


# The effect and MA plots: log fold changes `y` against `x` (a dispersion,
# from 0, with dashed lines at y = x and y = -x, for `guides = 'effect'`;
# a mean abundance for 'ma'), with a dotted line at y = 0, highlighting
# and names as draw_volcano().
plot_da_scatter <- function (
    x, y, p, reject, feature, labels, args, main, xlab, ylab, sub,
    guides = c('effect', 'ma'), robust = NULL, caption = NULL ) {

  guides <- match.arg(guides)
  if (!all(is.na(p))) panel_shows_p()
  mk     <- da_plot_marks(reject, robust)
  xlim   <- if (guides == 'effect') range(0, x, finite = TRUE) else range(x, finite = TRUE)

  plot_do(
    graphics::plot.default, c(list(x, y), args),
    list(
      col = mk$col, pch = mk$pch, las = 1, xlim = xlim,
      main = main, xlab = xlab, ylab = ylab, sub = sub, caption = caption ))

  graphics::abline(h = 0, lty = 3, col = 'grey70')
  if (guides == 'effect') {
    graphics::abline(0,  1, lty = 2, col = 'grey40')
    graphics::abline(0, -1, lty = 2, col = 'grey40')
  }

  da_plot_labels(x, y, p, feature, mk$named, labels)

  invisible()
}


# The x axis of a forest plot of the estimates `est` and bars `lo` to `hi`:
# list(xlim, wide (the bars it cuts off), note (for the caption, or NULL)).
# It is fitted to all but the bars that are more than FOREST_WIDE times as
# wide as the median one (the lower median, so that one of two can be
# wide), and the estimates in them, unless those are far off. `given` is the
# user's own `xlim`, or NULL.
FOREST_WIDE <- 20
forest_axis <- function (est, lo, hi, feature, given = NULL) {
  bar   <- is.finite(lo) & is.finite(hi)
  width <- ifelse(bar, hi - lo, NA_real_)
  mid   <- c(sort(width), 0)[max(1L, (sum(bar) + 1L) %/% 2L)]
  wide  <- bar & mid > 0 & width > FOREST_WIDE * mid
  xlim  <- range(0, est[!wide], lo[!wide], hi[!wide], finite = TRUE)
  far   <- 2 * diff(xlim)
  e     <- est[wide]
  xlim  <- range(xlim, e[e > xlim[[1]] - far & e < xlim[[2]] + far])
  lim   <- if (is.numeric(given) && length(given) == 2L) range(given) else xlim
  wide  <- wide & (lo < lim[[1]] | hi > lim[[2]])
  list(xlim = xlim, wide = wide, note = if (any(wide)) sprintf(
    'cut off at the arrows, more than %d times as wide as most: %s', FOREST_WIDE, name_list(feature[wide]) ))
}


# A forest plot: for the `n` features with the smallest `p` (ties in their
# order), a point at `est` and a bar from `lo` to `hi`, one row each,
# sorted by `est` (largest at the top) and labelled with `feature`, with
# the features that `reject` highlighted (robust ones filled) and a dotted
# line at 0. Features whose `est` is NaN are left out; a bar whose ends are
# NaN isn't drawn. A bar far wider than the rest (a fit that says next to
# nothing of its feature) is cut off with arrows, and named in the caption
# (forest_axis()). `bars` says what the bars are, for the caption,
# which also gets the notes `caption` and how many features are shown. Like
# dotchart(), it widens the left margin to fit the names, and restores it
# after.
draw_forest <- function (
    est, lo, hi, p, reject, feature, n, args, main, xlab, sub, robust = NULL,
    bars = NULL, caption = NULL ) {

  n <- plot_count(n, 'n_features')
  if (n < 1)
    stop_input('`n_features` must be at least 1.', arg = 'n_features')

  ok  <- which(is.finite(est))
  top <- utils::head(ok[order(p[ok])], n)
  idx <- top[order(est[top])]         # bottom to top
  k   <- length(idx)
  mk  <- da_plot_marks(reject[idx], if (!is.null(robust)) robust[idx])
  bar <- is.finite(lo[idx]) & is.finite(hi[idx])
  ax  <- forest_axis(est[idx], lo[idx], hi[idx], feature[idx], args$xlim)
  caption <- plot_join_notes(c(
    if (length(bars)) paste('bars:', bars), caption,
    ax$note,
    if (k < length(ok)) sprintf('top %d shown', k) ))

  opar <- graphics::par('mai', 'mar')
  on.exit(graphics::par(opar))
  linch <- max(graphics::strwidth(feature[idx], 'inch', cex = 0.8), 0, na.rm = TRUE)
  mai   <- graphics::par('mai')
  mai[2L] <- max(mai[2L], linch + 0.3)
  graphics::par(mai = mai)

  y <- seq_len(k)

  plot_do(
    graphics::plot.default, c(list(est[idx], y), args),
    list(
      type = 'n', yaxt = 'n', xlim = ax$xlim, ylim = c(0.5, max(k, 1) + 0.5),
      main = main, xlab = xlab, ylab = '', sub = sub, caption = caption, las = 1 ))

  graphics::abline(v = 0, lty = 3, col = 'grey70')
  graphics::abline(h = y, lty = 3, col = 'grey90')
  usr <- sort(graphics::par('usr')[1:2])
  x0  <- pmax(lo[idx], usr[[1]])
  x1  <- pmin(hi[idx], usr[[2]])
  if (any(bar))
    graphics::segments(x0[bar], y[bar], x1[bar], y[bar], col = mk$col[bar], lwd = 1.5)
  for (i in which(ax$wide)) {
    if (lo[idx][[i]] < usr[[1]])
      graphics::arrows(x0[[i]] + diff(usr) / 50, y[[i]], x0[[i]], y[[i]], length = 0.07, col = mk$col[[i]], lwd = 1.5)
    if (hi[idx][[i]] > usr[[2]])
      graphics::arrows(x1[[i]] - diff(usr) / 50, y[[i]], x1[[i]], y[[i]], length = 0.07, col = mk$col[[i]], lwd = 1.5)
  }
  graphics::points(est[idx], y, pch = mk$pch, col = mk$col, bg = 'white')
  if (k) plot_axis(2, at = y, labels = feature[idx], tick = FALSE, las = 1, cex.axis = 0.8)

  invisible()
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
plot_mieco_ancom <- function (x, n_features = 30, ...) {

  D   <- nrow(x)
  cut <- attr(x, 'cutoff', exact = TRUE)

  plot_ranked(
    x$W, x$feature, x$reject, n_features, list(...),
    main = plot_title(x, sprintf('ANCOM: %s', paste(attr(x, 'groups', exact = TRUE), collapse = ' vs '))),
    xlab = sprintf('W (of %d log ratios)', D - 1),
    xlim = c(0, max(D - 1, 1)),
    line = if (length(cut) && !is.na(cut)) cut * D )

  invisible(x)
}



# A dot chart of the `n` features with the largest `stat` (largest at the
# top), labelled with `labels`, those that `reject` highlighted, and a
# dashed line at `line` (if not NULL). `args` are the user's arguments for
# graphics::dotchart(). The subtitle counts the features rejected; the
# caption says what filled points mean (with `robust`) and how many
# features are shown. `unsure` marks rejected features to draw hollow too,
# for the reason `why`.
plot_ranked <- function (
    stat, labels, reject, n, args, main, xlab, xlim = NULL, line = NULL,
    robust = NULL, unsure = FALSE, why = NULL ) {

  n <- plot_count(n, 'n_features')
  if (n < 1)
    stop_input('`n_features` must be at least 1.', arg = 'n_features')

  D   <- length(stat)
  ord <- utils::head(order(stat, decreasing = TRUE), n)
  idx <- rev(ord)  # dotchart() draws from the bottom up.
  rej <- reject[idx] %in% TRUE

  sub <- da_plot_sub(NULL, reject, robust)
  hollow <- rep_len(unsure, D)[idx] & rej
  cap <- da_plot_caption(robust, c(
    if (any(hollow)) why,
    if (length(ord) < D) sprintf('top %d shown', length(ord)) ))

  # With a sensitivity analysis, significant but not robust: hollow.
  if (!is.null(robust)) hollow <- hollow | (rej & !(robust[idx] %in% TRUE))
  pch <- ifelse(hollow, 1, 19)

  if (is.null(xlim)) xlim <- range(0, stat[idx], finite = TRUE)

  plot_do(
    graphics::dotchart,
    c(list(stat[idx]), plot_dot_args(args), args[intersect('sub', names(args))]),
    list(
      labels = labels[idx], pch = pch,
      color  = ifelse(rej, PLOT_HIGHLIGHT, PLOT_MUTED),
      xlim   = xlim, main = main, xlab = xlab, sub = sub, caption = cap ))
  if (length(line) && is.finite(line))
    graphics::abline(v = line, lty = 2, col = 'grey40')

  invisible()
}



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
plot_mieco_bioenv <- function (x, ...) {

  args <- list(...)
  best <- attr(x, 'best', exact = TRUE)
  i    <- match(length(best), x$size)

  plot_do(
    graphics::plot.default, c(list(x$size, x$correlation), args),
    list(
      type = 'b', pch = 16, xaxt = 'n', las = 1,
      main = plot_title(x, if (isTRUE(attr(x, 'partial', exact = TRUE))) 'BIO-ENV (partial)' else 'BIO-ENV'),
      sub  = paste('Best:', paste(best, collapse = ', ')),
      xlab = 'Number of variables',
      ylab = sprintf('%s correlation with distances', plot_cap(attr(x, 'method', exact = TRUE))) ))

  if (plot_x_axis(args)) graphics::axis(1, at = x$size)
  if (!is.na(i))
    graphics::points(x$size[[i]], x$correlation[[i]], cex = 2.5, lwd = 2, col = PLOT_HIGHLIGHT)

  invisible(x)
}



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
plot_mieco_forward_select <- function (x, ...) {

  args <- list(...)
  g    <- attr(x, 'global', exact = TRUE)
  nb   <- attr(x, 'next_best', exact = TRUE)
  k    <- nrow(x)
  step <- 0:k
  y    <- c(0, x$adj_r_squared_cum)
  labs <- c('(none)', x$variable)

  nb_y <- if (!is.null(nb) && nrow(nb)) nb$adj_r_squared_cum[[1]]
  glob <- if (!is.null(g)) g$adj_r_squared[[1]]

  plot_do(
    graphics::plot.default, c(list(step, y), args),
    list(
      type = 'b', pch = 16, xaxt = 'n', las = 1,
      xlim = c(-0.3, k + if (!is.null(nb_y)) 1.3 else 0.3),
      ylim = range(y, nb_y, glob, finite = TRUE) + c(-0.06, 0.06) * max(abs(c(y, nb_y, glob)), na.rm = TRUE),
      main = plot_title(x, sprintf('Forward selection by %s', forward_select_how(x))),
      sub  = sprintf('Stopped: %s', attr(x, 'stop', exact = TRUE)),
      xlab = 'Variables selected', ylab = expression('Cumulative adjusted' ~ R^2) ))

  if (plot_x_axis(args)) graphics::axis(1, at = c(step, if (!is.null(nb_y)) k + 1))
  graphics::text(step, y, labs, pos = 1, cex = 0.8, xpd = NA)

  if (!is.null(nb_y) && is.finite(nb_y)) {
    graphics::segments(k, y[[k + 1]], k + 1, nb_y, lty = 3)
    graphics::points(k + 1, nb_y, pch = 1)
    graphics::text(k + 1, nb_y, sprintf('%s\n(next best)', nb$variable[[1]]), pos = 1, cex = 0.8, col = PLOT_MUTED, xpd = NA)
  }

  if (length(glob) && is.finite(glob)) {
    graphics::abline(h = glob, lty = 2, col = 'grey40')
    graphics::text(graphics::par('usr')[1], glob, 'global model', adj = c(-0.05, -0.4), cex = 0.8, col = 'grey40')
  }

  invisible(x)
}


# "RDA (hellinger)" or "db-RDA", as print_mieco_forward_select() says it.
forward_select_how <- function (x) {
  switch(
    attr(x, 'method', exact = TRUE),
    rda   = sprintf('RDA%s', if (!identical(attr(x, 'norm'), 'none')) sprintf(' (%s)', attr(x, 'norm')) else ''),
    dbrda = 'db-RDA' )
}
