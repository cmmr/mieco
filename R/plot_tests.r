# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of a Permutation Test
#'
#' `plot()` of a permutation test result draws [plot_null()], the
#' permutation distribution of its statistic with the observed value marked:
#' for [permanova()], [anosim()], [mantel()], [mantel_partial()],
#' [moran_i()], [dist_test()] and [nodf_test()]. Some tests have other plots:
#'
#' * [mrpp()] and [permdisp()]: [plot_bar()] by default, a bar for each
#'   group; [plot_null()] is also available.
#' * [procrustes_test()]: [plot_scatter()] by default, the Procrustes fit
#'   drawn as an ordination; [plot_null()] is also available.
#' * [mirkat()]: [plot_bar()], a bar for each distance matrix, and
#'   [plot_null()]. The default is [plot_null()] for one distance matrix
#'   tested by permutation, else [plot_bar()].
#'
#' [plot_null()] needs a test run with `permutations` above 0: a test run
#' without lists only its other plots (in `attr(x, ".mieco")$plots`, see
#' [mieco]). Nothing is recomputed: the plots are made from the stored
#' results.
#'
#' A result made with `split` ([mieco_split]) has [plot_dotchart()] by
#' default: see **Split results**.
#'
#' @section Split results:
#' [plot_dotchart()] of a distance test, [procrustes_test()] or [coinertia()]
#' made with `split` draws a row per level: a dot at its effect size, filled when its p-value (adjusted over the
#' levels, unless `split_adjust = "level"`) is at most 0.05; behind it, in
#' grey, the range of 95% of its permutations, those that a test at 5% doesn't
#' reject; and at the right the level's number of samples and its p-value. A
#' level that couldn't be tested has the reason in place of the dot. The
#' effect size is \eqn{R^2} for [permanova()], ANOSIM's \eqn{R}, MRPP's
#' \eqn{A}, the Mantel correlation, the Procrustes \eqn{r}, the RV coefficient,
#' and PERMDISP's \eqn{F}; [mirkat()], whose
#' statistic has no scale to compare levels by, shows \eqn{-\log_{10}} of the
#' p-value. It takes `panels` (which levels to draw), `max_panels` (at most
#' how many; default 50), and [graphics::plot.default()]'s arguments, `col`,
#' `pch` and `cex` for the dots.
#'
#' [plot_null()] and [plot_bar()] draw a panel per level.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `groups`, `data`, `axes`, `legend`, `col`, `pch`, `ellipses`,
#'   `conf_level`, `hulls`, `spiders`, `fill`: As for an ordination (see
#'   [ord_plots]), for [plot_scatter()] of [procrustes_test()].
#' * `target`: Whether to draw an arrow from each sample to its place in
#'   the target ordination, for [plot_scatter()] of [procrustes_test()].
#'   Default: `TRUE`.
#' * `...`: passed on to the plotting function: [graphics::hist()] for
#'   [plot_null()], [graphics::barplot()] for [plot_bar()], and the
#'   ordination plot (see [ord_plots]) for [plot_scatter()]. Such as
#'   `main`, `sub`, `xlab`, `col` or `breaks`; they replace the defaults
#'   made from `x`.
#'
#' @details
#' The title is the test's title (see [mieco]): its name, and the metric of
#' the distances it tested, as printed. The subtitle is its statistic,
#' p-value and standardized effect size \eqn{z}, as printed; for
#' [plot_null()], the caption gives the number of permutations and how they
#' were made.
#'
#' * [plot_null()]: a histogram of the statistic in each permutation (the
#'   `f_perm`, `r_perm` or `delta_perm` attribute), with a line at the
#'   observed statistic. The p-value is the proportion of permutations, with
#'   the observed one, at least as extreme as the observed statistic. For
#'   [mirkat()], the permuted `Q` (one distance matrix) or the permuted
#'   smallest p-values (the permutation omnibus test, `min_p_perm`).
#' * [plot_bar()] for [mrpp()]: the mean within-group distance of each
#'   group (`class_delta`), with lines at the observed \eqn{\delta} (their
#'   weighted mean) and the \eqn{\delta} expected by chance
#'   (`expected_delta`, the mean of all distances).
#' * [plot_bar()] for [permdisp()]: each group's mean distance to its
#'   centroid or median (`dispersions`).
#' * [plot_scatter()] for [procrustes_test()]: the symmetric Procrustes
#'   rotation it tested (its `procrustes` field), with an arrow from each
#'   sample to the target ordination.
#' * [plot_bar()] for [mirkat()]: \eqn{-\log_{10}} of each distance
#'   matrix's p-value (its `kernels` table), with a dashed line at p = 0.05
#'   and, for several, a line at the omnibus p-value.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name test_plots
#' @examples
#'     dm <- bray(iris[, 1:4])
#'
#'     # The pseudo-F of each permutation, and the observed F.
#'     res <- permanova(dm, 'Species', iris, permutations = 199)
#'     plot(res)
#'
#'     # MRPP: each species' mean within-group distance.
#'     res <- mrpp(dm, 'Species', iris, permutations = 199)
#'     plot(res)
#'     plot(res, type = 'null')
#'
#'     # PERMDISP: the dispersion of each species.
#'     plot_bar(permdisp(dm, 'Species', iris, permutations = 199))
#'
#'     # A test in each half of the samples: a row for each.
#'     plot(permanova(dm, 'Species', iris, permutations = 199, split = rep(c('odd', 'even'), 75)))
#'
#'     # PROTEST: the Procrustes fit of two ordinations.
#'     res <- procrustes_test(pcoa(dm, n_axes = 2), pca(iris[, 1:4], n_axes = 2))
#'     plot(res)
NULL


# Draws a test whose only plot is "null" (permanova(), anosim(), mantel(),
# moran_i(), dist_test()).
plot_mieco_test <- function (x, ...) {
  test_plot_null(x, ...)
}


# Draws an mrpp() result: plot_bar() or plot_null().
plot_mieco_mrpp <- function (x, type = c('bar', 'null'), ...) {

  type <- test_plot_type(type, c('bar', 'null'))
  if (type == 'null') return (test_plot_null(x, ...))

  d    <- x$class_delta
  exp_ <- x$expected_delta
  obs  <- x$statistic[[1]]
  top  <- max(d, exp_, obs, na.rm = TRUE)

  b <- panel_bars(d)
  plot_do(
    graphics::barplot, c(list(b$values), list(...)),
    list(
      main = test_title(x), sub = test_subtitle(x),
      ylab = 'Mean within-group distance', col = 'grey85',
      xlim = b$xlim, ylim = c(0, 1.5 * top), las = 1 ), xcat = b$xcat,
    legend = plot_legend_spec(
      'right', c('Observed delta', 'Expected delta'),
      col = c(PLOT_HIGHLIGHT, 'black'), lty = c(1, 2), lwd = 2 ))

  graphics::abline(h = obs, col = PLOT_HIGHLIGHT, lwd = 2)
  graphics::abline(h = exp_, lty = 2, lwd = 2)

  invisible(x)
}


# Draws a permdisp() result: plot_bar() or plot_null().
plot_mieco_permdisp <- function (x, type = c('bar', 'null'), ...) {

  type <- test_plot_type(type, c('bar', 'null'))
  if (type == 'null') return (test_plot_null(x, ...))

  d <- x$dispersions

  b <- panel_bars(d)
  plot_do(
    graphics::barplot, c(list(b$values), list(...)), xcat = b$xcat,
    list(
      main = test_title(x), sub = test_subtitle(x),
      ylab = sprintf('Mean distance to group %s', if (identical(x$type, 'median')) 'median' else 'centroid'),
      col = 'grey85', xlim = b$xlim, ylim = c(0, 1.1 * max(d, na.rm = TRUE)), las = 1 ))

  invisible(x)
}


# Draws a procrustes_test() result: plot_scatter() (its rotation, drawn as
# an ordination, with that plot's arguments) or plot_null().
split_args_mieco_procrustes_test <- function (x, levels, args) {
  attr(x, 'fits') <- lapply(attr(x, 'fits', exact = TRUE), function (f) f$procrustes)
  split_args_mieco_ord(x, levels, args)
}

plot_mieco_procrustes_test <- function (
    x, type = c('scatter', 'null'), groups = NULL, data = NULL, axes = c(1, 2),
    target = TRUE, legend = 'right', col = NULL, pch = NULL, ellipses = 'none',
    conf_level = 0.95, hulls = FALSE, spiders = FALSE, fill = 0, ... ) {

  type <- test_plot_type(type, c('scatter', 'null'))
  if (type == 'null') return (do.call(test_plot_null, c(list(x), null_plot_args(col, axes), list(...))))

  # The defaults, which the user's own `main` and `sub` replace. (Given to
  # plot_route() itself, so that the margins are sized for them.)
  args <- utils::modifyList(list(main = test_title(x), sub = test_subtitle(x)), list(...))
  do.call(plot_route, c(
    list(
      'scatter', x$procrustes, groups = groups, data = data, axes = axes, target = target,
      legend = legend, col = col, pch = pch, ellipses = ellipses, conf_level = conf_level,
      hulls = hulls, spiders = spiders, fill = fill ),
    args ))

  invisible(x)
}


# hist()'s own `col` and `axes`, for plot_null() of a result whose drawing
# function has arguments of those names for its other plot.
null_plot_args <- function (col, axes) {
  c(if (!is.null(col)) list(col = col), if (is.logical(axes)) list(axes = axes))
}



# Checks `type` against `choices`; returns it.
test_plot_type <- function (type, choices) {
  if (identical(type, choices)) return (choices[[1]])
  if (!is.character(type) || length(type) != 1 || !type %in% choices)
    stop_input('`type` must be ', paste0('"', choices, '"', collapse = ' or '), '.', arg = 'type')
  type
}


# The test's title (?mieco): "... (PERMANOVA) of Bray-Curtis
# Dissimilarity".
test_title <- function (x) {
  kind <- mieco_kind(x)
  plot_title(x, if (length(kind)) kind[[1]] else 'Permutation test')
}


# "F = 533, p = 0.005, z = 551", as print_mieco_test() gives it.
test_subtitle <- function (x) {
  s <- sprintf('%s = %s', names(x$statistic), plot_num(x$statistic))
  p <- x$p_adjusted %||% x$p_value  # a level of a split, adjusted over the levels
  if (isTRUE(x$n_perm > 0) || !is.na(p)) {
    panel_shows_p()
    pv <- plot_p(p)
    s  <- sprintf('%s, p %s', s, if (startsWith(pv, '<')) pv else paste('=', pv))
  }
  if (isTRUE(x$n_perm > 0) && !is.na(x$z))
    s <- sprintf('%s, z = %s', s, plot_num(x$z))
  s
}


# A histogram of the permuted statistics, with a line at the observed one.
test_plot_null <- function (x, ...) {

  stat <- x$statistic
  nm   <- names(stat)
  perm <- attr(x, paste0(tolower(nm), '_perm'), exact = TRUE)
  perm <- perm[is.finite(perm)]

  if (length(perm) == 0)
    stop_input(
      'There are no permutations to plot: run the test with `permutations` ',
      'above 0.' )

  obs  <- stat[[1]]
  args <- list(...)

  # The x axis spans the histogram's breaks, and the observed statistic.
  brk  <- graphics::hist(perm, breaks = plot_arg(args, 'breaks', 'Sturges'), plot = FALSE)$breaks

  # What the line is goes in the caption: beside the line, over the plot,
  # it would meet the subtitle.
  line <- if (is.finite(obs)) 'red line: observed'
  own  <- plot_in_panel() && PANEL$now$pass != 'plain'

  plot_do(
    graphics::hist, c(list(perm), args),
    list(
      main = test_title(x), sub = test_subtitle(x),
      xlab = nm,
      caption = plot_join_notes(c(sprintf('%d permutations, %s', x$n_perm, x$permutation), if (!own) line)),
      xlim = range(brk, if (is.finite(obs)) obs),
      col = 'grey85', border = 'grey45', las = 1 ))

  if (is.finite(obs)) {
    graphics::abline(v = obs, col = PLOT_HIGHLIGHT, lwd = 2)
    if (own) panel_note(line)
  }

  invisible(x)
}


# The bars `v` (named) of a plot. In a panel of a split result's figure, with
# a place for the bars of every panel, and their names as plot_frame()'s
# categories. Returns list(values, xcat, xlim).
# (A matrix has a bar per column, of the parts in its rows.)
panel_bars <- function (v) {
  if (!plot_in_panel()) return (list(values = v))
  panel_exact()
  own <- if (is.matrix(v)) colnames(v) else names(v)
  lev <- panel_places(own)
  at  <- 0.7 + 1.2 * (seq_along(lev) - 1)  # barplot()'s
  v   <- if (is.matrix(v)) v[, match(lev, own), drop = FALSE] else stats::setNames(unname(v[lev]), lev)
  if (is.matrix(v)) { v[is.na(v)] <- 0; colnames(v) <- lev }
  list(values = v, xcat = list(at = at, labels = lev, tick = FALSE), xlim = c(0.2, 1.2 * length(lev)))
}



#------------------------------------------------------------------------------
# The dot chart of a split test (?test_plots, "Split results"): a row per
# level, with its effect size as a dot, the range of 95% of its
# permutations in grey, its number of samples and its adjusted p-value.
#------------------------------------------------------------------------------
plot_combined_mieco_test <- function (x, type = 'dotchart', .levels, .of, ...) {

  info <- split_info(x)
  id   <- attr(x, 'method', exact = TRUE)
  nms  <- split_names(info)
  ok   <- info$levels$tested
  if (!any(ok[.levels]))
    stop_input('None of these levels could be tested: ', name_list(nms[.levels]), '.', arg = 'panels')

  # As many rows as fit at a readable size, and one for the columns' names,
  # between the title and the axis.
  one  <- split_fit(x, .levels[ok[.levels]][[1L]])
  # The text is smaller on a small page.
  args <- list(...)
  fin  <- graphics::par('fin')
  for (nm in c('cex.main', 'cex.lab', 'cex.axis')) if (!nm %in% names(args))
    args[[nm]] <- graphics::par(nm) * max(0.65, min(1, fin / c(5.5, 4)))
  main <- plot_arg(args, 'main', split_title(plot_title(one, test_title(one)), info))
  high <- function (s, w, pr) if (plot_has_text(s)) plot_n_lines(plot_fit_text(s, w, pr$cex, pr$font)) * plot_line_h(pr$cex) else 0
  tl   <- plot_text_par(args, 'lab')
  xlab <- plot_fit_text(split_test_label(x, id), 0.9 * fin[[1L]], tl$cex)
  rest <- 1.1 + high(main, 0.75 * fin[[1L]], plot_text_par(args, 'main')) + high(xlab, 0.9 * fin[[1L]], tl)
  n <- length(.levels)
  while (n > 1L && !plot_rows_fit(n + 1L, 0.55, reserve = rest)) n <- n - 1L
  shown <- .levels[seq_len(n)]
  y     <- rev(seq_len(n))

  fits <- lapply(shown, function (i) if (ok[[i]]) split_fit(x, i))
  # (`p_adjusted` NA: a test without permutations.)
  pts  <- do.call(rbind, lapply(fits, function (f)
    if (is.null(f)) data.frame(value = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_) else split_test_point(f, id)))
  sig  <- !is.na(pts$p) & pts$p <= 0.05
  null <- is.finite(pts$lo) & is.finite(pts$hi)
  logp <- id == 'mirkat'

  slot <- (fin[[2L]] - rest) / (n + 1)
  cex  <- plot_fit_ylabels(nms[shown], slot, 0.9, 1)$cex
  cols <- list(
    n = as.character(info$levels$n_samples[shown]),
    p = ifelse(ok[shown], vapply(pts$p, function (v) sub('^< ', '<', plot_p(signif(v, 2L), 2L)), ''), '') )
  heads <- c(n = 'n', p = if (info$p_adjust == 'none') 'p' else 'adjusted p')
  w     <- vapply(names(cols), function (k) max(plot_text_w(c(cols[[k]], heads[[k]]), cex)), 0) + 0.15

  xs <- c(pts$value, pts$lo[null], pts$hi[null], 0, if (logp) -log10(0.05))
  xs <- range(xs[is.finite(xs)])
  plot_do(
    graphics::plot.default, c(list(xs, c(1, n)), args[setdiff(names(args), c('col', 'pch', 'cex'))]),
    list(
      main = main,
      caption = panel_captions(c(
        if (any(sig) || any(ok[shown] & !sig)) 'Filled: p <= 0.05',
        if (any(null)) 'grey: 95% of the permutations',
        if (logp) 'dashed: p = 0.05',
        split_adjust_text(info), panel_left_out(info, n, .of) )),
      xlab = xlab, ylab = '',
      xlim = xs, ylim = c(0.5, n + 1.1), yaxs = 'i', type = 'n' ),
    ycat = list(at = y, labels = nms[shown], cex = cex, tick = FALSE), right = sum(w) )

  usr <- graphics::par('usr')
  graphics::segments(usr[[1L]], y, usr[[2L]], y, col = 'grey92')
  graphics::abline(v = 0, lty = 1, col = 'grey70')
  if (logp) graphics::abline(v = -log10(0.05), lty = 2, col = 'grey40')
  if (any(null)) {
    h <- min(0.3, 0.09 / graphics::par('pin')[[2L]] * diff(usr[3:4]))
    graphics::rect(pts$lo[null], y[null] - h, pts$hi[null], y[null] + h, col = 'grey82', border = NA)
  }
  graphics::points(pts$value, y, pch = plot_arg(args, 'pch', ifelse(sig, 16, 1)), col = plot_arg(args, 'col', 'black'),
                   cex = plot_arg(args, 'cex', 1.2 * min(1, cex / 0.8)))

  # The columns at the right.
  right <- plot_region()[[2L]] + cumsum(w)
  for (k in seq_along(cols)) {
    graphics::text(plot_fx(right[[k]]), y, cols[[k]], adj = c(1, 0.5), cex = cex, xpd = NA, font = if (k == 2L) ifelse(sig, 2, 1) else 1)
    graphics::text(plot_fx(right[[k]]), n + 0.8, heads[[k]], adj = c(1, 0.5), cex = cex, xpd = NA, col = 'grey30')
  }
  for (k in which(!ok[shown])) {
    why <- plot_ellipsize(paste('Not tested:', gsub('`', '', info$levels$reason[[shown[[k]]]], fixed = TRUE)),
                          0.95 * graphics::par('pin')[[1L]], 0.8 * cex / 0.9)
    graphics::text(usr[[1L]] + 0.01 * diff(usr[1:2]), y[[k]], why, adj = c(0, 0.5), cex = 0.8 * cex / 0.9, col = 'grey40')
  }
  invisible(x)
}


# One level's row: its effect size, the range that 95% of its permutations
# are in (on the side that the test doesn't reject), and its p-value. As
# effect sizes: PERMANOVA's R-squared and MRPP's A rather than the pseudo-F
# and delta, which depend on the number of samples and the distances' scale;
# of MiRKAT, which has none, the p-value.
split_test_point <- function (fit, id) {
  if (id == 'coinertia') {
    if (is.null(fit$test)) return (data.frame(value = fit$rv, lo = NA_real_, hi = NA_real_, p = NA_real_))
    fit$test['p_adjusted'] <- list(fit$p_adjusted)
    fit <- fit$test
  }
  st   <- fit$statistic[[1L]]
  perm <- attr(fit, paste0(tolower(names(fit$statistic)), '_perm'), exact = TRUE)
  perm <- perm[is.finite(perm)]
  p    <- fit$p_adjusted
  if (id == 'mirkat')
    return (data.frame(value = -log10(max(p, 1e-300)), lo = NA_real_, hi = NA_real_, p = p))
  if (id == 'permanova') {
    # F = (R2 / df) / ((1 - R2 - R2 of the conditions) / residual df)
    r2   <- as.data.frame(fit, part = 'table')
    rest <- r2$r_squared[r2$term == 'Residual'] + fit$r2
    k    <- fit$r2 / (rest - fit$r2) / st
    perm <- rest * k * perm / (1 + k * perm)
    st   <- fit$r2
  }
  if (id == 'mrpp') {
    perm <- 1 - perm / fit$expected_delta
    st   <- fit$A
  }
  side <- if (is.character(fit$alternative)) fit$alternative else 'greater'
  lim  <- if (!length(perm)) c(NA_real_, NA_real_) else switch(side,
    greater   = c(min(perm), stats::quantile(perm, 0.95, names = FALSE)),
    less      = c(stats::quantile(perm, 0.05, names = FALSE), max(perm)),
    two.sided = c(-1, 1) * stats::quantile(abs(perm), 0.95, names = FALSE) )
  data.frame(value = st, lo = lim[[1L]], hi = lim[[2L]], p = p)
}

# The x axis title: the effect size, and of what.
split_test_label <- function (x, id) {
  g  <- split_variable(x)
  of <- if (is.null(g)) '' else paste(' of', g)
  switch(
    id,
    permanova = paste0('R-squared: share of the variation explained', if (!is.null(g)) paste(' by', g)),
    anosim    = paste0('ANOSIM R', of),
    mrpp      = paste0("MRPP's A (agreement within groups, beyond chance)", of),
    procrustes_test = 'Procrustes correlation r of the two configurations',
    coinertia       = 'RV coefficient of the two tables',
    permdisp  = paste0('F: differences in dispersion between groups', of),
    mirkat    = paste0('-log10(', if (split_info(x)$p_adjust != 'none') 'adjusted ', 'p-value)', of),
    mantel    = paste0('Mantel correlation r', if (!is.null(g)) paste(' with', g)),
    mantel_partial = paste0('Partial Mantel correlation r', if (!is.null(g)) paste(' with', g)) )
}
