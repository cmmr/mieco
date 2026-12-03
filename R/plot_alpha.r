# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Plot an Alpha Diversity Test
#'
#' Plots one metric of an [alpha_test()] result: by default, boxplots of
#' the metric's values in each group with brackets between the groups
#' compared, labelled by their p-values; or the compared pairs' effects
#' with their confidence intervals; or, for a numeric variable, the values
#' against it. Nothing is recomputed: the plot is made from the result,
#' which keeps the values it tested (its `values` attribute).
#'
#' @param x  A result of [alpha_wilcoxon()], [alpha_ttest()],
#'        [alpha_kruskal()], [alpha_lm()], [alpha_cor()], or
#'        [alpha_test()].
#'
#' @param metric  Which metric to plot: a column name of the tested `x`,
#'        or its number. Default: the first.
#'
#' @param type  What to draw: `"box"` for boxplots of the values by group,
#'        with each sample a point and brackets between the pairs compared;
#'        `"forest"` for each compared pair's effect and interval (two-group
#'        tests, and the `pairwise = TRUE` results of [alpha_kruskal()] and
#'        [alpha_lm()]); or `"scatter"` for the values against a numeric
#'        variable ([alpha_cor()], and [alpha_lm()] whose term of interest
#'        is numeric). Default: `"scatter"` for a numeric variable,
#'        `"box"` otherwise.
#'
#' @param ...  Passed on to [graphics::boxplot()] (`"box"`) or
#'        [graphics::plot.default()] (`"forest"`, `"scatter"`), such as
#'        `main`, `sub`, `xlab`, `ylab`, `col` or `ylim`; they replace the
#'        defaults made from `x`.
#'
#' @details
#' The title is the test's name, " of ", and the metric: its display name
#' when it is an id of [alpha_div()] ("Kruskal-Wallis Test of Shannon
#' Diversity Index"), else its label as given. One metric is plotted at a
#' time.
#'
#' * `"box"`: a box per group. The brackets join the pairs that were
#'   compared, labelled with their p-values (adjusted, when the result has
#'   `p_adjusted`): the two groups of a two-group test, or every pair of a
#'   pairwise result. With more than 10 pairs, only those with a p-value of
#'   0.05 or less are drawn. Brackets that don't overlap share a level;
#'   when the levels need more than 60% of the plot's height, only the
#'   pairs with a p-value of 0.05 or less are drawn, and the subtitle says
#'   so. The groups' names are drawn level, wrapped onto two lines, or
#'   turned 45 or 90 degrees, whichever fits first. [alpha_lm()]'s pairs at chosen days (`at`) or
#'   of slopes (`trend`) aren't differences between the boxes, and have no
#'   brackets: see them with `"forest"`. The subtitle gives the overall
#'   test, for [alpha_kruskal()] (\eqn{H} and its p-value) and
#'   [alpha_lm()] (the term of interest's F-test, by `'terms'` or
#'   `'margin'`; the joint F-test, by `'joint'`).
#' * `"forest"`: a row per pair, `"a - b"`: the Hodges-Lehmann estimate
#'   ([alpha_wilcoxon()]), the difference in means ([alpha_ttest()]), the
#'   difference in model means or slopes ([alpha_lm()], labelled `"a - b
#'   (day 7)"` at the values `at` sets), each with its interval; or
#'   Dunn's \eqn{z} ([alpha_kruskal()]). Pairs with a p-value (adjusted,
#'   when it is) of 0.05 or less are filled.
#' * `"scatter"`: each sample's value against the variable, with the
#'   correlation and its p-value in the subtitle ([alpha_cor()]).
#'
#' @return `x`, invisibly.
#'
#' @name plot.mieco_alpha_test
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 30, 3), 24, 30)
#'     counts[17:24, 1:8] <- 0
#'     grp  <- rep(c('A', 'B', 'C'), each = 8)
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
#'     plot(res)
#'     plot(res, metric = 'observed', type = 'forest')
#'
#'     res <- alpha_wilcoxon(adiv, grp, contrast = c('A', 'C'))
#'     plot(res, metric = 2)
#'
#'     plot(alpha_cor(adiv, rep(1:8, 3)))
#'
plot.mieco_alpha_wilcoxon <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.mieco_alpha_test
#' @export
plot.mieco_alpha_ttest <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.mieco_alpha_test
#' @export
plot.mieco_alpha_kruskal <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.mieco_alpha_test
#' @export
plot.mieco_alpha_lm <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.mieco_alpha_test
#' @export
plot.mieco_alpha_cor <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}



alpha_plot <- function (x, metric, type, ...) {

  id   <- attr(x, 'method', exact = TRUE)
  vals <- attr(x, 'values', exact = TRUE)
  if (is.null(id) || is.null(vals))
    stop_input(
      '`x` has no `values` attribute (or `method`), which its plot needs: ',
      'plot the result as returned.', arg = 'x' )

  metrics <- colnames(vals$x)
  if (is.null(metric)) metric <- 1L
  j <- if (is.character(metric) && length(metric) == 1L) match(metric, metrics)
       else if (is.numeric(metric) && length(metric) == 1L && metric == round(metric)) as.integer(metric)
       else NA_integer_
  if (is.na(j) || j < 1L || j > length(metrics))
    stop_input(
      '`metric` must be one of ', paste0('"', metrics, '"', collapse = ', '),
      ', or a number from 1 to ', length(metrics), '.', arg = 'metric' )
  mname <- metrics[[j]]

  g       <- vals$groups
  numeric <- !is.null(g) && is.numeric(g) && !is.factor(g)
  pairs   <- alpha_plot_pairs(x, id, mname)

  choices <- c(
    if (!is.null(g) && !numeric) 'box',
    if (!is.null(pairs) && any(is.finite(pairs$effect))) 'forest',
    if (numeric) 'scatter' )
  if (!length(choices))
    stop_input('This result has no variable to plot the values by.')
  if (is.null(type)) type <- choices[[1]]
  if (!is.character(type) || length(type) != 1L || !type %in% choices)
    stop_input('`type` must be ', paste0('"', choices, '"', collapse = ' or '), ' for this result.', arg = 'type')

  # The metric by its name ("Shannon Diversity Index", not "shannon"), in
  # the title and on the axis.
  label <- alpha_metric_name(mname)
  title <- paste(alpha_print_label_short(x), 'of', label)
  y     <- vals$x[, j]
  ok    <- !is.na(y)

  switch(type,
    box     = alpha_plot_box(y[ok], g[ok], pairs, title, label, alpha_plot_sub(x, id, mname), ...),
    forest  = alpha_plot_forest(pairs, title, label, ...),
    scatter = alpha_plot_scatter(y[ok], g[ok], title, label, vals$name, alpha_plot_sub(x, id, mname), ...) )

  invisible(x)
}


# The test's name, for a plot's title.
alpha_print_label_short <- function (x) {
  nm <- alpha_print_label(x)
  sub(':.*$', '', nm)
}


# A metric's display name: METRICS' name for an alpha_div() id.
alpha_metric_name <- function (label) {
  i <- match(label, METRICS$id)
  if (is.na(i)) label else METRICS$name[[i]]
}


# The pairs compared for one metric: data.frame(group1, group2, effect,
# lower, upper, p), or NULL.
alpha_plot_pairs <- function (x, id, mname) {

  df <- if (id %in% c('alpha_wilcoxon', 'alpha_ttest')) x
        else attr(x, 'pairwise', exact = TRUE)
  if (!is.data.frame(df) || !nrow(df)) return (NULL)

  df <- df[df$metric == mname, , drop = FALSE]

  eff <- switch(id,
    alpha_wilcoxon = df$location_shift,
    alpha_ttest    = df$diff,
    alpha_kruskal  = if (!is.null(df$z)) df$z else rep(NaN, nrow(df)),
    alpha_lm       = df$estimate )
  lo <- if (!is.null(df$ci_lower)) df$ci_lower else rep(NaN, nrow(df))
  hi <- if (!is.null(df$ci_upper)) df$ci_upper else rep(NaN, nrow(df))
  p  <- if (!is.null(df$p_adjusted)) df$p_adjusted else df$p_value

  out <- data.frame(
    group1 = as.character(df$group1),
    group2 = as.character(df$group2),
    effect = eff,
    lower  = lo,
    upper  = hi,
    p      = p,
    stringsAsFactors = FALSE )

  # alpha_lm()'s pairs at values that `at` set ("day 7"), and of slopes
  # (`trend`): not differences between the boxes, so the box plot leaves
  # them out.
  if (id == 'alpha_lm') {
    own <- c('metric', 'group1', 'group2', 'estimate', 'se', 'dof', 't',
             'ci_lower', 'ci_upper', 'cohen_d', 'p_value', 'p_adjusted')
    at  <- setdiff(names(df), own)
    if (length(at))
      out$at <- do.call(paste, c(lapply(at, function (v) paste(v, df[[v]])), sep = ', '))
    attr(out, 'trend') <- attr(x, 'trend', exact = TRUE)
  }
  out
}


# The subtitle: the overall test of the metric.
alpha_plot_sub <- function (x, id, mname) {
  row <- x[x$metric == mname, , drop = FALSE]
  if (!nrow(row)) return (NULL)
  if (id == 'alpha_kruskal')
    return (sprintf('H = %s, %s', alpha_fmt(row$h[[1]]), alpha_fmt_p(row$p_value[[1]])))
  if (id == 'alpha_cor')
    return (sprintf(
      '%s = %s, %s',
      if (identical(attr(x, 'correlation', exact = TRUE), 'spearman')) 'rho' else 'r',
      alpha_fmt(row$estimate[[1]]), alpha_fmt_p(row$p_value[[1]]) ))
  if (id == 'alpha_lm') {
    g <- attr(x, 'groups', exact = TRUE)
    if (!is.null(row$term) && !is.null(g) && g %in% row$term) {
      r <- row[row$term == g, , drop = FALSE]
      return (sprintf('%s: F = %s, %s', g, alpha_fmt(r$f[[1]]), alpha_fmt_p(r$p_value[[1]])))
    }
    if (identical(attr(x, 'by', exact = TRUE), 'joint'))
      return (sprintf('%s: F = %s, %s', row$term[[1]], alpha_fmt(row$f[[1]]), alpha_fmt_p(row$p_value[[1]])))
    if (identical(attr(x, 'by', exact = TRUE), 'overall'))
      return (sprintf('F = %s, %s', alpha_fmt(row$f[[1]]), alpha_fmt_p(row$p_value[[1]])))
  }
  NULL
}


alpha_fmt <- function (v) trimws(formatC(v, digits = 3, format = 'g'))

alpha_fmt_p <- function (p) {
  if (is.na(p)) return ('p = NA')
  if (p < 0.001) return ('p < 0.001')
  paste('p =', formatC(p, digits = 2, format = 'g'))
}


alpha_plot_box <- function (y, g, pairs, title, mname, sub, ...) {

  g <- droplevels(as.factor(g))
  if (!is.null(pairs) && (!is.null(pairs$at) || !is.null(attr(pairs, 'trend')))) pairs <- NULL

  # A two-group test of one group against the rest: those two boxes.
  if (!is.null(pairs) && nrow(pairs) == 1L && is.na(pairs$group2)) {
    rest <- make.unique(c(levels(g), 'others'))[[nlevels(g) + 1L]]
    g    <- factor(ifelse(g == pairs$group1, pairs$group1, rest), levels = c(pairs$group1, rest))
    pairs$group2 <- rest
  }
  else if (!is.null(pairs) && nrow(pairs) == 1L) {
    keep <- g %in% c(pairs$group1, pairs$group2)
    y <- y[keep]
    g <- droplevels(g[keep])
  }

  lev <- levels(g)
  if (!is.null(pairs)) {
    pairs <- pairs[!is.na(pairs$p) & pairs$group1 %in% lev & pairs$group2 %in% lev, , drop = FALSE]
    if (nrow(pairs) > 10L) pairs <- pairs[pairs$p <= 0.05, , drop = FALSE]
  }
  nb <- if (is.null(pairs)) 0L else nrow(pairs)

  rng  <- range(y)
  span <- diff(rng)
  if (!(span > 0)) span <- max(1, abs(rng[[1]]))
  k    <- length(lev)

  # The margins, sized to the title and the groups' names.
  args <- list(...)
  main <- plot_arg(args, 'main', title)
  ylab <- plot_arg(args, 'ylab', mname)
  defs <- list(col = 'grey90', outline = FALSE, las = 1)
  all  <- c(args, defs[setdiff(names(defs), names(args))])
  fr   <- plot_frame(
    main, plot_arg(args, 'sub', sub), plot_arg(args, 'xlab', ''), ylab, all,
    xlim = c(0.5, k + 0.5), ylim = rng,
    xcat = list(at = seq_len(k), labels = lev) )

  # The brackets' levels, and the room above the boxes they need.
  rg <- plot_region()
  br <- alpha_bracket_layout(pairs, lev, rg[[2]] - rg[[1]], rg[[4]] - rg[[3]])

  # Too many brackets for the plot's height: those with p <= 0.05 only, as
  # the subtitle then says.
  if (br$squeezed && any(pairs$p > 0.05) && !'sub' %in% names(args)) {
    pairs <- pairs[pairs$p <= 0.05, , drop = FALSE]
    note  <- 'brackets for p <= 0.05 only'
    old   <- if (is.null(fr$sub)) 0 else plot_n_lines(fr$sub)
    fr$sub <- plot_fit_text(
      paste(c(if (plot_has_text(sub)) sub, note), collapse = '; '),
      plot_title_w(), fr$ts$cex, fr$ts$font )
    mai    <- graphics::par('mai')
    mai[[1]] <- mai[[1]] + (plot_n_lines(fr$sub) - old) * plot_line_h(fr$ts$cex) +
      (if (old == 0) 0.3 * fr$lu else 0)
    mai[[1]] <- min(mai[[1]], 0.85 * graphics::par('fin')[[2]] - mai[[3]])
    graphics::par(mai = mai)
    rg <- plot_region()
    br <- alpha_bracket_layout(pairs, lev, rg[[2]] - rg[[1]], rg[[4]] - rg[[3]])
  }
  if (!'ylim' %in% names(args)) {
    # boxplot() pads the y range by 4% at each end (yaxs = 'r'): solve for
    # the extra range E that leaves br$height inches above the data.
    a <- br$height
    E <- if (a > 0) 1.08 * a * span / (rg[[4]] - rg[[3]] - 1.08 * a) else 0
    all$ylim <- c(rng[[1]], rng[[2]] + E)
  }

  do.call(graphics::boxplot, c(list(split(y, g)), plot_frame_args(all, fr)))

  # The points, spread across each box by rank (no random jitter).
  for (b in seq_along(lev)) {
    v <- y[g == lev[[b]]]
    if (!length(v)) next  # nocov: g has no unused levels (droplevels() above)
    off <- if (length(v) > 1) seq(-0.15, 0.15, length.out = length(v))[rank(v, ties.method = 'first')] else 0
    graphics::points(b + off, v, pch = 16, cex = 0.6, col = '#00000099')
  }

  # The brackets, each level a line of text above the last.
  if (nrow(br$pairs)) {
    y0   <- graphics::grconvertY(rng[[2]], 'user', 'nfc') * graphics::par('fin')[[2]]
    tick <- 0.04
    for (i in seq_len(nrow(br$pairs))) {
      x1 <- br$pairs$x1[[i]]; x2 <- br$pairs$x2[[i]]
      h  <- plot_fy(y0 + br$gap + (br$pairs$level[[i]] - 1) * br$step + tick)
      ht <- plot_fy(y0 + br$gap + (br$pairs$level[[i]] - 1) * br$step)
      graphics::segments(c(x1, x1, x2), c(ht, h, h), c(x1, x2, x2), c(h, h, ht), xpd = NA)
      graphics::text((x1 + x2) / 2, plot_fy(y0 + br$gap + (br$pairs$level[[i]] - 1) * br$step + tick + 0.03),
                     br$pairs$label[[i]], adj = c(0.5, 0), cex = br$cex, xpd = NA)
    }
  }

  plot_annotate(fr)
}


# Where the brackets of a box plot's compared `pairs` go: a level each
# (1 at the bottom), shortest pairs first, and as low as each can go without
# its bracket or label touching another on that level. `w` and `h` are the
# plot region's size in inches. The labels shrink (down to cex 0.5) when
# the levels would take more than 60% of the plot's height, and then the
# levels move closer together (`squeezed`). Returns
# list(pairs = data.frame(x1, x2, label, level), cex, step (inches per
# level), gap (inches from the data to the first level), height (inches
# all the levels take)).
alpha_bracket_layout <- function (pairs, lev, w, h) {

  none <- list(
    pairs = data.frame(x1 = numeric(0), x2 = numeric(0), label = character(0), level = integer(0)),
    cex = 0.75, step = 0, gap = 0, height = 0, squeezed = FALSE )
  if (is.null(pairs) || !nrow(pairs)) return (none)

  x1  <- match(pairs$group1, lev)
  x2  <- match(pairs$group2, lev)
  lo  <- pmin(x1, x2); hi <- pmax(x1, x2)
  lab <- vapply(pairs$p, alpha_fmt_p, '')
  ord <- order(hi - lo, lo)
  per <- 1.08 * length(lev) / w     # user x units per inch

  for (cex in c(0.75, 0.65, 0.55, 0.5)) {
    lw   <- plot_text_w(lab, cex) * per
    mid  <- (lo + hi) / 2
    a    <- pmin(lo, mid - lw / 2) - 0.08
    b    <- pmax(hi, mid + lw / 2) + 0.08
    lvl  <- integer(length(lo))
    used <- list()
    clash <- function (i, L) any(a[[i]] < b[used[[L]]] & a[used[[L]]] < b[[i]])
    for (i in ord) {
      L <- 1L
      while (L <= length(used) && clash(i, L)) L <- L + 1L
      if (L > length(used)) used[[L]] <- integer(0)
      used[[L]] <- c(used[[L]], i)
      lvl[[i]]  <- L
    }
    step   <- plot_line_h(cex) * 1.1 + 0.06
    gap    <- 0.06
    height <- gap + max(lvl) * step
    if (height <= 0.6 * h) break
  }

  # Still too tall: the levels closer together, to fit.
  squeezed <- height > 0.6 * h
  if (squeezed) {
    step   <- max((0.6 * h - gap) / max(lvl), 0.02)
    height <- gap + max(lvl) * step
  }

  list(
    pairs = data.frame(x1 = lo, x2 = hi, label = lab, level = lvl, stringsAsFactors = FALSE)[ord, , drop = FALSE],
    cex = cex, step = step, gap = gap, height = height, squeezed = squeezed )
}


alpha_plot_forest <- function (pairs, title, mname, ...) {

  k    <- nrow(pairs)
  labs <- paste(pairs$group1, ifelse(is.na(pairs$group2), 'others', pairs$group2), sep = ' - ')
  if (!is.null(pairs$at)) labs <- paste0(labs, ' (', pairs$at, ')')
  tr   <- attr(pairs, 'trend')
  ci   <- !all(is.na(pairs$lower))
  xs   <- c(pairs$effect, if (ci) c(pairs$lower, pairs$upper), 0)
  xs   <- xs[is.finite(xs)]
  if (!length(xs)) xs <- 0  # nocov: 'forest' needs a finite effect
  sig  <- !is.na(pairs$p) & pairs$p <= 0.05
  yy   <- rev(seq_len(k))

  args <- list(...)
  defs <- list(
    main = title, sub = NULL,
    xlab = if (!is.null(tr)) paste0('Difference in the slope of ', mname, ' along ', tr)
           else if (ci) paste('Difference in', mname) else "Dunn's z",
    ylab = '', xlim = range(xs), ylim = c(0.5, k + 0.5), type = 'n' )
  plot_do(
    graphics::plot.default, c(list(range(xs), c(1, k)), args), defs,
    ycat = list(at = yy, labels = labs, cex = 0.8) )
  graphics::abline(v = 0, lty = 2, col = 'grey50')
  if (ci) graphics::segments(pairs$lower, yy, pairs$upper, yy)
  graphics::points(pairs$effect, yy, pch = ifelse(sig, 16, 1))
}


alpha_plot_scatter <- function (y, v, title, mname, vname, sub, ...) {
  args <- list(...)
  defs <- list(
    main = title, sub = sub, xlab = if (is.null(vname)) 'groups' else vname,
    ylab = mname, pch = 16, las = 1 )
  plot_do(graphics::plot.default, c(list(v, y), args), defs)
}
