# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Plots of Alpha Diversity Tests
#'
#' `plot()` of an [alpha_test()] result ([alpha_wilcoxon()], [alpha_ttest()],
#' [alpha_kruskal()], [alpha_lm()], [alpha_cor()]) draws one metric with
#' [plot_box()], [plot_forest()] or [plot_scatter()]: those that apply to
#' the result, as `attr(x, ".mieco")$plots` lists them (for the first
#' metric), the default first. [plot_box()] (boxplots of the metric's values
#' in each group, with brackets between the groups compared, labelled by
#' their p-values) is the default for a categorical variable, and
#' [plot_scatter()] (the values against the variable) for a numeric one;
#' [plot_forest()] (the compared pairs' effects with their confidence
#' intervals) is there when the result has pairs with effects. Nothing is
#' recomputed: the plot is made from the result, which keeps the values it
#' tested (its `values` attribute).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `metric`: which metric to plot, for a result of several (a test of a
#'   table of alpha diversities, such as `alpha_div()`'s of several
#'   metrics): a column name of the tested `x`, or its number. A result of
#'   one metric has nothing to choose. Default: the first.
#' * `p_max`: [plot_box()] only: the largest p-value (adjusted, when the
#'   result has `p_adjusted`) that a pair's bracket is drawn for; the
#'   caption says when pairs are left out. `1` draws every pair compared.
#'   Default: `0.05`.
#' * `letters`: [plot_box()] only: `TRUE` draws each box's compact letter
#'   display ([pairwise_letters()] at level `p_max`) above it, instead of
#'   the brackets: boxes that share no letter differ. Default: `FALSE`.
#' * `...`: passed on to [graphics::boxplot()] ([plot_box()]) or
#'   [graphics::plot.default()] ([plot_forest()], [plot_scatter()]), such
#'   as `main`, `sub`, `xlab`, `ylab`, `col` or `ylim`; they replace the
#'   defaults made from `x`. `sub` is the subtitle, under the title;
#'   `caption` adds a note under the plot.
#'
#' @details
#' The title is the test's name, " of ", and the metric: its display name
#' when it is an id of [alpha_div()] ("Kruskal-Wallis Test of Shannon
#' Diversity Index"), else its label as given. One metric is plotted at a
#' time.
#'
#' * [plot_box()]: a box per group. The brackets join the pairs that were
#'   compared, labelled with their p-values (adjusted, when the result has
#'   `p_adjusted`): the two groups of a two-group test, or every pair of a
#'   pairwise result, those with a p-value of `p_max` (0.05) or less.
#'   Brackets that don't overlap share a level; when the levels need more
#'   than 60% of the plot's height, only the pairs with a p-value of 0.05
#'   or less are drawn, and the caption says so. The groups' names are drawn level, wrapped onto two lines, or
#'   turned 45 or 90 degrees, whichever fits first. [alpha_lm()]'s pairs at
#'   chosen days (`at`) or of slopes (`trend`) aren't differences between
#'   the boxes, and have no brackets: see them with [plot_forest()]. The
#'   subtitle, under the title, gives the overall test, for
#'   [alpha_kruskal()] (\eqn{H} and its p-value) and [alpha_lm()] (the term
#'   of interest's F-test, by `'terms'` or `'margin'`; the joint F-test, by
#'   `'joint'`). For a categorical variable.
#' * [plot_forest()]: a row per pair, `"a - b"`: the Hodges-Lehmann
#'   estimate ([alpha_wilcoxon()]), the difference in means
#'   ([alpha_ttest()]), the difference in model means or slopes
#'   ([alpha_lm()], labelled `"a - b (day 7)"` at the values `at` sets),
#'   each with its interval; or Dunn's \eqn{z} ([alpha_kruskal()]). Pairs
#'   with a p-value (adjusted, when it is) of 0.05 or less are filled. For
#'   two-group tests, and the `pairwise = TRUE` results of
#'   [alpha_kruskal()] and [alpha_lm()].
#' * [plot_scatter()]: each sample's value against the variable, with the
#'   correlation and its p-value in the subtitle ([alpha_cor()]). For
#'   [alpha_cor()], and [alpha_lm()] whose term of interest is numeric.
#'
#' For a result made with `split`, [plot_box()] and [plot_scatter()] draw a
#' panel per level, and [plot_forest()] one forest with the pairs of each
#' level under its name; their further arguments (`panels`, `max_panels`,
#' `shared_axes`) are at [mieco_split].
#'
#' @return `x`, invisibly.
#'
#' @seealso [alpha_test()], [mieco_plots], [mieco_split]
#'
#' @name alpha_test_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 30, 3), 24, 30)
#'     counts[17:24, 1:8] <- 0
#'     grp  <- rep(c('A', 'B', 'C'), each = 8)
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
#'     attr(res, '.mieco')$plots
#'     plot(res)
#'     plot(res, metric = 'observed', type = 'forest')
#'     plot_forest(res, metric = 'observed')
#'
#'     res <- alpha_wilcoxon(adiv, grp, contrast = c('A', 'C'))
#'     plot(res, metric = 2)
#'
#'     plot(alpha_cor(adiv, rep(1:8, 3)))
#'
NULL


# Draws one metric of an alpha test (see ?alpha_test_plots).
plot_mieco_alpha_test <- function (x, metric = NULL, type = c('box', 'forest', 'scatter'), p_max = 0.05, letters = FALSE, ...) {
  if (missing(type)) type <- NULL
  p_max <- check_limits(p_max, 'p_max', 'plot_mieco_alpha_test')
  if (!isTRUE(letters) && !isFALSE(letters)) stop_input('`letters` must be TRUE or FALSE.', arg = 'letters')
  alpha_plot(x, metric, type, p_max = p_max, letters = letters, ...)
}



alpha_plot <- function (x, metric, type, p_max = 0.05, letters = FALSE, ...) {

  id   <- attr(x, 'method', exact = TRUE)
  vals <- attr(x, 'values', exact = TRUE)
  if (is.null(id) || is.null(vals))
    stop_input(
      '`x` has no `values` attribute (or `method`), which its plot needs: ',
      'plot the result as returned.', arg = 'x' )

  metrics <- colnames(vals$x)
  j       <- alpha_metric_index(metric, metrics)
  mname   <- metrics[[j]]

  g       <- vals$groups
  pairs   <- alpha_plot_pairs(x, id, mname)
  choices <- alpha_plot_choices(x, id, mname)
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
    curve   = alpha_gam_plot_curve(x, mname, y, title, label, alpha_plot_sub(x, id, mname), ...),
    box     = alpha_plot_box(y[ok], g[ok], pairs, title, label, alpha_plot_sub(x, id, mname), p_max = p_max, letters = letters, ...),
    forest  = alpha_plot_forest(pairs, title, label, ...),
    scatter = alpha_plot_scatter(y[ok], g[ok], title, label, vals$name, alpha_plot_sub(x, id, mname), ...) )

  invisible(x)
}


# The plots that can draw metric `mname` of alpha test `x` (whose `method`
# is `id`), the default first: 'box' for a categorical variable, 'forest'
# when there are pairs with effects, 'scatter' for a numeric variable.
alpha_plot_choices <- function (x, id, mname) {
  g       <- attr(x, 'values', exact = TRUE)$groups
  numeric <- !is.null(g) && is.numeric(g) && !is.factor(g)
  pairs   <- alpha_plot_pairs(x, id, mname)
  cv      <- if (id == 'alpha_gam') attr(x, 'curves', exact = TRUE)
  c(
    if (is.data.frame(cv) && any(cv$metric == mname)) 'curve',
    if (!is.null(g) && !numeric) 'box',
    if (!is.null(pairs) && any(is.finite(pairs$effect))) 'forest',
    if (numeric) 'scatter' )
}


# The test's name, for a plot's title.
alpha_print_label_short <- function (x) {
  nm <- sub(':.*$', '', alpha_print_label(x))
  if (identical(attr(x, 'method', exact = TRUE), 'alpha_gam')) nm <- sub(' \\(.*\\)$', '', nm)
  if (identical(attr(x, 'method', exact = TRUE), 'alpha_clme')) nm <- sub(' with a random intercept$', '', nm)
  nm
}


# The display names of metrics (the `metric` of an alpha test): METRICS'
# name for an alpha_div() id; for the values of another function whose
# results are of kind `alpha` (whose `method` is the function's name, as
# dysbiosis_score()'s and core_abundance()'s), the title of its results
# (RESULT_TITLES: "Dysbiosis Score"); else the label as it is (a vector's or
# a column's name).
alpha_metric_name <- function (label) {
  vapply(as.character(label), function (l) {
    i <- match(l, METRICS$id)
    if (!is.na(i)) return (METRICS$name[[i]])
    if (!is.na(l) && l %in% kind_fns('alpha') && !is.null(RESULT_TITLES[[l]])) return (RESULT_TITLES[[l]])
    l
  }, '', USE.NAMES = FALSE)
}


# The pairs compared for one metric: data.frame(group1, group2, effect,
# lower, upper, p), or NULL.
alpha_plot_pairs <- function (x, id, mname) {

  df <- if (id %in% c('alpha_wilcoxon', 'alpha_ttest')) x
        else attr(x, 'pairwise', exact = TRUE)
  if (!is.data.frame(df) || !nrow(df)) return (NULL)

  df <- df[df$metric == mname, , drop = FALSE]

  eff <- switch(id,
    alpha_wilcoxon = if (!is.null(df$location_shift)) df$location_shift
                     else if (!is.null(df$pseudo_median)) df$pseudo_median else df$median_diff,
    alpha_ttest    = df$diff,
    alpha_kruskal  = if (!is.null(df$z)) df$z else rep(NaN, nrow(df)),
    alpha_lm       = df$estimate,
    alpha_gam      = df$estimate )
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
  if (id %in% c('alpha_lm', 'alpha_gam')) {
    own <- c('metric', 'group1', 'group2', 'estimate', 'se', 'dof', 't', 'z',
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
  if (!is.null(row$p_adjusted)) row$p_value <- row$p_adjusted  # a level of a split, adjusted over the levels
  if (id == 'alpha_kruskal')
    return (sprintf('H = %s, %s', alpha_fmt(row$h[[1]]), alpha_fmt_p(row$p_value[[1]])))
  if (id == 'alpha_cor')
    return (sprintf(
      '%s = %s, %s',
      if (identical(attr(x, 'correlation', exact = TRUE), 'spearman')) 'rho' else 'r',
      alpha_fmt(row$estimate[[1]]), alpha_fmt_p(row$p_value[[1]]) ))
  if (id == 'alpha_clme')
    return (sprintf(
      '%s: %s = %s, %s', row$pattern[[1]],
      if (!is.null(row$lrt)) 'LRT-type statistic' else "Williams' W",
      alpha_fmt(if (!is.null(row$lrt)) row$lrt[[1]] else row$w[[1]]),
      alpha_fmt_p(row$p_value[[1]], row$p_adjusted_bound %||% attr(x, 'p_value_bound', exact = TRUE)) ))
  if (id == 'alpha_gam') {
    de <- attr(x, 'dev_expl', exact = TRUE)[[mname]]
    r2 <- attr(x, 'adj_r_squared', exact = TRUE)[[mname]]
    return (sprintf('Deviance explained %s%%, adjusted R-squared %s',
                    alpha_fmt(100 * de), alpha_fmt(r2)))
  }
  if (id == 'alpha_lm') {
    # The statistic: F, a likelihood ratio, or a Wald chi-square.
    stat <- function (r) {
      if (!is.null(r$lrt))   return (sprintf('LR = %s', alpha_fmt(r$lrt[[1]])))
      if (!is.null(r$chisq)) return (sprintf('Wald chi-sq = %s', alpha_fmt(r$chisq[[1]])))
      sprintf('F = %s', alpha_fmt(r$f[[1]]))
    }
    g <- attr(x, 'term', exact = TRUE)
    if (!is.null(row$term) && !is.null(g) && name_code(g) %in% row$term) {
      r <- row[row$term == name_code(g), , drop = FALSE]
      return (sprintf('%s: %s, %s', g, stat(r), alpha_fmt_p(r$p_value[[1]])))
    }
    if (identical(attr(x, 'by', exact = TRUE), 'joint')) {
      r <- row[row$term != '<none>', , drop = FALSE]
      return (sprintf('%s: %s, %s', term_label(r$term[[1]]), stat(r), alpha_fmt_p(r$p_value[[1]])))
    }
    if (identical(attr(x, 'by', exact = TRUE), 'overall'))
      return (sprintf('%s, %s', stat(row), alpha_fmt_p(row$p_value[[1]])))
  }
  NULL
}


alpha_fmt <- function (v) trimws(formatC(v, digits = 3, format = 'g'))

# `bound`: what a p-value of 0 is below (alpha_clme()'s bootstrap).
alpha_fmt_p <- function (p, bound = NULL) {
  panel_shows_p()
  if (is.na(p)) return ('p = NA')
  if (p == 0 && !is.null(bound) && bound > 0.001) return (paste('p <', formatC(bound, digits = 2, format = 'g')))
  if (p < 0.001) return ('p < 0.001')
  paste('p =', trimws(formatC(p, digits = 2, format = 'g')))
}


# (`stats` is the subtitle; the user's own `sub` comes in `...`.)
alpha_plot_box <- function (y, g, pairs, title, mname, stats, p_max = 0.05, letters = FALSE, points = TRUE, ...) {

  g <- droplevels(sorted_factor(g))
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

  if (!is.null(pairs)) panel_shows_p()
  own <- levels(g)
  lev <- panel_places(own)
  g   <- factor(g, levels = lev)
  args <- list(...)
  # Letters instead of brackets (R/pairwise_letters.r), from all the pairs.
  lt <- if (letters) box_letters(pairs, own, p_max)
  if (!is.null(lt)) lt$letters <- replace(rep('', length(lev)), match(own, lev), lt$letters)
  # Brackets for the pairs with a p-value of at most `p_max`; the caption
  # says when some are left out.
  note <- NULL
  if (!is.null(pairs)) {
    pairs <- pairs[!is.na(pairs$p) & pairs$group1 %in% lev & pairs$group2 %in% lev, , drop = FALSE]
    if (any(pairs$p > p_max)) {
      pairs <- pairs[pairs$p <= p_max, , drop = FALSE]
      note  <- paste('Brackets for p <=', format(p_max), 'only')
    }
  }
  if (!is.null(lt)) { pairs <- NULL; note <- lt$caption }
  nb <- if (is.null(pairs)) 0L else nrow(pairs)

  rng  <- range(y)
  span <- diff(rng)
  if (!(span > 0)) span <- max(1, abs(rng[[1]]))
  k    <- length(lev)

  # The margins, sized to the title and the groups' names.
  main <- plot_arg(args, 'main', title)
  ylab <- plot_arg(args, 'ylab', mname)
  defs <- list(col = 'grey90', outline = FALSE, las = 1)
  all  <- c(args, defs[setdiff(names(defs), names(args))])
  fr   <- plot_frame(
    main, plot_arg(args, 'sub', stats), plot_arg(args, 'xlab', ''), ylab, all,
    caption = if ('caption' %in% names(args)) args$caption else note, xlim = c(0.5, k + 0.5), ylim = rng,
    xcat = list(at = seq_len(k), labels = lev) )

  # The brackets' levels, and the room above the boxes they need.
  rg <- plot_region()
  br <- alpha_bracket_layout(pairs, lev, rg[[2]] - rg[[1]], rg[[4]] - rg[[3]])
  if (!is.null(lt)) br$height <- lt$height

  # Too many brackets for the plot's height (with `p_max` above 0.05): those
  # with p <= 0.05 only, as the caption then says.
  if (br$squeezed && any(pairs$p > 0.05) && !'caption' %in% names(args)) {
    pairs <- pairs[pairs$p <= 0.05, , drop = FALSE]
    if (plot_in_panel()) panel_note('Brackets for p <= 0.05 only')
    else {
      fr$caption <- plot_fit_text(
        'Brackets for p <= 0.05 only', plot_title_w(), fr$tc$cex, fr$tc$font )
      mai    <- graphics::par('mai')
      mai[[1]] <- mai[[1]] + plot_n_lines(fr$caption) * plot_line_h(fr$tc$cex) + 0.3 * fr$lu
      mai[[1]] <- min(mai[[1]], 0.85 * graphics::par('fin')[[2]] - mai[[3]])
      graphics::par(mai = mai)
    }
    rg <- plot_region()
    br <- alpha_bracket_layout(pairs, lev, rg[[2]] - rg[[1]], rg[[4]] - rg[[3]])
  }
  panel_above(rng[[2]], br$height)
  if (!'ylim' %in% names(args)) {
    # boxplot() pads the y range by 4% at each end (yaxs = 'r'): solve for
    # the extra range E that leaves br$height inches above the data.
    a <- br$height
    E <- if (a > 0) 1.08 * a * span / (rg[[4]] - rg[[3]] - 1.08 * a) else 0
    all$ylim <- c(rng[[1]], rng[[2]] + E)
  }

  do.call(graphics::boxplot, c(list(split(y, g)), plot_frame_args(all, fr)))

  # The points, spread across each box by rank (no random jitter); not for
  # thousands of bootstrap values (stochasticity_ratio()).
  for (b in if (points) seq_along(lev)) {
    v <- y[g == lev[[b]]]
    if (!length(v)) next  # a group that only another panel has
    off <- if (length(v) > 1) seq(-0.15, 0.15, length.out = length(v))[rank(v, ties.method = 'first')] else 0
    graphics::points(b + off, v, pch = 16, cex = 0.6, col = '#00000099')
  }

  if (!is.null(lt)) box_letters_draw(lt, rng[[2]])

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
  labs <- alpha_pair_labels(pairs)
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


# The forest of a split result: one figure, with the pairs of each level
# under its name; or, when every level compares the same two groups, a row
# per level. `.levels` are the levels to draw, of the `.of` asked for
# (plot_split()).
plot_combined_mieco_alpha_test <- function (x, metric = NULL, type = 'forest', .levels, .of, p_max = 0.05, letters = FALSE, ...) {

  info <- split_info(x)
  id   <- attr(x, 'method', exact = TRUE)
  nms  <- split_names(info)
  fits <- lapply(.levels, function (i) if (info$levels$tested[[i]]) split_fit(x, i))
  any1 <- Filter(Negate(is.null), fits)
  if (!length(any1))
    stop_input('None of these levels could be tested: ', name_list(nms[.levels]), '.', arg = 'panels')
  metrics <- colnames(attr(any1[[1L]], 'values', exact = TRUE)$x)
  mname   <- metrics[[alpha_metric_index(metric, metrics)]]

  # Each level's rows, the pairs' labels among them.
  pairs <- lapply(fits, function (f) if (!is.null(f)) alpha_plot_pairs(f, id, mname))
  trend <- attr(Filter(Negate(is.null), pairs)[[1L]], 'trend')
  labs  <- lapply(pairs, function (p) if (!is.null(p)) alpha_pair_labels(p))
  same  <- unique(unlist(labs))
  flat  <- length(same) == 1L

  # From the top: a level's name, then its pairs, and a gap; `flat`, a row
  # per level. As many levels as fit at a readable size.
  rows_of <- function (k) if (flat) 1 else 1 + max(1L, length(labs[[k]])) + 0.5
  n <- length(.levels)
  while (n > 1L && !plot_rows_fit(sum(vapply(seq_len(n), rows_of, 0)), reserve = 1.8)) n <- n - 1L
  top <- cumsum(c(0, vapply(seq_len(n), rows_of, 0)))
  end <- top[[n + 1L]]

  eff <- do.call(rbind, lapply(seq_len(n), function (k) {
    p <- pairs[[k]]
    if (is.null(p)) return (NULL)
    data.frame(p[c('effect', 'lower', 'upper', 'p')], label = if (flat) nms[[.levels[[k]]]] else labs[[k]],
               y = end - top[[k]] - if (flat) 0.5 else seq_len(nrow(p)) + 0.5, stringsAsFactors = FALSE)
  }))
  heads <- data.frame(label = nms[.levels[seq_len(n)]], y = end - top[seq_len(n)] - 0.5, stringsAsFactors = FALSE)
  lost  <- which(vapply(fits[seq_len(n)], is.null, logical(1)))

  ci   <- !all(is.na(eff$lower))
  xs   <- c(eff$effect, if (ci) c(eff$lower, eff$upper), 0)
  xs   <- range(xs[is.finite(xs)])
  sig  <- !is.na(eff$p) & eff$p <= 0.05
  name <- alpha_metric_name(mname)
  what <- if (!is.null(trend)) paste0('Difference in the slope of ', name, ' along ', trend)
          else if (ci) paste('Difference in', name) else "Dunn's z"
  # Untested levels, among the row labels; the names of the groups, in bold
  # over their pairs, are drawn after.
  ycat <- if (flat) list(at = heads$y, labels = heads$label, cex = 0.8)
          else list(at = c(eff$y, heads$y), labels = c(eff$label, rep('', nrow(heads))), cex = 0.8, tick = FALSE, heads = heads$label)

  plot_do(
    graphics::plot.default, c(list(xs, c(0, end)), list(...)),
    list(
      main = split_title(paste(alpha_print_label_short(any1[[1L]]), 'of', name), info),
      caption = panel_captions(c(
        if (any(sig)) 'Filled: p <= 0.05', split_adjust_text(info), panel_left_out(info, n, .of) )),
      xlab = paste0(what, if (flat) paste0(' (', same, ')')), ylab = '',
      xlim = xs, ylim = c(0, end), yaxs = 'i', type = 'n' ),
    ycat = ycat )

  graphics::abline(v = 0, lty = 2, col = 'grey50')
  if (ci) graphics::segments(eff$lower, eff$y, eff$upper, eff$y)
  graphics::points(eff$effect, eff$y, pch = ifelse(sig, 16, 1))
  if (!flat) {
    rg <- plot_region()
    plot_fit <- plot_fit_ylabels(heads$label, 1 / end * (rg[[4]] - rg[[3]]), 0.8, 2)
    graphics::text(plot_fx(0.08), heads$y, heads$label, adj = c(0, 0.5), cex = plot_fit$cex, font = 2, xpd = NA)
    if (n > 1L) graphics::abline(h = (end - top + 0.25)[2:n], col = 'grey85')
  }
  for (k in lost)
    graphics::text(graphics::par('usr')[[1L]], heads$y[[k]] - if (flat) 0 else 1, paste0(' Not tested: ', plot_ellipsize(
      gsub('`', '', info$levels$reason[[.levels[[k]]]], fixed = TRUE), 0.75 * graphics::par('pin')[[1L]], 0.75)),
      adj = c(0, 0.5), cex = 0.75, col = 'grey40')
  invisible(x)
}


# "a - b", or "a - b (day 7)", for each of alpha_plot_pairs()'s rows.
alpha_pair_labels <- function (pairs) {
  labs <- paste(pairs$group1, ifelse(is.na(pairs$group2), 'others', pairs$group2), sep = ' - ')
  if (is.null(pairs$at)) labs else paste0(labs, ' (', pairs$at, ')')
}


# Which of `metrics` the argument `metric` asks for: its position.
alpha_metric_index <- function (metric, metrics) {
  if (is.null(metric)) metric <- 1L
  j <- if (is.character(metric) && length(metric) == 1L) match(metric, metrics)
       else if (is.numeric(metric) && length(metric) == 1L && metric == round(metric)) as.integer(metric)
       else NA_integer_
  if (is.na(j) || j < 1L || j > length(metrics))
    stop_input(
      '`metric` must be one of ', paste0('"', metrics, '"', collapse = ', '),
      ', or a number from 1 to ', length(metrics), '.', arg = 'metric' )
  j
}


alpha_plot_scatter <- function (y, v, title, mname, vname, stats, ...) {
  args <- list(...)
  defs <- list(
    main = title, sub = stats, xlab = if (is.null(vname)) 'groups' else vname,
    ylab = mname, pch = 16, las = 1 )
  plot_do(graphics::plot.default, c(list(v, y), args), defs)
}
