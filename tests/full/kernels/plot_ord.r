# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/plot_ord.r, for the tests alone: README.md, here.

# The groups of `n` samples named `labels` (or NULL), from `groups` and
# `data` (by per_sample()'s rule), or else `stored`. As ord_plot_groups().
draw_groups <- function (n, labels, groups, data, stored = NULL, ref = '`x`') {

  if (inherits(groups, 'mieco_draw_groups')) return (groups)  # a panel's (split_sample_groups())

  title <- NULL

  if (is.null(groups)) {
    v <- stored
    if (is.null(v)) return (list(f = NULL, values = NULL, numeric = FALSE, title = NULL))
  }
  else {
    idx <- NULL
    if (!is.null(data)) {
      if (!is.data.frame(data) && !is.matrix(data))
        stop_input('`data` must be a data.frame.', arg = 'data')
      data <- as.data.frame(data, stringsAsFactors = FALSE)
      dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
      idx  <- match_rows(labels, n, dn, nrow(data), ref = ref)
      if (is.character(groups) && length(groups) == 1 && groups %in% names(data))
        title <- groups
    }
    v <- per_sample(groups, 'groups', data, idx, labels, n, ref = ref)
  }

  if (is.numeric(v) && !is.factor(v))
    return (list(f = NULL, values = as.double(v), numeric = TRUE, title = title))

  # A factor keeps its unused levels, for their colours.
  f <- if (is.factor(v)) v else sorted_factor(v)
  if (anyNA(f)) f <- addNA(f, ifany = TRUE)

  list(f = f, values = NULL, numeric = FALSE, title = title)
}


# Colours and symbols of the points, and of the legend. Returns list(col,
# pch (the points'), pal (one colour per level), used (which levels have
# samples), legend, legend_col, legend_pch). The legend has the used levels
# only.
ord_plot_look <- function (g, col, pch) {

  # No groups: the user's col and pch, as plot() takes them.
  if (is.null(g$f) && is.null(g$values))
    return (list(
      col = if (is.null(col)) plot_fg() else col,
      pch = if (is.null(pch)) 1 else pch ))

  if (is.null(pch)) pch <- 16

  # A gradient for numeric groups, in 100 steps. Its legend shows a few
  # round values within the range.
  if (!is.null(g$values)) {
    v    <- g$values
    ramp <- if (is.null(col)) grDevices::hcl.colors(100, 'Viridis')
            else gradient_colors(col, 100L)
    if (!any(is.finite(v)))
      return (list(col = rep(PLOT_MUTED, length(v)), pch = pch, legend = NULL))
    rng  <- g$range %||% range(v[is.finite(v)])
    wide <- rng[2] > rng[1]
    step <- if (wide) (v - rng[1]) / (rng[2] - rng[1]) else v * 0 + 0.5
    pcol <- ramp[1 + round(99 * step)]
    pcol[is.na(pcol)] <- PLOT_MUTED
    at   <- rng[1]
    if (wide) {
      at <- pretty(rng, 4)
      at <- at[at >= rng[1] & at <= rng[2]]
      if (length(at) < 2) at <- rng
    }
    lcol <- ramp[1 + round(99 * (if (wide) (at - rng[1]) / (rng[2] - rng[1]) else 0.5))]
    return (list(
      col = pcol, pch = pch,
      legend = format(at, trim = TRUE), legend_col = lcol, legend_pch = pch[[1]] ))
  }

  lev <- levels(g$f)
  k   <- length(lev)
  pal <- if (is.null(col)) plot_palette(k)
         else if (!is.null(names(col)) && all(lev[!is.na(lev)] %in% names(col)))
           col[ifelse(is.na(lev), NA, lev)]
         else rep_len(col, k)
  pal[is.na(pal)] <- PLOT_MUTED
  pal <- unname(pal)

  used <- g$used %||% (tabulate(as.integer(g$f), k) > 0)
  lpch <- if (length(pch) == k) pch[used] else pch[[1]]
  list(
    col = pal[as.integer(g$f)], pch = if (length(pch) == k) pch[as.integer(g$f)] else pch,
    pal = pal, used = used, legend = ifelse(is.na(lev), 'NA', lev)[used],
    legend_col = pal[used], legend_pch = lpch )
}
