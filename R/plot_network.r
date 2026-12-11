# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Plots of Association Networks
#'
#' `plot()` of an [assoc_network()] result draws [plot_network()], the
#' network on a circular layout. When the network has roles (it was made
#' with `clusters = "greedy"`), [plot_scatter()] is also available: the
#' Zi-Pi plot of the nodes' roles, each feature at its participation
#' coefficient and within-module degree z-score. `plot()` of an
#' [assoc_network_compare()] result draws [plot_network()] of the two
#' networks side by side, and of an [assoc_network_diff()] result
#' [plot_network()] of the significant differential associations.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_network()] or [plot_scatter()], after `x`:
#'
#' * `layout`: where to put the nodes: `NULL` (the default) for the
#'   circular layout described below, or a matrix with two columns (x and
#'   y) and one row per feature, with the features' names as row names.
#'   Not used by [plot_scatter()].
#' * `isolated`: whether to draw the features that have no edges. Default
#'   `FALSE`: the caption says how many were left out (all are drawn when
#'   there are no edges at all). Not used by [plot_scatter()].
#' * `curved`: whether to draw edges as curves bowed toward the centre,
#'   rather than straight lines. Default `FALSE`. Not used by
#'   [plot_scatter()].
#' * `labels`: whether to label the nodes with the features' names.
#'   Default `TRUE`.
#' * `legend`: where to put the legend, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: passed on to [graphics::plot()], such as `main` or `sub`.
#'
#' @details
#' **Layout.** The nodes go clockwise from 12 o'clock, grouped by cluster
#' (the largest clusters first) and, within a cluster, by decreasing
#' degree; features without edges come last. For [assoc_network_compare()]
#' both networks are drawn on `x`'s layout; for [assoc_network_diff()] the
#' features are in `x`'s input order.
#'
#' **Styling.** Nodes are coloured by cluster (grey for cluster 0) and sized by the first of the centralities that defined the hubs
#' (`hubs` in [assoc_network()]); hubs have a black border and a bold
#' label. Edges are red for positive and blue for negative associations
#' (from near the ends of [grDevices::hcl.colors()]'s "Blue-Red 3"
#' palette), with
#' widths proportional to \eqn{|r|}. For [assoc_network_diff()], an edge is
#' red when the association is larger in `x` and blue when it is larger in
#' `y`, and its width is proportional to \eqn{|z|}.
#'
#' **Roles** ([plot_scatter()]). Each feature with edges is a point at its
#' participation coefficient (Pi, on x) and within-module degree z-score
#' (Zi, on y), coloured by its role, with dashed lines at the network's
#' `role_cutoffs` dividing the four roles (Olesen et al. 2007), as in
#' MENAP's and ggClusterNet's Zi-Pi plots. Every feature that isn't a
#' peripheral is labelled. The title is the network's with " (Zi-Pi
#' roles)" added; the subtitle counts each role. A network made with
#' `clusters = 'none'` has no roles, and doesn't list this plot.
#'
#' The title is the result's (see [mieco]); the subtitle gives the number
#' of edges, and the caption the cutoff. The two panels of a comparison
#' are titled with the `groups` it was given (or "x" and "y"), under the
#' comparison's title.
#'
#' @return `x`, invisibly.
#'
#' @seealso [assoc_network()], [assoc_network_compare()],
#'   [assoc_network_diff()], [mieco_plots]
#'
#' @name network_plots
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:5] <- basis[, 2:5] + basis[, 1]
#'     counts <- matrix(rpois(1200, exp(basis + 4)), 60, 20,
#'                      dimnames = list(NULL, paste0('OTU', 1:20)))
#'     net <- assoc_network(sparcc(counts, n_draws = 10))
#'     plot(net)
#'     plot(net, curved = TRUE, isolated = TRUE)
#'     plot_scatter(net)
#'
NULL


# Draws an assoc_network() result (see ?network_plots): the network, or
# its Zi-Pi roles.
plot_mieco_network <- function (
    x, type = c('network', 'scatter'), layout = NULL, isolated = FALSE,
    curved = FALSE, labels = TRUE, legend = 'right', ... ) {

  type <- test_plot_type(type, c('network', 'scatter'))
  if (type == 'scatter')
    return (network_plot_roles(x, labels, legend, list(...)))

  args  <- list(...)
  nodes <- x$nodes
  edges <- x$edges
  legend <- plot_legend_pos(legend)

  pos <- network_plot_layout(
    layout, nodes$feature, nodes$cluster, nodes$degree,
    c(edges$from, edges$to), isolated )

  size_by <- attr(x, 'hubs', exact = TRUE)[1]
  if (is.null(size_by) || is.na(size_by)) size_by <- 'degree'
  sub <- sprintf('%d edge%s', nrow(edges), if (nrow(edges) == 1) '' else 's')
  cap <- plot_join_notes(c(
    sprintf('|r| >= %s', format(attr(x, 'threshold', exact = TRUE))),
    network_isolated_note(pos) ))

  network_plot_draw(
    pos, nodes, edges$from, edges$to,
    edge_col = network_sign_col(edges$sign),
    edge_lwd = 0.5 + 3 * abs(edges$association),
    size     = nodes[[size_by]],
    curved   = curved, labels = labels, args = args,
    main     = plot_title(x, 'Association Network'), sub = sub, caption = cap,
    legend   = if (nrow(edges) > 0) plot_legend_spec(
      legend, c('positive', 'negative'), col = network_sign_col(c(1L, -1L)), lty = 1, lwd = 2.5 ))

  invisible(x)
}



# Draws an assoc_network_compare() result: the two networks side by side.
plot_mieco_network_compare <- function (
    x, layout = NULL, isolated = FALSE, curved = FALSE, labels = TRUE,
    legend = 'right', ... ) {

  args   <- list(...)
  legend <- plot_legend_pos(legend)
  cl     <- x$clusters
  deg    <- x$nodes[x$nodes$centrality == 'degree', , drop = FALSE]
  deg_x  <- deg$x[match(cl$feature, deg$feature)]
  deg_y  <- deg$y[match(cl$feature, deg$feature)]

  pos <- network_plot_layout(
    layout, cl$feature, cl$cluster_x, deg_x,
    c(x$edges_x$from, x$edges_x$to, x$edges_y$from, x$edges_y$to), isolated )

  grp <- attr(x, 'groups', exact = TRUE)
  if (is.null(grp)) grp <- c('x', 'y')

  title <- plot_arg(args, 'main', plot_title(x, 'Comparison of Association Networks'))
  args  <- plot_drop(args, 'main')
  old <- graphics::par(mfrow = c(1L, 2L), oma = c(0, 0, 2.5, 0))
  on.exit(graphics::par(old))
  # The legend, outside both panels.
  leg <- plot_legend_spec(legend, c('positive', 'negative'), col = network_sign_col(c(1L, -1L)), lty = 1, lwd = 2.5)
  plot_legend_outer_reserve(leg, environment())

  sides <- list(
    list(e = x$edges_x, cl = cl$cluster_x, hub = cl$hub_x, deg = deg_x),
    list(e = x$edges_y, cl = cl$cluster_y, hub = cl$hub_y, deg = deg_y) )
  for (k in 1:2) {
    s     <- sides[[k]]
    nodes <- data.frame(feature = cl$feature, cluster = s$cl, hub = s$hub, stringsAsFactors = FALSE)
    network_plot_draw(
      pos, nodes, s$e$from, s$e$to,
      edge_col = network_sign_col(s$e$sign),
      edge_lwd = 0.5 + 3 * abs(s$e$association),
      size     = s$deg,
      curved   = curved, labels = labels, args = args,
      main     = grp[[k]],
      sub      = sprintf('%d edge%s', nrow(s$e), if (nrow(s$e) == 1) '' else 's'),
      caption  = if (k == 1L) network_isolated_note(pos) )
    if (k == 1L) x0 <- plot_outer_left()
  }
  graphics::mtext(title, side = 3, outer = TRUE, line = 0.5, font = 2, cex = 1.2, adj = 0, at = x0)
  plot_legend_outer_draw(leg)

  invisible(x)
}



# Draws an assoc_network_diff() result: its significant pairs as a network.
plot_mieco_network_diff <- function (
    x, layout = NULL, isolated = FALSE, curved = FALSE, labels = TRUE,
    legend = 'right', ... ) {

  args   <- list(...)
  legend <- plot_legend_pos(legend)
  df     <- as.data.frame(unclass(x), stringsAsFactors = FALSE)

  feats <- unique(c(df$feature1, df$feature2))
  e     <- df[df$reject %in% TRUE, , drop = FALSE]

  nodes <- data.frame(feature = feats, cluster = 0L, hub = FALSE, stringsAsFactors = FALSE)
  pos   <- network_plot_layout(layout, feats, NULL, NULL, c(e$feature1, e$feature2), isolated)

  larger <- ifelse(e$association_x > e$association_y, 1L, -1L)
  sub    <- sprintf('%d pair%s', nrow(e), if (nrow(e) == 1) '' else 's')
  cap    <- plot_join_notes(c(
    sprintf(
      'pairs with %s-adjusted p <= %s',
      attr(x, 'p_adjust', exact = TRUE), format(attr(x, 'alpha', exact = TRUE)) ),
    network_isolated_note(pos) ))

  network_plot_draw(
    pos, nodes, e$feature1, e$feature2,
    edge_col = network_sign_col(larger),
    edge_lwd = 0.5 + 0.5 * pmin(abs(e$z), 8),
    size     = NULL,
    curved   = curved, labels = labels, args = args,
    main     = plot_title(x, 'Differential Associations'), sub = sub, caption = cap,
    legend   = if (nrow(e) > 0) plot_legend_spec(
      legend, c('larger in x', 'larger in y'), col = network_sign_col(c(1L, -1L)), lty = 1, lwd = 2.5 ))

  invisible(x)
}



# The Zi-Pi plot of a network's roles.
network_plot_roles <- function (x, labels, legend, args) {

  nodes  <- x$nodes
  cut    <- attr(x, 'role_cutoffs', exact = TRUE)
  legend <- plot_legend_pos(legend)
  if (is.null(cut) || !network_has_roles(nodes))
    stop_input(
      'The network has no Zi-Pi roles: make it with assoc_network() and ',
      '`clusters = "greedy"`.' )

  nd   <- nodes[!is.na(nodes$role), , drop = FALSE]
  lev  <- levels(nodes$role)
  col  <- c(PLOT_MUTED, plot_palette(3L))[match(nd$role, lev)]
  tab  <- table(nodes$role)
  sub  <- paste(tab, gsub('_', ' ', names(tab)), collapse = ', ')
  ylim <- range(c(nd$within_module, cut[[1]], 0), finite = TRUE) + c(-0.3, 0.3)

  plot_do(graphics::plot, args, list(
    x = nd$participation, y = nd$within_module, pch = 21, bg = col,
    col = 'grey30', xlim = c(0, 1), ylim = ylim,
    xlab = 'Among-module connectivity (Pi)',
    ylab = 'Within-module connectivity (Zi)',
    main = paste(plot_title(x, 'Association Network'), '(Zi-Pi roles)'),
    sub  = sub ),
    legend = if (nrow(nd) > 0) plot_legend_spec(
      legend, gsub('_', ' ', lev), col = 'grey30', pt.bg = c(PLOT_MUTED, plot_palette(3L)), pch = 21 ))
  graphics::abline(v = cut[[2]], h = cut[[1]], lty = 2, col = 'grey40')

  # Quadrant labels, in the corners.
  usr <- graphics::par('usr')
  dx  <- 0.01 * diff(usr[1:2])
  dy  <- 0.04 * diff(usr[3:4])
  qx  <- c(usr[1] + dx, usr[2] - dx)
  qy  <- c(usr[3] + dy, usr[4] - dy)
  for (q in 1:4)
    graphics::text(
      qx[[2 - q %% 2]], qy[[(q + 1) %/% 2]],
      c('Peripherals', 'Connectors', 'Module hubs', 'Network hubs')[[q]],
      adj = c(1 - q %% 2, 0.5), col = 'grey40', cex = 0.8 )

  key <- nd$role != 'peripheral'
  if (isTRUE(labels) && any(key))
    plot_label(nd$participation[key], nd$within_module[key], nd$feature[key], col = 'black', pos = 3, cex = 0.75)

  invisible(x)
}



# Red for positive, blue for negative: from near the ends of "Blue-Red 3"
# (its very ends are almost black at the widths of thin edges).
network_sign_col <- function (sign) {
  pal <- grDevices::hcl.colors(11L, 'Blue-Red 3')
  ifelse(sign > 0, pal[[10]], pal[[2]])
}



# Node positions: a matrix (rows named by feature) for the features drawn.
# The circular layout orders clusters by size (largest first; ties by
# cluster id), nodes in a cluster by decreasing degree, then the features
# without edges (in input order).
network_plot_layout <- function (layout, features, cluster, degree, ends, isolated) {

  if (!isTRUE(isolated) && !isFALSE(isolated))
    stop_input('`isolated` must be TRUE or FALSE.', arg = 'isolated')

  linked <- features %in% ends
  keep   <- if (isolated || !any(linked)) rep(TRUE, length(features)) else linked

  if (!is.null(layout)) {
    if (!is.matrix(layout) || !is.numeric(layout) || ncol(layout) != 2L ||
        is.null(rownames(layout)) || !all(features[keep] %in% rownames(layout)))
      stop_input(
        '`layout` must be a numeric matrix with two columns and the ',
        'features\' names as row names.', arg = 'layout' )
    pos <- layout[features[keep], , drop = FALSE]
    attr(pos, 'n_isolated') <- sum(!keep)
    return (pos)
  }

  n <- length(features)
  if (is.null(cluster)) cluster <- integer(n)
  if (is.null(degree))  degree  <- numeric(n)
  cl   <- ifelse(linked, cluster, NA_integer_)
  size <- table(cl)
  csz  <- ifelse(is.na(cl), 0L, as.integer(size[as.character(cl)]))
  ord  <- order(!linked, -csz, cl, -degree, seq_len(n))
  ord  <- ord[keep[ord]]

  k   <- length(ord)
  ang <- pi / 2 - 2 * pi * (seq_len(k) - 1) / max(k, 1L)
  pos <- cbind(x = cos(ang), y = sin(ang))
  rownames(pos) <- features[ord]
  attr(pos, 'n_isolated') <- sum(!keep)
  pos
}


# The caption's note of the features left out for having no edges, or
# NULL.
network_isolated_note <- function (pos) {
  k <- attr(pos, 'n_isolated', exact = TRUE)
  if (!isTRUE(k > 0)) return (NULL)
  sprintf('%d %s without edges not shown', k, if (k == 1) 'feature' else 'features')
}



# Draws nodes and edges. `nodes` has feature, cluster, hub; edges are given
# by their ends' names.
network_plot_draw <- function (
    pos, nodes, from, to, edge_col, edge_lwd, size, curved, labels, args, main, sub,
    caption = NULL, legend = NULL ) {

  plot_do(graphics::plot, plot_drop(args, c('col')), list(
    x = 0, y = 0, type = 'n', asp = 1, axes = FALSE, xlab = '', ylab = '',
    xlim = range(c(pos[, 1], -1.15, 1.15)), ylim = range(c(pos[, 2], -1.15, 1.15)),
    main = main, sub = sub, caption = caption ), legend = legend)

  drawn <- from %in% rownames(pos) & to %in% rownames(pos)
  from  <- from[drawn]; to <- to[drawn]
  edge_col <- edge_col[drawn]; edge_lwd <- edge_lwd[drawn]

  # Thinner edges first, so strong ones are on top.
  for (e in order(edge_lwd)) {
    p0 <- pos[from[[e]], ]
    p1 <- pos[to[[e]], ]
    if (isTRUE(curved)) {
      mid <- (p0 + p1) / 4
      graphics::xspline(
        c(p0[1], mid[1], p1[1]), c(p0[2], mid[2], p1[2]),
        shape = c(0, 1, 0), open = TRUE, border = edge_col[[e]], lwd = edge_lwd[[e]] )
    }
    else {
      graphics::segments(p0[1], p0[2], p1[1], p1[2], col = edge_col[[e]], lwd = edge_lwd[[e]])
    }
  }

  i   <- match(rownames(pos), nodes$feature)
  cl  <- nodes$cluster[i]
  k   <- max(c(0L, cl), na.rm = TRUE)
  pal <- plot_palette(k)
  bg  <- ifelse(cl > 0L, pal[pmax(cl, 1L)], 'grey80')
  hub <- nodes$hub[i] %in% TRUE

  cex <- if (is.null(size)) rep(1.6, length(i)) else {
    v <- size[i]
    r <- max(v, na.rm = TRUE)
    if (!is.finite(r) || r <= 0) rep(1.2, length(i)) else 1 + 1.6 * v / r
  }

  graphics::points(
    pos[, 1], pos[, 2], pch = 21, bg = bg, cex = cex,
    col = ifelse(hub, 'black', 'grey40'), lwd = ifelse(hub, 2.5, 1) )

  # Labels just outside each node, away from the centre of the layout.
  if (isTRUE(labels) && nrow(pos) > 0) {
    ctr <- colMeans(pos)
    ang <- atan2(pos[, 2] - ctr[2], pos[, 1] - ctr[1])
    off <- graphics::strheight('M', cex = 0.75) * (0.6 + cex / 2.5)
    for (v in seq_len(nrow(pos)))
      graphics::text(
        pos[v, 1] + off[v] * cos(ang[v]), pos[v, 2] + off[v] * sin(ang[v]),
        rownames(pos)[v], cex = 0.75, font = if (hub[v]) 2 else 1, xpd = NA,
        adj = c((1 - cos(ang[v])) / 2, (1 - sin(ang[v])) / 2) )
  }
  invisible()
}
