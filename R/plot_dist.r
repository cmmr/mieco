# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of a Distance Matrix
#'
#' `plot()` of a distance matrix draws [plot_heatmap()]: one row and one
#' column per sample (or feature), each cell coloured by the distance
#' between its row's and its column's, with the samples ordered as the
#' `clust` it was made with says. That is the plot of every distance matrix
#' from [beta_div()] or any of its metric functions (such as [bray()] or
#' [unweighted_unifrac()]), and of the associations of features from
#' [vlr()], [rho_p()], [phi_s()], [sparcc()], [spiec_easi_mb()] and
#' [spiec_easi_glasso()]. A network from [spiec_easi_mb()] or
#' [spiec_easi_glasso()] that kept its StARS path also has
#' [plot_curve()], the path of its instability.
#'
#' [plot_heatmap()] also draws a `dist` object or a square symmetric matrix
#' from anywhere, such as `stats::dist()`'s.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `groups`: Sorts the samples by group: the name of a column of `data`,
#'   or a vector with one value per sample (matched by name when both are
#'   named, as for [permanova()]). Factor, character or logical groups are
#'   drawn as blocks, in the order of a factor's levels, separated by white
#'   lines and labelled with the group; numeric ones sort the samples from
#'   smallest to largest.
#' * `data`: A data frame of sample metadata, with one row per sample, when
#'   `groups` names one of its columns. Samples with a missing group (`NA`)
#'   are drawn as a group of their own: see [mieco_missing].
#' * `colors`: The colour scale, from the smallest value to the largest:
#'   a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours.
#'   Defaults to [grDevices::hcl.colors()]'s `"YlOrRd"` palette, light for
#'   near and dark for far; or, for correlations such as [rho_p()] and
#'   [sparcc()] (at least from -1 to 1, with the diagonal at 1), and when
#'   some values are negative, its `"Blue-Red 3"` palette, symmetric about
#'   0.
#' * `key`: Whether to draw the colour key on the right. Default `TRUE`.
#' * `...`: Passed on to [graphics::image()], such as `main`, `sub`, or
#'   `useRaster`; and `caption`, which replaces the caption (the number of
#'   samples, and how they are sorted).
#'
#' [plot_curve()] draws the StARS path of a network from
#' [spiec_easi_mb()] or [spiec_easi_glasso()]: the instability at each
#' \eqn{\lambda} fitted (from the largest, at the left), with the cap
#' `max_instability` as a dashed line and the selected \eqn{\lambda}
#' marked. It takes only `...`.
#'
#' @details
#' **Order.** The samples are ordered by the `clust` argument of the
#' function that made `x`, kept in its `.mieco` attribute
#' (`attr(x, ".mieco")$clust`; see [mieco]):
#'
#' * Not set (`clust = NULL`, the default): the plot clusters them itself,
#'   by average linkage (UPGMA, [stats::hclust()]), so that similar samples
#'   sit together. `x` is not changed.
#' * `"none"` (`clust = FALSE`): their order in `x`, which is the input's.
#' * A clustering method: `x` is already in that order, which is kept.
#'
#' To plot a matrix in its own order, make it with `clust = FALSE`.
#'
#' **Title.** The matrix's title (see [mieco]), the metric's display name,
#' such as `"Bray-Curtis Dissimilarity"`; or else the `method` attribute
#' that [stats::dist()] sets; `"Distances"` without either, as after
#' arithmetic on `x`.
#' With `groups`, the samples are sorted by group, keeping that order within
#' each group.
#'
#' The rows run from the first sample at the top to the last at the bottom,
#' and the columns from left to right in the same order, so the matrix is
#' symmetric about the diagonal from the top left; only the rows are
#' labelled. With more rows than the figure's height can name legibly
#' (hundreds of features), they aren't named, as the caption says: plot
#' fewer, or a taller figure. The diagonal, which a `dist` object doesn't store, is left
#' blank.
#'
#' The heatmap has one cell per pair of samples, so it needs memory for an
#' \eqn{n \times n}{n x n} matrix: subset or summarize thousands of samples
#' first. Large heatmaps are drawn as raster images, where the device can.
#'
#' A distance matrix from mieco has the class `c("mieco", "dist")` (see
#' [mieco]): `"dist"` comes after `"mieco"`, so every function for `dist`
#' objects works on it as before.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name dist_plots
#' @examples
#'     dm <- bray(iris[, 1:4])
#'     plot(dm)
#'
#'     # Sorted by species: three blocks along the diagonal.
#'     plot(dm, 'Species', iris)
#'
#'     # In the input's order, not clustered.
#'     plot(bray(iris[, 1:4], clust = FALSE))
#'
#'     # Clustered by Ward's method when computed: the result is reordered.
#'     dm <- bray(iris[, 1:4], clust = 'ward.D2')
#'     attr(dm, 'order')[1:6]
#'     plot_heatmap(dm, 'Species', iris)
#'
#'     # Proportionality, with negative values.
#'     plot(rho_p(ex_counts + 1))
#'
#'     # A distance matrix from anywhere.
#'     plot_heatmap(dist(iris[1:20, 1:4]))
NULL


# Draws a distance matrix: plot_heatmap(), or for a spiec_easi_*() network
# that kept its StARS path, plot_curve() (the path).
plot_mieco_dist <- function (
    x, groups = NULL, data = NULL, colors = NULL, key = TRUE,
    type = c('heatmap', 'curve'), ... ) {

  type <- match.arg(type)
  args <- list(...)
  if (type == 'curve') {
    if (!'curve' %in% mieco_plots(x))
      stop_input(
        'plot_curve() cannot draw a result of ', get_mieco(x, 'fn'), '(), which has ',
        plot_fn_names(mieco_plots(x)), ': only a network from spiec_easi_mb() or ',
        'spiec_easi_glasso() that kept its StARS path has one.', arg = 'type' )
    spiec_easi_plot_stability(x, args)
    return (invisible(x))
  }
  if (!isTRUE(key) && !isFALSE(key))
    stop_input('`key` must be TRUE or FALSE.', arg = 'key')

  n <- attr(x, 'Size', exact = TRUE)
  if (length(n) != 1 || is.na(n) || n < 2)
    stop_input('`x` must have at least 2 samples to plot.', arg = 'x')

  labels <- attr(x, 'Labels', exact = TRUE)
  names_ <- if (is.null(labels)) as.character(seq_len(n)) else as.character(labels)


  #--------------------------------------------------
  # The order of the samples: as `clust` says (clustered here when it isn't
  # set), then by group.
  #--------------------------------------------------
  cl   <- dist_clust_of(x)
  base <- if (is.null(cl) && !anyNA(x)) dist_clust_order(x, 'average') else seq_len(n)
  how  <- dist_plot_order_name(if (is.null(cl) && !anyNA(x)) 'average' else cl)

  g      <- dist_plot_groups(x, n, labels, groups, data)
  ord    <- base
  blocks <- NULL
  if (!is.null(g$f)) {
    ord    <- base[order(as.integer(g$f)[base])]  # stable: keeps `base` within groups
    runs   <- rle(as.integer(g$f[ord]))
    lev    <- levels(g$f)
    blocks <- list(
      ends   = cumsum(runs$lengths),
      labels = ifelse(is.na(lev), 'NA', lev)[runs$values] )
    blocks$mids <- blocks$ends - (runs$lengths - 1) / 2
  }
  else if (!is.null(g$values)) {
    ord <- base[order(g$values[base])]
  }

  # A similarity over features (rho_p(), sparcc()) is drawn on a diverging
  # scale centred on 0, at least from -1 to 1, with its diagonal at 1.
  sim <- is_similarity(x)
  m <- as.matrix(x)[ord, ord, drop = FALSE]
  diag(m) <- if (sim) 1 else NA
  names_ <- names_[ord]


  #--------------------------------------------------
  # The colour scale.
  #--------------------------------------------------
  # beta_nti() and raup_crick_bray() are drawn on a diverging scale
  # centred on 0, with their thresholds marked on the key.
  asm <- assembly_dist_info(dist_metric_of(x))
  v   <- as.vector(x)
  v   <- v[is.finite(v)]
  neg <- sim || isTRUE(asm$diverging) || (length(v) > 0 && any(v < 0))
  top <- if (length(v)) max(abs(v)) else 0
  if (sim) top <- max(top, 1)
  if (!is.null(asm$lim))   top <- max(top, asm$lim)
  if (!is.null(asm$marks)) top <- max(top, abs(asm$marks))
  if (top == 0) top <- 1
  lim <- if (neg) c(-top, top) else c(0, top)
  pal <- if (neg) scale_colors(colors, 65L, 'diverging')
         else scale_colors(colors, 64L, 'sequential')
  brk <- seq(lim[[1]], lim[[2]], length.out = length(pal) + 1L)


  #--------------------------------------------------
  # Margins: sized by plot_frame() to the labels (the samples', or the
  # groups' on both axes), the title, the caption and the key.
  #--------------------------------------------------
  opar <- graphics::par('mai', 'mar')
  on.exit(graphics::par(opar))
  # Too many rows to name legibly (hundreds of features): no names, as
  # the caption says.
  named <- !is.null(blocks) || plot_rows_fit(n)
  ycat  <- if (!is.null(blocks)) list(at = n - blocks$mids + 1, labels = blocks$labels)
           else if (named) list(at = n - seq_len(n) + 1, labels = names_)
  if (!is.null(ycat)) ycat <- c(ycat, cex = 0.7, tick = FALSE)
  xcat <- if (!is.null(blocks)) list(at = blocks$mids, labels = blocks$labels, cex = 0.7, tick = FALSE)

  # image() draws its first row at the bottom: rows reversed, to put the
  # first sample at the top.
  z    <- t(m[rev(seq_len(n)), , drop = FALSE])
  rast <- n > 100 && identical(grDevices::dev.capabilities('rasterImage')$rasterImage, 'yes')
  what <- dist_plot_name(x)

  plot_do(
    graphics::image, c(list(seq_len(n), seq_len(n), z), args),
    list(
      col = pal, breaks = brk, xlab = '', ylab = '', xlim = c(0.5, n + 0.5),
      ylim = c(0.5, n + 0.5), xaxt = if (is.null(xcat)) 'n' else 's',
      yaxt = if (is.null(ycat)) 'n' else 's',
      useRaster = rast, main = what$title,
      caption = paste0(
        n, ' ', what$unit,
        if (!is.null(g$title)) paste0(', by ', g$title)
        else if (!is.null(groups)) ', by group',
        if (!is.null(how)) paste0(', ', how),
        if (!named) ', too many to name' ) ),
    xcat = xcat, ycat = ycat, right = if (key) 0.8 else 0, frame = TRUE )

  if (!is.null(blocks)) {
    cuts <- utils::head(blocks$ends, -1) + 0.5
    if (length(cuts))
      graphics::abline(v = cuts, h = n + 1 - cuts, col = 'white', lwd = 2)
  }
  graphics::box()

  # The key, with its title within the plot's height (the margin above
  # holds only the title and subtitle).
  if (key) {
    usr <- graphics::par('usr')
    h   <- (plot_line_h(0.75) + 0.08) * diff(usr[3:4]) / graphics::par('pin')[[2]]
    dist_plot_key(pal, brk, what$key, y = c(usr[[3]], usr[[4]] - h), marks = asm$marks)
  }

  invisible(x)
}



# The groups of the samples of `x`, for `groups` and `data` as draw_groups()
# takes them. When `clust` reordered `x`, metadata is in the input's order,
# so the groups are found for the samples in that order (by their labels, or
# by position for samples that had none) and then put in `x`'s.
dist_plot_groups <- function (x, n, labels, groups, data) {
  o <- attr(x, 'order', exact = TRUE)
  if (!is.numeric(o) || length(o) != n || anyDuplicated(o) || !all(o %in% seq_len(n)))
    return (draw_groups(n, labels, groups, data))
  input <- if (is.null(labels) || identical(as.character(labels), as.character(o))) NULL
           else labels[order(o)]
  g <- draw_groups(n, input, groups, data)
  if (!is.null(g$f))      g$f      <- g$f[o]
  if (!is.null(g$values)) g$values <- g$values[o]
  g
}


# How the samples were ordered, for the caption, from a `clust` value: NULL
# for their own order.
dist_plot_order_name <- function (clust) {
  if (is.null(clust) || identical(clust, 'none')) return (NULL)
  if (identical(clust, 'pcoa')) return ('ordered by PCoA axis 1')
  sprintf('clustered (%s linkage)', clust)
}


# The title, the unit (samples or features) and the colour key's title of a
# distance matrix: its title (the metric's display name), the rest from its
# `method` attribute (the metric's ID, as stats::dist() also sets it).
# Without either, "Distances".
dist_plot_name <- function (x) {
  m     <- dist_metric_of(x)
  title <- plot_title(x, if (nzchar(m)) m else 'Distances')
  features <- !is.null(feature_assoc_info(m))
  list(
    title = title,
    unit  = if (features) 'features' else if (identical(m, 'nmit')) 'subjects' else 'samples',
    key   = if (features) m else if (!is.null(assembly_dist_info(m))) assembly_dist_info(m)$key else 'Distance' )
}



# A vertical colour key in the right margin: one box per colour of `pal`
# between the `brk`s, labelled with round values. `x` and `y` (user
# coordinates, each a pair) place it; by default it spans the plot's height
# just right of it.
dist_plot_key <- function (pal, brk, title, x = NULL, y = NULL, marks = NULL) {

  usr <- graphics::par('usr')
  w   <- diff(usr[1:2])
  if (is.null(x)) x <- usr[[2]] + c(0.04, 0.08) * w
  if (is.null(y)) y <- usr[3:4]
  x0  <- x[[1]]
  x1  <- x[[2]]
  y0  <- y[[1]]
  y   <- y0 + (brk - brk[[1]]) / diff(range(brk)) * diff(y)
  k   <- length(pal)

  graphics::rect(x0, y[-(k + 1)], x1, y[-1], col = pal, border = NA, xpd = NA)
  graphics::rect(x0, y[[1]], x1, y[[k + 1]], xpd = NA)

  at <- pretty(range(brk), 5)
  at <- at[at >= min(brk) & at <= max(brk)]
  ya <- y0 + (at - brk[[1]]) / diff(range(brk)) * (y[[k + 1]] - y0)
  graphics::segments(x1, ya, x1 + 0.01 * w, ya, xpd = NA)
  graphics::text(x1 + 0.015 * w, ya, format(at, trim = TRUE), adj = c(0, 0.5), cex = 0.7, xpd = NA)
  # (The title starts at the key's left edge, clear of the plot.)
  graphics::text(x0, y[[k + 1]], title, adj = c(0, -0.6), cex = 0.75, xpd = NA)

  # Thresholds: lines across the key.
  marks <- marks[marks >= min(brk) & marks <= max(brk)]
  if (length(marks)) {
    ym <- y0 + (marks - brk[[1]]) / diff(range(brk)) * (y[[k + 1]] - y0)
    graphics::segments(x0, ym, x1, ym, lwd = 2, xpd = NA)
  }

  invisible()
}
