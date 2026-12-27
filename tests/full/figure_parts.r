# What a plot shows, for the tests: read from the figure that the core lays out
# (plans/core_plots.md) on a page large enough for no text to be wrapped.

figure_of <- function (x, type = 'scatter', ..., w = 20, h = 14)
  asNamespace('mieco')$core_figure(x, type, list(...), list(width = w, height = h))
figure_marks <- function (fig, role = NULL, type = NULL) {
  m <- c(fig$marks, unlist(lapply(fig$panels, `[[`, 'marks'), recursive = FALSE))
  Filter(function (m) (is.null(role) || m$role %in% role) && (is.null(type) || m$type %in% type), m)
}
# Its text of a role ("title", "subtitle", "caption", "x-title", "y-title", "legend",
# ...), without the marks for what is below, above or slanted; NULL for none.
figure_text <- function (role, x, type = 'scatter', ...)
  unlist(lapply(figure_marks(figure_of(x, type, ...), role, 'text'), function (m) if (isTRUE(m$markup)) gsub('[_^]\\{([^}]*)\\}|\\*([^*]+)\\*', '\\1\\2', m$label) else m$label))

ord_subtitle    <- function (x) figure_text('subtitle', x)
ord_caption     <- function (x) figure_text('caption', x)
ord_axis_titles <- function (x) c(figure_text('x-title', x), figure_text('y-title', x))

# The samples' colours, by row, and the legend: its title and keys.
ord_look <- function (x, groups = NULL, data = NULL, ...) {
  f    <- figure_of(x, 'scatter', groups = groups, data = data, ...)
  keys <- figure_marks(f, 'legend', 'text')
  dots <- figure_marks(f, 'legend', 'points')
  name <- if (length(keys) > 1L) keys[[1L]]$label
  s    <- figure_marks(f, 'samples')[[1L]]
  n    <- figure_marks(f, 'centroids', 'text')
  list(col = rep_len(s$color, length(s$x)), pch = s$shape, title = name, legend = if (length(keys)) keys[[length(keys)]]$label,
       legend_col = if (length(dots)) dots[[1L]]$color, centroids = if (length(n)) n[[1L]]$label, centroids_col = if (length(n)) n[[1L]]$color)
}

# A biplot's parts, in the plot's coordinates: `rows`, the samples; `cols`, the
# features' arrows, rays or points (`style`), by name, which are `mult` times their
# loadings in this scaling; `row_mul`, what each axis of the stored scores is
# multiplied by; and `links`, the rows of `cols` that each joins and its length.
ord_scaled <- function (x, axes, scaling = NULL, n_load = 10, links = NULL, arrows = NULL) {
  f    <- figure_of(x, 'scatter', axes = axes, scaling = scaling, loadings = n_load, links = links, arrows = arrows)
  s    <- figure_marks(f, 'samples')[[1L]]
  rows <- cbind(s$x, s$y)
  xy   <- unclass(x)[, axes, drop = FALSE]
  dimnames(rows) <- dimnames(xy)
  rmul <- colSums(rows * xy) / colSums(xy ^ 2)
  met  <- attr(x, 'method'); eig <- attr(x, 'eig')[axes]
  form <- !is.null(scaling) && scaling %in% c(1, 'form', 'sites')
  cov  <- !is.null(scaling) && scaling %in% c(2, 'covariance', 'species')
  part <- function (type) { m <- figure_marks(f, 'features', type); if (length(m)) m[[1L]] }
  arr  <- part('segments'); dot <- part('points'); txt <- part('text')
  if (!is.null(dot)) arr <- NULL   # (Lines are from names to their points then.)
  cols <- NULL; mult <- 1; load <- NULL
  if (!is.null(arr) || !is.null(dot)) {
    cols <- if (is.null(arr)) cbind(dot$x, dot$y) else cbind(arr$x1, arr$y1)
    load <- if (is.null(arrows)) attr(x, 'loadings') else unclass(arrows)
    if (!is.null(load) && ncol(load) >= max(axes)) {
      load <- as.matrix(load[, axes, drop = FALSE])
      if (is.null(rownames(load))) rownames(load) <- seq_len(nrow(load))
      cmul <- if (met %in% c('rda', 'cca', 'ca') || !is.null(arrows)) 1 / rmul else if (cov) sqrt(eig) else c(1, 1)
      load <- sweep(load, 2, cmul, '*')
      size <- if (identical(scaling, 'contribution')) as.vector(load ^ 2 %*% eig) else rowSums(load ^ 2)
      # (A contribution biplot names only those above the average.)
      rownames(cols) <- if (length(txt$label) == nrow(cols)) txt$label else rownames(load)[order(size, decreasing = TRUE)][seq_len(nrow(cols))]
      at   <- load[rownames(cols), , drop = FALSE]
      mult <- sum(cols * at) / sum(at ^ 2)
    }
    else if (length(txt$label) == nrow(cols)) rownames(cols) <- txt$label
  }
  l  <- figure_marks(f, 'links', 'segments')
  lk <- if (length(l)) {
    l  <- l[[1L]]
    at <- function (x, y) vapply(seq_along(x), function (i) which.min((cols[, 1L] - x[[i]]) ^ 2 + (cols[, 2L] - y[[i]]) ^ 2), 0L)
    data.frame(from = unname(at(l$x, l$y)), to = unname(at(l$x1, l$y1)), length = sqrt((l$x1 - l$x) ^ 2 + (l$y1 - l$y) ^ 2))
  }
  list(rows = rows, cols = cols, mult = mult, row_mul = rmul, col_mul = 1 / rmul, links = lk, labels = txt$label,
       style = if (!is.null(arr$head)) 'arrows' else if (!is.null(arr)) 'rays' else 'points', col = if (length(cols)) rep_len(if (is.null(arr)) dot$color else arr$color, nrow(cols)),
       sub = ord_text(f, 'subtitle'), caption = ord_text(f, 'caption'))
}
ord_text <- function (f, role) { m <- figure_marks(f, role, 'text'); if (length(m)) m[[1L]]$label }

# A permutation test's subtitle, as print() has it.
test_subtitle <- function (x) figure_text('subtitle', x, mieco_plots(x)[[1L]])

# The subtitle of an alpha diversity test's plot.
alpha_says <- function (x, metric = NULL, type = NULL, ...) {
  if (is.null(type)) type <- mieco_plots(x)[[1L]]
  figure_text('subtitle', x, type, metric = metric, ...)
}

# The dot of a test's row in a split result's chart, and the range behind it: `fit` in
# place of the first level's of `like`.
split_point <- function (fit, id, like) {
  attr(like, 'fits')[[1L]] <- fit
  attr(like, 'method')     <- id
  f <- figure_of(like, 'dotchart', panels = 1)
  p <- figure_marks(f, type = 'points')
  r <- figure_marks(f, 'null', 'rect')
  list(value = if (length(p)) p[[1L]]$x, lo = if (length(r)) r[[1L]]$x, hi = if (length(r)) r[[1L]]$x1)
}

# The figure that the calls in `expr` draw, on a page of w by h inches.
drawn_figure <- function (expr, w = 20, h = 14) {
  env  <- asNamespace('mieco')$PLOT_CORE
  seen <- NULL
  env$seen <- function (...) seen <<- list(...)
  grDevices::pdf(NULL, w, h)
  on.exit({ env$seen <- NULL; grDevices::dev.off() })
  force(expr)
  do.call(asNamespace('mieco')$core_figure, c(unname(seen), list(list(width = w, height = h))))
}
drawn_text <- function (fig, role) unlist(lapply(figure_marks(fig, role, 'text'), `[[`, 'label'))
