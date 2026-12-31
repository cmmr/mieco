# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/plot_overlays.r, for the tests alone: README.md, here.
#
# No reference code was read. The normal-theory regions are textbook
# (Hotelling 1931; Friendly, Monette & Fox 2013). The data ellipse's radius
# and divisor, vegan's sd/se forms and weights, the multivariate-t
# iteration behind ggplot2's stat_ellipse(type = "t") (MASS::cov.trob()),
# and the spanning-ellipse iteration behind vegan's kind = "ehull"
# (cluster::ellipsoidhull(), Titterington 1976) were settled from those
# functions' documentation and outputs only.


# The kinds of `ellipses`, in the order the docs list them.
PLOT_ELLIPSE_KINDS <- c('confidence', 'prediction', 'data', 'data_t', 'sd', 'se', 'ehull')


# Checks `ellipses` (a kind, or its unique prefix) and `conf_level`.
# Returns the canonical kind, or 'none'.
plot_ellipses_arg <- function (ellipses, conf_level, kinds = PLOT_ELLIPSE_KINDS) {

  all <- c('none', kinds)
  msg <- paste0(
    '`ellipses` must be ', paste0('"', all[-length(all)], '"', collapse = ', '),
    ' or "', all[[length(all)]], '".' )
  if (!is.character(ellipses) || length(ellipses) != 1L || is.na(ellipses) || !nzchar(ellipses))
    stop_input(msg, arg = 'ellipses')

  kind <- if (ellipses %in% all) ellipses else {
    hit <- all[startsWith(all, ellipses)]
    if (length(hit) > 1L)
      stop_input(sprintf(
        '`ellipses = "%s"` is ambiguous: it could be %s.', ellipses,
        paste0('"', hit, '"', collapse = ' or ') ), arg = 'ellipses')
    if (length(hit) == 0L) stop_input(msg, arg = 'ellipses')
    hit
  }

  if (is.null(conf_level)) {
    if (!kind %in% c('none', 'sd', 'se', 'ehull'))
      stop_input(
        '`conf_level = NULL` (one standard deviation or error) is for ',
        '`ellipses = "sd"` or `"se"`.', arg = 'conf_level' )
  }
  else if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
           !(conf_level > 0 && conf_level < 1)) {
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')
  }

  kind
}


# Checks `hulls`: TRUE or FALSE.
plot_hulls_arg <- function (hulls) {
  if (!isTRUE(hulls) && !isFALSE(hulls))
    stop_input('`hulls` must be TRUE or FALSE.', arg = 'hulls')
  hulls
}


# Checks `spiders`: FALSE, TRUE (centroids), "centroid" or "median" (or a
# prefix). Returns NULL, 'centroid' or 'median'.
plot_spiders_arg <- function (spiders) {
  if (isFALSE(spiders)) return (NULL)
  if (isTRUE(spiders))  return ('centroid')
  if (is.character(spiders) && length(spiders) == 1L && !is.na(spiders) && nzchar(spiders)) {
    i <- pmatch(spiders, c('centroid', 'median'))
    if (!is.na(i)) return (c('centroid', 'median')[[i]])
  }
  stop_input('`spiders` must be TRUE, FALSE, "centroid" or "median".', arg = 'spiders')
}


# Checks `fill`: FALSE (0), TRUE (0.25), or an opacity from 0 to 1.
# Returns the opacity.
plot_fill_arg <- function (fill) {
  if (isFALSE(fill)) return (0)
  if (isTRUE(fill))  return (0.25)
  if (!is.numeric(fill) || length(fill) != 1L || is.na(fill) || fill < 0 || fill > 1)
    stop_input('`fill` must be TRUE, FALSE, or an opacity from 0 to 1.', arg = 'fill')
  as.double(fill)
}

# The kinds of `ellipses`, in the order the docs list them.
PLOT_ELLIPSE_KINDS <- c('confidence', 'prediction', 'data', 'data_t', 'sd', 'se', 'ehull')


# Checks `ellipses` (a kind, or its unique prefix) and `conf_level`.
# Returns the canonical kind, or 'none'.
plot_ellipses_arg <- function (ellipses, conf_level, kinds = PLOT_ELLIPSE_KINDS) {

  all <- c('none', kinds)
  msg <- paste0(
    '`ellipses` must be ', paste0('"', all[-length(all)], '"', collapse = ', '),
    ' or "', all[[length(all)]], '".' )
  if (!is.character(ellipses) || length(ellipses) != 1L || is.na(ellipses) || !nzchar(ellipses))
    stop_input(msg, arg = 'ellipses')

  kind <- if (ellipses %in% all) ellipses else {
    hit <- all[startsWith(all, ellipses)]
    if (length(hit) > 1L)
      stop_input(sprintf(
        '`ellipses = "%s"` is ambiguous: it could be %s.', ellipses,
        paste0('"', hit, '"', collapse = ' or ') ), arg = 'ellipses')
    if (length(hit) == 0L) stop_input(msg, arg = 'ellipses')
    hit
  }

  if (is.null(conf_level)) {
    if (!kind %in% c('none', 'sd', 'se', 'ehull'))
      stop_input(
        '`conf_level = NULL` (one standard deviation or error) is for ',
        '`ellipses = "sd"` or `"se"`.', arg = 'conf_level' )
  }
  else if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
           !(conf_level > 0 && conf_level < 1)) {
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')
  }

  kind
}


# Checks `hulls`: TRUE or FALSE.
plot_hulls_arg <- function (hulls) {
  if (!isTRUE(hulls) && !isFALSE(hulls))
    stop_input('`hulls` must be TRUE or FALSE.', arg = 'hulls')
  hulls
}


# Checks `spiders`: FALSE, TRUE (centroids), "centroid" or "median" (or a
# prefix). Returns NULL, 'centroid' or 'median'.
plot_spiders_arg <- function (spiders) {
  if (isFALSE(spiders)) return (NULL)
  if (isTRUE(spiders))  return ('centroid')
  if (is.character(spiders) && length(spiders) == 1L && !is.na(spiders) && nzchar(spiders)) {
    i <- pmatch(spiders, c('centroid', 'median'))
    if (!is.na(i)) return (c('centroid', 'median')[[i]])
  }
  stop_input('`spiders` must be TRUE, FALSE, "centroid" or "median".', arg = 'spiders')
}


# Checks `fill`: FALSE (0), TRUE (0.25), or an opacity from 0 to 1.
# Returns the opacity.
plot_fill_arg <- function (fill) {
  if (isFALSE(fill)) return (0)
  if (isTRUE(fill))  return (0.25)
  if (!is.numeric(fill) || length(fill) != 1L || is.na(fill) || fill < 0 || fill > 1)
    stop_input('`fill` must be TRUE, FALSE, or an opacity from 0 to 1.', arg = 'fill')
  as.double(fill)
}


#--------------------------------------------------
# The regions, hulls and centres: the core's
# (src/core/overlays.c, whose comments say how each
# is found). `Z`: points, m x p with p 1 or 2; `w`:
# their weights, or NULL.
#--------------------------------------------------
core_overlay <- function (.what, .z = NULL, ...)
  .Call(C_mieco_call, '.overlay', list(what = .what, z = if (!is.null(.z)) unname(.z) * 1, ...), cpu_limits())


# The `kind` ellipse of the points `Z` (m x 2): list(xy = 200 points (200 x 2),
# center, cov, r2), the curve (z - center)' cov^-1 (z - center) = r2. NULL for
# fewer than 3 points or a singular covariance.
plot_ellipse <- function (Z, kind, conf_level, w = NULL)
  core_overlay('region', Z, kind = kind, conf_level = conf_level, w = w)


# The one-axis form, of the values `z`: list(range = c(low, high), center, var,
# r2), or NULL for fewer than 2 values or none apart. 'ehull' gives the range.
plot_interval <- function (z, kind, conf_level, w = NULL)
  core_overlay('region', matrix(z, ncol = 1L), kind = kind, conf_level = conf_level, w = w)


# The convex hull of the points `Z` (m x 2), as its vertices in order; the
# segment between the two points furthest apart when it has no area (two points,
# or collinear ones); NULL for one point.
plot_hull <- function (Z) {
  i <- core_overlay('hull', Z)
  if (length(i)) Z[i, , drop = FALSE]
}


# The centre that the spiders of the points `Z` (m x p) join: their
# (weighted) mean, or their (weighted) spatial median, which minimizes the
# sum of (weighted) Euclidean distances to them (on one axis, the ordinary
# or weighted median). NULL for one point, which draws no spider.
plot_spider_center <- function (Z, how, w = NULL) {
  ctr <- core_overlay('center', Z, median = as.integer(how == 'median'), w = w)
  if (!is.null(ctr)) stats::setNames(ctr, colnames(Z))
}


# The overlays of the points `Z` (n x p, p = 1 or 2) in the groups `g`
# (draw_groups()'s list) coloured by `look` (ord_plot_look()'s), with the
# user's `col`: one per group with samples (the NA group has none), or one
# for all the samples ("all") without groups; none for numeric groups (with
# a warning). `w` are the samples' weights, or NULL. With `na_group`, the NA
# group (named "NA") gets overlays too, as in plot_ternary(); `what` names
# the points in the warning. Returns a list with
# one element per group, list(col, idx, ellipse, hull, center), and the
# attribute `none`, the groups too small for an ellipse.
plot_overlays <- function (
    Z, g, look, col, kind, conf_level, hulls, spiders, w = NULL,
    na_group = FALSE, what = 'points' ) {

  out <- list()
  attr(out, 'none') <- character(0)
  if (kind == 'none' && !hulls && is.null(spiders)) return (out)

  if (!is.null(g$values)) {
    warning(
      'Numeric `groups` are drawn as a gradient, so no ',
      plot_overlay_names(kind, hulls, spiders), ' are drawn. ',
      'Give factor(groups) for one per value.', call. = FALSE )
    return (out)
  }

  if (is.null(g$f)) {
    sets <- list(all = seq_len(nrow(Z)))
    cols <- list(all = if (is.null(col) || length(col) != 1L) plot_fg() else col)
  }
  else {
    lev  <- levels(g$f)
    sets <- lapply(seq_along(lev), function (k) which(as.integer(g$f) == k))
    names(sets) <- ifelse(is.na(lev), 'NA', lev)
    keep <- lengths(sets) > 0 & (na_group | !is.na(lev))
    sets <- sets[keep]
    cols <- as.list(look$pal[keep])
    names(cols) <- names(sets)
  }

  none <- character(0)
  one  <- ncol(Z) == 1L
  for (nm in names(sets)) {
    i  <- sets[[nm]]
    Zi <- Z[i, , drop = FALSE]
    wi <- if (is.null(w)) NULL else w[i]
    e  <- NULL
    if (kind != 'none') {
      e <- if (one) plot_interval(Zi[, 1], kind, conf_level, wi)
           else     plot_ellipse(Zi, kind, conf_level, wi)
      if (is.null(e)) none <- c(none, nm)
    }
    out[[nm]] <- list(
      col     = cols[[nm]],
      idx     = i,
      ellipse = e,
      hull    = if (hulls) { if (one) { if (length(i) > 1L) range(Zi) } else plot_hull(Zi) },
      center  = if (!is.null(spiders)) plot_spider_center(Zi, spiders, wi) )
  }

  if (length(none))
    warning(
      sprintf(
        'No %s for %s with fewer than %d samples or %s: %s.',
        if (one) 'interval' else 'ellipse',
        if (length(none) == 1L) '1 group' else paste(length(none), 'groups'),
        if (one) 2L else 3L,
        if (one) 'no spread' else paste('collinear', what),
        name_list(none) ),
      call. = FALSE )
  attr(out, 'none') <- none
  out
}


# "ellipses, hulls or spiders", for messages.
plot_overlay_names <- function (kind, hulls, spiders) {
  nms <- c(if (kind != 'none') 'ellipses', if (hulls) 'hulls', if (!is.null(spiders)) 'spiders')
  if (length(nms) == 1L) nms else
    paste(paste(nms[-length(nms)], collapse = ', '), 'or', nms[[length(nms)]])
}


# The caption's notes for the overlays: "95% confidence ellipses", "1-sd
# ellipses", "convex hulls", "spiders to medians", ... `word` is
# "ellipses", "regions" (plot_ternary()) or "intervals" (one axis).
plot_overlay_caption <- function (kind, conf_level, hulls, spiders, weighted = FALSE, word = 'ellipses') {
  pct <- if (!is.null(conf_level)) plot_pct(conf_level)
  e <- switch(
    kind,
    none       = NULL,
    confidence = ,
    prediction = ,
    data       = paste(pct, kind, word),
    data_t     = paste(pct, 'robust data', word),
    sd         = ,
    se         = if (is.null(conf_level)) paste0('1-', kind, ' ', word) else paste(pct, kind, word),
    ehull      = paste('enclosing', word) )
  c(
    e,
    if (hulls) 'convex hulls',
    if (!is.null(spiders)) paste0('spiders to ', spiders, 's'),
    if (weighted) 'weighted by sample totals' )
}


# Those of a multivariate t distribution with `nu` degrees of freedom (as
# MASS::cov.trob()), and of the spanning ellipse (as cluster::ellipsoidhull()).
plot_trob      <- function (Z, nu = 5, tol = 0.01, maxit = 25L) core_overlay('trob', Z, nu = nu, tol = tol, maxit = as.integer(maxit))


plot_ehull_fit <- function (Z, tol = 0.01, maxit = 5000L)       core_overlay('ehull', Z, tol = tol, maxit = as.integer(maxit))


# The squared Mahalanobis radius of a `kind` region for m points in p
# dimensions, at `conf_level` (NULL: one standard deviation or error), with
# `sw2` = sum(w^2) of the normalized weights (1 / m unweighted), which 'se'
# uses: the covariance of the (weighted) mean is S * sw2.
plot_ellipse_r2 <- function (m, kind, conf_level, p = 2L, sw2 = 1 / m)
  core_overlay('radius2', m = as.integer(m), kind = kind, conf_level = conf_level, p = p, sw2 = sw2)
