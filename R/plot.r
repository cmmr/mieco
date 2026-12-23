# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Helpers shared by mieco's plot() methods (plot_ord.r, plot_tests.r and
# plot_tables.r). The methods only draw what a result already holds: their
# titles, labels and legends come from its columns and attributes, and they
# compute no new statistics. They use only the 'graphics' and 'grDevices'
# packages, and only functions that R 3.6.0 already had.



# Calls `fun` with `args` (a list, usually list(...) from the user), and with
# each of `defaults` that `args` doesn't name. So the user's main =, xlab =,
# col =, ... replace mieco's defaults, as with any base plot().
#
# A default `main` that is too wide for the plot is wrapped onto more lines.
# The subtitle `sub` goes under the title, and a `caption` (in `args` or
# `defaults`; never passed to `fun`) under the plot: see plot_heads_h().
#
# With `xcat` or `ycat` (category axes: list(at, labels, cex, font); see
# plot_frame()), or `frame = TRUE`, the figure's margins are sized to the
# titles and labels first (plot_frame()), `fun` draws without them, and
# plot_annotate() adds them: no label is dropped or cut off. `right` keeps
# that many inches at the right (a legend), and `bottom` that many at the
# bottom, under everything else (both with a frame only). Returns what
# `fun` returns.
plot_do <- function (fun, args, defaults, xcat = NULL, ycat = NULL,
                     frame = !is.null(xcat) || !is.null(ycat), right = 0, bottom = 0,
                     legend = NULL) {
  given <- names(args)
  if (is.null(given)) given <- character(0)

  # A panel of a split result's figure (R/plot_panels.r): margins sized to
  # its text, and one legend for all the panels.
  if (plot_in_panel()) frame <- TRUE
  legend <- panel_legend(legend)

  # The legend (plot_legend_spec()), outside the plot region: room for it
  # in the frame, or in the margins until the caller returns.
  if (!is.null(legend) && frame) {
    if (legend$side == 'right') right  <- right + legend$w
    else                        bottom <- bottom + legend$h
  }

  if (!frame) {
    hd  <- plot_heads_room(args, defaults)
    all <- hd$all
    tt  <- hd$tt
    # After the titles' room: the legend's, below the caption.
    plot_legend_reserve(legend, parent.frame())
    val <- do.call(fun, all)
    plot_title_left(tt, all)
    plot_legend_outside(legend)
    return (val)
  }

  all <- c(args, defaults[setdiff(names(defaults), given)])
  txt <- function (nm) if (nm %in% names(all)) all[[nm]]
  fr  <- plot_frame(
    main = txt('main'), sub = txt('sub'), xlab = txt('xlab'), ylab = txt('ylab'),
    caption = txt('caption'),
    args = all, xlim = plot_lim(all, 'x'), ylim = plot_lim(all, 'y'),
    xcat = xcat, ycat = ycat, right = right, bottom_extra = bottom,
    log = if (is.character(all$log)) all$log else '' )
  val <- do.call(fun, plot_frame_args(all, fr))
  plot_annotate(fr)
  plot_legend_outside(legend)
  invisible(val)
}


# For plot_do() without a frame: the call's arguments `all` (the user's
# `args`, then `defaults`), with the title and subtitle left blank and no
# caption, and those three in `tt`, for plot_title_left() to draw from the
# plot's left edge after `fun` (which would centre them); the top and
# bottom margins grown to hold them. The same again changes nothing, so a
# plot can size its own margins first (plot_tree()'s key).
plot_heads_room <- function (args, defaults) {
  given <- names(args)
  if (is.null(given)) given <- character(0)
  if (!'main' %in% given && !is.null(defaults$main))
    defaults$main <- plot_fit_title(defaults$main)
  all <- c(args, defaults[setdiff(names(defaults), given)])
  tt  <- all[intersect(c('main', 'sub', 'caption'), names(all))]
  tt  <- tt[vapply(tt, plot_has_text, TRUE)]
  all[intersect(names(tt), c('main', 'sub'))] <- ''
  all$caption <- NULL
  list(all = all, tt = plot_title_room(tt, all))
}


# The range of axis `xy` ('x' or 'y') of a call's arguments `all`: its
# `xlim` or `ylim`, else the range of its first (x) or second (y) unnamed
# argument when that is numeric, else NULL. Only for sizing tick labels.
plot_lim <- function (all, xy) {
  lim <- all[[paste0(xy, 'lim')]]
  if (is.numeric(lim)) return (lim)
  pos <- all[if (is.null(names(all))) seq_along(all) else !nzchar(names(all))]
  v   <- if (xy == 'x') pos[1] else pos[2]
  if (xy == 'y' && length(pos) == 1L) v <- pos[1]
  v <- if (length(v)) v[[1]]
  if (is.numeric(v) && any(is.finite(v))) range(v, finite = TRUE)
}


# `main`, wrapped at spaces to fit the width from the current figure's plot
# region's left edge to the figure's right edge: the fewest lines, as even
# as they can be (plot_fit_text()).
plot_fit_title <- function (main) {
  if (!is.character(main) || length(main) != 1 || is.na(main)) return (main)
  avail <- tryCatch(plot_title_w(), error = function (e) NA_real_)
  if (!isTRUE(avail > 0)) return (main)  # nocov: plot_title_w() is at least 0.1 inch; NA only if the device fails
  tryCatch(
    plot_fit_text(main, avail, graphics::par('cex.main'), graphics::par('font.main')),
    error = function (e) main )
}


# `args` without the elements named `drop`.
plot_drop <- function (args, drop) {
  args[setdiff(names(args), drop)]
}


# Whether the user's arguments `args` (list(...)) leave the x axis to be
# drawn: neither `axes = FALSE` nor `xaxt = "n"`.
plot_x_axis <- function (args) {
  !isFALSE(args[['axes']]) && !identical(args[['xaxt']], 'n')
}


# The user's arguments for graphics::dotchart(), which takes the points'
# colours as `color`: a `col` is given as `color`, and `sub` is left out (for
# graphics::title()).
plot_dot_args <- function (args) {
  if ('col' %in% names(args) && !'color' %in% names(args))
    args[['color']] <- args[['col']]
  args[setdiff(names(args), c('col', 'sub'))]
}


# The user's value for argument `nm` from `args` (list(...)), else `default`.
plot_arg <- function (args, nm, default) {
  if (nm %in% names(args)) args[[nm]] else default
}


# A number for a title or label: `digits` significant digits, as
# print_mieco_test() shows them.
plot_num <- function (v, digits = 3L) {
  if (length(v) == 0 || is.na(v[[1]])) return ('NA')
  trimws(formatC(v[[1]], digits = digits, format = 'g'))
}


# A p-value for a title or label, as print_mieco_test() shows it.
plot_p <- function (p, digits = 3L) {
  if (length(p) == 0 || is.na(p[[1]])) return ('NA')
  trimws(format.pval(p[[1]], digits = digits))
}


# `s` with its first letter in upper case: for a caption made of notes.
plot_capitalise <- function (s) {
  if (!plot_has_text(s)) return (s)
  paste0(toupper(substr(s, 1, 1)), substring(s, 2))
}


# "1 Sample" or "49 Samples": `n` and `word`, made plural unless n is 1.
plot_count_of <- function (n, word) {
  paste0(n, ' ', word, if (n != 1) 's')
}


# " by site" when `groups` names a column of `data`, else "": for titles
# such as "Composition of 49 Samples by site".
plot_by <- function (groups, data) {
  if (is.character(groups) && length(groups) == 1 && !is.na(groups) &&
      !is.null(data) && groups %in% colnames(data))
    paste(' by', groups)
  else ''
}


# "Spearman" from "spearman".
plot_cap <- function (s) {
  paste0(toupper(substring(s, 1L, 1L)), substring(s, 2L))
}


# The colors of `k` groups, safe for color vision deficiencies: the
# Okabe-Ito palette (Okabe & Ito 2008, as grDevices::palette.colors() of
# R >= 4.0 has it), yellow and black last, for up to 8 groups. No palette
# of more colors is distinguishable to everyone: for 9 or more,
# hcl.colors()'s "Dark 3", even hues at one lightness (R >= 3.6.0).
PLOT_OKABE_ITO <- c('#E69F00', '#56B4E9', '#009E73', '#0072B2', '#D55E00', '#CC79A7', '#F0E442', '#000000')
plot_palette <- function (k) {
  if (k <= length(PLOT_OKABE_ITO)) return (PLOT_OKABE_ITO[seq_len(k)])
  grDevices::hcl.colors(k, 'Dark 3')
}


# Colour of the marks that stand out (observed statistics, rejected
# features, constraint arrows), and of those that don't.
PLOT_HIGHLIGHT <- 'firebrick'
PLOT_MUTED     <- 'grey50'


# Checks `legend` (plot_legend_side()): where the legend goes, outside the
# plot region. (Was a position inside it; see plot_legend_side().)
plot_legend_pos <- function (legend) plot_legend_side(legend)


# The x axis of a curve against depth (or coverage): `x_max`, the axis's
# upper limit in x's own units (NULL: the largest x), and `x_scale`,
# "linear", "log" (a log axis; x of 0 or less is left out) or "sqrt" (a
# square-root axis, labelled in x's units), both checked. Returns
# list(x, within, defaults, axis): `x` as drawn (square roots for "sqrt",
# NA where a log axis can't show it), `within` the values at most `x_max`
# (for the y range), the arguments of graphics::plot.default() that set
# the axis, and a function that draws a square-root axis after the plot.
plot_curve_x <- function (x, x_max, x_scale, fn) {
  x_scale <- plot_choice(x_scale, c('linear', 'log', 'sqrt'), 'x_scale')
  x_max   <- check_limits(x_max, 'x_max', fn, null_ok = TRUE)
  ok <- is.finite(x) & (x_scale != 'log' | x > 0)
  if (!any(ok)) stop_input('`x` has no values to draw on this axis.', arg = 'x_scale')
  lo <- min(x[ok])
  hi <- if (is.null(x_max)) max(x[ok]) else x_max
  if (is.null(x_max) && hi <= lo && panel_is_one()) hi <- lo + 1  # one point: the other panels' curves give the axis
  if (hi <= lo)
    stop_input('`x_max` must be above the smallest x value drawn (', format(lo), ').', arg = 'x_max')
  f  <- if (x_scale == 'sqrt') sqrt else identity
  xx <- ifelse(ok, f(pmax(x, 0)), NA_real_)
  list(
    x        = xx,
    within   = ok & x <= hi,
    defaults = c(list(xlim = f(c(lo, hi))), if (x_scale == 'log') list(log = 'x'),
                 if (x_scale == 'sqrt') list(xaxt = 'n')),
    at       = f,
    axis     = function () if (x_scale == 'sqrt') {
      t <- pretty(c(lo, hi))
      t <- t[t >= lo & t <= hi]
      graphics::axis(1, at = sqrt(t), labels = format(t, scientific = FALSE, trim = TRUE))
    } )
}

# A choice: exactly, else by a unique prefix, ignoring case.
plot_choice <- function (v, choices, arg) {
  if (is.character(v) && length(v) == 1L && !is.na(v) && nzchar(v)) {
    hit <- choices[tolower(choices) == tolower(v)]
    if (!length(hit)) hit <- choices[startsWith(choices, tolower(v))]
    if (length(hit) == 1L) return (hit)
  }
  stop_input('`', arg, '` must be one of ', paste0('"', choices, '"', collapse = ', '), '.', arg = arg)
}


# Checks a count of things to draw or label (`loadings`, `labels`, `n_taxa`,
# ...): a number >= 0, Inf, TRUE (all) or FALSE (none). Returns a number.
plot_count <- function (v, arg) {
  if (isTRUE(v))  return (Inf)
  if (isFALSE(v)) return (0)
  if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 0)
    stop_input('`', arg, '` must be a number of at least 0, Inf, TRUE or FALSE.', arg = arg)
  floor(v)
}


# Checks `axes`, which two of the `n` columns to plot. Returns them as
# integers.
plot_axes <- function (axes, n) {
  ok <- is.numeric(axes) && length(axes) == 2 && all(is.finite(axes)) &&
    all(axes == floor(axes)) && all(axes >= 1) && all(axes <= n) && axes[[1]] != axes[[2]]
  if (!ok)
    stop_input(sprintf('`axes` must be two different axis numbers from 1 to %d.', n), arg = 'axes')
  as.integer(axes)
}


# The factor that scales arrows `a` (a matrix with two columns: their tips)
# so that the longest reaches `frac` of the extent `ext` (two half-widths,
# measured from the origin) on each axis. As biplots do, only the arrows'
# directions and relative lengths are kept. `ext` may instead be a 2 x 2
# matrix of each axis's extents (rows) below and above the origin
# (columns; plot_arrow_ext()), for samples that lie more on one side.
plot_arrow_mul <- function (a, ext, frac = 0.8) {
  if (is.matrix(ext)) {
    top <- c(max(-a[, 1], 0), max(a[, 1], 0), max(-a[, 2], 0), max(a[, 2], 0))
    m   <- as.vector(t(ext)) / top
  }
  else {
    top <- c(max(abs(a[, 1])), max(abs(a[, 2])))
    m   <- ext / top
  }
  m   <- m[is.finite(m) & m > 0]
  if (length(m)) frac * min(m) else 1
}


# The extents of points `p` (two columns) below and above the origin on
# each axis, for plot_arrow_mul(): a side the points hardly reach counts as
# a third of the other.
plot_arrow_ext <- function (p) {
  t(vapply(1:2, function (j) {
    e <- c(max(-p[, j], 0, na.rm = TRUE), max(p[, j], 0, na.rm = TRUE))
    pmax(e, max(e) / 3)
  }, numeric(2)))
}


# Which arrows from (x0, y0) to (x1, y1) are long enough to draw: at least
# 1/100 inch on the device. graphics::arrows() skips those under 1/1000
# inch, with a warning.
plot_arrow_keep <- function (x0, y0, x1, y1) {
  dx <- graphics::grconvertX(x1, 'user', 'inches') - graphics::grconvertX(x0, 'user', 'inches')
  dy <- graphics::grconvertY(y1, 'user', 'inches') - graphics::grconvertY(y0, 'user', 'inches')
  len <- sqrt(dx ^ 2 + dy ^ 2)
  is.finite(len) & len >= 0.01
}


# Draws arrows from the origin to the rows of `a` (already scaled), with
# their row names at their tips (plot_place_labels(), clear of the labels
# whose boxes are `taken`). Arrows too short to draw are left out. Returns,
# invisibly, the boxes of the labels.
plot_arrows <- function (a, col, cex = 0.8, taken = NULL) {
  keep <- plot_arrow_keep(0, 0, a[, 1], a[, 2])
  a    <- a[keep, , drop = FALSE]
  if (nrow(a) == 0) return (invisible())
  graphics::arrows(0, 0, a[, 1], a[, 2], length = 0.08, col = col)
  pl <- plot_place_labels(a[, 1], a[, 2], rownames(a), cex, tips = TRUE, taken = taken)
  plot_draw_placed(pl, col)
  invisible(pl$boxes)
}


# Text with a thin halo in the background colour, so that labels stay
# readable over points of their own colour.
plot_label <- function (x, y, labels, col, pos = NULL, cex = 0.85, font = 1) {
  if (length(x) == 0) return (invisible())
  bg <- graphics::par('bg')
  if (identical(bg, 'transparent')) bg <- 'white'
  dx <- graphics::strwidth('x', cex = cex) * 0.15
  dy <- graphics::strheight('x', cex = cex) * 0.15
  for (a in seq(0, 2 * pi, length.out = 13)[-13])
    graphics::text(
      x + dx * cos(a), y + dy * sin(a), labels, col = bg, pos = pos,
      cex = cex, font = font, xpd = NA )
  graphics::text(x, y, labels, col = col, pos = pos, cex = cex, font = font, xpd = NA)
  invisible()
}


# Labels made to fit a plot region `room` inches wide, at `cex`: one wider
# than that is split at a space onto two lines, or else all are drawn
# smaller, down to `min_cex`, and what is still too wide is cut short with
# "...". Returns list(labels, cex).
plot_fit_names <- function (labels, room, cex, font = 1, min_cex = 0.6) {
  labels  <- as.character(labels)
  min_cex <- min(min_cex, cex)
  repeat {
    out <- labels
    for (i in which(plot_text_w(labels, cex, font) > room)) {
      two <- plot_split2(labels[[i]], cex, font)
      if (!is.null(two)) out[[i]] <- two
    }
    if (cex <= min_cex || all(plot_text_w(out, cex, font) <= room)) break
    cex <- max(min_cex, cex * 0.9)
  }
  for (i in which(plot_text_w(out, cex, font) > room))
    out[[i]] <- paste(plot_ellipsize(strsplit(out[[i]], '\n', fixed = TRUE)[[1]], room, cex, font), collapse = '\n')
  list(labels = out, cex = cex)
}


# Where the labels of the points (x, y) go, in the plot now open: inside the
# plot region, and each moved as little as it takes to clear the labels
# placed before it, and those whose boxes are `taken`. A label is above its
# point, else below, right or left, else further above or below; with
# `tips`, for arrows from the origin, beyond the arrow's tip first. Points
# are taken from the top down, tips in their order.
#
# Returns a list: `px`, `py` (the points), `x`, `y` (the labels' centres),
# all in user coordinates; `labels` and `cex` as they fit (plot_fit_names());
# `far`, which are more than a line of text from their point; `clear`, which
# overlap no other; and `boxes` (x0, x1, y0, y1 in inches).
plot_place_labels <- function (x, y, labels, cex = 0.85, font = 1, tips = FALSE, taken = NULL) {

  n   <- length(x)
  usr <- graphics::par('usr')
  # Inches, for distances that mean the same along both axes.
  inx <- function (v) graphics::grconvertX(v, 'user', 'inches')
  iny <- function (v) graphics::grconvertY(v, 'user', 'inches')
  rx  <- sort(inx(usr[1:2])) + c(0.03, -0.03)
  ry  <- sort(iny(usr[3:4])) + c(0.03, -0.03)
  ix  <- inx(x)
  iy  <- iny(y)
  fit <- plot_fit_names(labels, 0.55 * diff(rx), cex, font)
  cex <- fit$cex
  w   <- plot_text_w(fit$labels, cex, font) + 0.04
  h   <- plot_n_lines(fit$labels) * plot_line_h(cex) * 0.9 + 0.02
  gap <- 0.06
  cx  <- cy <- over <- numeric(n)
  far <- logical(n)
  placed <- if (is.null(taken)) matrix(numeric(0), 0, 4) else taken
  boxes  <- matrix(0, n, 4)
  hits <- function (b) {
    if (!nrow(placed)) return (0)
    ox <- pmax(0, pmin(b[[2]], placed[, 2]) - pmax(b[[1]], placed[, 1]))
    oy <- pmax(0, pmin(b[[4]], placed[, 4]) - pmax(b[[3]], placed[, 3]))
    sum(ox * oy)
  }
  # Inside `r`, as near `v` as a label of half-width `m` can be.
  inside <- function (v, r, m) if (2 * m >= diff(r)) mean(r) else min(max(v, r[[1]] + m), r[[2]] - m)

  for (i in if (tips) seq_len(n) else order(-iy)) {
    # (A point without a place has no label.)
    if (!is.finite(ix[[i]]) || !is.finite(iy[[i]])) { cx[[i]] <- cy[[i]] <- NA; next }
    up    <- h[[i]] / 2 + gap
    side  <- w[[i]] / 2 + gap
    steps <- rep(1:6, each = 2) * c(1, -1) * h[[i]]
    more  <- rbind(cbind(0, steps + c(up, -up)), cbind(side, steps), cbind(-side, steps))
    cand  <- rbind(
      c(0, up), c(0, -up), c(side, 0), c(-side, 0),
      more[order(rep(rep(1:6, each = 2), 3)), ] )   # the nearest first
    if (tips) {
      # Beyond the tip, the way it points, just clear of it.
      d    <- c(ix[[i]] - inx(0), iy[[i]] - iny(0))
      out  <- d * min(c(side, up) / pmax(abs(d), 1e-6))
      cand <- rbind(out, cand)
    }
    best <- NULL
    for (k in seq_len(nrow(cand))) {
      px <- inside(ix[[i]] + cand[k, 1], rx, w[[i]] / 2)
      py <- inside(iy[[i]] + cand[k, 2], ry, h[[i]] / 2)
      b  <- c(px - w[[i]] / 2, px + w[[i]] / 2, py - h[[i]] / 2, py + h[[i]] / 2)
      o  <- hits(b)
      # (Moved in from the edge, a label could cover its own point.)
      on <- ix[[i]] > b[[1]] && ix[[i]] < b[[2]] && iy[[i]] > b[[3]] && iy[[i]] < b[[4]]
      p  <- o + on * w[[i]] * h[[i]] / 2
      if (is.null(best) || p < best$p) best <- list(x = px, y = py, b = b, o = o, p = p)
      if (p == 0) break
    }
    cx[[i]]    <- best$x
    cy[[i]]    <- best$y
    # (From its box to the point, in inches.)
    off        <- pmax(best$b[c(1, 3)] - c(ix[[i]], iy[[i]]), c(ix[[i]], iy[[i]]) - best$b[c(2, 4)], 0)
    far[[i]]   <- sqrt(sum(off ^ 2)) > plot_line_h(cex)
    over[[i]]  <- best$o
    boxes[i, ] <- best$b
    placed     <- rbind(placed, best$b)
  }

  list(
    px = x, py = y,
    x = graphics::grconvertX(cx, 'inches', 'user'), y = graphics::grconvertY(cy, 'inches', 'user'),
    labels = fit$labels, cex = cex, font = font, far = far, clear = over == 0, boxes = boxes )
}


# The boxes (as plot_place_labels()'s) of plus signs at the points (x, y),
# for labels to clear.
plot_mark_boxes <- function (x, y, r = 0.06) {
  ix <- graphics::grconvertX(x, 'user', 'inches')
  iy <- graphics::grconvertY(y, 'user', 'inches')
  cbind(ix - r, ix + r, iy - r, iy + r)
}


# Draws labels placed by plot_place_labels(), as plot_label() does, with a
# thin line to a point whose label had to move far from it.
plot_draw_placed <- function (pl, col) {
  far <- pl$far
  if (any(far))
    graphics::segments(pl$px[far], pl$py[far], pl$x[far], pl$y[far], col = PLOT_MUTED, lwd = 0.7, xpd = NA)
  plot_label(pl$x, pl$y, pl$labels, col = rep_len(col, length(pl$x)), cex = pl$cex, font = pl$font)
}


# Labels for the points (x, y), placed and drawn so that they clear each
# other and those whose boxes are `taken`. Returns, invisibly, the labels'
# centres and boxes, as plot_place_labels() does.
plot_spread_labels <- function (x, y, labels, col, cex = 0.85, font = 1, taken = NULL) {
  if (length(x) == 0) return (invisible(NULL))
  pl <- plot_place_labels(x, y, labels, cex, font, taken = taken)
  plot_draw_placed(pl, col)
  invisible(pl[c('x', 'y', 'boxes')])
}


# Where, in an outer margin's coordinates (mtext(outer = TRUE, at =)), the
# current panel's plot region starts: for a title over panels side by
# side, to start at the first panel's left edge as every plot's own title
# does.
plot_outer_left <- function () {
  graphics::grconvertX(graphics::par('usr')[[1]], 'user', 'nic')
}


# Checks `legend`: where a plot draws its legend, outside the plot region,
# as every mieco plot does: "right", "bottom", or NULL, FALSE or NA for
# none. Returns the side, or NULL. The keywords of graphics::legend() that
# placed a legend inside the plot before are still taken, for code written
# then: those of the bottom ("bottom", "bottomleft", "bottomright") put it
# below, the others on the right.
PLOT_LEGEND_INSIDE <- c('bottomright', 'bottomleft', 'left', 'topleft', 'top', 'topright', 'center')
plot_legend_side <- function (legend) {
  if (is.null(legend) || isFALSE(legend) || identical(legend, NA)) return (NULL)
  if (!is.character(legend) || length(legend) != 1 || !legend %in% c('right', 'bottom', PLOT_LEGEND_INSIDE))
    stop_input('`legend` must be "right", "bottom", or NULL for none.', arg = 'legend')
  if (legend %in% c('right', 'bottom')) return (legend)
  if (startsWith(legend, 'bottom')) 'bottom' else 'right'
}


# For a figure of several panels (par(mfrow)): room for the legend `spec`
# in the outer margin, on its side, until the caller returns (`envir`);
# then plot_legend_outer_draw() draws it there.
plot_legend_outer_reserve <- function (spec, envir = parent.frame()) {
  if (is.null(spec)) return (invisible())
  old <- graphics::par('omi')
  omi <- old
  if (spec$side == 'right') omi[[4]] <- omi[[4]] + spec$w + 0.1
  else                      omi[[1]] <- omi[[1]] + spec$h
  graphics::par(omi = omi)
  do.call(base::on.exit, list(bquote(graphics::par(omi = .(old))), TRUE, FALSE), envir = envir)
  invisible()
}

plot_legend_outer_draw <- function (spec) {
  if (is.null(spec)) return (invisible())
  din <- graphics::par('din')
  omi <- graphics::par('omi')
  op  <- graphics::par(fig = c(0, 1, 0, 1), omi = c(0, 0, 0, 0), mai = c(0, 0, 0, 0), new = TRUE)
  on.exit(graphics::par(op))
  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = 'i', yaxs = 'i')
  if (spec$side == 'right') {
    x <- 1 - (spec$w + 0.05) / din[[1]]; y <- 1 - omi[[3]] / din[[2]]; xj <- 0; yj <- 1
  }
  else {
    x <- 0.5; y <- 0.05 / din[[2]]; xj <- 0.5; yj <- 0
  }
  do.call(graphics::legend, c(
    list(x, y, legend = spec$labels), spec$keys,
    list(title = spec$title, ncol = spec$ncol, cex = spec$cex, bty = 'n',
         xjust = xj, yjust = yj, xpd = NA) ))
  invisible()
}


# A legend to draw outside the plot region (plot_do(legend =), or
# plot_legend_reserve() and plot_legend_outside()): its layout
# (plot_legend_layout()) and its keys, as graphics::legend() takes them:
# points (`pch`, `col`, `pt.bg`, `pt.cex`), lines (`lty`, `lwd`) or boxes
# (`fill`). NULL for no legend (`side` NULL, or no labels).
plot_legend_spec <- function (
    side, labels, col = NULL, pch = NULL, lty = NULL, lwd = NULL, fill = NULL,
    title = NULL, ..., cex = 0.8) {
  if (is.null(side) || !length(labels)) return (NULL)
  lines <- !is.null(lty) && any(!is.na(lty) & lty != 0)
  lay <- plot_legend_layout(side, labels, title, cex, key = if (lines) 4 else 3)
  keys <- list(col = col, pch = pch, lty = lty, lwd = lwd, fill = fill, ...)
  keys <- keys[!vapply(keys, is.null, logical(1))]
  if (!is.null(fill)) keys$border <- if (is.null(keys$border)) NA else keys$border
  lay$keys <- keys
  lay
}


# Room for the legend `spec` (plot_legend_spec()) in the margins of the
# next plot, for a plot drawn without plot_do()'s frame: the right or
# bottom margin grown by its size. The margins are put back when the
# function that called this one returns (`envir`).
plot_legend_reserve <- function (spec, envir = parent.frame()) {
  if (is.null(spec)) return (invisible())
  old <- graphics::par('mai')
  mai <- old
  if (spec$side == 'right') mai[[4]] <- max(mai[[4]], spec$w + 0.1)
  else                      mai[[1]] <- mai[[1]] + spec$h
  graphics::par(mai = plot_squash_mai(mai))
  do.call(base::on.exit, list(bquote(graphics::par(mai = .(old))), TRUE, FALSE), envir = envir)
  invisible()
}


# The layout of a legend of points (no box) outside the plot region, on
# `side` ("right" or "bottom"), in inches, for the current figure (whose
# other margins are taken to be about `mai`, as plot_frame() makes them):
# list(side, w, h, ncol, cex, labels, title). On the right
# it is top-aligned with the plot, in as many columns as its height needs;
# below, under everything else, in as many columns as the plot's width
# holds. A legend too wide for the right (more than 45% of the figure, as
# with long names) goes below instead, so that the plot keeps its room.
# NULL for no legend.
plot_legend_layout <- function (side, labels, title = NULL, cex = 0.8, mai = c(1, 0.8, 0.8, 0.2), key = 3) {
  if (is.null(side) || !length(labels)) return (NULL)
  asked <- side
  labels <- as.character(labels)
  fin   <- graphics::par('fin')
  cw    <- graphics::par('cin')[[1]] * cex             # a character's width
  rh    <- graphics::par('cin')[[2]] * cex             # a row's height
  colw  <- max(plot_text_w(labels, cex), 0) + key * cw # key, gap, text, gap
  tw    <- if (plot_has_text(title)) plot_text_w(title, cex) + cw else 0
  th    <- if (plot_has_text(title)) rh else 0
  n     <- length(labels)
  if (side == 'right') {
    rows <- max(1L, floor((fin[[2]] - mai[[3]] - 0.1 - th) / rh))
    ncol <- ceiling(n / rows)
    w    <- max(ncol * colw, tw) + 0.15
    if (w > 0.45 * fin[[1]]) side <- 'bottom'
    else return (list(side = side, w = w, h = th + ceiling(n / ncol) * rh,
                      ncol = ncol, cex = cex, labels = labels, title = title, asked = asked))
  }
  pw   <- max(fin[[1]] - mai[[2]] - mai[[4]], 0.5)
  ncol <- max(1L, min(n, floor(pw / colw)))
  list(side = 'bottom', w = max(ncol * colw, tw), h = th + ceiling(n / ncol) * rh + 0.15,
       ncol = ncol, cex = cex, labels = labels, title = title, asked = asked)
}


# Draws a legend laid out by plot_legend_layout(), once the plot is drawn,
# outside the plot region: its keys (plot_legend_spec()), or else points
# `pch` in colours `col`, no lines.
plot_legend_outside <- function (lay, col = NULL, pch = NULL) {
  if (is.null(lay)) return (invisible())
  keys <- if (!is.null(lay$keys)) lay$keys else list(col = col, pch = pch)
  rg <- plot_region()
  if (lay$side == 'right') {
    x <- plot_fx(rg[[2]] + 0.1); y <- plot_fy(rg[[4]]); xj <- 0; yj <- 1
  }
  else {
    x <- plot_fx((rg[[1]] + rg[[2]]) / 2); y <- plot_fy(0.05); xj <- 0.5; yj <- 0
  }
  do.call(graphics::legend, c(
    list(x, y, legend = lay$labels), keys,
    list(title = lay$title, ncol = lay$ncol, cex = lay$cex, bty = 'n',
         xjust = xj, yjust = yj, xpd = NA) ))
  invisible()
}
