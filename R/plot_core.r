# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Plots laid out by the C core and drawn with base graphics
# (plans/core_plots.md, which describes the figure's list). Not exported.
#
#   core_plot()       draws a result: the core lays it out for the current
#                     device, and core_replay() draws what it says.
#   core_figure()     only the layout: the figure, a list of panels and marks.
#   core_svg()        a figure as SVG, which the core writes itself.
#
# Three things are asked of R's graphics while the core works: the device's
# settings (core_device()), its size once the arguments have been checked, so
# that a mistake leaves no empty page (core_plot_open()), and the widths of text
# (core_plot_widths()). src/r_plot.c calls the last two.


# Whether the core draws plot `type` of `x` with the user's arguments `args`.
# Not when options(mieco.old_plots = TRUE) asks for the drawing code in R that
# it replaces, in a panel which that code draws, or for what plot.default()
# took through `...` and the core doesn't have: a logarithmic axis, a `type` other
# than points or none.
core_draws <- function (x, type, args) {
  type == 'scatter' && !isTRUE(getOption('mieco.old_plots')) && !plot_in_panel() &&
    is_mieco(x, c('ord', 'procrustes_test', 'coinertia')) && is.null(args[['log']]) &&
    (is.null(args[['type']]) || is.character(args$type) && length(args$type) == 1L && args$type %in% c('n', 'p', 'scatter'))
}


# The arguments that the function whose environment is `env` was given, but `x`:
# those of its `...` too. Those left out have the core's defaults, which are the
# same.
core_given <- function (env) {
  has <- setdiff(names(formals(sys.function(sys.parent()))), c('x', '...'))
  has <- has[!vapply(has, function (nm) eval(call('missing', as.name(nm)), env), NA)]
  c(mget(has, envir = env), eval(quote(list(...)), env))
}


core_plot <- function (x, type, args) {
  split <- is_mieco(x, 'split')
  op    <- graphics::par(no.readonly = TRUE)
  if (split) on.exit(graphics::par(op[c('mfrow', 'oma', 'mar', 'cex', 'mgp')]))
  core_replay(core_figure(x, type, args), core_extras(args))
  invisible(x)
}


# The figure of plot `type` of `x`. `device`: list(width, height) in inches (and
# any of core_device()'s settings) for a figure measured with the core's own
# widths, on no device; NULL for the current one.
core_figure <- function (x, type, args = list(), device = core_device()) {
  # (Those of `...` that the layout needs.)
  if (is.character(args[['xaxs']])) device$pad[[1L]] <- if (args$xaxs == 'i') 0 else 0.04
  if (is.character(args[['yaxs']])) device$pad[[2L]] <- if (args$yaxs == 'i') 0 else 0.04
  if (is.numeric(args[['lab']]) && length(args$lab) > 1L) device$lab <- args$lab
  .Call(C_mieco_call, '.plot', list(x = x, type = type, args = core_args(args), device = device), cpu_limits())
}

core_svg <- function (figure) .Call(C_mieco_call, '.svg', list(figure = figure), cpu_limits())


#------------------------------------------------------------------------------
# What the core is told.
#------------------------------------------------------------------------------

# Colours as "#RRGGBB" or "#RRGGBBAA": numbers are of palette(), and what is no
# colour stays as it is, for the core to refuse. Names are kept.
core_colors <- function (col) {
  nms <- names(col)
  if (is.factor(col)) col <- as.integer(col)
  if (is.logical(col)) col <- as.integer(col)
  if (is.numeric(col)) {
    bg <- !is.na(col) & col == 0
    out <- rep(NA_character_, length(col))
    if (any(ok <- !is.na(col) & !bg)) out[ok] <- core_hex(col[ok])
    out[bg] <- core_hex(graphics::par('bg'))
  }
  else {
    out <- as.character(col)
    for (v in unique(out[!is.na(out)])) out[out %in% v] <- tryCatch(core_hex(v), error = function (e) v)
  }
  names(out) <- nms
  out
}

core_hex <- function (col) {
  v   <- grDevices::col2rgb(col, alpha = TRUE)
  out <- grDevices::rgb(v[1L, ], v[2L, ], v[3L, ], v[4L, ], maxColorValue = 255)
  unname(ifelse(v[4L, ] == 255, substr(out, 1L, 7L), out))
}


# The user's arguments for the core: colours in one form, and values that only R
# can put in order with their order (native_order()).
core_args <- function (args) {
  for (nm in intersect(names(args), c('col', 'bg', 'col.main', 'col.sub', 'col.lab', 'col.axis')))
    if (!(nm == 'col' && is_gradient(args[[nm]])) && !is.null(args[[nm]])) args[[nm]] <- core_colors(args[[nm]])
  for (nm in c('main', 'sub', 'caption', 'xlab', 'ylab')) if (is.language(args[[nm]])) args[nm] <- list(NULL)
  native_order(args[!names(args) %in% names(core_extras(args))])
}

# What the core doesn't know among them: settings of R's devices (`family`, `bty`,
# `mgp`, `tck`, ...), which the base functions that draw the marks are given, as
# plot.default() gave them its `...`.
CORE_PLOT_ARGS <- c(
  'groups', 'data', 'axes', 'loadings', 'biplot', 'centroids', 'target', 'legend', 'col', 'pch', 'scaling', 'links',
  'numerator', 'denominator', 'ellipses', 'conf_level', 'hulls', 'spiders', 'fill', 'arrows', 'type',
  'panels', 'max_panels', 'shared_axes',
  'main', 'sub', 'caption', 'xlab', 'ylab', 'xlim', 'ylim', 'asp', 'cex', 'bg', 'lwd', 'ann', 'xaxt', 'yaxt', 'frame.plot',
  'las', 'cex.main', 'cex.sub', 'cex.lab', 'cex.axis', 'font.main', 'font.sub', 'font.lab', 'font.axis',
  'col.main', 'col.sub', 'col.lab', 'col.axis' )
core_extras <- function (args) args[!names(args) %in% c(CORE_PLOT_ARGS, 'panel.first', 'panel.last')]


# The current device's settings. (Its size is asked for when it is needed.)
core_device <- function () {
  p <- graphics::par(c(
    'cin', 'cex', 'mex', 'mgp', 'tcl', 'las', 'lab', 'fg', 'bg', 'xaxs', 'yaxs',
    'cex.main', 'cex.sub', 'cex.lab', 'cex.axis', 'font.main', 'font.sub', 'font.lab', 'font.axis',
    'col.main', 'col.sub', 'col.lab', 'col.axis' ))
  for (nm in c('fg', 'bg', 'col.main', 'col.sub', 'col.lab', 'col.axis')) p[[nm]] <- core_colors(p[[nm]])
  if (identical(p$bg, '#FFFFFF00')) p$bg <- NA_character_
  p$pad       <- ifelse(c(p$xaxs, p$yaxs) == 'i', 0, 0.04)
  p$pointsize <- graphics::par('ps')
  p$ascii     <- !isTRUE(l10n_info()[['UTF-8']])
  p
}

# Begins the figure, or with `page` a new page for all of it, and leaves it to be
# drawn in: its width, its height, and the heights of a capital letter and of a
# line, in inches. (par('csi') is right only after plot.new().)
core_plot_open <- function (page) {
  if (page) graphics::par(mfrow = c(1L, 1L), omi = numeric(4L), cex = 1)
  graphics::par(mai = numeric(4L))
  graphics::plot.new()
  graphics::par(new = TRUE)
  c(graphics::par(if (page) 'din' else 'fin'), c(graphics::strheight('M', units = 'inches', cex = 1), graphics::par('csi')) / graphics::par('cex'))
}

# (`size` counts par('cex') in, which strwidth() does too.)
core_plot_widths <- function (s, size, font)
  as.double(graphics::strwidth(s, units = 'inches', cex = size / graphics::par('cex'), font = font))


#------------------------------------------------------------------------------
# The replay. After it, the current plot is the last panel's, in the data's
# coordinates, so that base graphics can add to it.
#------------------------------------------------------------------------------
core_replay <- function (fig, extras = list()) {

  page <- c(fig$width, fig$height)
  many <- length(fig$panels) != 1L || length(fig$marks) || !identical(fig$panels[[1L]]$cell, c(0, 0, 1, 1))
  PANEL$last <- NULL
  if (!many) {
    p <- fig$panels[[1L]]
    graphics::par(mai = p$margins)
    core_replay_panel(p, extras)
    return (invisible(fig))
  }

  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = 'i', yaxs = 'i')
  for (m in fig$marks) core_mark(m, function (v) v / page[[1L]], function (v) v / page[[2L]], list())
  last <- list()
  for (p in fig$panels) {
    rect <- p$cell * page[c(1L, 2L, 1L, 2L)]
    panel_cell(rect, page, p$text_size)
    graphics::par(mai = p$margins)
    core_replay_panel(p, extras)
    has <- any(vapply(p$marks, function (m) m$role == 'samples', NA))
    last[[p$name]] <- list(rect = rect, mai = p$margins, usr = graphics::par('usr'), ok = has)
  }
  # What panel_add() needs to draw over these panels.
  PANEL$last <- list(
    panels = last, page = graphics::par('din'), cex = fig$panels[[1L]]$text_size, dev = grDevices::dev.cur(), usr = graphics::par('usr') )
  invisible(fig)
}

core_replay_panel <- function (p, extras) {
  graphics::plot.new()
  do.call(graphics::plot.window, c(list(p$x_limits, p$y_limits, asp = p$aspect), extras))
  for (m in p$marks) core_mark(m, plot_fx, plot_fy, extras)
  invisible()
}


# One mark. `fx`, `fy`: from its inches to the coordinates of the plot.
core_mark <- function (m, fx, fy, extras) {
  if (m$units == 'inches') { m$x <- fx(m$x); m$y <- fy(m$y) }
  none <- function (col) if (is.null(col)) NA else col
  xpd  <- if (m$clip) graphics::par('xpd') else NA
  switch(
    m$type,

    points = {
      shape <- m$shape
      if (any(shape >= 32L, na.rm = TRUE))
        shape <- if (all(shape >= 32L, na.rm = TRUE)) vapply(shape, function (k) if (is.na(k)) NA_character_ else intToUtf8(k), '') else ifelse(shape > 127L, -shape, shape)
      do.call(graphics::points, c(
        list(m$x, m$y, pch = shape, col = none(m$color), bg = none(m$fill), cex = m$size, lwd = m$width, xpd = xpd),
        if (m$role == 'samples') extras ))
    },

    lines = graphics::lines(m$x, m$y, col = none(m$color), lwd = m$width, lty = m$dash %||% 'solid', xpd = xpd),

    polygon = graphics::polygon(m$x, m$y, col = none(m$fill), border = none(m$color), lwd = m$width, lty = m$dash %||% 'solid', xpd = xpd),

    rect = graphics::rect(m$x, m$y, m$x1, m$y1, col = none(m$fill), border = none(m$color), lwd = m$width, xpd = xpd),

    segments =
      if (is.null(m$head)) graphics::segments(m$x, m$y, m$x1, m$y1, col = m$color, lwd = m$width, lty = m$dash %||% 'solid', xpd = xpd)
      else graphics::arrows(m$x, m$y, m$x1, m$y1, length = m$head, angle = m$head_angle, code = m$ends, col = m$color,
                            lwd = m$width, lty = m$dash %||% 'solid', xpd = xpd),

    text = {
      if (!is.null(m$halo)) {
        # (`halo_width`, as this device has it.)
        dx <- graphics::strwidth('x', cex = m$size) * 0.15
        dy <- graphics::strheight('x', cex = m$size) * 0.15
        for (a in seq(0, 2 * pi, length.out = 13)[-13])
          graphics::text(m$x + dx * cos(a), m$y + dy * sin(a), m$label, adj = c(m$h, m$v), srt = m$angle, cex = m$size, font = m$font, col = m$halo, xpd = xpd)
      }
      graphics::text(m$x, m$y, m$label, adj = c(m$h, m$v), srt = m$angle, cex = m$size, font = m$font, col = m$color, xpd = xpd)
    },

    axis = do.call(graphics::axis, c(
      # (A missing label is none; an empty one would keep others away.)
      list(m$side, at = m$at, labels = if (all(m$labels == '')) FALSE else ifelse(m$labels == '', NA, m$labels), las = if (m$perpendicular) 2 else 0,
           cex.axis = m$size, font.axis = m$font, col.axis = m$color, col = extras$fg %||% m$line_color), extras )),

    frame = do.call(graphics::box, c(list(col = extras$fg %||% m$color, lwd = m$width), extras)) )
  invisible()
}
