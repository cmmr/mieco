# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Plots laid out by the C core and drawn with base graphics
# (plans/core_plots.md, which describes the figure's list). Not exported.
#
#   core_plot()       draws a result: the core lays it out for the current
#                     device, and core_replay() draws what it says.
#   core_figure()     only the layout: the figure, a list of panels and marks.
#   core_svg()        a figure as SVG, which the core writes itself.
#   core_file()       a figure as an SVG, PDF or PNG file, which the core writes too.
#   core_page()       what a call draws, as a figure laid out for a page of that
#                     size: no device of R's is open or opened. For files (R/cli_files.r).
#
# Three things are asked of R's graphics while the core works: the device's
# settings (core_device()), its size once the arguments have been checked, so
# that a mistake leaves no empty page (core_plot_open()), and the widths of text
# (core_plot_widths()). src/r_plot.c calls the last two.


# Whether the core draws plot `type` of `x`.
core_draws <- function (x, type) {
  if (is.null(PLOT_CORE$plots)) PLOT_CORE$plots <- .Call(C_mieco_call, '.plots', list(), 1L)
  for (k in mieco_kind(x)) if (type %in% PLOT_CORE$plots[[k]]) return (TRUE)
  FALSE
}

# The body of a drawing function whose every plot is the core's: its arguments are
# still what R's are matched and checked by (core_own_args()).
drawn_by_core <- function () stop('Internal error: the core draws this.', call. = FALSE)  # nocov

# What is kept between calls: the plots that the core has, by kind of result; and
# while one is drawn, the user's titles that are expressions (core_args()).
PLOT_CORE <- new.env(parent = emptyenv())
PLOT_CORE$plots <- NULL
PLOT_CORE$math  <- list()
PLOT_CORE$seen  <- NULL
PLOT_CORE$page  <- NULL   # list(width, height), and the figure drawn on it: core_page().
PLOT_CORE$r_colors <- NULL # TRUE: a page's colours have R's names (save_plot()), not CSS's.
PLOT_CORE$drawn <- NULL


core_plot <- function (x, type, args) {
  fig <- core_draw(x, type, args)
  # (Some give back more than the result: where a tree's nodes are.)
  invisible(if (is.null(fig$value)) x else fig$value)
}

# The same, giving the figure.
core_draw <- function (x, type, args) {
  core_check_args(type, args)
  # (A test's: tests/full/plot_marks.r.)
  if (is.function(PLOT_CORE$seen)) PLOT_CORE$seen(x, type, args)
  if (!is.null(PLOT_CORE$page)) {
    on.exit(PLOT_CORE$math <- list())
    return (invisible(PLOT_CORE$drawn <- core_figure(x, type, args, PLOT_CORE$page)))
  }
  op  <- graphics::par(no.readonly = TRUE)
  own <- core_own_args(x, type)
  on.exit(PLOT_CORE$math <- list())
  fig <- core_figure(x, type, args)
  more <- core_extras(args, own)
  # (boxplot() took what it doesn't know without a word.)
  if (type == 'box' && !is_mieco(x, c('first_differences', 'first_distances'))) more <- more[names(more) %in% c(names(op), 'family')]
  if (isTRUE(fig$over)) {
    for (m in fig$panels[[1L]]$marks) core_mark(m, plot_fx, plot_fy, more)
    return (invisible(fig))
  }
  if (length(fig$panels) != 1L || length(fig$marks)) on.exit(graphics::par(op[c('mfrow', 'oma', 'mar', 'cex', 'mgp')]), add = TRUE)
  # (These put the margins back, whose left one was made for their names: as dotchart() does.)
  else if (is_mieco(x, c('composition', 'abundance')) || type %in% c('dotchart', 'heatmap', 'detection', 'groups') || (type == 'forest' && !is_mieco(x, c('alpha_test', 'alpha_gam', 'titan')))) on.exit(graphics::par(mai = op$mai), add = TRUE)
  core_replay(fig, more)
  # (The room of a legend beside a plot in the user's own margins isn't the next plot's.)
  # And margins that are as they were are in lines again, so that they follow a par(cex = ) or par(mfrow = ).
  p <- fig$panels[[1L]]
  if (length(fig$panels) == 1L && isTRUE(p$own_margins) &&
      (any(vapply(p$marks, function (m) m$role == 'legend', NA)) || isTRUE(all.equal(p$margins, op$mai))))
    graphics::par(mar = op$mar)
  invisible(fig)
}

# Kinds that only the drawing knows, of functions that draw without making a result, and
# the arguments of theirs that the core reads.
CORE_TREE_ARGS <- c('values', 'groups', 'data', 'layout', 'labels', 'node_labels', 'clade_labels', 'legend', 'col')
CORE_OWN_KINDS <- list(frequency = c('models', 'log', 'legend'), composition = 'legend', abundance = c('legend', 'key'), tree = CORE_TREE_ARGS,
                       ternary = 'legend', balances = 'legend')
core_object <- function (x, kind, ...) structure(x, ..., .mieco = list(kind = kind))

# The names of the arguments of the function that draws `x` in R: the core's too.
core_own_args <- function (x, type) {
  for (k in names(CORE_OWN_KINDS)) if (is_mieco(x, k)) return (CORE_OWN_KINDS[[k]])
  c(setdiff(names(formals(mieco_method('plot', x))), c('x', '...')), if (type == 'tree') CORE_TREE_ARGS, if (is_mieco(x, 'ord_surface')) c('labcex', 'method', 'vfont'))
}


# The figure of plot `type` of `x`. `device`: list(width, height) in inches (and
# any of core_device()'s settings) for a figure measured with the core's own
# widths, on no device; NULL for the current one.
core_figure <- function (x, type, args = list(), device = core_device()) {
  # (Those of `...` that the layout needs.)
  if (is.character(args[['xaxs']])) device$pad[[1L]] <- if (args$xaxs == 'i') 0 else 0.04
  if (is.character(args[['yaxs']])) device$pad[[2L]] <- if (args$yaxs == 'i') 0 else 0.04
  if (is.numeric(args[['lab']]) && length(args$lab) > 1L) device$lab <- args$lab
  .Call(C_mieco_call, '.plot', list(x = x, type = type, args = core_args(args, core_own_args(x, type)), device = device), cpu_limits())
}

core_svg <- function (figure) .Call(C_mieco_call, '.svg', list(figure = figure), cpu_limits())

# The bytes of a figure's file, `format` "svg", "pdf" or "png" (of `dpi` pixels to the inch),
# as list(bytes, lacks): `lacks` names the letters that the font of PDF and PNG lacks.
core_file <- function (figure, format, dpi = 150) {
  out <- .Call(C_mieco_call, '.figure_file', list(figure = figure, format = format, dpi = as.double(dpi)), cpu_limits())
  list(bytes = as.raw(out$bytes), lacks = out$lacks)
}

# The (last) figure that `draw()` draws, for a page of so many inches: laid out by the core's
# own widths of text, and with its names of colours (CSS's), as mieco's program in C does.
core_page <- function (width, height, draw) {
  old <- mget(c('page', 'drawn'), envir = PLOT_CORE)
  on.exit(for (nm in names(old)) assign(nm, old[[nm]], envir = PLOT_CORE))
  PLOT_CORE$page  <- list(width = as.double(width), height = as.double(height))
  PLOT_CORE$drawn <- NULL
  draw()
  PLOT_CORE$drawn
}

# The colour of what has none of its own.
plot_fg <- function () if (is.null(PLOT_CORE$page)) graphics::par('fg') else '#000000'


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
    # (No device is opened for a page: its background is white.)
    out[bg] <- if (is.null(PLOT_CORE$page)) core_hex(graphics::par('bg')) else '#FFFFFF'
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
core_args <- function (args, own = character()) {
  if (is.null(PLOT_CORE$page) || isTRUE(PLOT_CORE$r_colors)) for (nm in intersect(names(args), c('col', 'bg', 'border', 'col.main', 'col.sub', 'col.lab', 'col.axis')))
    if (!(nm == 'col' && is_gradient(args[[nm]])) && !is.null(args[[nm]])) args[[nm]] <- core_colors(args[[nm]])
  # (A title that is an expression is drawn as such: the core has its name.)
  for (nm in c('main', 'sub', 'caption', 'xlab', 'ylab')) if (is.language(args[[nm]])) {
    PLOT_CORE$math[[nm]] <- args[[nm]]
    args[[nm]] <- paste0('\001\002', nm)
  }
  args <- args[!names(args) %in% names(core_extras(args, own))]
  native_order(args)
}

# What plot.default() and boxplot() took and the core has nothing for, which would
# be lost without a word. (The core checks `type` and `log` itself.)
core_check_args <- function (type, args) {
  own <- names(args) %||% rep('', length(args))
  if (any(!nzchar(own)))
    stop_input('An argument of plot_', type, '() has no name, and it isn\'t one that goes by its place.', arg = '...')
  bad <- intersect(own, c('panel.first', 'panel.last', if (type %in% c('box', 'log_ratio')) CORE_BOX_ARGS else if (type %in% names(CORE_BAR_ARGS)) CORE_BAR_ARGS[[type]]))
  if (length(bad))
    stop_input(
      '`', bad[[1L]], '` is not an argument of plot_', type, '(). ',
      if (startsWith(bad[[1L]], 'panel.')) 'To draw over a plot, do so after it.'
      else if (type %in% c('null', 'histogram')) 'Its bins take `breaks`, `freq`, and `col`, `border` and the like.'
      else if (type %in% names(CORE_BAR_ARGS)) 'Its bars take `names.arg`, and `col`, `border` and the like.'
      else 'Its boxes take `boxwex`, and `col`, `border` and the like.', arg = bad[[1L]] )
}

# What boxplot() takes that the core's boxes don't.
CORE_BOX_ARGS <- c(
  'notch', 'varwidth', 'horizontal', 'width', 'staplewex', 'outwex', 'outline', 'range', 'pars', 'add', 'at', 'names', 'show.names', 'plot', 'boxfill',
  'boxlty', 'boxlwd', 'boxcol', 'medlty', 'medlwd', 'medcol', 'medpch', 'medcex', 'medbg', 'whisklty', 'whisklwd', 'whiskcol', 'staplelty', 'staplelwd', 'staplecol',
  'outlty', 'outlwd', 'outcol', 'outpch', 'outcex', 'outbg' )

# And what barplot() and hist() take that its bars and bins don't.
CORE_BAR_ARGS <- list(bar = c(
  'width', 'space', 'beside', 'density', 'angle', 'legend.text', 'args.legend', 'inside', 'offset', 'axis.lty', 'add', 'plot' ))
CORE_BAR_ARGS$partition <- CORE_BAR_ARGS$composition <- CORE_BAR_ARGS$bar
CORE_BAR_ARGS$null <- CORE_BAR_ARGS$histogram <- c('density', 'angle', 'labels', 'plot', 'add', 'right', 'include.lowest', 'nclass', 'warn.unused', 'fuzz')

# What the core doesn't know among them: settings of R's devices (`family`, `bty`,
# `mgp`, `tck`, ...), which the base functions that draw the marks are given, as
# plot.default() gave them its `...`.
CORE_PLOT_ARGS <- c(
  'axes', 'col', 'pch', 'type', 'border', 'boxwex', 'names.arg', 'cex.names', 'axisnames', 'breaks', 'freq', 'probability', 'panels', 'max_panels', 'shared_axes', 'log',
  'main', 'sub', 'caption', 'xlab', 'ylab', 'xlim', 'ylim', 'asp', 'cex', 'bg', 'lwd', 'lty', 'ann', 'xaxt', 'yaxt', 'frame.plot',
  'las', 'cex.main', 'cex.sub', 'cex.lab', 'cex.axis', 'font.main', 'font.sub', 'font.lab', 'font.axis',
  'col.main', 'col.sub', 'col.lab', 'col.axis', 'side', 'at', 'labels', 'tick', 'useRaster' )
core_extras <- function (args, own = character()) args[!names(args) %in% c(CORE_PLOT_ARGS, own)]


# The current device's settings. (Its size is asked for when it is needed.)
core_device <- function () {
  p <- graphics::par(c(
    'cin', 'cex', 'mex', 'mai', 'usr', 'mgp', 'tcl', 'las', 'lab', 'fg', 'bg', 'col', 'xaxs', 'yaxs',
    'cex.main', 'cex.sub', 'cex.lab', 'cex.axis', 'font.main', 'font.sub', 'font.lab', 'font.axis',
    'col.main', 'col.sub', 'col.lab', 'col.axis' ))
  for (nm in c('fg', 'bg', 'col', 'col.main', 'col.sub', 'col.lab', 'col.axis')) p[[nm]] <- core_colors(p[[nm]])
  if (identical(p$bg, '#FFFFFF00')) p$bg <- NA_character_
  # (par('mai') is what it was before a par(cex = ), until the next plot begins.)
  p$mai       <- graphics::par('mar') * p$cin[[2L]] * p$cex * p$mex
  p$pad       <- ifelse(c(p$xaxs, p$yaxs) == 'i', 0, 0.04)
  p$pointsize <- graphics::par('ps')
  p$ascii     <- !isTRUE(l10n_info()[['UTF-8']])
  p
}

# Begins the figure, or with `page` 1 a new page for all of it, and leaves it to be
# drawn in (or with 2 begins nothing: it is drawn over the plot that is there): its
# width, its height, and the heights of a capital letter and of a line, in inches.
# (par('csi') is right only after plot.new().)
core_plot_open <- function (page) {
  if (page == 1L) graphics::par(mfrow = c(1L, 1L), omi = numeric(4L), cex = 1)
  if (page != 2L) {
    graphics::par(mai = numeric(4L))
    graphics::plot.new()
    graphics::par(new = TRUE)
  }
  c(graphics::par(if (page == 1L) 'din' else 'fin'), c(graphics::strheight('M', units = 'inches', cex = 1), graphics::par('csi')) / graphics::par('cex'))
}

# (`size` counts par('cex') in, which strwidth() does too.)
core_plot_widths <- function (s, size, font) {
  out <- as.double(graphics::strwidth(s, units = 'inches', cex = size / graphics::par('cex'), font = font))
  for (i in which(startsWith(s, '\001')))
    out[[i]] <- graphics::strwidth(core_math(substring(s[[i]], 2L)), units = 'inches', cex = size / graphics::par('cex'), font = font)
  out
}

# Text with parts below, above or slanted, "-log_{10} (adjusted *p*)", as an
# expression of plotmath's; or the user's own expression, by its name.
core_math <- function (s) {
  if (startsWith(s, '\002')) return (PLOT_CORE$math[[substring(s, 2L)]])
  # (Two plain words are one string: "Cumulative adjusted" ~ R^2.)
  s <- strsplit(gsub('([[:alpha:]]{3,}( [[:alpha:]]{3,})+)', '"\\1"', s), '"', fixed = TRUE)[[1L]]
  i <- seq_along(s) %% 2L == 1L
  p <- gsub('_\\{([^}]*)\\}', '[\\1]', s[i])
  p <- gsub('\\^\\{([^}]*)\\}', '^\\1', p)
  p <- gsub('\\*([^*]+)\\*', 'italic(\\1)', p)
  p <- gsub('\u03b2', 'beta*', p, fixed = TRUE)
  s[i]  <- gsub(' ', ' ~ ', p, fixed = TRUE)
  s[!i] <- paste0('"', s[!i], '"')
  parse(text = paste(s, collapse = ''), keep.source = FALSE)
}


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
    has <- !any(vapply(p$marks, function (m) m$role == 'reason', NA))
    last[[p$name]] <- list(rect = rect, mai = p$margins, usr = graphics::par('usr'), ok = has)
  }
  # What panel_add() needs to draw over these panels.
  PANEL$last <- list(
    panels = last, page = graphics::par('din'), cex = fig$panels[[1L]]$text_size, dev = grDevices::dev.cur(), usr = graphics::par('usr') )
  invisible(fig)
}

# Inches from the current figure's bottom-left corner in the coordinates of its data.
plot_fx <- function (v) graphics::grconvertX(v / graphics::par('fin')[[1]], 'nfc', 'user')
plot_fy <- function (v) graphics::grconvertY(v / graphics::par('fin')[[2]], 'nfc', 'user')

core_replay_panel <- function (p, extras) {
  graphics::plot.new()
  do.call(graphics::plot.window, c(list(p$x_limits, p$y_limits, log = p$log, asp = p$aspect), extras, core_padding(p, extras)))
  for (m in p$marks) core_mark(m, plot_fx, plot_fy, extras)
  invisible()
}


# Whether an axis ends at its limits, where the core says so and the user doesn't.
core_padding <- function (p, extras) {
  f   <- function (v, log) if (grepl(log, p$log, fixed = TRUE)) log10(v) else v
  end <- function (w, l) isTRUE(all.equal(w, l, tolerance = 1e-9))
  out <- list(
    xaxs = if (end(f(p$window[1:2], 'x'), f(p$x_limits, 'x'))) 'i',
    yaxs = if (end(f(p$window[3:4], 'y'), f(p$y_limits, 'y'))) 'i' )
  # (Of one scale for both, one axis goes farther than its limits to fill the plot.)
  if (length(p$aspect) && !anyNA(p$aspect) && !all(vapply(out, is.null, NA))) out <- list(xaxs = 'i', yaxs = 'i')
  out[!vapply(out, is.null, NA) & !names(out) %in% names(extras)]
}


# `args` with `more` over those of the same names.
core_over <- function (args, more) c(args[!names(args) %in% names(more)], more[!duplicated(names(more), fromLast = TRUE)])

# The device's `mgp` for an axis whose labels are as far out as the mark says, where
# that isn't what the device has.
core_gap <- function (m) {
  gap <- m$gap / (graphics::par('csi') * graphics::par('mex'))
  if (!isTRUE(all.equal(gap, graphics::par('mgp')[[2L]], tolerance = 1e-6))) list(mgp = c(3, gap, 0))
}


# One mark. `fx`, `fy`: from its inches to the coordinates of the plot.
core_mark <- function (m, fx, fy, extras) {
  if (m$units == 'inches') {
    m$x <- fx(m$x)
    m$y <- fy(m$y)
    if (!is.null(m$x1)) { m$x1 <- fx(m$x1); m$y1 <- fy(m$y1) }
  }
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

    lines = graphics::lines(m$x, m$y, col = none(m$color), lwd = m$width, lty = m$dash %||% 'solid', lend = m$cap %||% graphics::par('lend'), xpd = xpd),

    polygon = graphics::polygon(m$x, m$y, col = none(m$fill), border = none(m$color), lwd = m$width, lty = m$dash %||% 'solid', xpd = xpd),

    rect = graphics::rect(m$x, m$y, m$x1, m$y1, col = none(m$fill), border = none(m$color), lwd = m$width, xpd = xpd),

    # (A picture where there are many cells of one size, and the device takes one.)
    image = {
      cell <- m$cells
      nx   <- length(m$x) - 1L; ny <- length(m$y) - 1L
      even <- function (v) isTRUE(all.equal(diff(v), rep(diff(range(v)) / (length(v) - 1), length(v) - 1), tolerance = 1e-6))
      if (length(cell) > 1e4 && is.null(m$border) && even(m$x) && even(m$y) && identical(grDevices::dev.capabilities('rasterImage')$rasterImage, 'yes'))
        graphics::rasterImage(t(matrix(none(m$colors)[cell], nx))[rev(seq_len(ny)), , drop = FALSE], m$x[[1L]], m$y[[1L]], m$x[[nx + 1L]], m$y[[ny + 1L]], interpolate = FALSE, xpd = xpd)
      else {
        at <- which(!is.na(cell)); i <- (at - 1L) %% nx + 1L; j <- (at - 1L) %/% nx + 1L
        graphics::rect(m$x[i], m$y[j], m$x[i + 1L], m$y[j + 1L], col = m$colors[cell[at]], border = none(m$border), lwd = m$width %||% 1, xpd = xpd)
      }
    },

    segments =
      if (is.null(m$head)) graphics::segments(m$x, m$y, m$x1, m$y1, col = m$color, lwd = m$width, lty = m$dash %||% 'solid', lend = m$cap %||% graphics::par('lend'), xpd = xpd)
      else graphics::arrows(m$x, m$y, m$x1, m$y1, length = m$head, angle = m$head_angle, code = m$ends, col = m$color,
                            lwd = m$width, lty = m$dash %||% 'solid', xpd = xpd),

    text = {
      if (isTRUE(m$markup)) m$label <- core_math(m$label)
      if (!is.null(m$halo)) {
        # (`halo_width`: one distance in inches; or two, as this device has them.)
        n <- if (length(m$halo_width) > 1L) 12L else 8L
        x <- graphics::grconvertX(m$x, 'user', 'inches')
        y <- graphics::grconvertY(m$y, 'user', 'inches')
        dx <- if (n == 12L) graphics::strwidth('x', units = 'inches', cex = m$size) * 0.15 else m$halo_width
        dy <- if (n == 12L) graphics::strheight('x', units = 'inches', cex = m$size) * 0.15 else m$halo_width
        for (a in if (n == 12L) seq(0, 2 * pi, length.out = 13)[-13] else seq(0, 2 * pi, length.out = 9)[-1])
          graphics::text(graphics::grconvertX(x + dx * cos(a), 'inches', 'user'), graphics::grconvertY(y + dy * sin(a), 'inches', 'user'), m$label,
                         adj = c(m$h, m$v), srt = m$angle, cex = m$size, font = m$font, col = m$halo, xpd = xpd)
      }
      if (length(m$angle) < 2L && length(m$h) < 2L && length(m$v) < 2L)
        graphics::text(m$x, m$y, m$label, adj = c(m$h, m$v), srt = m$angle, cex = m$size, font = m$font, col = m$color, xpd = xpd)
      else for (i in seq_along(m$label)) {   # (Each with an angle of its own: text() takes one.)
        of <- function (v) v[[(i - 1L) %% length(v) + 1L]]
        graphics::text(of(m$x), of(m$y), m$label[[i]], adj = c(of(m$h), of(m$v)), srt = of(m$angle), cex = of(m$size), font = of(m$font), col = of(m$color), xpd = xpd)
      }
    },

    axis = do.call(graphics::axis, core_over(
      # (A missing label is none; an empty one would keep others away.)
      list(m$side, at = m$at, labels = if (all(m$labels == '')) FALSE else ifelse(m$labels == '', NA, m$labels), las = if (m$perpendicular) 2 else 0, tick = !isTRUE(m$bare),
           cex.axis = m$size, font.axis = m$font, col.axis = m$color, col = extras$fg %||% m$line_color), c(core_gap(m), extras) )),

    frame = do.call(graphics::box, c(list(col = extras$fg %||% m$color, lwd = m$width), extras)) )
  invisible()
}
