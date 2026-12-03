# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# The layout of a plot: margins sized to what is drawn in them, and
# category labels that are never dropped or overprinted.
#
# Base graphics leave both to the user. Its margins are fixed numbers of
# lines, so long titles are cut off, rotated labels run into the axis
# title, and panels in par(mfrow) lose their titles; and axis() leaves out
# any label that would touch its neighbour, with no warning. Here, every
# piece of text is measured (strwidth()) before the plot is drawn:
#
# * plot_fit_labels() chooses how category labels fit their slots: level,
#   wrapped onto two lines, at 45 degrees, at 90 degrees, and smaller only
#   when none of those fits.
# * plot_frame() opens the next figure (so par(mfrow) and layout() work
#   as usual), measures the title, subtitle, axis titles and tick labels at
#   that figure's size, and sets the margins to hold them.
# * plot_annotate() then draws the text where plot_frame() made room.
#
# All sizes are in inches. Positions within a figure are inches from its
# bottom-left corner, converted with plot_fx() and plot_fy().



# The height, in inches, of a line of text at `cex` (relative to
# par('cex'), as text() takes it).
plot_line_h <- function (cex = 1) {
  graphics::par('csi') * cex
}


# The widths, in inches, of strings at `cex` and `font`; a multi-line
# string by its widest line.
plot_text_w <- function (s, cex = 1, font = 1) {
  if (!length(s)) return (numeric(0))
  graphics::strwidth(as.character(s), units = 'inches', cex = cex, font = font)
}


# The number of lines in each string.
plot_n_lines <- function (s) {
  if (!length(s)) return (integer(0))
  lengths(regmatches(s, gregexpr('\n', s, fixed = TRUE))) + 1L
}


# Whether `s` is text to draw: a non-empty string.
plot_has_text <- function (s) {
  is.character(s) && length(s) >= 1 && !all(is.na(s)) && any(nzchar(s[!is.na(s)]))
}


# `s` (one string) wrapped at spaces so that no line is wider than `width`
# inches, as evenly as it can: the fewest lines, then the narrowest. A word
# wider than `width` keeps a line of its own.
plot_fit_text <- function (s, width, cex = 1, font = 1) {
  if (!plot_has_text(s) || length(s) != 1) return (s)
  s <- paste(s, collapse = '\n')
  if (!(width > 0) || plot_text_w(s, cex, font) <= width) return (s)
  paras <- strsplit(s, '\n', fixed = TRUE)[[1]]
  out <- vapply(paras, function (p) {
    if (plot_text_w(p, cex, font) <= width) return (p)
    words <- strsplit(p, ' ', fixed = TRUE)[[1]]
    words <- words[nzchar(words)]
    if (length(words) < 2) return (p)
    # Greedy wrapping fixes the number of lines; then each line's width is
    # balanced by wrapping to the narrowest width that keeps that number.
    wrap <- function (lim) {
      lines <- character(0); cur <- words[[1]]
      for (w in words[-1]) {
        nxt <- paste(cur, w)
        if (plot_text_w(nxt, cex, font) <= lim) cur <- nxt
        else { lines <- c(lines, cur); cur <- w }
      }
      c(lines, cur)
    }
    best <- wrap(width)
    k    <- length(best)
    lo   <- max(plot_text_w(words, cex, font))
    hi   <- width
    for (i in 1:12) {
      mid <- (lo + hi) / 2
      if (length(wrap(mid)) <= k) hi <- mid else lo <- mid
    }
    alt <- wrap(hi)
    if (length(alt) <= k) best <- alt
    paste(best, collapse = '\n')
  }, '', USE.NAMES = FALSE)
  paste(out, collapse = '\n')
}


# `label` split at the space that makes its two lines narrowest, or NULL
# when it has no space.
plot_split2 <- function (label, cex, font) {
  sp <- gregexpr(' ', label, fixed = TRUE)[[1]]
  if (sp[[1]] < 0) return (NULL)
  best <- NULL; bw <- Inf
  for (i in sp) {
    two <- paste0(substring(label, 1L, i - 1L), '\n', substring(label, i + 1L))
    w   <- plot_text_w(two, cex, font)
    if (w < bw) { best <- two; bw <- w }
  }
  best
}


# How category labels fit along an axis. `slot` is the room each label has
# along the axis, in inches (the distance between neighbouring labels'
# centres, or a group's width); `max_h` the most room across it. Tried in
# turn, at `cex` and then at smaller sizes down to `min_cex`: the labels
# level; level, with those too wide wrapped at a space onto two lines; at
# 45 degrees; at 90 degrees. The first that fits is used; if none does, the
# labels are drawn at 90 degrees and `min_cex`, so that none is ever left
# out.
#
# Returns list(labels (with any line breaks), srt (0, 45 or 90), cex,
# height (inches across the axis), left and right (inches each label
# reaches beyond its centre along the axis, per label)).
plot_fit_labels <- function (labels, slot, cex = 1, font = 1, max_h = Inf, min_cex = 0.5) {

  labels <- as.character(labels)
  labels[is.na(labels)] <- 'NA'
  n    <- length(labels)
  slot <- rep_len(as.double(slot), n)
  if (!n) return (list(labels = labels, srt = 0, cex = cex, height = 0, left = numeric(0), right = numeric(0)))

  s45 <- sqrt(0.5)
  try_at <- function (cx) {
    lh  <- plot_line_h(cx)
    gap <- 0.6 * lh
    w   <- plot_text_w(labels, cx, font)

    level <- function (lab, w, nl)
      list(labels = lab, srt = 0, cex = cx, height = nl * lh, left = w / 2, right = w / 2)

    # Level.
    if (all(w + gap <= slot) && lh <= max_h)
      return (level(labels, w, 1))

    # Level, wrapped onto two lines.
    wide <- w + gap > slot
    two  <- labels
    ok   <- TRUE
    for (i in which(wide)) {
      sp <- plot_split2(labels[[i]], cx, font)
      if (is.null(sp) || plot_text_w(sp, cx, font) + gap > slot[[i]]) { ok <- FALSE; break }
      two[[i]] <- sp
    }
    if (ok && 2 * lh <= max_h) {
      w2 <- plot_text_w(two, cx, font)
      return (level(two, w2, max(plot_n_lines(two))))
    }

    # At 45 degrees: the labels' baselines are slot * sin(45) apart, which
    # leaves a quarter of a line between them (small bold type, rasterised,
    # needs it).
    h45 <- max(w) * s45 + lh * s45
    if (all(slot * s45 >= 1.25 * lh) && h45 <= max_h)
      return (list(labels = labels, srt = 45, cex = cx, height = h45,
                   left = w * s45 + lh * s45 / 2, right = rep(lh * s45 / 2, n)))

    # At 90 degrees.
    if (all(slot >= 1.25 * lh) && max(w) <= max_h)
      return (list(labels = labels, srt = 90, cex = cx, height = max(w),
                   left = rep(lh / 2, n), right = rep(lh / 2, n)))
    NULL
  }

  cx <- cex
  repeat {
    fit <- try_at(cx)
    if (!is.null(fit)) return (fit)
    if (cx <= min_cex) break
    cx <- max(min_cex, cx * 0.9)
  }

  lh <- plot_line_h(min_cex)
  w  <- plot_text_w(labels, min_cex, font)
  list(labels = labels, srt = 90, cex = min_cex, height = max(w),
       left = rep(lh / 2, n), right = rep(lh / 2, n))
}


# The size of category labels on a vertical axis, drawn level: `cex`, or
# smaller (down to `min_cex`) when `slot`, the distance between the labels'
# centres in inches, is less than a line. Returns list(cex, width).
plot_fit_ylabels <- function (labels, slot, cex = 1, font = 1, min_cex = 0.5) {
  labels <- as.character(labels)
  labels[is.na(labels)] <- 'NA'
  slot <- if (length(slot)) min(slot) else Inf
  cx   <- max(min_cex, min(cex, if (is.finite(slot)) cex * slot / (1.05 * plot_line_h(cex)) else cex))
  list(labels = labels, cex = cx, width = max(c(0, plot_text_w(labels, cx, font))))
}


# The room along an axis for labels at `at` (user units, on an axis that
# spans `lim` over `len` inches): the distance to each label's nearest
# neighbour, or `len` for a single label.
plot_slots <- function (at, lim, len) {
  per <- len / abs(diff(lim))
  n   <- length(at)
  if (n < 2) return (rep(len, n))
  o  <- order(at)
  d  <- diff(at[o]) * per
  s  <- numeric(n)
  s[o] <- pmin(c(d, Inf), c(Inf, d))
  s
}


# Converts inches from the current figure's bottom-left corner to user
# coordinates.
plot_fx <- function (v) graphics::grconvertX(v / graphics::par('fin')[[1]], 'nfc', 'user')
plot_fy <- function (v) graphics::grconvertY(v / graphics::par('fin')[[2]], 'nfc', 'user')


# The plot region's edges, in inches from the figure's bottom-left corner:
# c(left, right, bottom, top).
plot_region <- function () {
  plt <- graphics::par('plt')
  fin <- graphics::par('fin')
  c(plt[1:2] * fin[[1]], plt[3:4] * fin[[2]])
}


# Draws category labels fitted by plot_fit_labels() (side 1 or 3) or
# plot_fit_ylabels() (side 2 or 4), at `at` (user coordinates), `offset`
# inches out from the plot region. Every label is drawn.
plot_draw_labels <- function (side, at, fit, offset = 0.1, font = 1, col = NULL) {
  if (!length(at)) return (invisible())
  rg  <- plot_region()
  if (is.null(col)) col <- graphics::par('col.axis')
  if (side %in% c(1, 3)) {
    y <- if (side == 1) plot_fy(rg[[3]] - offset) else plot_fy(rg[[4]] + offset)
    if (fit$srt == 0)
      graphics::text(at, y, fit$labels, adj = c(0.5, if (side == 1) 1 else 0),
                     cex = fit$cex, font = font, col = col, xpd = NA)
    else if (fit$srt == 45)
      graphics::text(at, y, fit$labels, srt = if (side == 1) 45 else -45,
                     adj = c(1, if (side == 1) 1 else 0), cex = fit$cex, font = font, col = col, xpd = NA)
    else
      graphics::text(at, y, fit$labels, srt = 90, adj = c(if (side == 1) 1 else 0, 0.5),
                     cex = fit$cex, font = font, col = col, xpd = NA)
  }
  else {
    x <- if (side == 2) plot_fx(rg[[1]] - offset) else plot_fx(rg[[2]] + offset)
    graphics::text(x, at, fit$labels, adj = c(if (side == 2) 1 else 0, 0.5),
                   cex = fit$cex, font = font, col = col, xpd = NA)
  }
  invisible()
}


# A category axis in place of graphics::axis(side, at, labels, ...) for a
# plot whose margins are already set: every label is drawn, fitted to the
# room along the axis (plot_fit_labels(), within the margin's depth, for
# level labels on the x axis; smaller type, as needed, for the others)
# instead of axis()'s leaving out those that would touch.
plot_axis <- function (
    side, at, labels, las = graphics::par('las'), cex.axis = graphics::par('cex.axis'),
    tick = TRUE, font = 1, col.axis = NULL, line = 0, ... ) {

  at <- as.double(at)
  if (tick) graphics::axis(side, at = at, labels = FALSE, line = line, ...)
  if (!length(at)) return (invisible())
  labels <- rep_len(as.character(labels), length(at))
  labels[is.na(labels)] <- 'NA'

  rg  <- plot_region()
  lu  <- graphics::par('csi') * graphics::par('mex')
  mai <- graphics::par('mai')
  usr <- graphics::par('usr')
  off <- (line + max(graphics::par('mgp')[[2]], 0.5)) * lu * (if (tick) 1 else 0.7)
  if (side %in% c(1, 3)) {
    slot <- plot_slots(at, usr[1:2], rg[[2]] - rg[[1]])
    fit  <- if (las %in% c(0, 1))
              plot_fit_labels(labels, slot, cex.axis, font, max_h = max(mai[[side]] - off - 0.05, plot_line_h(cex.axis)))
            else {
              cx <- max(0.3, min(cex.axis, cex.axis * min(slot) / (0.9 * plot_line_h(cex.axis))))
              list(labels = labels, srt = 90, cex = cx)
            }
  }
  else {
    slot <- plot_slots(at, usr[3:4], rg[[4]] - rg[[3]])
    fit  <- plot_fit_ylabels(labels, slot, cex.axis, font, min_cex = 0.3)
  }
  plot_draw_labels(side, at, fit, off, font, col.axis)
  invisible()
}


# The user's text settings for a title, subtitle or axis title (`what`:
# 'main', 'sub' or 'lab'): cex, font and col from `args` (cex.main, ...),
# else par().
plot_text_par <- function (args, what) {
  get <- function (p) {
    nm <- paste0(p, '.', what)
    if (nm %in% names(args)) args[[nm]] else graphics::par(nm)
  }
  list(cex = get('cex'), font = get('font'), col = get('col'))
}


# The widths, in inches, of the tick labels a numeric axis over `lim` would
# have, as axis() labels them.
plot_tick_w <- function (lim, cex = 1, log = FALSE) {
  lim <- lim[is.finite(lim)]
  if (length(lim) < 2) return (0)
  at <- if (log) grDevices::axisTicks(log10(range(lim)), log = TRUE)
        else pretty(range(lim))
  max(plot_text_w(format(at, trim = TRUE), cex), 0)
}



# Opens the next figure and sets its margins to hold what will be drawn in
# them. The high-level plotting function called next draws in this figure
# (plot_frame() leaves par(new = TRUE) set) with its own titles and its
# category axis turned off (plot_frame_args()); plot_annotate() then draws
# them where plot_frame() made room.
#
# main, sub, xlab, ylab  Text, or NULL or '' for none.
# args     The user's arguments (list(...)), for ann, cex.main, las, ...
# xlim, ylim  The axes' ranges, for the widths of numeric tick labels.
# xcat, ycat  Category axes: list(at = user positions, labels =, cex =,
#          font =) along x (drawn below) or y (drawn at the left).
# xaxis, yaxis  Whether numeric axes are drawn (TRUE), not (FALSE).
# right    Inches to keep at the right of the plot region (a legend).
# bottom_extra, top_extra  Inches to add below the subtitle, or above the
#          title.
#
# Returns the frame: a list of what plot_annotate() draws, and where.
plot_frame <- function (
    main = NULL, sub = NULL, xlab = NULL, ylab = NULL, args = list(),
    xlim = NULL, ylim = NULL, xcat = NULL, ycat = NULL,
    xaxis = TRUE, yaxis = TRUE, right = 0, bottom_extra = 0, top_extra = 0,
    log = '' ) {

  # (The margins are set to none first: plot.new() refuses a figure too
  # small for the margins it has.)
  graphics::par(mai = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::par(new = TRUE)

  ann <- !isFALSE(args[['ann']])
  if (!ann) main <- sub <- xlab <- ylab <- NULL
  if (!plot_x_axis(args)) { xaxis <- FALSE; xcat <- NULL }
  if (isFALSE(args[['axes']]) || identical(args[['yaxt']], 'n')) { yaxis <- FALSE; ycat <- NULL }

  fin  <- graphics::par('fin')
  lu   <- graphics::par('csi') * graphics::par('mex')   # a margin line
  mgp  <- graphics::par('mgp')
  las  <- plot_arg(args, 'las', graphics::par('las'))
  cax  <- plot_arg(args, 'cex.axis', graphics::par('cex.axis'))
  tm   <- plot_text_par(args, 'main')
  ts   <- plot_text_par(args, 'sub')
  tl   <- plot_text_par(args, 'lab')
  pad  <- 0.08

  # The gap from the plot region to the tick labels (the ticks, and
  # axis()'s own spacing), and to the axis titles beyond them.
  tick_gap <- max(mgp[[2]], 0.5) * lu

  # Left: the y tick labels and the y axis title.
  ylab_on <- plot_has_text(ylab)
  yfit    <- NULL
  ytw     <- 0
  if (!is.null(ycat)) {
    ycex <- if (is.null(ycat$cex)) cax else ycat$cex
    ytw  <- max(c(0, plot_text_w(ycat$labels, ycex, if (is.null(ycat$font)) 1 else ycat$font)))
  }
  else if (yaxis) {
    ytw <- if (las %in% c(1, 2)) plot_tick_w(ylim, cax, grepl('y', log, fixed = TRUE))
           else plot_line_h(cax)
  }
  left <- pad + (if (yaxis || !is.null(ycat)) tick_gap + ytw else 0) +
    (if (ylab_on) 0.25 * lu + plot_n_lines(ylab) * plot_line_h(tl$cex) else 0)
  left <- max(left, 0.2)
  right <- max(right, 0) + 0.2

  # x category labels: fitted to their slots, which depend on the width
  # left for the plot; a label at 45 degrees may reach left of the plot.
  xfit <- NULL
  if (!is.null(xcat)) {
    xcex  <- if (is.null(xcat$cex)) cax else xcat$cex
    xfont <- if (is.null(xcat$font)) 1 else xcat$font
    lim   <- if (is.null(xlim)) range(xcat$at) + c(-0.5, 0.5) else xlim
    for (pass in 1:2) {
      pw   <- max(fin[[1]] - left - right, 0.2)
      xfit <- plot_fit_labels(
        xcat$labels, plot_slots(xcat$at, lim, pw), xcex, xfont, max_h = 0.3 * fin[[2]] )
      pos  <- (xcat$at - lim[[1]]) / diff(lim) * pw
      over <- max(xfit$left - pos) + pad
      if (!(over > left - (if (ylab_on) 0.25 * lu + plot_line_h(tl$cex) else 0))) break
      left <- over + (if (ylab_on) 0.25 * lu + plot_line_h(tl$cex) else 0)
    }
  }
  pw <- max(fin[[1]] - left - right, 0.2)

  # Top: the title, from the plot's left edge, wrapped to the figure's
  # right edge.
  tw   <- plot_title_w(left)
  main <- if (plot_has_text(main)) plot_fit_text(main, tw, tm$cex, tm$font)
  top  <- pad + top_extra +
    (if (!is.null(main)) plot_n_lines(main) * plot_line_h(tm$cex) * 1.05 + 0.5 * lu else 0.1)

  # Bottom: tick labels, the x axis title, then the subtitle.
  xtick_h <- if (!is.null(xfit)) xfit$height
             else if (xaxis) (if (las %in% c(2, 3)) plot_tick_w(xlim, cax, grepl('x', log, fixed = TRUE))
                              else plot_line_h(cax))
             else 0
  xlab_on <- plot_has_text(xlab)
  sub     <- if (plot_has_text(sub)) plot_fit_text(sub, tw, ts$cex, ts$font)
  bottom  <- pad + bottom_extra +
    (if (xaxis || !is.null(xfit)) tick_gap + xtick_h else 0) +
    (if (xlab_on) 0.3 * lu + plot_n_lines(xlab) * plot_line_h(tl$cex) else 0) +
    (if (!is.null(sub)) 0.3 * lu + plot_n_lines(sub) * plot_line_h(ts$cex) else 0)
  bottom  <- max(bottom, 0.2)

  # Too small a figure: shrink the margins so that some plot remains.
  mai  <- plot_squash_mai(c(bottom, left, top, right), fin)
  vmar <- mai[c(1, 3)]
  graphics::par(mai = mai)

  # y category labels: as small as their spacing needs.
  if (!is.null(ycat)) {
    ph   <- fin[[2]] - vmar[[1]] - vmar[[2]]
    lim  <- if (is.null(ylim)) range(ycat$at) + c(-0.5, 0.5) else ylim
    yfit <- plot_fit_ylabels(
      ycat$labels, plot_slots(ycat$at, lim, ph),
      if (is.null(ycat$cex)) cax else ycat$cex, if (is.null(ycat$font)) 1 else ycat$font )
  }

  list(
    main = main, sub = sub, xlab = if (xlab_on) xlab, ylab = if (ylab_on) ylab,
    tm = tm, ts = ts, tl = tl, xcat = xcat, ycat = ycat, xfit = xfit, yfit = yfit,
    tick_gap = tick_gap, xtick_h = xtick_h, ytick_w = ytw,
    xaxis = xaxis, yaxis = yaxis, lu = lu )
}


# The arguments that make a high-level plotting function draw no titles
# (plot_annotate() draws them) and no category axes (plot_annotate()
# draws those too): `args` with these set.
plot_frame_args <- function (args, frame) {
  args[c('main', 'sub', 'xlab', 'ylab')] <- list('', '', '', '')
  if (!is.null(frame$xcat)) args$xaxt <- 'n'
  if (!is.null(frame$ycat)) args$yaxt <- 'n'
  args
}


# Margins `mai` (inches: bottom, left, top, right) shrunk, in proportion,
# to leave at least 15% of the figure `fin` for the plot each way: in a
# small figure (a panel of par(mfrow)), some plot remains, and plot.new()
# doesn't stop with "figure margins too large".
plot_squash_mai <- function (mai, fin = graphics::par('fin')) {
  for (k in list(c(1L, 3L), c(2L, 4L))) {
    room <- 0.85 * fin[[if (k[[1]] == 1L) 2L else 1L]]
    if (sum(mai[k]) > room) mai[k] <- mai[k] * room / sum(mai[k])
  }
  mai
}


# The width, in inches, a title or subtitle has: from the plot's left edge
# (`left` inches into the figure) to the figure's right edge, or more of
# the figure when the left margin is wide (plot_left_x() then moves the
# text left).
plot_title_w <- function (left = graphics::par('mai')[[2]]) {
  fw <- graphics::par('fin')[[1]]
  max(fw - left - 0.08, 0.6 * fw, 0.1)
}


# Where to start text `s` (inches from the figure's left edge): at the
# plot region's left edge, as titles and subtitles are, but moved left as
# far as it takes to keep it in the figure.
plot_left_x <- function (s, cex = 1, font = 1) {
  rg <- plot_region()
  fw <- graphics::par('fin')[[1]]
  w  <- max(plot_text_w(s, cex, font))
  max(min(rg[[1]], fw - w - 0.05), 0.05)
}


# Draws `main` and `sub` as graphics::title() would, but starting at the
# plot region's left edge, for plots whose titles are left to the
# high-level function (plot_do() without a frame). `args` gives their
# cex, font and colour (cex.main, font.main, ...) and `ann`.
plot_title_left <- function (main = NULL, sub = NULL, args = list()) {
  if (isFALSE(args[['ann']])) return (invisible())
  if (plot_has_text(main)) {
    tm <- plot_text_par(args, 'main')
    graphics::title(main = main, adj = 0, cex.main = tm$cex, font.main = tm$font, col.main = tm$col)
  }
  if (plot_has_text(sub)) {
    ts <- plot_text_par(args, 'sub')
    graphics::title(sub = sub, adj = 0, cex.sub = ts$cex, font.sub = ts$font, col.sub = ts$col)
  }
  invisible()
}


# A title and a subtitle that go above the plot, one over the other (as in
# composition_plot() and abundance_plot()), wrapped to `width` inches.
# Returns list(main, sub, tm, sub_cex, height): the height in inches they
# take, with their gaps.
plot_top_text <- function (main, sub, width, args = list(), sub_cex = 0.8) {
  tm   <- plot_text_par(args, 'main')
  lu   <- graphics::par('csi') * graphics::par('mex')
  main <- if (plot_has_text(main)) plot_fit_text(main, width, tm$cex, tm$font)
  sub  <- if (plot_has_text(sub))  plot_fit_text(sub, width, sub_cex)
  h <- (if (!is.null(main)) plot_n_lines(main) * plot_line_h(tm$cex) * 1.05 else 0) +
       (if (!is.null(sub)) plot_n_lines(sub) * plot_line_h(sub_cex) + 0.2 * lu else 0)
  list(main = main, sub = sub, tm = tm, sub_cex = sub_cex, height = h)
}


# Draws plot_top_text()'s title and subtitle, starting `gap` inches above
# the plot region.
plot_draw_top <- function (top, gap = 0.1) {
  rg <- plot_region()
  lu <- graphics::par('csi') * graphics::par('mex')
  y  <- rg[[4]] + gap
  if (!is.null(top$sub)) {
    graphics::text(
      plot_fx(plot_left_x(top$sub, top$sub_cex)), plot_fy(y), top$sub,
      adj = c(0, 0), cex = top$sub_cex, xpd = NA )
    y <- y + plot_n_lines(top$sub) * plot_line_h(top$sub_cex) + 0.2 * lu
  }
  if (!is.null(top$main))
    graphics::text(
      plot_fx(plot_left_x(top$main, top$tm$cex, top$tm$font)), plot_fy(y), top$main,
      adj = c(0, 0), cex = top$tm$cex, font = top$tm$font, col = top$tm$col, xpd = NA )
  invisible()
}


# Draws the titles and category labels of `frame` (from plot_frame()),
# once the plot is drawn.
plot_annotate <- function (frame) {

  rg <- plot_region()
  cx <- (rg[[1]] + rg[[2]]) / 2

  if (!is.null(frame$xcat)) {
    graphics::axis(1, at = frame$xcat$at, labels = FALSE)
    plot_draw_labels(1, frame$xcat$at, frame$xfit, frame$tick_gap,
                     if (is.null(frame$xcat$font)) 1 else frame$xcat$font)
  }
  if (!is.null(frame$ycat)) {
    graphics::axis(2, at = frame$ycat$at, labels = FALSE)
    plot_draw_labels(2, frame$ycat$at, frame$yfit, frame$tick_gap,
                     if (is.null(frame$ycat$font)) 1 else frame$ycat$font)
  }

  below <- rg[[3]] - (if (frame$xaxis || !is.null(frame$xfit)) frame$tick_gap + frame$xtick_h else 0)
  if (!is.null(frame$xlab)) {
    below <- below - 0.3 * frame$lu
    graphics::text(
      plot_fx(cx), plot_fy(below), frame$xlab, adj = c(0.5, 1), xpd = NA,
      cex = frame$tl$cex, font = frame$tl$font, col = frame$tl$col )
    below <- below - plot_n_lines(frame$xlab) * plot_line_h(frame$tl$cex)
  }
  if (!is.null(frame$sub)) {
    below <- below - 0.3 * frame$lu
    graphics::text(
      plot_fx(plot_left_x(frame$sub, frame$ts$cex, frame$ts$font)), plot_fy(below), frame$sub,
      adj = c(0, 1), xpd = NA, cex = frame$ts$cex, font = frame$ts$font, col = frame$ts$col )
  }

  if (!is.null(frame$ylab)) {
    x <- rg[[1]] - (if (frame$yaxis || !is.null(frame$yfit))
                      frame$tick_gap + (if (is.null(frame$yfit)) frame$ytick_w else frame$yfit$width)
                    else 0) - 0.25 * frame$lu
    graphics::text(
      plot_fx(x), plot_fy((rg[[3]] + rg[[4]]) / 2), frame$ylab, srt = 90,
      adj = c(0.5, 0), xpd = NA, cex = frame$tl$cex, font = frame$tl$font, col = frame$tl$col )
  }

  if (!is.null(frame$main))
    graphics::text(
      plot_fx(plot_left_x(frame$main, frame$tm$cex, frame$tm$font)), plot_fy(rg[[4]] + 0.35 * frame$lu),
      frame$main, adj = c(0, 0), xpd = NA,
      cex = frame$tm$cex, font = frame$tm$font, col = frame$tm$col )

  invisible()
}
