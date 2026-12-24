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


# Strings `s` cut short with "..." to at most `w` inches wide (one width,
# or one each) at `cex` (and `font`); those that fit unchanged.
plot_ellipsize <- function (s, w, cex = 1, font = 1) {
  s <- as.character(s)
  w <- rep_len(w, length(s))
  for (i in which(plot_text_w(s, cex, font) > w)) {
    t <- s[[i]]
    while (nchar(t) > 1L && plot_text_w(paste0(t, '...'), cex, font) > w[[i]])
      t <- substr(t, 1L, nchar(t) - 1L)
    s[[i]] <- paste0(t, '...')
  }
  s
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


# The words of `p` for wrapping: a statistic, "p = 0.01", "adj. R-squared =
# 0.14" or "KL: 0.3", is one. Where one is wider than `width`, "adj." can be
# left on the line before; the name before "=" and the value after it part
# only where they have no room together.
PLOT_BREAKS <- c('(?<![=<>])(?<!adj\\.) (?![=<>])(?<!: (?=[-+.0-9]))', '(?<![=<>]) (?![=<>])(?<!: (?=[-+.0-9]))', ' ')
plot_words <- function (p, width, cex = 1, font = 1) {
  words <- p
  for (at in PLOT_BREAKS) {
    wide  <- plot_text_w(words, cex, font) > width
    words <- as.list(words)
    words[wide] <- strsplit(as.character(words[wide]), at, perl = TRUE)
    words <- unlist(words)
  }
  words[nzchar(words)]
}


# `s` (one string) wrapped at spaces so that no line is wider than `width`
# inches, as evenly as it can: the fewest lines, then the narrowest. A word
# (plot_words()) wider than `width` keeps a line of its own.
plot_fit_text <- function (s, width, cex = 1, font = 1) {
  if (!plot_has_text(s) || length(s) != 1) return (s)
  s <- paste(s, collapse = '\n')
  if (!(width > 0) || plot_text_w(s, cex, font) <= width) return (s)
  paras <- strsplit(s, '\n', fixed = TRUE)[[1]]
  out <- vapply(paras, function (p) {
    if (plot_text_w(p, cex, font) <= width) return (p)
    words <- plot_words(p, width, cex, font)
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


# Whether `n` category labels, one per row, fit a plot `len` inches high
# at `min_cex` (plot_fit_ylabels()'s smallest): each row at least a line
# of that text. A figure's height less `reserve` inches (titles, axis,
# caption) when `len` isn't given.
plot_rows_fit <- function (n, min_cex = 0.5, len = NULL, reserve = 1.4) {
  if (is.null(len)) len <- graphics::par('fin')[[2]] - reserve
  n <= 1L || len / n >= 0.95 * plot_line_h(min_cex)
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
  if (log) {
    at <- grDevices::axisTicks(log10(range(lim)), log = TRUE)
    return (max(plot_text_w(format(at, trim = TRUE), cex), 0))
  }
  # The ticks axis() draws: R's own algorithm on the range padded by 4% at
  # each end (xaxs/yaxs = 'r'), which often steps more finely than
  # pretty() ("0.0", "0.5", ... where pretty() gives "0", "1", ...). Both,
  # for a range that a plot pads further.
  lim <- range(lim)
  pad <- if (diff(lim) > 0) 0.04 * diff(lim) else 0
  at  <- list(pretty(lim), tryCatch(
    grDevices::axisTicks(lim + c(-pad, pad), log = FALSE),
    error = function (e) NULL ))
  max(vapply(at, function (a) max(plot_text_w(format(a, trim = TRUE), cex), 0), numeric(1)))
}



# The size of the values written in the cells of a heatmap of `nx` by `ny`
# cells filling the plot region: `cex`, or smaller where the cells are too
# small for `labels` (down to 0.3), so that no value spills into the next.
plot_cell_cex <- function (labels, nx, ny, cex) {
  rg <- plot_region()
  cw <- (rg[[2]] - rg[[1]]) / max(nx, 1)
  ch <- (rg[[4]] - rg[[3]]) / max(ny, 1)
  w  <- max(plot_text_w(labels, 1, 2), 0)
  fit <- min(if (w > 0) 0.9 * cw / w else Inf, 0.9 * ch / plot_line_h(1))
  max(0.3, min(cex, fit))
}


# The gap, in margin lines, between the y tick labels and the y axis title
# (plot_frame(), plot_annotate()): enough that the title never touches the
# longest label, whose drawn width can exceed strwidth()'s on some devices.
PLOT_YLAB_GAP <- 0.5


# Opens the next figure and sets its margins to hold what will be drawn in
# them. The high-level plotting function called next draws in this figure
# (plot_frame() leaves par(new = TRUE) set) with its own titles and its
# category axis turned off (plot_frame_args()); plot_annotate() then draws
# them where plot_frame() made room.
#
# main, sub, xlab, ylab  Text, or NULL or '' for none. The subtitle `sub`
#          goes under the title, for statistics.
# caption  Text under the plot, below the x axis title, for notes on the
#          method (how samples are ordered, what the bands show, ...).
# args     The user's arguments (list(...)), for ann, cex.main, las, ...
# xlim, ylim  The axes' ranges, for the widths of numeric tick labels.
# xcat, ycat  Category axes: list(at = user positions, labels =, cex =,
#          font =, tick =) along x (drawn below) or y (drawn at the left);
#          `tick = FALSE` draws no tick marks. `heads` of a y axis: names in
#          bold that the caller draws among the labels, to make room for.
# xaxis, yaxis  Whether numeric axes are drawn (TRUE), not (FALSE).
# right    Inches to keep at the right of the plot region (a legend).
# bottom_extra, top_extra  Inches to add below the caption, or above the
#          title.
#
# Returns the frame: a list of what plot_annotate() draws, and where.
plot_frame <- function (
    main = NULL, sub = NULL, xlab = NULL, ylab = NULL, args = list(),
    xlim = NULL, ylim = NULL, xcat = NULL, ycat = NULL,
    xaxis = TRUE, yaxis = TRUE, right = 0, bottom_extra = 0, top_extra = 0,
    log = '', caption = NULL ) {

  # (The margins are set to none first: plot.new() refuses a figure too
  # small for the margins it has.)
  graphics::par(mai = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::par(new = TRUE)

  # A panel of a split result's figure has its level's title, and margins
  # that all its panels share (R/plot_panels.r).
  tt <- panel_text(list(main = main, sub = sub, xlab = xlab, ylab = ylab, caption = caption))
  main <- tt$main; sub <- tt$sub; xlab <- tt$xlab; ylab <- tt$ylab; caption <- tt$caption
  now  <- PANEL$now

  ann <- !isFALSE(args[['ann']])
  if (!ann) main <- sub <- xlab <- ylab <- caption <- NULL
  if (!plot_x_axis(args)) { xaxis <- FALSE; xcat <- NULL }
  if (isFALSE(args[['axes']]) || identical(args[['yaxt']], 'n')) { yaxis <- FALSE; ycat <- NULL }
  panel_axes(xcat, ycat, log)

  fin  <- graphics::par('fin')
  lu   <- graphics::par('csi') * graphics::par('mex')   # a margin line
  mgp  <- graphics::par('mgp')
  las  <- plot_arg(args, 'las', graphics::par('las'))
  cax  <- plot_arg(args, 'cex.axis', graphics::par('cex.axis'))
  tm   <- plot_text_par(args, 'main')
  ts   <- plot_text_par(args, 'sub')
  tl   <- plot_text_par(args, 'lab')
  tc   <- plot_caption_par()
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
    ytw  <- max(c(0, plot_text_w(ycat$labels, ycex, if (is.null(ycat$font)) 1 else ycat$font),
                  plot_text_w(ycat$heads, ycex, 2)))
  }
  else if (yaxis) {
    ytw <- if (las %in% c(1, 2)) plot_tick_w(ylim, cax, grepl('y', log, fixed = TRUE))
           else plot_line_h(cax)
  }
  left <- pad + (if (yaxis || !is.null(ycat)) tick_gap + ytw else 0) +
    (if (ylab_on) PLOT_YLAB_GAP * lu + plot_n_lines(ylab) * plot_line_h(tl$cex) else 0)
  left <- max(left, 0.2)
  right <- max(right, 0) + 0.2
  if (!is.null(now$mai)) { left <- now$mai[[2]]; right <- now$mai[[4]] }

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
        xcat$labels, plot_slots(xcat$at, lim, pw), xcex, xfont,
        max_h = min(0.3 * fin[[2]], if (length(now$mai)) max(now$mai[[1]] - pad - tick_gap, 0.01)) )
      pos  <- (xcat$at - lim[[1]]) / diff(lim) * pw
      over <- max(xfit$left - pos) + pad
      if (!is.null(now$mai) || !(over > left - (if (ylab_on) PLOT_YLAB_GAP * lu + plot_line_h(tl$cex) else 0))) break
      left <- over + (if (ylab_on) PLOT_YLAB_GAP * lu + plot_line_h(tl$cex) else 0)
    }
  }
  pw <- max(fin[[1]] - left - right, 0.2)

  # Top: the title, and the subtitle under it, from the plot's left edge,
  # wrapped to the figure's right edge.
  tw   <- plot_title_w(left)
  main <- if (plot_has_text(main)) plot_fit_text(main, tw, tm$cex, tm$font)
  sub  <- if (plot_has_text(sub))  plot_fit_text(sub, tw, ts$cex, ts$font)
  sub  <- panel_sub_lines(sub)
  hh   <- plot_heads_h(main, sub, tm, ts, lu)
  top  <- pad + top_extra + (if (hh > 0) hh + 0.5 * lu else 0.1)

  # Bottom: tick labels, the x axis title, then the caption.
  xtick_h <- if (!is.null(xfit)) xfit$height
             else if (xaxis) (if (las %in% c(2, 3)) plot_tick_w(xlim, cax, grepl('x', log, fixed = TRUE))
                              else plot_line_h(cax))
             else 0
  xlab_on <- plot_has_text(xlab)
  caption <- if (plot_has_text(caption)) plot_fit_text(caption, tw, tc$cex, tc$font)
  bottom  <- pad + bottom_extra +
    (if (xaxis || !is.null(xfit)) tick_gap + xtick_h else 0) +
    (if (xlab_on) 0.3 * lu + plot_n_lines(xlab) * plot_line_h(tl$cex) else 0) +
    (if (!is.null(caption)) 0.3 * lu + plot_n_lines(caption) * plot_line_h(tc$cex) else 0)
  bottom  <- max(bottom, 0.2)

  # Too small a figure: shrink the margins so that some plot remains.
  mai  <- if (is.null(now$mai)) plot_squash_mai(c(bottom, left, top, right), fin) else now$mai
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
    main = main, sub = sub, caption = caption,
    xlab = if (xlab_on) xlab, ylab = if (ylab_on) ylab,
    tm = tm, ts = ts, tl = tl, tc = tc, xcat = xcat, ycat = ycat, xfit = xfit, yfit = yfit,
    tick_gap = tick_gap, xtick_h = xtick_h, ytick_w = ytw,
    xaxis = xaxis, yaxis = yaxis, lu = lu,
    xbare = isFALSE(now$xticks), ybare = isFALSE(now$yticks) )
}


# The arguments that make a high-level plotting function draw no titles
# (plot_annotate() draws them) and no category axes (plot_annotate()
# draws those too): `args` with these set, and without `caption`.
plot_frame_args <- function (args, frame) {
  args[c('main', 'sub', 'xlab', 'ylab')] <- list('', '', '', '')
  args$caption <- NULL
  if (!is.null(frame$xcat) || frame$xbare) args$xaxt <- 'n'
  if (!is.null(frame$ycat) || frame$ybare) args$yaxt <- 'n'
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


# Titles, subtitles and captions follow one rule in every plot:
#   title     what the plot shows (its data);
#   subtitle  directly under the title: the statistics (a test's statistic
#             and p-value, a fit, a stress), only when there are any;
#   caption   under the plot: notes on the method (how samples are
#             ordered or clustered, what bands or ellipses show, what was
#             left out), only when there are any.
# All three start at the plot's left edge. Neither the subtitle nor the
# caption repeats what the title or an axis title says.

# The look of a caption: smaller than the subtitle, and grey.
plot_caption_par <- function () {
  list(cex = 0.8, font = 1, col = 'grey30')
}


# The height, in inches, of a title `main` over a subtitle `sub` (either
# may be NULL), with the gap between them. `tm` and `ts` are their text
# settings (plot_text_par()), `lu` a margin line in inches.
plot_heads_h <- function (main, sub, tm, ts, lu) {
  h <- 0
  if (!is.null(main)) h <- plot_n_lines(main) * plot_line_h(tm$cex) * 1.05
  if (!is.null(sub))
    h <- h + plot_n_lines(sub) * plot_line_h(ts$cex) + (if (!is.null(main)) 0.2 * lu else 0)
  h
}


# Draws the subtitle `sub` with its bottom `y` inches up the figure, and the
# title `main` over it (either may be NULL). Returns the height at which
# the title starts.
plot_draw_heads <- function (main, sub, tm, ts, y) {
  lu <- graphics::par('csi') * graphics::par('mex')
  if (!is.null(sub)) {
    graphics::text(
      plot_fx(plot_left_x(sub, ts$cex, ts$font)), plot_fy(y), sub,
      adj = c(0, 0), xpd = NA, cex = ts$cex, font = ts$font, col = ts$col )
    y <- y + plot_n_lines(sub) * plot_line_h(ts$cex) + 0.2 * lu
  }
  if (!is.null(main))
    graphics::text(
      plot_fx(plot_left_x(main, tm$cex, tm$font)), plot_fy(y), main,
      adj = c(0, 0), xpd = NA, cex = tm$cex, font = tm$font, col = tm$col )
  invisible(y)
}


# Draws the caption with its top `y` inches up the figure, when there is
# one. `tc` is its look (plot_caption_par()).
plot_draw_caption <- function (caption, tc, y) {
  if (is.null(caption)) return (invisible())
  graphics::text(
    plot_fx(plot_left_x(caption, tc$cex, tc$font)), plot_fy(y), caption,
    adj = c(0, 1), xpd = NA, cex = tc$cex, font = tc$font, col = tc$col )
  invisible()
}


# A caption for plots that lay out their own margins (plot_composition()
# and plot_abundance()): wrapped to `width` inches. Returns list(caption,
# tc, height): the height in inches it takes below what is above it, with
# the gap, or 0 when there is none.
plot_caption_text <- function (caption, width, args = list()) {
  tc <- plot_caption_par()
  lu <- graphics::par('csi') * graphics::par('mex')
  caption <- if (!isFALSE(args[['ann']]) && plot_has_text(caption)) plot_fit_text(caption, width, tc$cex, tc$font)
  list(
    caption = caption, tc = tc,
    height  = if (is.null(caption)) 0 else 0.3 * lu + plot_n_lines(caption) * plot_line_h(tc$cex) )
}


# Where a caption starts, in margin lines below the plot region, for plots
# whose axes the high-level function draws (plot_do() without a frame):
# under the x axis title when there is one (`args` gives xlab and
# cex.lab), else under the tick labels.
plot_caption_line <- function (args) {
  mgp  <- graphics::par('mgp')
  xlab <- args[['xlab']]
  if (is.character(xlab) && !plot_has_text(xlab)) return (mgp[[2]] + 1.3)
  n <- if (is.character(xlab)) plot_n_lines(xlab) else 1
  mgp[[1]] + n * plot_arg(args, 'cex.lab', graphics::par('cex.lab')) + 0.3
}


# For plots whose titles are left to the high-level function (plot_do()
# without a frame): the title, subtitle and caption of `tt` (a list with
# any of main, sub, caption), the latter two wrapped to the figure, with
# the figure's top and bottom margins grown, where they must be, to hold
# them. Call before the plot is drawn; plot_title_left() then draws them.
plot_title_room <- function (tt, args = list()) {
  if (isFALSE(args[['ann']])) return (list())
  lu  <- graphics::par('csi') * graphics::par('mex')
  mai <- graphics::par('mai')
  tw  <- plot_title_w(mai[[2]])
  ts  <- plot_text_par(args, 'sub')
  tc  <- plot_caption_par()
  out <- list(
    main    = if (plot_has_text(tt$main)) tt$main,
    sub     = if (plot_has_text(tt$sub)) plot_fit_text(tt$sub, tw, ts$cex, ts$font),
    caption = if (plot_has_text(tt$caption)) plot_fit_text(tt$caption, tw, tc$cex, tc$font) )
  if (!is.null(out$sub)) {
    tm <- plot_text_par(args, 'main')
    mn <- if (is.character(out$main)) out$main
    mai[[3]] <- max(mai[[3]], 0.35 * lu + plot_heads_h(mn, out$sub, tm, ts, lu) + 0.1)
  }
  if (!is.null(out$caption))
    mai[[1]] <- max(mai[[1]], plot_caption_line(args) * lu +
                      plot_n_lines(out$caption) * plot_line_h(tc$cex) + 0.08)
  if (!isTRUE(all.equal(mai, graphics::par('mai'))))
    graphics::par(mai = plot_squash_mai(mai))
  out
}


# Draws plot_title_room()'s title, subtitle and caption `tt`, once the plot
# is drawn: the title with graphics::title(), but from the plot region's
# left edge, and over the subtitle when there is one. `args` gives their
# cex, font and colour (cex.main, font.main, ...), xlab and `ann`.
plot_title_left <- function (tt, args = list()) {
  if (isFALSE(args[['ann']])) return (invisible())
  rg <- plot_region()
  lu <- graphics::par('csi') * graphics::par('mex')
  ts <- plot_text_par(args, 'sub')
  line <- NA
  if (!is.null(tt$sub)) {
    plot_draw_heads(NULL, tt$sub, NULL, ts, rg[[4]] + 0.35 * lu)
    line <- 0.35 + (plot_n_lines(tt$sub) * plot_line_h(ts$cex) + 0.2 * lu) / lu
  }
  if (plot_has_text(tt$main)) {
    tm <- plot_text_par(args, 'main')
    graphics::title(
      main = tt$main, adj = 0, line = line,
      cex.main = tm$cex, font.main = tm$font, col.main = tm$col )
  }
  plot_draw_caption(tt$caption, plot_caption_par(), rg[[3]] - plot_caption_line(args) * lu)
  invisible()
}


# A title and a subtitle that go above the plot, one over the other (as in
# plot_composition() and plot_abundance()), wrapped to `width` inches.
# Returns list(main, sub, tm, ts, height): the height in inches they take,
# with their gaps.
plot_top_text <- function (main, sub, width, args = list()) {
  tm   <- plot_text_par(args, 'main')
  ts   <- plot_text_par(args, 'sub')
  lu   <- graphics::par('csi') * graphics::par('mex')
  if (isFALSE(args[['ann']])) main <- sub <- NULL
  main <- if (plot_has_text(main)) plot_fit_text(main, width, tm$cex, tm$font)
  sub  <- if (plot_has_text(sub))  plot_fit_text(sub, width, ts$cex, ts$font)
  list(main = main, sub = sub, tm = tm, ts = ts, height = plot_heads_h(main, sub, tm, ts, lu))
}


# Draws plot_top_text()'s title and subtitle, starting `gap` inches above
# the plot region.
plot_draw_top <- function (top, gap = 0.1) {
  plot_draw_heads(top$main, top$sub, top$tm, top$ts, plot_region()[[4]] + gap)
  invisible()
}


# Draws the titles and category labels of `frame` (from plot_frame()),
# once the plot is drawn.
plot_annotate <- function (frame) {

  rg <- plot_region()
  cx <- (rg[[1]] + rg[[2]]) / 2

  if (!is.null(frame$xcat)) {
    if (!isFALSE(frame$xcat$tick)) graphics::axis(1, at = frame$xcat$at, labels = FALSE)
    if (!frame$xbare) plot_draw_labels(1, frame$xcat$at, frame$xfit, frame$tick_gap,
                     if (is.null(frame$xcat$font)) 1 else frame$xcat$font)
  }
  if (!is.null(frame$ycat)) {
    if (!isFALSE(frame$ycat$tick)) graphics::axis(2, at = frame$ycat$at, labels = FALSE)
    if (!frame$ybare) plot_draw_labels(2, frame$ycat$at, frame$yfit, frame$tick_gap,
                     if (is.null(frame$ycat$font)) 1 else frame$ycat$font)
  }

  # A panel's axis whose labels another panel shows: its tick marks.
  if (frame$xbare && frame$xaxis && is.null(frame$xcat)) graphics::axis(1, labels = FALSE)
  if (frame$ybare && frame$yaxis && is.null(frame$ycat)) graphics::axis(2, labels = FALSE)

  below <- rg[[3]] - (if (frame$xaxis || !is.null(frame$xfit)) frame$tick_gap + frame$xtick_h else 0)
  if (!is.null(frame$xlab)) {
    below <- below - 0.3 * frame$lu
    graphics::text(
      plot_fx(cx), plot_fy(below), frame$xlab, adj = c(0.5, 1), xpd = NA,
      cex = frame$tl$cex, font = frame$tl$font, col = frame$tl$col )
    below <- below - plot_n_lines(frame$xlab) * plot_line_h(frame$tl$cex)
  }
  plot_draw_caption(frame$caption, frame$tc, below - 0.3 * frame$lu)

  if (!is.null(frame$ylab)) {
    x <- rg[[1]] - (if (frame$yaxis || !is.null(frame$yfit))
                      frame$tick_gap + (if (is.null(frame$yfit)) frame$ytick_w else frame$yfit$width)
                    else 0) - PLOT_YLAB_GAP * frame$lu
    graphics::text(
      plot_fx(x), plot_fy((rg[[3]] + rg[[4]]) / 2), frame$ylab, srt = 90,
      adj = c(0.5, 0), xpd = NA, cex = frame$tl$cex, font = frame$tl$font, col = frame$tl$col )
  }

  plot_draw_heads(frame$main, frame$sub, frame$tm, frame$ts, rg[[4]] + 0.35 * frame$lu)

  invisible()
}
