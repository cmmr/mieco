# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# The figures of split results (R/split.r): a panel per level, or one
# figure with the levels inside it. See ?mieco_split, "Plots".
#
# A panel is drawn by the kind's own drawing function, plot_mieco_<kind>(),
# in a cell of the page made with outer margins (par(omi)): plot_frame()
# measures the figure, which is then the cell. What the panels have in
# common is drawn once, around them: the title, the caption, the axis
# titles and the legend. plot_frame(), plot_do() and the drawing functions
# learn that they draw a panel from PANEL$now, with the functions below:
#
#   panel_text()    plot_frame()'s texts: kept for the figure, and replaced
#                   by the panel's (its title is its level).
#   panel_legend()  plot_do()'s legend, kept for the figure.
#   panel_note()    A caption that a drawing function writes later.
#   panel_places()  The categories along the x axis: those of every panel,
#                   when the panels share it.
#   panel_keys()    The categories of the legend: those of every panel, so
#                   that each has one colour throughout.
#   panel_above()   The room above the data that a drawing needs in inches
#                   (brackets), for a shared y axis.
#   panel_exact()   That the y axis ends at its limits, without the 4% that
#                   plot.default() adds (bars, which stand on it).
#   panel_about()   What every panel compares: the figure's subtitle, when it
#                   is the same in all.
#
# The figure is drawn twice: first to a null device of the page's size (the
# measuring pass), which finds the axes' ranges, the categories, the
# margins and the texts; then on the page.



# The state of the panel being drawn (NULL, apart from panels): a list of
#   pass    'measure', 'draw', or 'plain' (one level, drawn as an ordinary
#           plot).
#   title   The panel's title.
#   sub     Whether the panel shows its subtitle (its level's statistics).
#   mai     Margins to use, in inches, in place of plot_frame()'s own.
#   xlab, ylab, xticks, yticks  Whether the panel shows these itself.
#   places, keys  The categories of every panel, or NULL for its own.
PANEL <- new.env(parent = emptyenv())
PANEL$now  <- NULL
PANEL$seen <- NULL

plot_in_panel <- function () !is.null(PANEL$now)

# Keeps `value` as `name` of what the measuring pass saw of this panel.
panel_see <- function (name, value) PANEL$seen[name] <- list(value)


panel_text <- function (tt) {
  now <- PANEL$now
  if (is.null(now)) return (tt)
  if (now$pass == 'plain') {
    tt$main    <- if (plot_has_text(tt$main)) paste0(tt$main, now$title) else tt$main
    tt$caption <- panel_captions(c(tt$caption, if (isTRUE(PANEL$seen$p)) now$p_note, now$note))
    return (tt)
  }
  for (nm in c('main', 'xlab', 'ylab')) panel_see(nm, tt[[nm]])
  panel_note(tt$caption)
  tt$main <- now$title
  if (!now$sub)  tt['sub']  <- list(NULL)
  if (!now$xlab) tt['xlab'] <- list(NULL)
  if (!now$ylab) tt['ylab'] <- list(NULL)
  tt['caption'] <- list(NULL)
  tt
}

panel_note <- function (caption) {
  if (plot_has_text(caption)) panel_see('caption', unique(c(PANEL$seen$caption, caption)))
  invisible()
}

panel_legend <- function (legend) {
  if (!plot_in_panel() || PANEL$now$pass == 'plain') return (legend)
  panel_see('legend', legend)
  NULL
}

# That a p-value is shown, which the figure's caption then explains.
panel_shows_p <- function () {
  if (plot_in_panel()) panel_see('p', TRUE)
  invisible()
}

# The panel's subtitle, as wrapped, with as many lines as any panel's, so
# that the panels' titles are level.
panel_sub_lines <- function (sub) {
  if (!plot_in_panel() || PANEL$now$pass == 'plain') return (sub)
  n <- if (is.null(sub)) 0L else plot_n_lines(sub)
  panel_see('lines', n)
  more <- max(0L, PANEL$now$lines - n)
  if (more) paste(c(sub, rep(' ', more)), collapse = '\n') else sub
}

panel_places <- function (lev) {
  if (!plot_in_panel()) return (lev)
  panel_see('places', lev)
  if (is.null(PANEL$now$places)) lev else PANEL$now$places
}

panel_keys <- function (lev) {
  if (!plot_in_panel()) return (lev)
  panel_see('keys', lev)
  if (is.null(PANEL$now$keys)) lev else PANEL$now$keys
}

# `inches` above the data, whose largest value is `top`.
panel_above <- function (top, inches) {
  if (plot_in_panel()) panel_see('above', list(top = top, inches = inches))
  invisible()
}

panel_exact <- function () {
  if (plot_in_panel()) panel_see('exact', TRUE)
  invisible()
}

panel_about <- function (text) {
  if (plot_in_panel() && plot_has_text(text)) panel_see('about', text)
  invisible()
}

# Captions as one: "A; b; c", each once.
panel_captions <- function (x) {
  x <- unique(x[!is.na(x) & nzchar(x)])
  if (!length(x)) return (NULL)
  x <- paste(x, collapse = '; ')
  paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))
}



#------------------------------------------------------------------------------
# Draws the split result `x` as plot `type`: called by plot_route(), with
# the user's arguments `args` (list(...)).
#------------------------------------------------------------------------------
SPLIT_PLOT_ARGS <- c('panels', 'max_panels', 'shared_axes')

plot_split <- function (x, type, args, panels = NULL, max_panels = 12L, shared_axes = NULL) {

  info  <- split_info(x)
  kind  <- mieco_kind(x)
  nms   <- split_names(info)
  shown <- if (is.null(panels)) seq_along(nms) else split_pick(panels, info, 'panels')
  if (!is.numeric(max_panels) || length(max_panels) != 1L || is.na(max_panels) || max_panels < 1)
    stop_input('`max_panels` must be a number of at least 1.', arg = 'max_panels')
  tier   <- split_plot_tier(kind, type)
  # A row per level takes less room than a panel.
  if (missing(max_panels) && type == 'dotchart') max_panels <- SPLIT_MAX_ROWS
  if (tier == 'combined' && !is.null(shared_axes))
    stop_input('`shared_axes` is for plots with a panel per level: plot_', type, '() draws one figure.', arg = 'shared_axes')
  shared <- shared_axes
  if (is.null(shared)) shared <- split_axes(kind, type)
  if (!is.character(shared) || length(shared) != 1L || !shared %in% c('both', 'x', 'y', 'none'))
    stop_input("`shared_axes` must be 'both', 'x', 'y' or 'none'.", arg = 'shared_axes')

  n     <- length(shown)
  shown <- shown[seq_len(min(n, floor(max_panels)))]

  if (tier == 'combined')
    do.call(mieco_method('plot_combined', x), c(list(x, type = type, .levels = shown, .of = n), args))
  else {
    # A level whose own result doesn't have the plot (no permutation gave a
    # statistic).
    has  <- vapply(attr(x, 'fits', exact = TRUE), function (f) type %in% mieco_plots(f), NA)
    skip <- if (!all(has)) ifelse(nms %in% names(has)[!has], 'It has nothing to draw here.', NA_character_)
    # Fewer names in a panel than in a plot of its own; and one coefficient
    # of a model, which a level may lack.
    if (n > 1L && is_mieco(x, 'da') && !'labels' %in% names(args)) args$labels <- SPLIT_LABELS
    if (is_mieco(x, 'da') && !is.null(x[['covariate']])) {
      cov  <- split_covariate(x, args$covariate)
      if ('covariate' %in% names(formals(mieco_method('plot', x)))) args$covariate <- cov$covariate
      skip <- cov$skip
    }
    draw <- function (i, a) {
      f <- mieco_method('plot', x)
      if ('type' %in% names(formals(f))) a$type <- type
      do.call(f, c(list(split_fit(x, i)), a))
    }
    plot_panels(info, shown, n, draw, args, shared, skip)
  }
  invisible(x)
}

# The most levels of a figure with a row for each (fewer where the page is too
# small), and how many features a volcano or MA panel names.
SPLIT_MAX_ROWS <- 50L
SPLIT_LABELS   <- 3L


# The caption's words for the levels left out: `n` of `of` shown.
panel_left_out <- function (info, n, of) {
  if (n < of) sprintf('the first %d of %d levels of %s', n, of, split_label(info))
}


#------------------------------------------------------------------------------
# A panel per level.
#
#   info    split_info() of the result.
#   shown   The levels to draw (positions), of the `of` asked for.
#   draw    function (i, a): draws level i, with the arguments `a`.
#   args    The user's arguments: `main`, `sub` and `caption` are the
#           figure's.
#   shared  'both', 'x', 'y' or 'none'.
#   skip    By level, why its result has nothing to draw here (a text to
#           show in its panel), else NA; or NULL.
#------------------------------------------------------------------------------
plot_panels <- function (info, shown, of, draw, args, shared, skip = NULL) {

  nms  <- split_names(info)
  ok   <- info$levels$tested
  note <- split_adjust_text(info)
  why  <- paste('Not tested.', info$levels$reason)
  if (!is.null(skip)) {
    why[ok] <- skip[ok]
    ok      <- ok & is.na(skip)
  }

  # Several levels, one after another, share R's graphical state.
  op <- graphics::par(no.readonly = TRUE)
  on.exit({ PANEL$now <- PANEL$seen <- NULL })
  none <- list(main = NULL, sub = NULL, caption = NULL)

  # One level: an ordinary plot, titled with it.
  if (length(shown) == 1L && ok[[shown]]) {
    PANEL$now <- list(
      pass  = 'plain', p_note = note, note = panel_left_out(info, 1L, of),
      title = paste0(', ', if (is.null(info$by)) '' else paste0(info$by, ': '), nms[[shown]]) )
    return (draw(shown, args))
  }
  own    <- args[intersect(names(args), names(none))]
  inner  <- args[setdiff(names(args), names(none))]
  silent <- isFALSE(args[['ann']])
  page   <- graphics::par('din')


  #--------------------------------------------------------
  # How many fit, and their grid.
  #--------------------------------------------------------
  while (length(shown) > 1L) {
    grid <- panel_grid(length(shown), page[[1L]], page[[2L]] - 0.8)
    if (page[[1L]] / grid[[2L]] >= PANEL_MIN[[1L]] && (page[[2L]] - 0.8) / grid[[1L]] >= PANEL_MIN[[2L]]) break
    shown <- shown[-length(shown)]
  }
  if (length(shown) == 1L) grid <- c(1L, 1L)
  if (!any(ok[shown]))
    stop_input('None of these levels could be tested: ', name_list(nms[shown]), '.', arg = 'panels')
  n    <- length(shown)
  nr   <- grid[[1L]]
  nc   <- grid[[2L]]
  row  <- (seq_len(n) - 1L) %/% nc + 1L
  col  <- (seq_len(n) - 1L) %% nc + 1L
  cell <- c(page[[1L]] / nc, (page[[2L]] - 0.8) / nr)
  cex  <- max(0.65, min(1, sqrt(min(cell / c(3.2, 3)))))


  #--------------------------------------------------------
  # The measuring pass, on a null device of the same size.
  #--------------------------------------------------------
  sx <- shared %in% c('both', 'x')
  sy <- shared %in% c('both', 'y')
  sees <- vector('list', n)
  lim  <- list()
  panel_null_device(page, op, {
    places <- keys <- NULL
    lines  <- 0L
    for (pass in 1:3) for (k in which(ok[shown])) {
      # First as each panel would be; then with every panel's categories;
      # then with the axes' limits too, for the margins they need.
      PANEL$now <- list(pass = 'measure', title = nms[[shown[[k]]]], sub = !'sub' %in% names(own),
                        xlab = FALSE, ylab = FALSE, xticks = TRUE, yticks = TRUE, places = places, keys = keys, lines = lines)
      PANEL$seen <- list()
      panel_cell(c(0, 0, cell), page, cex, first = pass == 1L && k == which(ok[shown])[[1L]])
      draw(shown[[k]], c(inner, lim))
      usr <- graphics::par('usr')
      sees[[k]] <- c(PANEL$seen, list(
        x = panel_range(usr[1:2], 'x'), y = if (isTRUE(PANEL$seen$exact)) usr[3:4] else panel_range(usr[3:4], 'y'),
        mai = graphics::par('mai'), ph = graphics::par('pin')[[2L]] ))
      if (pass == 1L && k == max(which(ok[shown]))) {
        if (sx) places <- panel_union(lapply(sees, `[[`, 'places'), info$orders)
        keys <- panel_union(lapply(sees, `[[`, 'keys'), info$orders)
      }
      if (pass == 2L && k == max(which(ok[shown]))) {
        got   <- sized <- Filter(Negate(is.null), sees)
        lines <- max(vapply(got, function (s) s$lines %||% 0L, 0L))
        if (sx && !'xlim' %in% names(args) && is.null(places)) lim$xlim <- range(unlist(lapply(got, `[[`, 'x')))
        if (sy && !'ylim' %in% names(args)) lim$ylim <- panel_ylim(got, min(vapply(got, `[[`, 0, 'ph')))
      }
    }
  })
  seen <- Filter(Negate(is.null), sees)
  # (A little more at the left: tick labels can be wider on this device.)
  mai  <- do.call(pmax, lapply(seen, `[[`, 'mai')) + c(0, 0.03, 0, 0)


  #--------------------------------------------------------
  # The texts around the panels.
  #--------------------------------------------------------
  one  <- function (nm) length(unique(lapply(seen, `[[`, nm))) == 1L
  same <- function (nm) if (one(nm)) seen[[1L]][[nm]]
  part <- function (nm, default) if (nm %in% names(own)) own[[nm]] else default
  xlab <- same('xlab')
  ylab <- same('ylab')
  main <- same('main')
  if (is.null(main)) main <- seen[[1L]]$main  # nocov: every level of an alpha test has the same title
  left_out <- panel_left_out(info, n, of)
  caption  <- part('caption', panel_captions(c(
    unlist(lapply(seen, `[[`, 'caption')), if (any(unlist(lapply(seen, `[[`, 'p')))) note, left_out )))

  graphics::par(mfrow = c(1L, 1L), omi = numeric(4L), mai = numeric(4L), cex = 1)
  on.exit(graphics::par(op[c('mfrow', 'oma', 'mar', 'cex', 'mgp')]), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = 'i', yaxs = 'i')
  edge <- 0.12
  gap  <- 0.08
  wide <- page[[1L]] - 2 * edge
  top  <- plot_top_text(part('main', split_title(main, info)), part('sub', same('about')), wide, args)
  cap  <- plot_caption_text(caption, wide, args)
  tl   <- plot_text_par(args, 'lab')
  labh <- function (s) if (plot_has_text(s) && !silent) plot_n_lines(s) * plot_line_h(tl$cex) + gap else 0
  leg  <- panel_figure_legend(seen, page)
  legw <- if (!is.null(leg) && leg$side == 'right') leg$w + gap else 0
  legh <- if (!is.null(leg) && leg$side == 'bottom') leg$h else 0

  area <- c(
    edge / 2 + labh(ylab),                                                # left
    page[[1L]] - edge / 2 - legw,                                         # right
    edge / 2 + cap$height + legh + labh(xlab),                            # bottom
    page[[2L]] - edge / 2 - (if (top$height > 0) top$height + gap else 0) ) # top

  text <- function (x, y, s, pr, ...) graphics::text(
    x / page[[1L]], y / page[[2L]], s, cex = pr$cex, font = pr$font, col = pr$col, xpd = NA, ...)
  y <- page[[2L]] - edge / 2
  if (!is.null(top$main)) {
    text(edge, y, top$main, top$tm, adj = c(0, 1))
    y <- y - plot_n_lines(top$main) * plot_line_h(top$tm$cex) * 1.05 - gap / 2
  }
  if (!is.null(top$sub))     text(edge, y, top$sub, top$ts, adj = c(0, 1))
  if (!is.null(cap$caption)) text(edge, edge / 2, cap$caption, cap$tc, adj = c(0, 0))


  #--------------------------------------------------------
  # The panels: plot regions of one size on a grid, each
  # with the margins its text needs. With a shared axis,
  # only the panels at its edge have tick labels: those of
  # the first column, and those with none below them.
  #--------------------------------------------------------
  tidy_x <- sx && one('xlab')
  tidy_y <- sy && one('ylab')
  edge_x <- if (tidy_x) vapply(seq_len(n), function (k) !any(col == col[[k]] & row == row[[k]] + 1L), logical(1)) else rep(TRUE, n)
  edge_y <- if (tidy_y) col == 1L else rep(TRUE, n)
  bare   <- 0.12
  bot <- if (tidy_x) c(rep(bare, nr - 1L), mai[[1L]]) else rep(mai[[1L]], nr)
  lft <- if (tidy_y) c(mai[[2L]], rep(bare, nc - 1L)) else rep(mai[[2L]], nc)
  rgt <- mai[[4L]]
  pw  <- (area[[2L]] - area[[1L]] - sum(lft) - nc * rgt) / nc
  ph  <- (area[[4L]] - area[[3L]] - sum(bot) - nr * mai[[3L]]) / nr
  x0  <- area[[1L]] + cumsum(lft) + (seq_len(nc) - 1) * (pw + rgt)
  y1  <- area[[4L]] - mai[[3L]] - c(0, cumsum(bot + mai[[3L]])[-nr]) - (seq_len(nr) - 1) * ph

  # The limits again, for panels of this height.
  if (!is.null(lim$ylim)) lim$ylim <- panel_ylim(sized, ph)

  if (plot_has_text(xlab) && !silent)
    text((x0[[1L]] + x0[[nc]] + pw) / 2, area[[3L]], xlab, tl, adj = c(0.5, 1))
  if (plot_has_text(ylab) && !silent)
    text(area[[1L]] - gap / 2, (y1[[1L]] + y1[[nr]] - ph) / 2, ylab, tl, adj = c(0.5, 0), srt = 90)
  if (!is.null(leg)) panel_draw_legend(leg, page, c(area[[2L]] + gap, y1[[1L]]), c((area[[1L]] + area[[2L]]) / 2, edge / 2 + cap$height))

  for (k in seq_len(n)) {
    m <- c(if (edge_x[[k]]) mai[[1L]] else bare, if (edge_y[[k]]) mai[[2L]] else bare, mai[[3L]], rgt)
    x <- x0[[col[[k]]]]
    y <- y1[[row[[k]]]]
    PANEL$now <- list(
      pass = 'draw', title = nms[[shown[[k]]]], sub = !'sub' %in% names(own), mai = m,
      xlab = !one('xlab'), ylab = !one('ylab'), xticks = edge_x[[k]], yticks = edge_y[[k]],
      places = places, keys = keys, lines = lines )
    PANEL$seen <- list()
    panel_cell(c(x - m[[2L]], y - ph - m[[1L]], x + pw + rgt, y + m[[3L]]), page, cex)
    if (ok[[shown[[k]]]]) draw(shown[[k]], c(inner, lim))
    else panel_reason(why[[shown[[k]]]], inner, lim, places, tidy_x, tidy_y, any(unlist(lapply(seen, `[[`, 'exact'))))
  }
  invisible()
}


# The smallest cell, in inches, that a panel is drawn in.
PANEL_MIN <- c(1.4, 1.3)


# The rows and columns of `n` panels on a page of `w` x `h` inches: those
# that give the largest panels, a little wider than high; of equal ones,
# those with the fewest empty cells.
panel_grid <- function (n, w, h) {
  nc   <- seq_len(n)
  nr   <- ceiling(n / nc)
  size <- pmin(w / nc / 1.15, h / nr)
  best <- which(size >= max(size) * (1 - 1e-9))
  k    <- best[[which.min((nc * nr)[best])]]
  c(nr[[k]], nc[[k]])
}


# Makes `rect` (x0, y0, x1, y1 in inches) of a page the next figure, on
# the page that is there; with `first`, on a new one.
panel_cell <- function (rect, page, cex, first = FALSE) {
  graphics::par(mfrow = c(1L, 1L), mai = numeric(4L))
  graphics::par(omi = pmax(0, c(rect[[2L]], rect[[1L]], page[[2L]] - rect[[4L]], page[[1L]] - rect[[3L]])), cex = cex)
  if (!first) graphics::par(new = TRUE)
  invisible()
}


# Evaluates `expr` with a null device of `page`'s size, and the graphical
# parameters `op`, as the current one.
panel_null_device <- function (page, op, expr) {
  cur <- grDevices::dev.cur()
  grDevices::pdf(NULL, width = page[[1L]], height = page[[2L]], pointsize = op$ps)
  on.exit({ grDevices::dev.off(); grDevices::dev.set(cur) })
  graphics::par(op[c('las', 'mgp', 'tcl', 'tck', 'cex.axis', 'cex.lab', 'cex.main', 'cex.sub',
                     'font.axis', 'font.lab', 'font.main', 'font.sub', 'xaxs', 'yaxs')])
  expr
}


# The limits that give an axis (`xy`, 'x' or 'y') the extent `usr`:
# without the 4% that a plot adds at each end.
panel_range <- function (usr, xy) {
  if (graphics::par(paste0(xy, 'axs')) == 'r') usr <- usr + c(1, -1) * diff(usr) * 0.04 / 1.08
  if (graphics::par(paste0(xy, 'log'))) 10^usr else usr
}


# The y limits that hold every panel's: the lowest and highest, and above
# them the room that each panel's brackets take over its data, in inches,
# in plots `ph` inches high.
panel_ylim <- function (sees, ph) {
  lo   <- min(vapply(sees, function (s) min(s$y), 0))
  hi   <- vapply(sees, function (s) {
    if (is.null(s$above)) return (max(s$y))
    # top + inches * (hi - lo) * 1.08 / height = hi
    f <- min(1.08 * s$above$inches / ph, 0.8)
    (s$above$top - f * lo) / (1 - f)
  }, 0)
  c(lo, max(hi))
}


# The categories of every panel, `sets` (NULL where a panel has none), in
# their own order: the first of `orders` that has the most of them; those
# it doesn't have last.
panel_union <- function (sets, orders) {
  all <- unique(unlist(sets))
  if (is.null(all) || !length(orders)) return (all)
  known <- vapply(orders, function (o) sum(all %in% o), 0L)
  all[order(match(all, orders[[which.max(known)]]))]
}


# The panels' legend, laid out for the figure: that of the first panel with
# the most entries (each has every group, when the panels share them). NULL
# when they have none.
panel_figure_legend <- function (seen, page) {
  specs <- Filter(Negate(is.null), lapply(seen, `[[`, 'legend'))
  if (!length(specs)) return (NULL)
  s <- specs[[which.max(vapply(specs, function (s) length(s$labels), 0L))]]
  do.call(plot_legend_spec, c(
    list(s$side, s$labels, title = s$title, cex = s$cex), s$keys ))
}

panel_draw_legend <- function (leg, page, right, bottom) {
  at <- if (leg$side == 'right') right else bottom
  do.call(graphics::legend, c(
    list(at[[1L]] / page[[1L]], at[[2L]] / page[[2L]], legend = leg$labels), leg$keys,
    list(title = leg$title, ncol = leg$ncol, cex = leg$cex, bty = 'n', xpd = NA,
         xjust = if (leg$side == 'right') 0 else 0.5, yjust = if (leg$side == 'right') 1 else 0) ))
  invisible()
}


# The panel of a level that couldn't be tested: its title, and why (the text
# `reason`), with the axes that the panels share (`limits`, `places`).
panel_reason <- function (reason, args, limits, places, share_x, share_y, exact = FALSE) {
  las  <- plot_arg(args, 'las', 1)
  ylim <- if (share_y && !is.null(limits$ylim)) limits$ylim
  xlim <- if (share_x && !is.null(places)) c(0.5, length(places) + 0.5) else if (share_x) limits$xlim
  fr <- plot_frame(
    main = '', args = c(args[intersect(names(args), c('ann', 'axes', 'xaxt', 'yaxt', 'cex.main', 'font.main', 'col.main', 'cex.axis'))], list(las = las)),
    xlim = xlim, ylim = ylim, xaxis = !is.null(xlim), yaxis = !is.null(ylim),
    xcat = if (share_x && !is.null(places)) list(at = seq_along(places), labels = places) )
  graphics::plot.window(xlim %||% c(0, 1), ylim %||% c(0, 1), yaxs = if (exact) 'i' else graphics::par('yaxs'))
  if (!is.null(xlim) && is.null(places) && fr$xaxis && !fr$xbare) graphics::axis(1, las = las)
  if (fr$yaxis && !fr$ybare) graphics::axis(2, las = las)
  graphics::box(col = 'grey80')
  pin <- graphics::par('pin')
  usr <- graphics::par('usr')
  cex <- 0.8
  txt <- plot_fit_text(gsub('`', '', reason, fixed = TRUE), 0.88 * pin[[1L]], cex)
  # As much of the reason as the panel holds.
  most  <- max(1L, floor(0.94 * pin[[2L]] / plot_line_h(cex)))
  lines <- strsplit(txt, '\n', fixed = TRUE)[[1L]]
  if (length(lines) > most) lines <- c(lines[seq_len(most - 1L)], '...')
  graphics::text(mean(usr[1:2]), mean(usr[3:4]), paste(lines, collapse = '\n'), cex = cex, col = 'grey40', xpd = NA)
  plot_annotate(fr)
  invisible()
}
