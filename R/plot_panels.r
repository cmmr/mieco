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
#   panel_see('names', TRUE)  That what is under the x axis (samples, their
#                   groups) is the panel's own, though the axis be shared.
#   panel_about()   What every panel compares: the figure's subtitle, when it
#                   is the same in all.
#
# A drawing function whose arguments hold something for every sample or every
# level (an ordination's `groups` and `data`) has a function
# split_args_mieco_<kind>(), which gives each panel its own: see plot_split().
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
PANEL$last <- NULL   # the panels last drawn, for panel_add()

plot_in_panel <- function () !is.null(PANEL$now)

# Whether this is one panel of several: what is only its own (its number of
# samples) doesn't go into the figure's one caption or legend.
panel_is_one <- function () plot_in_panel() && PANEL$now$pass != 'plain'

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
  # (plot_do() asks too, with none, after a drawing that has its own.)
  if (!is.null(legend)) panel_see('legend', legend)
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

# The panel's axes, for those of a panel that has nothing to draw: ticks at
# given places (`xcat`, `ycat`), or logarithmic.
panel_axes <- function (xcat, ycat, log) {
  if (plot_in_panel()) panel_see('axes', list(xcat = xcat, ycat = ycat, log = log))
  invisible()
}

# The least of a number that every panel computes for itself, and that they
# must agree on (where a zero goes on a logarithmic axis).
panel_least <- function (v) {
  if (!panel_is_one()) return (v)
  panel_see('least', v)
  min(v, PANEL$now$least)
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

  info   <- split_info(x)
  kind   <- mieco_kind(x)
  # The core draws some (R/plot_core.r).
  f      <- mieco_method('plot', x)
  if (core_draws(x, type, named <- plot_name_args(f, args))) {
    own <- list(panels = panels, shared_axes = shared_axes)
    if (!missing(max_panels)) own['max_panels'] <- list(max_panels)
    return (core_plot(x, type, c(named, own)))
  }
  # A row per level takes less room than a panel.
  if (missing(max_panels) && type %in% c('dotchart', 'partition')) max_panels <- SPLIT_MAX_ROWS
  shown  <- panel_choice(info, panels, max_panels)
  n      <- attr(shown, 'of')
  tier   <- split_plot_tier(kind, type)
  if (tier == 'combined' && !is.null(shared_axes))
    stop_input('`shared_axes` is for plots with a panel per level: plot_', type, '() draws one figure.', arg = 'shared_axes')
  shared <- panel_shared(shared_axes, split_axes(kind, type))
  attr(shown, 'of') <- NULL

  # Levels of one group each: one figure of them, with a bar (say) per level
  # rather than a panel with one bar.
  merge <- mieco_method('split_merge', x)
  one   <- if (tier == 'panels' && !is.null(merge) && length(shown) > 1L && is.null(shared_axes)) merge(x, type)

  if (tier == 'combined')
    do.call(mieco_method('plot_combined', x), c(list(x, type = type, .levels = shown, .of = n), args))
  else if (!is.null(one)) {
    # (Bars take less room than panels; as many curves can't be told apart.)
    if (missing(max_panels) && type != 'curve') shown <- panel_choice(info, panels, SPLIT_MAX_ROWS)
    plot_split_merged(x, type, one, shown, n, args)
  }
  else {
    f    <- mieco_method('plot', x)
    # (With its `type`, so that `groups` given by position isn't taken for it.)
    typed <- 'type' %in% names(formals(f)) && !'type' %in% names(args)
    args  <- plot_name_args(f, c(args, if (typed) list(type = type)))
    if (typed) args$type <- NULL
    each <- list()
    # A level whose own result doesn't have the plot (no permutation gave a
    # statistic).
    has  <- vapply(attr(x, 'fits', exact = TRUE), function (f) type %in% mieco_plots(f), NA)
    skip <- if (!all(has)) ifelse(split_names(info) %in% names(has)[!has], 'It has nothing to draw here.', NA_character_)
    # split_args_mieco_<kind>(x, levels, args): list(args, those that every
    # panel takes; each, by level (its number), those of its own; skip, as
    # plot_panels()'s).
    own <- mieco_method('split_args', x)
    if (!is.null(own)) {
      res  <- own(x, shown, args)
      args <- res$args
      each <- res$each
      skip <- res$skip %||% skip
    }
    draw <- function (i, a) {
      if ('type' %in% names(formals(f))) a$type <- a$type %||% type
      a[names(each[[as.character(i)]])] <- each[[as.character(i)]]
      if (isTRUE(a$add) && core_draws(split_fit(x, i), type, a)) return (core_plot(split_fit(x, i), type, a))
      do.call(f, c(list(split_fit(x, i)), a))
    }
    if (split_free(kind, type)) info$note <- 'each panel is an ordination of its own, whose axes have an arbitrary direction'
    if (isTRUE(args$add)) {
      if (!is.null(skip)) info$levels$tested <- info$levels$tested & is.na(skip)
      panel_add(info, shown, draw, args)
    }
    else plot_panels(info, shown, n, draw, args, shared, skip)
  }
  invisible(x)
}


# Draws a split result whose levels have one group each as the plot `type` of
# the plain result of all of them: `one` (split_merge_mieco_<kind>()) is a
# function of the levels' names that gives it, with the levels as its groups.
plot_split_merged <- function (x, type, one, shown, of, args) {
  info <- split_info(x)
  nms  <- split_names(info)[shown]
  bad  <- !info$levels$tested[shown]
  if (all(bad)) stop_input('None of these levels has a result to plot: ', name_list(nms), '.', arg = 'panels')
  on.exit({ PANEL$now <- PANEL$seen <- NULL })
  PANEL$now <- list(
    pass = 'plain', title = split_title('', info), p_note = split_adjust_text(info),
    note = c(if (any(bad)) paste0(split_untested(info), ': ', name_list(nms[bad])),
             panel_left_out(info, length(shown), of)) )
  PANEL$seen <- list()
  do.call(mieco_method('plot', x), c(list(one(nms), type = type), args))
}

# The rows of `tables` (each level's, by name; a data frame each, with the row
# to take first) for the levels `nms`, as one table whose `group` is the
# level: NA in one without a result.
split_merge_rows <- function (tables, nms) {
  out <- do.call(rbind, lapply(nms, function (l) if (is.null(tables[[l]])) tables[[1L]][NA_integer_, ] else tables[[l]][1L, ]))
  out$group <- nms
  rownames(out) <- NULL
  out
}

# The result `fit` with `rows` as its table.
split_with_rows <- function (fit, rows) {
  a <- attributes(fit)
  a$names     <- names(rows)
  a$row.names <- seq_len(nrow(rows))
  attributes(rows) <- a
  rows
}


# The most levels of a figure with a row for each (fewer where the page is too
# small).
SPLIT_MAX_ROWS <- 50L


# For a function that draws without making a result (plot_composition()): the
# panels of the levels of `info`, which draw(i, args) draws. Their axes are
# shared as `share` says, unless the user does.
plot_split_panels <- function (info, draw, args, share, panels = NULL, max_panels = 12L, shared_axes = NULL) {
  shown <- panel_choice(info, panels, max_panels)
  n     <- attr(shown, 'of')
  attr(shown, 'of') <- NULL
  plot_panels(info, shown, n, draw, args, panel_shared(shared_axes, share))
}


# The levels to draw, for the user's `panels` and `max_panels`: their
# positions, with the number asked for as attribute `of`.
panel_choice <- function (info, panels, max_panels) {
  shown <- if (is.null(panels)) seq_len(nrow(info$levels)) else split_pick(panels, info, 'panels')
  if (!is.numeric(max_panels) || length(max_panels) != 1L || is.na(max_panels) || max_panels < 1)
    stop_input('`max_panels` must be a number of at least 1.', arg = 'max_panels')
  n <- length(shown)
  structure(shown[seq_len(min(n, floor(max_panels)))], of = n)
}

# The user's `shared_axes`, or else `default`.
panel_shared <- function (shared, default) {
  if (is.null(shared)) return (default)
  if (!is.character(shared) || length(shared) != 1L || !shared %in% c('both', 'x', 'y', 'none'))
    stop_input("`shared_axes` must be 'both', 'x', 'y' or 'none'.", arg = 'shared_axes')
  shared
}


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
#   again   TRUE to use the page that a first try has begun.
#------------------------------------------------------------------------------
plot_panels <- function (info, shown, of, draw, args, shared, skip = NULL, again = FALSE) {

  nms  <- split_names(info)
  ok   <- info$levels$tested
  note <- split_adjust_text(info)
  why  <- paste0(split_untested(info), ': ', info$levels$reason)
  if (!is.null(skip)) {
    why[ok] <- skip[ok]
    ok      <- ok & is.na(skip)
  }

  # Several levels, one after another, share R's graphical state.
  op <- graphics::par(no.readonly = TRUE)
  on.exit({ PANEL$now <- PANEL$seen <- NULL })
  PANEL$last <- NULL
  none <- list(main = NULL, sub = NULL, caption = NULL)

  # One level: an ordinary plot, titled with it.
  if (length(shown) == 1L && ok[[shown]]) {
    PANEL$now <- list(
      pass  = 'plain', p_note = note, note = panel_left_out(info, 1L, of),
      title = paste0(', ', if (is.null(info$by)) '' else paste0(info$by, ': '), nms[[shown]]) )
    if (again) graphics::par(new = TRUE)
    return (draw(shown, args))
  }
  own    <- args[intersect(names(args), names(none))]
  inner  <- args[!names(args) %in% names(none)]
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
    stop_input('None of these levels ', if (split_untested(info) == 'Not tested') 'could be tested' else 'has a result to plot',
               ': ', name_list(nms[shown]), '.', arg = 'panels')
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
    least  <- NULL
    own_x  <- own_y <- FALSE
    for (pass in 1:3) for (k in which(ok[shown])) {
      # First as each panel would be; then with every panel's categories;
      # then with the axes' limits too, for the margins they need.
      PANEL$now <- list(pass = 'measure', title = nms[[shown[[k]]]], sub = !'sub' %in% names(own),
                        xlab = own_x, ylab = own_y, xticks = TRUE, yticks = TRUE, places = places, keys = keys, lines = lines, least = least)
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
        least <- unlist(lapply(sees, `[[`, 'least'))
        if (!is.null(least)) least <- min(least)
        # Axis titles that differ between the panels are each panel's own.
        own_x <- !panel_one(sees, 'xlab')
        own_y <- !panel_one(sees, 'ylab')
        # The legend takes its place beside the panels.
        graphics::par(mfrow = c(1L, 1L), omi = numeric(4L), mai = numeric(4L), cex = 1)
        leg <- panel_figure_legend(Filter(Negate(is.null), sees), page)
        if (!is.null(leg) && leg$side == 'right')  cell[[1L]] <- (page[[1L]] - leg$w) / nc
        if (!is.null(leg) && leg$side == 'bottom') cell[[2L]] <- (page[[2L]] - 0.8 - leg$h) / nr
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
  one  <- function (nm) panel_one(seen, nm)
  same <- function (nm) if (one(nm)) seen[[1L]][[nm]]
  part <- function (nm, default) if (nm %in% names(own)) own[[nm]] else default
  xlab <- same('xlab')
  ylab <- same('ylab')
  main <- same('main')
  if (is.null(main)) main <- seen[[1L]]$main  # nocov: every level of an alpha test has the same title
  left_out <- panel_left_out(info, n, of)
  caption  <- part('caption', panel_captions(c(
    unlist(lapply(seen, `[[`, 'caption')), if (any(unlist(lapply(seen, `[[`, 'p')))) note, if (n > 1L) info$note, left_out )))

  graphics::par(mfrow = c(1L, 1L), omi = numeric(4L), mai = numeric(4L), cex = 1)
  on.exit(graphics::par(op[c('mfrow', 'oma', 'mar', 'cex', 'mgp')]), add = TRUE)
  if (again) graphics::par(new = TRUE)  # on the page that is there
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

  #--------------------------------------------------------
  # The panels: plot regions of one size on a grid, each
  # with the margins its text needs. With a shared axis,
  # only the panels at its edge have tick labels: those of
  # the first column, and those with none below them (but
  # every panel, where what is under them is its own).
  #--------------------------------------------------------
  tidy_x <- sx && one('xlab') && !any(unlist(lapply(seen, `[[`, 'names')))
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

  # Too small a page for the panels' subtitles: without them; or for so many
  # panels: fewer; the last as an ordinary plot.
  if (min(pw, ph) < 0.25) {
    if (lines > 0L && !'sub' %in% names(own)) args$sub <- ''
    else shown <- shown[seq_len(max(1L, n - 1L))]
    return (plot_panels(info, shown, of, draw, args, shared, skip, again = TRUE))
  }

  text <- function (x, y, s, pr, ...) graphics::text(
    x / page[[1L]], y / page[[2L]], s, cex = pr$cex, font = pr$font, col = pr$col, xpd = NA, ...)
  y <- page[[2L]] - edge / 2
  if (!is.null(top$main)) {
    text(edge, y, top$main, top$tm, adj = c(0, 1))
    y <- y - plot_n_lines(top$main) * plot_line_h(top$tm$cex) * 1.05 - gap / 2
  }
  if (!is.null(top$sub))     text(edge, y, top$sub, top$ts, adj = c(0, 1))
  if (!is.null(cap$caption)) text(edge, edge / 2, cap$caption, cap$tc, adj = c(0, 0))

  # The limits again, for panels of this height.
  if (!is.null(lim$ylim)) lim$ylim <- panel_ylim(sized, ph)

  if (plot_has_text(xlab) && !silent)
    text((x0[[1L]] + x0[[nc]] + pw) / 2, area[[3L]], xlab, tl, adj = c(0.5, 1))
  if (plot_has_text(ylab) && !silent)
    text(area[[1L]] - gap / 2, (y1[[1L]] + y1[[nr]] - ph) / 2, ylab, tl, adj = c(0.5, 0), srt = 90)
  if (!is.null(leg)) panel_draw_legend(leg, page, c(area[[2L]] + gap, y1[[1L]]), c((area[[1L]] + area[[2L]]) / 2, edge / 2 + cap$height))

  last <- list()
  for (k in seq_len(n)) {
    m <- c(if (edge_x[[k]]) mai[[1L]] else bare, if (edge_y[[k]]) mai[[2L]] else bare, mai[[3L]], rgt)
    x <- x0[[col[[k]]]]
    y <- y1[[row[[k]]]]
    PANEL$now <- list(
      pass = 'draw', title = nms[[shown[[k]]]], sub = !'sub' %in% names(own), mai = m,
      xlab = !one('xlab'), ylab = !one('ylab'), xticks = edge_x[[k]], yticks = edge_y[[k]],
      places = places, keys = keys, lines = lines, least = least )
    PANEL$seen <- list()
    rect <- c(x - m[[2L]], y - ph - m[[1L]], x + pw + rgt, y + m[[3L]])
    panel_cell(rect, page, cex)
    if (ok[[shown[[k]]]]) draw(shown[[k]], c(inner, lim))
    else panel_reason(why[[shown[[k]]]], inner, lim, places, tidy_x, tidy_y, any(unlist(lapply(seen, `[[`, 'exact'))), seen[[1L]]$axes)
    last[[nms[[shown[[k]]]]]] <- list(
      rect = rect, mai = graphics::par('mai'), usr = graphics::par('usr'), ok = ok[[shown[[k]]]] )
  }
  # What panel_add() needs to draw over these panels.
  PANEL$last <- list(
    panels = last, page = page, cex = cex, dev = grDevices::dev.cur(), usr = graphics::par('usr') )
  invisible()
}


# Draws over the panels that are on the page (`add = TRUE`): over each
# panel, the same level of this result, in the panel's coordinates.
panel_add <- function (info, shown, draw, args) {
  nms  <- split_names(info)
  last <- PANEL$last
  here <- !is.null(last) && identical(last$dev, grDevices::dev.cur()) &&
    identical(last$page, graphics::par('din')) && identical(last$usr, graphics::par('usr'))

  # Over an ordinary plot (of one level), one level.
  if (!here && length(shown) == 1L && info$levels$tested[[shown]]) return (draw(shown, args))
  at <- shown[nms[shown] %in% names(last$panels)]
  if (!here || !length(at))
    stop_input(
      '`add = TRUE` draws over the panels of the same levels: draw those first, such as with ',
      'plot_scatter() of the split ordination, or choose one level with `panels`.', arg = 'add' )

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op[c('mfrow', 'oma', 'mar', 'cex', 'mgp')]))
  for (i in at) {
    p <- last$panels[[nms[[i]]]]
    if (!p$ok || !info$levels$tested[[i]]) next
    panel_cell(p$rect, last$page, last$cex)
    graphics::par(mai = p$mai)
    graphics::plot.new()
    graphics::plot.window(p$usr[1:2], p$usr[3:4], xaxs = 'i', yaxs = 'i')
    draw(i, args)
  }
  PANEL$last$usr <- graphics::par('usr')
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


# Whether `nm` is the same in what the measuring pass saw of every panel.
panel_one <- function (sees, nm) length(unique(lapply(Filter(Negate(is.null), sees), `[[`, nm))) == 1L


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
  # (On the side asked for: a cell may have had no room for it there.)
  do.call(plot_legend_spec, c(
    list(s$asked %||% s$side, s$labels, title = s$title, cex = s$cex), s$keys ))
}

panel_draw_legend <- function (leg, page, right, bottom) {
  at <- if (leg$side == 'right') right else bottom
  do.call(graphics::legend, c(
    list(at[[1L]] / page[[1L]], at[[2L]] / page[[2L]], legend = leg$labels), leg$keys,
    list(title = leg$title, ncol = leg$ncol, cex = leg$cex, bty = 'n', xpd = NA,
         xjust = if (leg$side == 'right') 0 else 0.5, yjust = if (leg$side == 'right') 1 else 0) ))
  invisible()
}


# The panel of a level that couldn't be tested: its title, and why (`reason`,
# such as "Not tested: `groups` must have ..."), with the axes that the panels share (`limits`, `places`).
# `axes`: what panel_axes() kept of the other panels'.
panel_reason <- function (reason, args, limits, places, share_x, share_y, exact = FALSE, axes = NULL) {
  las  <- plot_arg(args, 'las', 1)
  ylim <- if (share_y) limits$ylim %||% args$ylim
  xlim <- if (share_x && !is.null(places)) c(0.5, length(places) + 0.5) else if (share_x) limits$xlim %||% args$xlim
  fr <- plot_frame(
    main = '', args = c(args[intersect(names(args), c('ann', 'axes', 'xaxt', 'yaxt', 'cex.main', 'font.main', 'col.main', 'cex.axis'))], list(las = las)),
    xlim = xlim, ylim = ylim, xaxis = !is.null(xlim), yaxis = !is.null(ylim),
    xcat = if (share_x && !is.null(places)) list(at = seq_along(places), labels = places) else if (!is.null(xlim)) axes$xcat,
    ycat = if (!is.null(ylim)) axes$ycat )
  # (A logarithmic axis, where the panels share it.)
  log <- paste(c(if (!is.null(xlim)) 'x', if (!is.null(ylim)) 'y'), collapse = '')
  log <- gsub(sprintf('[^%s]', if (nzchar(log)) log else ' '), '', axes$log %||% '')
  graphics::plot.window(xlim %||% c(0, 1), ylim %||% c(0, 1), log = log, yaxs = if (exact) 'i' else graphics::par('yaxs'))
  if (!is.null(xlim) && is.null(places) && is.null(axes$xcat) && fr$xaxis && !fr$xbare) graphics::axis(1, las = las)
  if (fr$yaxis && is.null(axes$ycat) && !fr$ybare) graphics::axis(2, las = las)
  graphics::box(col = 'grey80')
  pin <- graphics::par('pin')
  usr <- graphics::par('usr')
  cex <- 0.8
  txt <- plot_fit_text(gsub('`', '', reason, fixed = TRUE), 0.88 * pin[[1L]], cex)
  # As much of the reason as the panel holds.
  most  <- max(1L, floor(0.94 * pin[[2L]] / plot_line_h(cex)))
  lines <- strsplit(txt, '\n', fixed = TRUE)[[1L]]
  if (length(lines) > most) lines <- c(lines[seq_len(most - 1L)], '...')
  mid <- c(mean(usr[1:2]), mean(usr[3:4]))
  if (graphics::par('xlog')) mid[[1L]] <- 10 ^ mid[[1L]]
  if (graphics::par('ylog')) mid[[2L]] <- 10 ^ mid[[2L]]  # nocov: no plot has such a y axis yet
  graphics::text(mid[[1L]], mid[[2L]], paste(lines, collapse = '\n'), cex = cex, col = 'grey40', xpd = NA)
  plot_annotate(fr)
  invisible()
}
