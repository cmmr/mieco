# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# The figures of split results (R/split.r): a panel per level, or one figure with the
# levels inside it (?mieco_split, "Plots"). The core lays them out (src/core/figure_panels.c,
# plot_split.c). What is here draws over the panels that are on the page (`add = TRUE`).


# The panels last drawn (core_replay()), for panel_add(): list(panels, by level list(ok,
# rect, mai, usr); page; cex; dev; usr), or NULL.
PANEL <- new.env(parent = emptyenv())
PANEL$last <- NULL


#------------------------------------------------------------------------------
# Draws the split result `x` as plot `type`: called by plot_route(), with
# the user's arguments `args` (list(...)).
#------------------------------------------------------------------------------
SPLIT_PLOT_ARGS <- c('panels', 'max_panels', 'shared_axes')

plot_split <- function (x, type, args, panels = NULL, max_panels = 12L, shared_axes = NULL) {

  f      <- mieco_method('plot', x)
  # (Its `type` first, so that `groups` given by position isn't taken for it.)
  typed  <- 'type' %in% names(formals(f)) && !'type' %in% names(args)
  args   <- plot_name_args(f, c(args, if (typed) list(type = type)))
  if (typed) args$type <- NULL
  if (!isTRUE(args$add)) {
    own <- list(panels = panels, shared_axes = shared_axes)
    if (!missing(max_panels)) own['max_panels'] <- list(max_panels)
    return (core_plot(x, type, c(args, own)))
  }

  # Over the panels that are there. split_args_mieco_<kind>(x, levels, args): list(args,
  # those that every panel takes; each, by level (its number), those of its own; skip, by
  # level, why its result has nothing to draw).
  info  <- split_info(x)
  shown <- panel_choice(info, panels, max_panels)
  each  <- list()
  own   <- mieco_method('split_args', x)
  if (!is.null(own)) {
    res  <- own(x, shown, args)
    args <- res$args
    each <- res$each
    if (!is.null(res$skip)) info$levels$tested <- info$levels$tested & is.na(res$skip)
  }
  panel_add(info, shown, function (i, a) {
    a[names(each[[as.character(i)]])] <- each[[as.character(i)]]
    core_plot(split_fit(x, i), type, a)
  }, args)
  invisible(x)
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


# The caption's words for the levels left out: `n` of `of` shown.
panel_left_out <- function (info, n, of) {
  if (n < of) sprintf('the first %d of %d levels of %s', n, of, split_label(info))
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


# Makes `rect` (x0, y0, x1, y1 in inches) of a page the next figure, on
# the page that is there; with `first`, on a new one.
panel_cell <- function (rect, page, cex, first = FALSE) {
  graphics::par(mfrow = c(1L, 1L), mai = numeric(4L))
  graphics::par(omi = pmax(0, c(rect[[2L]], rect[[1L]], page[[2L]] - rect[[4L]], page[[1L]] - rect[[3L]])), cex = cex)
  if (!first) graphics::par(new = TRUE)
  invisible()
}
