# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# plot_venn(layout = 'proportional'): Venn diagrams whose regions have areas
# in proportion to their values (area-proportional Euler diagrams). The fit
# is src/core/euler.c's, which follows eunoia 1.12.1 (MIT; see that file, and
# plans/venn_proportional.md); here are how the figure is turned and its
# parts set side by side (after eunoia's src/fitter/normalize.rs and
# packing.rs), and where the labels go.
#
# A region is an integer mask: bit i - 1 is on when it is inside set i. The
# values of the 2^k - 1 regions of k sets are vectors by mask.


# eunoia's loss functions that are ported, in src/core/euler.c's order.
EULER_LOSSES <- c('sum_squared', 'sum_absolute', 'sum_squared_region_error',
                  'sum_absolute_region_error', 'stress', 'log_sum_absolute')

# How many times the fit starts over (src/core/euler.c): after this many, more
# hardly ever find a better one (plans/venn_proportional.md).
EULER_STARTS <- 60L


# Which of k sets each region is in: a logical matrix, regions x sets.
euler_sets <- function (k) {
  mask <- seq_len(2L ^ k - 1L)
  matrix(bitwAnd(rep(mask, k), rep(2L ^ (seq_len(k) - 1L), each = length(mask))) > 0L, ncol = k)
}

# The mask of a region given as the numbers of its sets.
euler_mask <- function (sets) sum(2L ^ (sets - 1L))


# The ellipses of k sets whose regions have the areas `want` (by mask, none
# negative, some positive in every set), as nearly as `shape` allows. Returns
# a list: `shapes` (a row per set: x, y, a, b, angle in degrees), `area`
# (the regions' areas, in `want`'s units), `region_error` (the difference of
# their shares of the total), `stress` and `diag_error` (eunoia's
# src/fitter/layout.rs: venneuler's stress, and eulerAPE's largest region
# error).
euler_layout <- function (want, shape = 'circle', loss = 'sum_squared') {

  k     <- as.integer(log2(length(want) + 1))
  total <- sum(want)
  share <- want / total
  sets  <- euler_sets(k)

  # A Venn diagram is one of the starts, when every two sets meet.
  meet <- crossprod(sets * share, sets) > 0
  venn <- if (k > 1L && all(meet)) venn_layout(k)$shapes
  if (!is.null(venn)) venn[, 'angle'] <- venn[, 'angle'] * pi / 180

  fit <- .Call(
    C_euler_fit, as.double(want), identical(shape, 'ellipse'), venn,
    EULER_STARTS, match(loss, EULER_LOSSES) )
  m    <- euler_arrange(fit[[1L]])
  area <- pmax(.Call(C_euler_areas, m), 0)

  err  <- abs(area / sum(area) - share)
  beta <- sum(area * share) / sum(share ^ 2)
  m[, 5L]     <- ifelse(m[, 3L] - m[, 4L] < 1e-9 * m[, 3L], 0, (m[, 5L] * 180 / pi) %% 180)
  dimnames(m) <- list(NULL, c('x', 'y', 'a', 'b', 'angle'))
  list(
    shapes = m, area = area * total, region_error = err, diag_error = max(err),
    stress = sum((area - beta * share) ^ 2) / sum(area ^ 2) )
}


# The ellipses `m` turned by `angle` about the origin, and mirrored across
# the x axis when `flip`.
euler_turn <- function (m, angle, flip = FALSE) {
  at <- cbind(m[, 1L] * cos(angle) - m[, 2L] * sin(angle), m[, 1L] * sin(angle) + m[, 2L] * cos(angle))
  m[, 1:2] <- at
  m[, 5L]  <- m[, 5L] + angle
  if (flip) m[, c(2L, 5L)] <- -m[, c(2L, 5L)]
  m
}

# The box around each ellipse: x0, x1, y0, y1.
euler_boxes <- function (m) {
  ex <- sqrt((m[, 3L] * cos(m[, 5L])) ^ 2 + (m[, 4L] * sin(m[, 5L])) ^ 2)
  ey <- sqrt((m[, 3L] * sin(m[, 5L])) ^ 2 + (m[, 4L] * cos(m[, 5L])) ^ 2)
  cbind(m[, 1L] - ex, m[, 1L] + ex, m[, 2L] - ey, m[, 2L] + ey)
}

# The box around them all.
euler_box <- function (b) c(min(b[, 1L]), max(b[, 2L]), min(b[, 3L]), max(b[, 4L]))


# A fit's place on the page is arbitrary. Here: a set alone inside another is
# moved off its middle, for room beside it; each group of sets that meet is
# turned so that its first two are level, the first at the left, and the rest
# below them (as in the fixed layout); and the groups are set side by side.
euler_arrange <- function (m) {

  k    <- nrow(m)
  sets <- euler_sets(k)
  area <- .Call(C_euler_areas, m)
  tiny <- 1e-10
  on   <- area > tiny
  size <- colSums(sets * pmax(area, 0))

  # Which sets each meets, other than itself.
  meet <- crossprod(sets * on, sets) > 0
  diag(meet) <- FALSE

  # The sets inside others, and the smallest set around each. One that meets
  # no set but those and the ones inside itself can move, with these.
  within <- meet & crossprod(sets * on, !sets) == 0 & outer(size, size * (1 - 1e-6), `<`)
  parent <- vapply(seq_len(k), function (i) {
    p <- which(within[i, ])
    if (length(p)) p[[which.min(size[p])]] else 0L
  }, 0L)
  for (i in order(-size)) {
    p <- parent[[i]]
    if (p > 0L && sum(parent == p) == 1L && !any(meet[i, ] & !within[i, ] & !within[, i]))
      m <- euler_offset(m, i, which(within[, i]), p, area)
  }

  # The groups of sets that meet, directly or through others.
  grp <- seq_len(k)
  for (i in seq_len(k)) for (j in which(meet[i, ])) grp[grp == grp[[j]]] <- grp[[i]]
  grps <- split(seq_len(k), factor(grp, unique(grp)))

  for (g in grps) {
    v   <- m[g, , drop = FALSE]
    v[, 1:2] <- sweep(v[, 1:2, drop = FALSE], 2L, v[1L, 1:2])
    far <- which(sqrt(v[, 1L] ^ 2 + v[, 2L] ^ 2) > 1e-6 * max(v[, 3L]))
    if (length(far)) {
      v <- euler_turn(v, -atan2(v[far[[1L]], 2L], v[far[[1L]], 1L]))
      if (sum(v[, 2L]) > 1e-9 * max(v[, 3L])) v <- euler_turn(v, 0, flip = TRUE)
    }
    m[g, ] <- v
  }

  # Side by side: rows of a page as wide as the golden ratio, the groups in
  # the sets' order, each in the middle of its cell.
  n    <- length(grps)
  cols <- if (n == 1L) 1L else ceiling(sqrt(n * 1.618))
  bx   <- vapply(grps, function (g) euler_box(euler_boxes(m[g, , drop = FALSE])), numeric(4))
  w    <- bx[2L, ] - bx[1L, ]
  h    <- bx[4L, ] - bx[3L, ]
  pad  <- 0.12 * max(w)
  col  <- (seq_len(n) - 1L) %% cols + 1L
  row  <- (seq_len(n) - 1L) %/% cols + 1L
  cw   <- vapply(seq_len(max(col)), function (i) max(w[col == i]), 0) + pad
  rh   <- vapply(seq_len(max(row)), function (i) max(h[row == i]), 0) + pad
  for (i in seq_len(n)) {
    g <- grps[[i]]
    m[g, 1L] <- m[g, 1L] - (bx[1L, i] + bx[2L, i]) / 2 + sum(cw[seq_len(col[[i]])]) - cw[[col[[i]]]] / 2
    m[g, 2L] <- m[g, 2L] - (bx[3L, i] + bx[4L, i]) / 2 - sum(rh[seq_len(row[[i]])]) + rh[[row[[i]]]] / 2
  }

  bx <- euler_box(euler_boxes(m))
  m[, 1L] <- m[, 1L] - (bx[[1L]] + bx[[2L]]) / 2
  m[, 2L] <- m[, 2L] - (bx[[3L]] + bx[[4L]]) / 2
  m
}


# Ellipse i of `m`, with those inside it, `own`, moved half of the way from
# the middle of p, which it is inside, to its edge, on the side where it is;
# or left where it is when that would change an area.
euler_offset <- function (m, i, own, p, area) {
  move <- function (d, u) {
    by <- m[p, 1:2] + d * u - m[i, 1:2]
    m[c(i, own), 1:2] <- sweep(m[c(i, own), 1:2, drop = FALSE], 2L, by, `+`)
    m
  }
  same <- function (d, u) max(abs(.Call(C_euler_areas, move(d, u)) - area)) < 1e-9
  u <- m[i, 1:2] - m[p, 1:2]
  d <- sqrt(sum(u ^ 2))
  u <- if (d > 1e-6 * m[p, 3L]) u / d else c(1, 0)
  if (!same(0, u)) return (m)
  lo <- 0
  hi <- 2 * m[p, 3L]
  for (it in 1:40) {
    mid <- (lo + hi) / 2
    if (same(mid, u)) lo <- mid else hi <- mid
  }
  if (same(lo / 2, u)) move(lo / 2, u) else m
}



#------------------------------------------------------------------------------
# Drawing
#------------------------------------------------------------------------------

# plot_venn()'s `layout`, `shape` and `loss`, checked (the last two with the
# fixed layout too, which has no use for them): a list. The default of
# each is all of its choices: the first then.
venn_args <- function (layout, shape, loss) {
  pick <- function (v, choices, arg)
    if (identical(v, choices)) choices[[1L]] else plot_choice(v, choices, arg)
  list(
    layout = pick(layout, c('fixed', 'proportional'), 'layout'),
    shape  = pick(shape, c('circle', 'ellipse'), 'shape'),
    loss   = pick(loss, EULER_LOSSES, 'loss') )
}


# "A & B (12), C (3)", or with more than `max`, "..., and 4 more".
euler_list <- function (names, values = NULL, max = 4L) {
  s <- if (is.null(values)) names else sprintf('%s (%s)', names, values)
  n <- length(s)
  if (n > max) s <- c(s[seq_len(max - 1L)], sprintf('and %d more', n - max + 1L))
  paste(s, collapse = ', ')
}


# Draws the regions of the sets `nms`, and returns a data frame of them.
#
# value   The regions' values, by mask: their areas are in proportion to
#         them. None is drawn for a negative or missing one.
# label   What to write in each region; NA for one that isn't in the data.
# sub     Smaller, under it, where there is room: or NULL.
# of      What the areas are in proportion to: "the numbers of features".
# corner  What to write in the corner.
# caption What comes before the notes on the fit.
# shape, loss  As venn_args() gives them.
plot_venn_proportional <- function (
    nms, value, label, sub, of, corner, main, caption, shape, loss, col, args ) {

  k     <- length(nms)
  sets  <- euler_sets(k)
  want  <- ifelse(is.na(value) | value < 0, 0, value)
  want[want < 1e-9 * sum(want)] <- 0      # (too small to have a shape)
  if (!any(want > 0))
    stop_input('layout = "proportional" needs a region whose value is above 0. Use layout = "fixed".', arg = 'layout')

  # A set without a region of its own to draw has no shape.
  keep <- which(colSums(sets * want) > 0)
  sub_mask <- function (mask) euler_mask(which(sets[mask, keep]))
  has  <- which(rowSums(sets[, -keep, drop = FALSE]) == 0)
  to   <- vapply(has, sub_mask, 0)
  fit  <- euler_layout(want[has][order(to)], shape, loss)
  area <- err <- numeric(length(want))
  area[has] <- fit$area[to]
  err[has]  <- fit$region_error[to]

  total <- sum(want)
  names_of <- apply(sets, 1L, function (s) paste(nms[s], collapse = ' & '))
  show  <- area > pmax(1e-6 * total, 0.01 * want)
  in_x  <- !is.na(label)
  lost  <- in_x & !show
  # Overlaps that the shapes can't help but have: "0", or in the caption when
  # there is hardly anything to see.
  extra <- !in_x & area > 1e-4 * total
  zero  <- extra & area > 0.005 * total

  worst <- which.max(round(err, 9))
  notes <- c(
    if (fit$diag_error < 5e-4) sprintf('areas in proportion to %s', of)
    else sprintf(
      'areas in proportion to %s, as nearly as %ss can be%s: largest error %s of the total (%s), stress %s',
      of, shape, if (loss == EULER_LOSSES[[1L]]) '' else sprintf(' (by %s)', loss),
      shared_pct(fit$diag_error), names_of[[worst]], plot_num(fit$stress) ),
    if (any(lost & want > 0))
      sprintf('no room to draw: %s', euler_list(names_of[lost & want > 0], label[lost & want > 0])),
    if (any(lost & want == 0))
      sprintf('not above 0, so not drawn: %s', euler_list(names_of[lost & want == 0], label[lost & want == 0])),
    if (length(keep) < k) sprintf('sets with nothing to draw: %s', euler_list(nms[-keep])),
    if (any(extra & !zero)) sprintf('drawn though empty: %s', euler_list(names_of[extra & !zero])) )

  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    list(
      type = 'n', xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = '', ylab = '',
      main = main, caption = paste(c(caption, notes), collapse = '; ') ),
    frame = TRUE )

  label[zero] <- '0'
  if (!is.null(sub)) sub[!in_x] <- ''
  text <- which(show & !is.na(label))
  shapes <- fit$shapes
  pl <- euler_labels(
    shapes, nms[keep], vapply(text, sub_mask, 0), label[text], if (is.null(sub)) rep('', length(text)) else sub[text] )

  # The window at the labels' scale, `pl$scale` inches to a unit.
  pin <- graphics::par('pin')
  graphics::plot.window(
    pl$at[[1L]] + c(-0.5, 0.5) * pin[[1L]] / pl$scale, pl$at[[2L]] + c(-0.5, 0.5) * pin[[2L]] / pl$scale,
    xaxs = 'i', yaxs = 'i' )
  col <- if (is.null(col)) plot_palette(k) else rep_len(col, k)
  plot_venn_outlines(shapes, col[keep])
  euler_draw_labels(pl, col[keep])

  usr <- graphics::par('usr')
  graphics::text(usr[[2L]], usr[[3L]], corner, adj = c(1, 0), cex = pl$corner_cex, xpd = NA)

  rows <- which(in_x | area > 1e-6 * total)
  out  <- data.frame(
    region = names_of[rows], size = value[rows], area = area[rows], residual = want[rows] - area[rows],
    region_error = err[rows], drawn = show[rows], stringsAsFactors = FALSE )
  attr(out, 'stress')     <- fit$stress
  attr(out, 'diag_error') <- fit$diag_error
  attr(out, 'shape')      <- shape
  attr(out, 'loss')       <- loss
  attr(out, 'shapes')     <- data.frame(set = nms[keep], shapes, stringsAsFactors = FALSE)
  invisible(out)
}


# Where the labels go, in the diagram's units, and the scale (inches to a
# unit) at which the diagram and they fill the plot region.
#
# Each region's label is inside it, where it has the most room, smaller or
# without its second line when need be; else outside, with a line to the
# region. A set's name is outside its shape, touching nothing else; or,
# for a set inside others, further out, with a line to its edge.
euler_labels <- function (shapes, nms, masks, label, sub) {

  m   <- shapes
  m[, 5L] <- m[, 5L] * pi / 180
  k   <- nrow(m)
  n   <- length(masks)
  pin <- graphics::par('pin') - 0.05     # (for the outlines' width)
  bx  <- euler_box(euler_boxes(m))
  W   <- bx[[2L]] - bx[[1L]]
  H   <- bx[[4L]] - bx[[3L]]

  tt    <- seq(0, 2 * pi, length.out = 181L)[-181L]
  outln <- lapply(seq_len(k), function (i) {
    u <- m[i, 3L] * cos(tt); v <- m[i, 4L] * sin(tt); co <- cos(m[i, 5L]); s <- sin(m[i, 5L])
    nx <- cos(tt) / m[i, 3L]; ny <- sin(tt) / m[i, 4L]
    nn <- sqrt(nx ^ 2 + ny ^ 2)
    cbind(m[i, 1L] + u * co - v * s, m[i, 2L] + u * s + v * co, (nx * co - ny * s) / nn, (nx * s + ny * co) / nn)
  })

  # In a small figure, smaller text leaves more of it to the diagram.
  best <- NULL
  for (shrink in c(1, 0.85, 0.7, 0.55)) {

    # The ways to write a region's label, the first that fits is used.
    ways <- list(c(1, 1), c(0.85, 1), c(1, 0), c(0.85, 0), c(0.7, 0))
    if (k > 3L) ways <- lapply(ways, `*`, c(0.9, 1))
    size <- function (way) {
      cex <- way[[1L]] * shrink
      two <- way[[2L]] == 1 & nzchar(sub)
      w1  <- plot_text_w(label, cex)
      w2  <- ifelse(two, plot_text_w(sub, 0.75 * cex), 0)
      list(cex = rep(cex, n), two = two, w = pmax(w1, w2) / 2 + 0.03,
           h = (1 + 0.75 * two) * plot_line_h(cex) * 0.42 + 0.02)
    }
    tried <- lapply(ways, function (w) {
      s <- size(w)
      c(s, list(at = .Call(C_euler_place, m, as.integer(masks), as.double(s$w), as.double(s$h))))
    })

    name_cex <- shrink
    nw  <- plot_text_w(nms, name_cex, 2) / 2 + 0.03
    nh  <- rep(plot_line_h(name_cex) * 0.42 + 0.02, k)
    ch  <- plot_line_h(0.85 * shrink)                    # the corner's
    ph  <- pin[[2L]] - ch

    scale <- min(pin[[1L]] / W, ph / H)
    for (it in 1:12) {
      pl   <- euler_place_all(outln, m, scale, tried, nms, nw, nh)
      box  <- euler_box(rbind(pl$boxes, bx * scale))
      over <- c(box[[2L]] - box[[1L]] - pin[[1L]], box[[4L]] - box[[3L]] - ph)
      if (all(over <= 1e-6) || it == 12L) break
      scale <- scale * min(0.97, max(0.75, 1 - 1.02 * max(over[[1L]] / (W * scale), over[[2L]] / (H * scale), 0)))
    }
    if (is.null(best) || scale > 1.15 * best$scale) {
      pl[c('scale', 'name_cex', 'corner_cex')] <- list(scale, name_cex, 0.85 * shrink)
      pl$at <- c(box[[1L]] + box[[2L]], box[[3L]] + box[[4L]] - ch) / 2 / scale
      best  <- pl
    }
    if (best$scale > 0.6 * min(pin[[1L]] / W, ph / H)) break
  }

  c(best, list(label = label, sub = sub, names = nms))
}


# The labels at `scale`: `region` and `name`, a data frame each, with a row
# per label: its centre x, y; the end of its line x0, y0 and where that starts,
# x1, y1 (NA without one), in the diagram's units; `boxes`: all the labels'
# (x0, x1, y0, y1), in inches from the origin.
euler_place_all <- function (outln, m, scale, tried, nms, nw, nh) {

  k   <- length(outln)
  pts <- do.call(rbind, outln)[, 1:2, drop = FALSE] * scale
  n   <- length(tried[[1L]]$w)
  use <- integer(n)
  for (w in seq_along(tried)) use[use == 0L & tried[[w]]$at[, 3L] * scale >= 1] <- w
  out <- use == 0L
  use[out] <- length(tried) - 1L
  pick <- function (f) vapply(seq_len(n), function (i) as.numeric(f(tried[[use[[i]]]], i)), 0)

  reg <- data.frame(
    x = pick(function (t, i) t$at[i, 1L]), y = pick(function (t, i) t$at[i, 2L]),
    x0 = rep(NA_real_, n), y0 = rep(NA_real_, n), x1 = rep(NA_real_, n), y1 = rep(NA_real_, n),
    cex = pick(function (t, i) t$cex[[i]]), two = pick(function (t, i) t$two[[i]]) == 1,
    w = pick(function (t, i) t$w[[i]]), h = pick(function (t, i) t$h[[i]]) )
  nam <- data.frame(
    x = rep(NA_real_, k), y = NA_real_, x0 = NA_real_, y0 = NA_real_, x1 = NA_real_, y1 = NA_real_, w = nw, h = nh )

  box  <- function (x, y, w, h) cbind(x - w, x + w, y - h, y + h)
  bxs  <- box(reg$x * scale, reg$y * scale, reg$w, reg$h)[!out, , drop = FALSE]
  line <- matrix(numeric(0), 0L, 2L)      # points along the lines drawn so far

  # Whether a box touches a shape, a label or a line.
  hits <- function (b, bxs, line) {
    any(pts[, 1L] > b[[1L]] & pts[, 1L] < b[[2L]] & pts[, 2L] > b[[3L]] & pts[, 2L] < b[[4L]]) ||
      any(bxs[, 1L] < b[[2L]] & bxs[, 2L] > b[[1L]] & bxs[, 3L] < b[[4L]] & bxs[, 4L] > b[[3L]]) ||
      any(line[, 1L] > b[[1L]] & line[, 1L] < b[[2L]] & line[, 2L] > b[[3L]] & line[, 2L] < b[[4L]]) ||
      inside((b[[1L]] + b[[2L]]) / 2 / scale, (b[[3L]] + b[[4L]]) / 2 / scale)
  }
  inside <- function (x, y) {
    dx <- x - m[, 1L]; dy <- y - m[, 2L]; co <- cos(m[, 5L]); s <- sin(m[, 5L])
    any(((co * dx + s * dy) / m[, 3L]) ^ 2 + ((co * dy - s * dx) / m[, 4L]) ^ 2 < 1)
  }
  along <- function (a, b) cbind(seq(a[[1L]], b[[1L]], length.out = 40L), seq(a[[2L]], b[[2L]], length.out = 40L))

  # How far along `u` from `a` a box of half-width w and half-height h first
  # clears everything: at least d0.
  clear <- function (a, u, w, h, d0) {
    lo <- c(pts[, 1L], line[, 1L], bxs[, 1L]) - a[[1L]] - w
    hi <- c(pts[, 1L], line[, 1L], bxs[, 2L]) - a[[1L]] + w
    lw <- c(pts[, 2L], line[, 2L], bxs[, 3L]) - a[[2L]] - h
    up <- c(pts[, 2L], line[, 2L], bxs[, 4L]) - a[[2L]] + h
    # The distances at which it touches each: on both axes at once.
    u  <- ifelse(abs(u) < 1e-9, 1e-9, u)
    i0 <- pmax(pmin(lo / u[[1L]], hi / u[[1L]]), pmin(lw / u[[2L]], up / u[[2L]]))
    i1 <- pmin(pmax(lo / u[[1L]], hi / u[[1L]]), pmax(lw / u[[2L]], up / u[[2L]]))
    on <- which(i0 < i1 & i1 > d0)
    on <- on[order(i0[on])]
    end <- cummax(c(d0, i1[on]))
    for (d in end[c(i0[on], Inf) >= end])
      if (!inside((a[[1L]] + d * u[[1L]]) / scale, (a[[2L]] + d * u[[2L]]) / scale)) return (d)
  }

  # The nearest place outside for a box of half-width w and half-height h,
  # with a line from one of `from` (points and directions, in inches) that
  # crosses as few labels and lines as can be.
  reach <- function (from, w, h) {
    best <- NULL
    for (i in seq_len(nrow(from))) {
      a <- from[i, 1:2]; u <- from[i, 3:4]
      d <- clear(a, u, w + 0.02, h + 0.02, 0.12 + abs(u[[1L]]) * w + abs(u[[2L]]) * h)
      if (!is.null(best) && d >= best$cost) next
      # The line stops at the label's edge.
      end  <- a + u * (d - min(c(w, h) / pmax(abs(u), 1e-9)))
      ln   <- along(a, end)
      over <- sum(apply(bxs, 1L, function (b)
        any(ln[, 1L] > b[[1L]] & ln[, 1L] < b[[2L]] & ln[, 2L] > b[[3L]] & ln[, 2L] < b[[4L]])))
      near <- nrow(line) > 0L && min(outer(ln[, 1L], line[, 1L], `-`) ^ 2 + outer(ln[, 2L], line[, 2L], `-`) ^ 2) < 0.03 ^ 2
      cost <- d + over + near
      if (is.null(best) || cost < best$cost - 1e-6) best <- list(cost = cost, at = a + d * u, end = end, from = a, ln = ln)
    }
    best
  }

  # The names: beside the shape, away from the others, above it, or below it
  # when it is among the lowest.
  mid  <- colMeans(m[, 1:2, drop = FALSE])
  span <- diff(range(m[, 2L]))
  late <- integer(0)
  for (i in seq_len(k)) {
    o   <- outln[[i]]
    away <- m[i, 1:2] - mid
    away <- if (sum(away ^ 2) > 1e-6) away / sqrt(sum(away ^ 2)) else c(0, 0)
    up   <- if (away[[2L]] < 0 && mid[[2L]] - m[i, 2L] > 0.25 * span) -1 else 1
    cost <- -o[, 4L] * up - 0.6 * (o[, 3L] * away[[1L]] + o[, 4L] * away[[2L]])
    # (Not where another shape is as near: whose name would it be?)
    shut <- FALSE
    if (k > 1L) {
      oth  <- do.call(rbind, outln[-i])
      gap  <- sqrt(apply(outer(o[, 1L], oth[, 1L], `-`) ^ 2 + outer(o[, 2L], oth[, 2L], `-`) ^ 2, 1L, min)) * scale
      cost <- cost + pmax(0, 1 - gap / 0.5)
      shut <- gap < 0.06 & any(gap > 0.06)
    }
    done <- FALSE
    for (j in setdiff(order(round(cost, 6)), which(shut))) {
      d  <- 0.05 + abs(o[j, 3L]) * nw[[i]] + abs(o[j, 4L]) * nh[[i]]
      at <- o[j, 1:2] * scale + d * o[j, 3:4]
      b  <- box(at[[1L]], at[[2L]], nw[[i]], nh[[i]])
      if (hits(b, bxs, line)) next
      nam$x[[i]] <- at[[1L]] / scale
      nam$y[[i]] <- at[[2L]] / scale
      bxs  <- rbind(bxs, b)
      done <- TRUE
      break
    }
    if (!done) late <- c(late, i)
  }

  # Then what needs a line: the regions, and the sets inside others.
  turn <- seq(0, 2 * pi, length.out = 33L)[-33L]
  put  <- function (tab, i, r) {
    tab[i, c('x', 'y', 'x0', 'y0', 'x1', 'y1')] <- c(r$at, r$from, r$end) / scale
    tab
  }
  for (i in which(out)) {
    a <- c(reg$x[[i]], reg$y[[i]]) * scale
    r <- reach(cbind(a[[1L]], a[[2L]], cos(turn), sin(turn)), reg$w[[i]], reg$h[[i]])
    reg  <- put(reg, i, r)
    bxs  <- rbind(bxs, box(r$at[[1L]], r$at[[2L]], reg$w[[i]], reg$h[[i]]))
    line <- rbind(line, r$ln)
  }
  for (i in late) {
    o <- outln[[i]][seq(1L, 180L, by = 4L), ]
    r <- reach(cbind(o[, 1:2] * scale, o[, 3:4]), nw[[i]], nh[[i]])
    nam  <- put(nam, i, r)
    bxs  <- rbind(bxs, box(r$at[[1L]], r$at[[2L]], nw[[i]], nh[[i]]))
    line <- rbind(line, r$ln)
  }

  list(region = reg, name = nam, boxes = bxs)
}


# Draws what euler_labels() placed.
euler_draw_labels <- function (pl, col) {
  r <- pl$region
  s <- pl$name
  graphics::segments(r$x0, r$y0, r$x1, r$y1, col = PLOT_MUTED, lwd = 0.8, xpd = NA)
  graphics::points(r$x0, r$y0, pch = 16, cex = 0.35, col = PLOT_MUTED, xpd = NA)
  graphics::segments(s$x0, s$y0, s$x1, s$y1, col = col, lwd = 0.8, xpd = NA)
  for (two in unique(r$two)) {
    i <- r$two == two
    graphics::text(r$x[i], r$y[i], pl$label[i], cex = r$cex[i], adj = c(0.5, if (two) -0.05 else 0.4), xpd = NA)
    if (two) graphics::text(r$x[i], r$y[i], pl$sub[i], cex = 0.75 * r$cex[i], adj = c(0.5, 1.15), col = 'grey35', xpd = NA)
  }
  graphics::text(s$x, s$y, pl$names, cex = pl$name_cex, font = 2, col = col, adj = c(0.5, 0.4), xpd = NA)
}
