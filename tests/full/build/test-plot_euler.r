# (Build tier. The validation tier's tests/full/validation/test-plot_euler.r
# compares the fits with eunoia's.)
#
# plot_venn(layout = 'proportional'): src/core/plot_sets.c and src/core/euler.c.

source('../figure_parts.r', local = TRUE)
source('../sets_parts.r', local = TRUE)

LOSSES <- c('sum_squared', 'sum_absolute', 'sum_squared_region_error',
            'sum_absolute_region_error', 'stress', 'log_sum_absolute')

A <- function (x, nm) attr(x, nm, exact = TRUE)

# A shared_features() result with `size` features in each combination of the
# groups `nms`, by bit mask, and 2 in none.
shared_of <- function (size, nms) {
  k   <- length(nms)
  pat <- euler_sets(k)[rep(seq_along(size), size), , drop = FALSE]
  n   <- nrow(pat)
  m   <- rbind(pat * (seq_len(n) %% 7 + 1), 0, 0)[, rep(seq_len(k), each = 2)]
  dimnames(m) <- list(paste0('F', seq_len(n + 2)), paste0('S', seq_len(2 * k)))
  shared_features(t(m), rep(nms, each = 2))
}
three <- c(310, 42, 88, 12, 25, 9, 31)
four  <- c(120, 45, 30, 200, 12, 8, 3, 60, 22, 5, 0, 14, 6, 2, 35)
five  <- c(250, 90, 40, 60, 30, 10, 5, 120, 40, 12, 3, 8, 0, 2, 20, 35, 6, 3, 0, 9, 0, 0, 4, 22, 7, 1, 0, 3, 0, 0, 48)

# Whether points (x, y) are in the ellipse `e` (its angle in degrees).
inside <- function (e, x, y) {
  r <- e[['angle']] * pi / 180
  u <- (x - e[['x']]) * cos(r) + (y - e[['y']]) * sin(r)
  v <- (y - e[['y']]) * cos(r) - (x - e[['x']]) * sin(r)
  (u / e[['a']]) ^ 2 + (v / e[['b']]) ^ 2 < 1
}
mask_at <- function (m, x, y)
  Reduce(`+`, lapply(seq_len(nrow(m)), function (i) 2 ^ (i - 1) * inside(m[i, ], x, y)))


# The fit. ====

# Two sets: exact, with the areas asked for, whatever the shape and loss.
for (loss in LOSSES) for (shape in c('circle', 'ellipse')) {
  f <- euler_layout(c(10, 8, 3), shape, loss)
  expect_equal(f$area, c(10, 8, 3), tolerance = 1e-5, info = paste(loss, shape))
  expect_true(f$stress < 1e-9)
}
# Their radii are those of the sets' sizes, in units of a total of 1.
f <- euler_layout(c(10, 8, 3))
expect_equal(f$shapes[, 'a'] ^ 2 * pi * 21, c(13, 11), tolerance = 1e-8)
expect_identical(f$shapes[, 'a'], f$shapes[, 'b'])
expect_identical(f$shapes[, 'angle'], c(0, 0))
expect_equal(f$shapes[, 'y'], c(0, 0), tolerance = 1e-9)
expect_true(f$shapes[[1, 'x']] < f$shapes[[2, 'x']])

# Three: nearly, with circles; exactly, with ellipses.
f3 <- euler_layout(three)
expect_equal(f3$stress, 0.0004411602, tolerance = 1e-5)
expect_equal(f3$diag_error, 0.0126179918, tolerance = 1e-5)
expect_equal(f3$diag_error, max(abs(f3$area / sum(f3$area) - three / sum(three))), tolerance = 1e-12)
expect_equal(euler_layout(three, 'ellipse')$area, three, tolerance = 1e-8)
# The third is below the first two, which are level.
expect_equal(f3$shapes[[1, 'y']], f3$shapes[[2, 'y']], tolerance = 1e-9)
expect_true(f3$shapes[[3, 'y']] < f3$shapes[[1, 'y']])

# The same every time.
expect_identical(euler_layout(three), f3)
# More than circles can do, and a loss of its own each.
got <- vapply(LOSSES, function (l) euler_layout(four, 'circle', l)$stress, 0)
expect_true(all(got > 0.019 & got < 0.04))

# The areas are those of the shapes: counted on a grid.
f5 <- euler_layout(five, 'ellipse')
bx <- euler_box(cbind(f5$shapes[, 1:4], f5$shapes[, 5] * pi / 180))
g  <- expand.grid(
  x = bx[[1]] + (seq_len(500) - 0.5) / 500 * (bx[[2]] - bx[[1]]),
  y = bx[[3]] + (seq_len(500) - 0.5) / 500 * (bx[[4]] - bx[[3]]) )
n  <- tabulate(mask_at(f5$shapes, g$x, g$y), 31) / 500 ^ 2 * (bx[[2]] - bx[[1]]) * (bx[[4]] - bx[[3]])
expect_true(max(abs(n - f5$area / sum(five))) < 1e-3)

# Areas of shapes that touch, coincide or nest.
areas <- function (...) .Call(C_euler_areas, rbind(...))
expect_equal(areas(c(0, 0, 2, 1, 0.3)), 2 * pi)
expect_equal(areas(c(0, 0, 1, 1, 0), c(0, 0, 1, 1, 0)), c(0, 0, pi))
expect_equal(areas(c(0, 0, 2, 1, 0.3), c(0, 0, 2, 1, 0.3)), c(0, 0, 2 * pi))
expect_equal(areas(c(0, 0, 1, 1, 0), c(1, 0, 2, 2, 0)), c(0, 3 * pi, pi), tolerance = 1e-9)
expect_equal(areas(c(0, 0, 1, 1, 0), c(2, 0, 1, 1, 0)), c(pi, pi, 0), tolerance = 1e-9)
expect_equal(areas(c(0, 0, 1, 1, 0), c(5, 0, 2, 1, 0)), c(pi, 2 * pi, 0))
# Two that touch and are circles but for rounding: the square of the sine of the angle at which
# they do can come out below 0, and its root as NaN, which left out all of both.
touch <- function (a, b, by, long) areas(c(0, 0, a * (1 + long), a, 1), c((a + b) * (1 + by * 2^-53), 0, b * (1 + long), b, 2))
for (a in c(0.7, 1, 1.3)) for (b in c(0.9, 1.7)) for (by in -8:8) for (long in c(0, 1e-15, 3e-15, 1e-14, 2e-14))
  expect_equal(touch(a, b, by, long), c(pi * a^2, pi * b^2, 0), tolerance = 1e-6, info = paste(a, b, by, long))
# Two ellipses that cross at four points: the overlap of a cross.
cr <- 4 * 2 * 1 * atan(1 / 2)
expect_equal(areas(c(0, 0, 2, 1, 0), c(0, 0, 2, 1, pi / 2)), c(2 * pi - cr, 2 * pi - cr, cr), tolerance = 1e-9)


# The arrangement. ====

# Sets that share nothing are apart, side by side, in their order.
f <- euler_layout(replace(numeric(31), 2 ^ (0:4), c(100, 60, 30, 12, 5)))
expect_equal(f$area[2 ^ (0:4)], c(100, 60, 30, 12, 5), tolerance = 1e-8)
expect_true(all(diff(f$shapes[1:3, 'x']) > 0))
expect_true(all(f$shapes[4:5, 'y'] < min(f$shapes[1:3, 'y'])))
# Two pairs: each level, the first pair at the left.
f <- euler_layout(replace(numeric(15), c(1, 2, 3, 4, 8, 12), c(20, 15, 6, 9, 12, 4)))
expect_true(all(diff(f$shapes[, 'x']) > 0))

# Sets inside others are between the middle and the edge, with the ones
# inside them.
gap <- function (m, p, i) unname(sqrt(sum((m[p, 1:2] - m[i, 1:2]) ^ 2)) / (m[p, 3] - m[i, 3]))
f <- euler_layout(c(180, 0, 40))
expect_equal(f$area, c(180, 0, 40), tolerance = 1e-8)
expect_equal(gap(f$shapes, 1, 2), 0.5, tolerance = 1e-4)
f <- euler_layout(c(100, 0, 60, 0, 0, 0, 20))
expect_equal(f$area, c(100, 0, 60, 0, 0, 0, 20), tolerance = 1e-8)
expect_equal(gap(f$shapes, 1, 2), 0.5, tolerance = 1e-4)
expect_equal(gap(f$shapes, 2, 3), 0.5, tolerance = 1e-4)
# The same set twice.
f <- euler_layout(c(0, 0, 7))
expect_equal(f$area, c(0, 0, 7))
expect_equal(f$shapes[1, ], f$shapes[2, ], tolerance = 1e-9)


# The labels. ====

# On a page of w x h inches: every label within the plot region, clear of the others; the
# regions' in their regions, or at the end of a line from it; the names outside every
# shape, or at the end of a line. (A device of the same font measures them.)
check_labels <- function (size, shape, w, h, nms = LETTERS[seq_len(log2(length(size) + 1))]) {
  info <- paste(shape, w, h, paste(size, collapse = ' '))
  f    <- sets_figure(sets_of(size, nms), shape, main = '', caption = '', w = w, h = h)
  m    <- euler_of(f)$shapes
  p    <- f$panels[[1]]
  of   <- function (role, type = 'text') figure_marks(f, role, type)
  grDevices::pdf(NULL, w, h)
  on.exit(grDevices::dev.off())
  graphics::plot.new()
  # (In the diagram's units an inch is `u`; capitals are 0.72 of the text's size high.)
  u    <- (p$window[[2]] - p$window[[1]]) / (w - p$margins[[2]] - p$margins[[4]])
  box  <- function (l) {
    ww <- mapply(function (s, z) graphics::strwidth(s, 'inches', cex = z, font = l$font), l$label, rep_len(l$size, length(l$x))) * u
    hh <- 0.12 * l$size * u
    cbind(l$x - ww / 2, l$x + ww / 2, l$y - l$v * hh, l$y + (1 - l$v) * hh)
  }
  val  <- of('values')
  b    <- do.call(rbind, lapply(c(val, of('names')), box))
  expect_true(all(b[, 1] >= p$window[[1]] - 1e-6 & b[, 2] <= p$window[[2]] + 1e-6 & b[, 3] >= p$window[[3]] - 1e-6 & b[, 4] <= p$window[[4]] + 1e-6), info = info)
  hit <- 0
  for (i in seq_len(nrow(b))) for (j in seq_len(i - 1L))
    hit <- hit + (b[i, 1] < b[j, 2] && b[j, 1] < b[i, 2] && b[i, 3] < b[j, 4] && b[j, 3] < b[i, 4])
  expect_identical(hit, 0, info = info)
  # Each says its region's size; the lines begin in theirs.
  x    <- unlist(lapply(val, `[[`, 'x')); y <- unlist(lapply(val, `[[`, 'y')); lab <- unlist(lapply(val, `[[`, 'label'))
  at   <- mask_at(m, x, y)
  ln   <- of('values', 'segments')
  expect_identical(lab[at > 0], sprintf('%.0f', size[at[at > 0]]), info = info)
  expect_identical(sum(at == 0), if (length(ln)) length(ln[[1]]$x) else 0L, info = info)
  if (length(ln)) expect_true(all(mask_at(m, ln[[1]]$x, ln[[1]]$y) > 0) && all(mask_at(m, ln[[1]]$x1, ln[[1]]$y1) == 0), info = info)
  nm   <- of('names')[[1]]
  expect_identical(nm$label, nms, info = info)
  expect_true(all(mask_at(m, nm$x, nm$y) == 0), info = info)
  list(name_size = nm$size, lines = length(ln) > 0, name_lines = length(unlist(lapply(of('names', 'segments'), `[[`, 'x'))))
}
for (shape in c('circle', 'ellipse')) {
  check_labels(c(10, 8, 3), shape, 6, 6)
  check_labels(three, shape, 6, 6, c('Colon', 'Oral cavity', 'Skin'))
  check_labels(five, shape, if (shape == 'circle') 9 else 6, 5)
}
long <- c('Healthy controls, first visit (baseline)', 'Inflammatory bowel disease', 'Irritable bowel syndrome')
pl <- check_labels(three, 'circle', 6, 6, long)
pl <- check_labels(four, 'circle', 2, 2)
expect_true(pl$name_size < 1)            # smaller text in a small figure
expect_true(pl$lines)                    # with lines to some regions
pl <- check_labels(c(100, 0, 60, 0, 0, 0, 20), 'circle', 6, 6)
expect_identical(pl$name_lines, 2L)      # and to the sets inside others

# The room for a label, in regions of known size: a square in a circle; none in
# a sliver, whose place is on its edge; a thin one between the points of the
# search's first grid.
place <- function (m, mask, w, h) .Call(C_euler_place, m, as.integer(mask), w, h)
expect_true(max(abs(place(rbind(c(0, 0, 1, 1, 0)), 1, 1, 1) - c(0, 0, sqrt(0.5)))) < 0.01)
m <- rbind(c(0, 0, 1, 1, 0), c(1e-9, 0, 1, 1, 0))
p <- place(m, 1, 0.1, 0.1)
expect_true(p[[3]] < 0.1)
expect_equal(sqrt(p[[1]] ^ 2 + p[[2]] ^ 2), 1, tolerance = 1e-6)
p <- place(rbind(c(0, 0, 1, 1, 0), c(0, 0, 0.985, 0.985, 0)), 1, 0.1, 0.1)
expect_true(p[[3]] > 0 && p[[3]] < 0.2)


# The figure, and what it returns. ====

# The text that plot_venn(x, ...) draws, and its value.
draw <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  v   <- withVisible(plot_venn(x, ...))
  txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
    a <- unlist(op[[2]], recursive = TRUE)
    a[vapply(a, is.character, logical(1))]
  }))
  expect_false(v$visible)
  list(value = v$value, text = gsub('\n', ' ', unique(unlist(txt))))
}
has <- function (d, s) any(grepl(s, d$text, fixed = TRUE))

s3 <- shared_of(three, c('Colon', 'Oral', 'Skin'))       # (a sorted order already)
d  <- draw(s3, layout = 'proportional')
expect_identical(names(d$value), c('region', 'size', 'area', 'residual', 'region_error', 'drawn'))
expect_identical(class(d$value), 'data.frame')
expect_identical(d$value$region[c(1, 3, 7)], c('Colon', 'Colon & Oral', 'Colon & Oral & Skin'))
expect_equal(d$value$size, three)
expect_equal(d$value$residual, three - d$value$area)
expect_true(all(d$value$drawn))
expect_equal(A(d$value, 'stress'), f3$stress)
expect_equal(A(d$value, 'diag_error'), max(d$value$region_error))
expect_identical(A(d$value, 'shape'), 'circle')
expect_identical(A(d$value, 'loss'), 'sum_squared')
expect_identical(A(d$value, 'shapes')$set, c('Colon', 'Oral', 'Skin'))
expect_equal(as.matrix(A(d$value, 'shapes')[, -1]), f3$shapes, check.attributes = FALSE)
expect_true(all(c('Colon', 'Oral', 'Skin', as.character(three), 'In no group: 2', 'Shared features') %in% d$text))
expect_true(has(d, 'areas in proportion to the numbers of features, as nearly as circles can be: largest error 1.3% of the total (Oral & Skin), stress 0.000441'))

# Ellipses; shapes and losses by a unique prefix.
d <- draw(s3, layout = 'prop', shape = 'ell')
expect_true(has(d, 'areas in proportion to the numbers of features'))
expect_false(has(d, 'as nearly as'))
expect_identical(A(d$value, 'shape'), 'ellipse')
d <- draw(s3, layout = 'proportional', loss = 'stress', main = 'Mine', col = 'red')
expect_true(has(d, 'as nearly as circles can be (by stress): '))
expect_true('Mine' %in% d$text)
expect_false(has(draw(s3, layout = 'proportional', caption = NULL), 'areas'))

# By abundance.
d <- draw(s3, layout = 'proportional', weighted = TRUE)
expect_true(has(d, '% of mean abundance; areas in proportion to the mean abundances'))
expect_equal(sort(d$value$size), sort(s3$share_abundance))

# Regions without room, and overlaps with nothing in them.
d <- draw(shared_of(four, LETTERS[1:4]), layout = 'proportional')
expect_true(has(d, 'no room to draw: '))
expect_identical(d$value$drawn[d$value$region == 'A & B & C & D'], FALSE)
d <- draw(shared_of(c(5, 5, 60, 5, 60, 60, 0), LETTERS[1:3]), layout = 'proportional')
expect_true('0' %in% d$text)
d <- draw(shared_of(five, LETTERS[1:5]), layout = 'proportional', shape = 'ellipse')
expect_true(has(d, 'drawn though empty: '))

# Apart from the new layouts, what plot_venn() draws and returns is as it was.
expect_identical(draw(s3)$value, s3)
expect_identical(draw(s3)$text, draw(s3, layout = 'fixed')$text)

# Variation partitioning: negative fractions have no area, and are named.
vp <- varpart(iris[, 3:4], species = ~ Species, length = ~ Sepal.Length, width = ~ Sepal.Width, data = iris, norm = 'hellinger')
expect_true(vp$adj_r_squared[[5]] < 0)
d  <- draw(vp, layout = 'proportional')
expect_true(has(d, 'not above 0, so not drawn: length & width (-0.01)'))
expect_true(has(d, 'areas in proportion to the fractions'))
expect_true('Residuals = 0.27' %in% d$text)
expect_equal(d$value$size, vp$adj_r_squared[c(1, 2, 4, 3, 6, 5, 7)])
expect_equal(d$value$area, pmax(d$value$size, 0), tolerance = 1e-6)
expect_identical(d$value$drawn, d$value$size > 0)
expect_equal(d$value$residual, pmax(d$value$size, 0) - d$value$area)
expect_identical(draw(vp)$value, vp)
hp <- varpart_hierarchical(iris[, 3:4], ~ Species + Sepal.Length + Sepal.Width, data = iris, norm = 'hellinger')
d2 <- draw(hp, layout = 'proportional', digits = 3)
expect_equal(d2$value$size, d$value$size, tolerance = 1e-8)
expect_true('0.228' %in% d2$text)

# A set without a fraction above 0 has no shape; nor has anything, without one.
frac <- function (values) {   # (By mask from the order of varpart()'s rows.)
  x <- vp
  x$adj_r_squared <- c(values, 0.5)
  plot_venn(x, layout = 'proportional')
}
grDevices::pdf(NULL)
r <- frac(c(0.3, 0.2, -0.05, 0.1, -0.01, NA, 0))
expect_identical(A(r, 'shapes')$set, c('species', 'length'))
expect_equal(r$area[1:3], c(0.3, 0.2, 0.1), tolerance = 1e-8)
expect_equal(nrow(frac(c(0.3, -0.2, -0.05, -0.1, 0, 0, 0))), 7)
expect_identical(A(frac(c(0.3, 0.2, 1e-14, 0.1, 0, 0, 0)), 'shapes')$set, c('species', 'length'))
expect_error(frac(rep(-0.1, 7)), 'needs a region whose value is above 0')

# Argument checks.
expect_error(plot_venn(s3, layout = 'scaled'), '`layout` must be one of "fixed", "proportional"')
expect_error(plot_venn(vp, layout = NA), '`layout` must be one of')
expect_error(plot_venn(s3, layout = 'proportional', shape = 'square'), '`shape` must be one of "circle", "ellipse"')
expect_error(plot_venn(s3, layout = 'proportional', loss = 'sum'), '`loss` must be one of "sum_squared"')
expect_error(plot_venn(s3, shape = 'square'), '`shape` must be one of')     # with the fixed layout too
expect_error(plot_venn(vp, loss = 'none'), '`loss` must be one of')
grDevices::dev.off()

# The schema: `shape` and `loss` go with the proportional layout.
for (k in c('shared_features', 'varpart', 'varpart_hierarchical')) {
  args <- mieco_schema('plot_venn')$kinds[[k]]$args
  names(args) <- vapply(args, `[[`, '', 'name')
  expect_identical(args$layout$choices, c('fixed', 'proportional'), info = k)
  expect_identical(args$layout$default, 'fixed', info = k)
  expect_identical(args$shape$choices, c('circle', 'ellipse'), info = k)
  expect_identical(args$loss$choices, LOSSES, info = k)
  expect_identical(args$shape$when, list(list(param = 'layout', is = 'proportional')), info = k)
  expect_identical(args$loss$when, args$shape$when, info = k)
}
expect_identical(
  mieco_check('plot_venn', list(layout = 'proportional', shape = 'ellipse'), kind = 'varpart'),
  list(layout = 'proportional', shape = 'ellipse') )
expect_error(mieco_check('plot_venn', list(layout = 'scaled'), kind = 'varpart'), '`layout` must be one of')
