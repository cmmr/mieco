# (Validation tier. The build tier's tests/full/build/test-plot_euler.r has the
# rest.)
#
# plot_venn(layout = 'proportional')'s fits (src/core/euler.c)
# against those of eunoia 1.12.1, whose method they follow
# (data-raw/expected/euler.r), and against what they should be by themselves.

source('../sets_parts.r', local = TRUE)
E <- readRDS('../expected/euler.rds')

mine <- lapply(E$fits, function (e) euler_layout(e$size, e$shape, e$loss))
what <- vapply(E$fits, function (e) paste(e$name, e$shape, e$loss), '')
of   <- function (f) vapply(E$fits, f, '')
name <- of(function (e) e$name); shape <- of(function (e) e$shape); loss <- of(function (e) e$loss)

# The losses, of areas `f` for sizes `t`: square roots of the sums of squares.
LOSS <- list(
  sum_squared               = function (f, t) sqrt(sum((f - t) ^ 2) / sum(t ^ 2)),
  sum_absolute              = function (f, t) sum(abs(f - t)) / sum(t),
  sum_squared_region_error  = function (f, t) sqrt(sum((f / sum(f) - t / sum(t)) ^ 2)),
  sum_absolute_region_error = function (f, t) sum(abs(f / sum(f) - t / sum(t))),
  stress                    = function (f, t) sqrt(sum((f - sum(f * t) / sum(t ^ 2) * t) ^ 2) / sum(f ^ 2)),
  log_sum_absolute          = function (f, t) sum(abs(log1p(f) - log1p(t))) / sum(log1p(t)) )
value <- function (i, area) LOSS[[loss[[i]]]](pmax(area, 0), E$fits[[i]]$size)
ours   <- vapply(seq_along(mine), function (i) value(i, mine[[i]]$area), 0)
theirs <- vapply(seq_along(mine), function (i) value(i, E$fits[[i]]$area), 0)


# Against eunoia. ====

# By its own loss, no fit is worse than eunoia's: by the default one, not by
# more than 1 in 10,000; by the others, not by more than 1 in 1,000.
ls <- loss == 'sum_squared'
expect_identical(what[ls & ours > theirs * (1 + 1e-4) + 1e-7], character(0))
expect_identical(what[!ls & ours > theirs * 1.001 + 1e-6], character(0))

# The same measures of fit: eunoia's stress and diag_error are those of its
# areas by this package's formulas.
for (i in seq_along(mine)) {
  e <- E$fits[[i]]
  if (e$diag_error > 1e-9) {
    expect_equal(LOSS$stress(e$area, e$size) ^ 2, e$stress, tolerance = 1e-6, info = what[[i]])
    expect_equal(max(abs(e$area / sum(e$area) - e$size / sum(e$size))), e$diag_error, tolerance = 1e-6, info = what[[i]])
  }
}

# Circles that fit as well are the same circles: the radii, and the
# distances between the centres of those that overlap. (In `three_pairs`, any
# of the three sets fits as well as another in the middle.)
same <- which(ls & shape == 'circle' & abs(ours - theirs) < 1e-6 & name != 'three_pairs')
expect_true(length(same) >= 35)
for (i in same) {
  e <- E$fits[[i]]
  m <- mine[[i]]
  u <- sqrt(sum(e$size))        # mieco's shapes are for a total of 1
  expect_equal(m$shapes[, 'a'] * u, e$shapes[, 'a'], tolerance = 1e-6, info = what[[i]])
  s    <- euler_sets(nrow(e$shapes))
  meet <- crossprod(s * e$size, s) > 0 & crossprod(s * e$size, !s) > 0 & crossprod(!s, s * e$size) > 0
  d    <- function (x) as.matrix(stats::dist(x[, 1:2]))[meet]
  if (any(meet)) expect_true(max(abs(d(m$shapes) * u - d(e$shapes))) < 1e-5 * u, info = what[[i]])
  expect_equal(m$stress, e$stress, tolerance = 1e-5, info = what[[i]])
  expect_equal(m$diag_error, e$diag_error, tolerance = 1e-5, info = what[[i]])
}


# Exact fits. ====

exact <- (name %in% c('two', 'two_unequal', 'two_disjoint', 'two_nested', 'two_same', 'three_disjoint',
                      'three_nested', 'chain', 'four_disjoint', 'two_twos', 'five_sparse')) |
  (shape == 'ellipse' & name %in% c('three_circles', 'three', 'three_even', 'three_no_middle', 'three_tiny'))
expect_true(all(ours[exact & ls] < 1e-8))
for (i in which(exact)) expect_equal(mine[[i]]$area, E$fits[[i]]$size, tolerance = 1e-5, info = what[[i]])
# Areas that are those of three circles give the circles back.
m <- mine[[which(name == 'three_circles' & shape == 'circle')]]$shapes
u <- sqrt(sum(E$fits[[which(name == 'three_circles')[[1]]]]$size))
expect_equal(unname(m[, 'a']) * u, c(1, 1.2, 0.9), tolerance = 1e-5)
expect_equal(as.numeric(stats::dist(m[, 1:2])) * u, c(1.1, sqrt(0.97), sqrt(0.49 + 0.81)), tolerance = 1e-5)


# The areas are the shapes' own. ====

# Counted on a grid of 1,500 x 1,500 points.
for (i in which(ls)) {
  m <- mine[[i]]$shapes
  r <- m[, 'angle'] * pi / 180
  b <- euler_box(cbind(m[, 1:4, drop = FALSE], r))
  n <- 1500
  x <- b[[1]] + (seq_len(n) - 0.5) / n * (b[[2]] - b[[1]])
  y <- b[[3]] + (seq_len(n) - 0.5) / n * (b[[4]] - b[[3]])
  mask <- 0
  for (j in seq_len(nrow(m))) {
    dx <- rep(x - m[j, 'x'], n); dy <- rep(y - m[j, 'y'], each = n)
    mask <- mask + 2 ^ (j - 1) *
      (((cos(r[[j]]) * dx + sin(r[[j]]) * dy) / m[j, 'a']) ^ 2 + ((cos(r[[j]]) * dy - sin(r[[j]]) * dx) / m[j, 'b']) ^ 2 < 1)
  }
  got <- tabulate(mask, length(mine[[i]]$area)) * (b[[2]] - b[[1]]) * (b[[4]] - b[[3]]) / n ^ 2
  expect_true(max(abs(got - mine[[i]]$area / sum(E$fits[[i]]$size))) < 4e-4, info = what[[i]])
}

# Two circles: the lens's area by the formula in every textbook.
for (d in c(0.31, 0.8, 1.2, 1.69)) {
  a  <- .Call(C_euler_areas, rbind(c(0, 0, 1, 1, 0), c(d, 0, 0.7, 0.7, 0)))
  ar <- 0
  if (d < 1.7) ar <- acos((d ^ 2 + 1 - 0.49) / (2 * d)) + 0.49 * acos((d ^ 2 + 0.49 - 1) / (1.4 * d)) -
    0.5 * sqrt((1.7 - d) * (d + 0.3) * (d - 0.3) * (d + 1.7))
  expect_equal(a, c(pi - ar, 0.49 * pi - ar, ar), tolerance = 1e-10)
}
# Stretching the plane multiplies every area, and turning it does nothing.
set.seed(4)
for (i in 1:40) {
  m <- cbind(stats::runif(5, -1, 1), stats::runif(5, -1, 1), stats::runif(5, 0.3, 1.5), stats::runif(5, 0.3, 1.5), stats::runif(5, 0, pi))
  a <- .Call(C_euler_areas, m)
  expect_equal(.Call(C_euler_areas, euler_turn(m, 1.234)), a, tolerance = 1e-9)
  expect_equal(.Call(C_euler_areas, euler_turn(m, 0, flip = TRUE)), a, tolerance = 1e-9)
  # Each set's regions add up to its ellipse.
  expect_equal(as.numeric(crossprod(euler_sets(5), a)), pi * m[, 3] * m[, 4], tolerance = 1e-10)
}


# The fits are minima. ====

# No small step of a shape's centre or size makes the default loss smaller.
for (i in which(ls & ours > 1e-6)) {
  size <- E$fits[[i]]$size
  m    <- mine[[i]]$shapes
  m[, 5] <- m[, 5] * pi / 180
  at   <- function (m) LOSS$sum_squared(.Call(C_euler_areas, m) * sum(size), size)
  now  <- at(m)
  low  <- Inf
  for (j in seq_len(nrow(m))) for (h in c(-1e-3, 1e-3)) {
    for (cc in list(1, 2, 3:4)) {
      g <- m
      g[j, cc] <- g[j, cc] + h * (if (length(cc) == 2) g[j, cc] else 1)
      low <- min(low, at(g))
    }
  }
  expect_true(low > now - 1e-6, info = what[[i]])
}


# What it shouldn't depend on. ====

# The unit of the sizes; or their last digits, as another platform's sums
# would have.
set.seed(9)
for (i in which(ls)) {
  size <- E$fits[[i]]$size
  m    <- mine[[i]]$shapes[, 1:4]
  expect_equal(euler_layout(size * 1024, shape[[i]])$shapes[, 1:4], m, tolerance = 1e-9, info = what[[i]])
  expect_equal(euler_layout(size * (1 + 1e-15 * stats::rnorm(length(size))), shape[[i]])$shapes[, 1:4], m, tolerance = 1e-6, info = what[[i]])
}
