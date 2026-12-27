# Diagrams of sets, for their tests: read from the figures that the core lays out
# (src/core/plot_sets.c).

# Which of k sets each region is in, by mask: a logical matrix, regions x sets.
euler_sets <- function (k) {
  mask <- seq_len(2L ^ k - 1L)
  matrix(bitwAnd(rep(mask, k), rep(2L ^ (seq_len(k) - 1L), each = length(mask))) > 0L, ncol = k)
}

# A result that plot_venn() draws as sets `nms` with regions of the sizes `want`, by mask.
sets_of <- function (want, nms = LETTERS[seq_len(log2(length(want) + 1))]) {
  s <- euler_sets(length(nms))
  x <- data.frame(
    groups = apply(s, 1L, function (r) paste(nms[r], collapse = ' & ')), degree = rowSums(s),
    n_features = want, share_features = want / sum(want), share_abundance = want / sum(want) )
  structure(x, patterns = s, set_sizes = stats::setNames(as.vector(crossprod(s, want)), nms), n_absent = 0,
            detection = 0, prevalence = 1, .mieco = list(kind = 'shared_features'), class = c('mieco', 'data.frame'))
}
sets_figure <- function (want, shape = 'circle', loss = 'sum_squared', ..., w = 7, h = 7)
  asNamespace('mieco')$core_figure(want, 'venn', list(layout = 'proportional', shape = shape, loss = loss, ...), list(width = w, height = h))

# The ellipses (a row per set: x, y, a, b, angle in degrees) of the areas `want`, their
# regions' areas, and how well they fit.
euler_of <- function (fig) {
  v <- fig$value
  s <- as.matrix(attr(v, 'shapes')[, -1L])
  dimnames(s) <- list(NULL, c('x', 'y', 'a', 'b', 'angle'))
  list(shapes = s, area = v$area, diag_error = attr(v, 'diag_error'), stress = attr(v, 'stress'))
}
euler_layout <- function (want, shape = 'circle', loss = 'sum_squared') euler_of(sets_figure(sets_of(want), shape, loss))

# The ellipses (their angles in radians) turned by `angle` about the origin, and mirrored
# across the x axis; and the box around them all: x0, x1, y0, y1.
euler_turn <- function (m, angle, flip = FALSE) {
  m[, 1:2] <- cbind(m[, 1L] * cos(angle) - m[, 2L] * sin(angle), (if (flip) -1 else 1) * (m[, 1L] * sin(angle) + m[, 2L] * cos(angle)))
  m[, 5L]  <- (if (flip) -1 else 1) * (m[, 5L] + angle)
  m
}
euler_box <- function (m) {
  ex <- sqrt((m[, 3L] * cos(m[, 5L])) ^ 2 + (m[, 4L] * sin(m[, 5L])) ^ 2)
  ey <- sqrt((m[, 3L] * sin(m[, 5L])) ^ 2 + (m[, 4L] * cos(m[, 5L])) ^ 2)
  c(min(m[, 1L] - ex), max(m[, 1L] + ex), min(m[, 2L] - ey), max(m[, 2L] + ey))
}

# The bars of an UpSet plot, left to right: their heights, and how many groups each is of.
upset_bars <- function (x, ...) {
  f    <- figure_of(x, 'upset', ...)
  bars <- figure_marks(f, 'bars', 'rect')[[1L]]
  dots <- figure_marks(f, 'groups', 'points')[[1L]]
  list(size = bars$y1, degree = tabulate(dots$x, length(bars$y1)))
}
