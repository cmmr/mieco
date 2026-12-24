# Writes tests/full/expected/euler.rds: diagrams fitted by eunoia, for
# tests/full/validation/test-plot_euler.r, so that the tests don't need it.
#
# Run from the package root, with Rust's cargo on the PATH:
#
#     Rscript data-raw/expected/euler.r [a directory to build in]
#
# eunoia 1.12.1 (https://github.com/jolars/eunoia, MIT OR Apache-2.0) comes
# from crates.io; data-raw/expected/euler/ is a small program around it.
# Recorded, per case: the regions' sizes by bit mask (`size`), the shape and
# the loss, and of eunoia's fit the loss, stress, diag_error, the regions'
# areas and the shapes.

build <- commandArgs(TRUE)
build <- if (length(build)) build[[1]] else tempfile('euler')
dir.create(build, showWarnings = FALSE, recursive = TRUE)
file.copy('data-raw/expected/euler', build, recursive = TRUE)
status <- system2('cargo', c('build', '--release', '--manifest-path', file.path(build, 'euler/Cargo.toml')))
stopifnot(status == 0)

# The regions of k sets by mask: A, B, AB, C, AC, BC, ABC, D, ...
at <- function (k, ...) replace(numeric(2 ^ k - 1), as.integer(sub('m', '', names(c(...)))), c(...))
sizes <- list(
  # Exact with circles.
  two             = c(10, 8, 3),
  two_unequal     = c(1000, 5, 2),
  two_disjoint    = c(12, 5, 0),
  two_nested      = c(30, 0, 9),
  two_same        = c(0, 0, 7),
  # Circles of 1, 1.2 and 0.9 at (0, 0), (1.1, 0) and (0.4, 0.9): exact with
  # circles (areas by integration on a fine grid, in the script below).
  three_circles   = NULL,
  three_disjoint  = c(9, 4, 0, 2, 0, 0, 0),
  three_nested    = c(100, 0, 60, 0, 0, 0, 20),
  chain           = c(40, 20, 6, 30, 0, 8, 0),
  # Circles can't; ellipses can.
  three           = c(310, 42, 88, 12, 25, 9, 31),
  three_even      = c(10, 10, 10, 10, 10, 10, 10),
  three_no_middle = c(20, 15, 6, 12, 5, 4, 0),
  three_tiny      = c(500, 300, 90, 200, 60, 1, 40),
  # Neither can.
  three_pairs     = c(5, 5, 60, 5, 60, 60, 0),
  # Four and five sets.
  four            = c(120, 45, 30, 200, 12, 8, 3, 60, 22, 5, 0, 14, 6, 2, 35),
  # The rheumatoid arthritis data of Larsson & Lee (2026): SE, Treat,
  # Anti-CCP and DAS28.
  junta           = at(4, m1 = 13, m2 = 28, m4 = 101, m8 = 91, m3 = 1, m9 = 14, m6 = 6, m13 = 1),
  four_disjoint   = at(4, m1 = 5, m2 = 6, m4 = 7, m8 = 8),
  two_twos        = at(4, m1 = 20, m2 = 15, m3 = 6, m4 = 9, m8 = 12, m12 = 4),
  five            = c(250, 90, 40, 60, 30, 10, 5, 120, 40, 12, 3, 8, 0, 2, 20, 35, 6, 3, 0, 9, 0, 0, 4, 22, 7, 1, 0, 3, 0, 0, 48),
  five_sparse     = at(5, m1 = 50, m2 = 40, m4 = 30, m8 = 20, m16 = 25, m3 = 8, m6 = 7, m12 = 5, m24 = 4, m17 = 6) )

sizes$three_circles <- local({
  h <- 4e-4
  g <- expand.grid(x = seq(-1.2, 2.5, h) + h / 2, y = seq(-1.4, 2, h) + h / 2)
  mask <- 1 * (g$x ^ 2 + g$y ^ 2 < 1) + 2 * ((g$x - 1.1) ^ 2 + g$y ^ 2 < 1.44) +
    4 * ((g$x - 0.4) ^ 2 + (g$y - 0.9) ^ 2 < 0.81)
  round(tabulate(mask, 7) * h ^ 2, 6)
})

# And random ones, half with empty regions.
set.seed(139)
for (i in 1:24) {
  k <- c(3, 4, 5)[[i %% 3 + 1]]
  v <- round(exp(stats::rnorm(2 ^ k - 1, 3, 1.2)))
  if (i %% 2) v[sample(length(v), length(v) %/% 2)] <- 0
  v[2 ^ (seq_len(k) - 1)] <- pmax(v[2 ^ (seq_len(k) - 1)], 1)
  sizes[[paste0('random', i)]] <- v
}

LOSSES <- c('sum_squared', 'sum_absolute', 'sum_squared_region_error',
            'sum_absolute_region_error', 'stress', 'log_sum_absolute')
cases <- expand.grid(name = names(sizes), shape = c('circle', 'ellipse'), loss = 'sum_squared', stringsAsFactors = FALSE)
cases <- rbind(cases, expand.grid(
  name = c('three', 'three_pairs', 'four', 'five'), shape = c('circle', 'ellipse'), loss = LOSSES[-1], stringsAsFactors = FALSE ))

# (The smooth |x| that mieco uses: of 1e-4 of the total, or 1e-3 of a logarithm.)
lines <- vapply(seq_len(nrow(cases)), function (i) {
  v   <- sizes[[cases$name[[i]]]]
  eps <- switch(cases$loss[[i]], sum_absolute = 1e-4 * sum(v), log_sum_absolute = 1e-3, 1e-4)
  paste(cases$shape[[i]], cases$loss[[i]], format(eps, digits = 15), log2(length(v) + 1), paste(format(v, digits = 15, trim = TRUE), collapse = ' '))
}, '')
out <- system2(file.path(build, 'euler/target/release/euler'), input = lines, stdout = TRUE)
stopifnot(length(out) == nrow(cases))

fits <- lapply(seq_along(out), function (i) {
  z <- as.numeric(strsplit(out[[i]], ' ')[[1]])
  m <- length(sizes[[cases$name[[i]]]])
  list(
    name = cases$name[[i]], shape = cases$shape[[i]], loss = cases$loss[[i]], size = sizes[[cases$name[[i]]]],
    value = z[[1]], stress = z[[2]], diag_error = z[[3]], area = z[3 + seq_len(m)],
    shapes = matrix(z[-seq_len(3 + m)], ncol = 5, byrow = TRUE, dimnames = list(NULL, c('x', 'y', 'a', 'b', 'angle'))) )
})
saveRDS(list(eunoia = '1.12.1', fits = fits), 'tests/full/expected/euler.rds', version = 2)
