# Plots laid out by the C core (plans/core_plots.md), those that are not of an
# ordination: each draws the marks that R's own code drew, to 0.01 points, alone,
# with arguments, and split into panels. A few thousand random ones are in the
# validation tier.

source('../plot_results.r', local = TRUE)
op <- options(mieco.plot_note = FALSE)
ns <- asNamespace('mieco')

jobs <- plot_jobs()
expect_true(length(jobs) >= 300L)
agree <- function (job, args = list(), ...) {
  d <- charts_differ(job, args, ...)
  # (The weights' names beside response curves are spread by a PDF's height of type, or the font's.)
  expect_true(isTRUE(d < if (job$type == 'prc') 1.5 else 0.0101), info = paste(job$name, paste(deparse(args), collapse = ''), format(as.vector(d)), attr(d, 'why'), attr(d, 'at')))
}
for (job in jobs) if (job$type != 'contour') {
  agree(job)
  # (diablo()'s plots warned of a caption.)
  agree(job, c(if (!is_mieco(job$x, c('first_differences', 'first_distances'))) list(main = 'M'), list(las = 1, col = c('red', 'blue')), if (!is_mieco(job$x, 'diablo')) list(caption = 'cc')), w = 10, h = 5)
}


# Contours: the lines are those of contourLines(), where no cell is a saddle. ====

su   <- Find(function (j) j$type == 'contour', jobs)$x
ends <- function (x, y) {   # Each piece of a line, from its left end.
  n <- length(x)
  s <- cbind(x[-n], y[-n], x[-1], y[-1])
  s <- s[stats::complete.cases(s), , drop = FALSE]
  s <- ifelse(rep(s[, 1] < s[, 3] | s[, 1] == s[, 3] & s[, 2] <= s[, 4], 4), s, s[, c(3, 4, 1, 2)])
  dim(s) <- c(length(s) / 4, 4)
  apply(round(s, 6), 1, paste, collapse = ' ')
}
set.seed(4)
grids <- c(attr(su, 'grid')[1], lapply(1:20, function (i) {
  nx <- sample(3:14, 1); ny <- sample(3:14, 1)
  z  <- outer(1:nx, 1:ny, function (a, b) a / nx + (b / ny) ^ 2 + sin(i) * a * b / nx / ny)
  if (i %% 3 == 0) z[sample(nx * ny, nx * ny %/% 6)] <- NA
  list(x = sort(stats::runif(nx)), y = sort(stats::runif(ny)), z = z)
}))
for (g in grids) {
  attr(su, 'grid')[[1L]] <- g
  f <- ns$core_figure(su, 'contour', list(labels = FALSE, n_levels = 6), list(width = 7, height = 7))
  m <- Filter(function (m) m$role == 'contours', f$panels[[1L]]$marks)
  a <- unlist(lapply(m, function (m) ends(m$x, m$y)))
  b <- unlist(lapply(grDevices::contourLines(g$x, g$y, g$z, levels = pretty(range(g$z, na.rm = TRUE), 6)), function (l) ends(l$x, l$y)))
  expect_identical(sort(unique(a)), sort(unique(b)))
}


# The SVG that the core writes has as many texts and symbols as the figure. ====

for (job in jobs[seq(1, length(jobs), 3)]) if (job$type != 'map') {   # (A map needs coordinates.)
  f   <- ns$core_figure(job$x, job$type, list(), list(width = 7, height = 7))
  svg <- strsplit(ns$core_svg(f), '\n', fixed = TRUE)[[1L]]
  m   <- c(f$marks, unlist(lapply(f$panels, `[[`, 'marks'), recursive = FALSE))
  said <- unlist(lapply(m, function (m) if (m$type == 'text') m$label[!is.na(m$label) & nzchar(m$label)] else if (m$type == 'axis') m$labels[nzchar(m$labels)]))
  expect_true(sum(startsWith(svg, '<text') & !grepl(' stroke="', svg, fixed = TRUE)) >= length(said), info = job$name)
  expect_true(all(vapply(m, function (m) all(is.finite(c(m$x, m$y)) | is.na(c(m$x, m$y))), NA)), info = job$name)
  expect_false(any(grepl('nan|inf', tolower(gsub('>[^<]*<', '><', svg)))), info = job$name)
}
options(op)
