# (The build tier's tests/full/build/test-tree_plot.r has most of plot_tree()'s tests.)
source('../figure_parts.r', local = TRUE)

# The key of the clades' codes, with many of them: beside the tree, in the right margin,
# its rows within the plot region's height and its columns within the figure; the tree the
# plot region's full height, as wide as that needs (circular), or at least 60% of the
# figure's width (phylogram). At 640 x 420, 900 x 600 and 1200 x 800 pixels (96 dpi).
big <- data.frame(P = rep(paste0('P', 1:2), each = 40), C = paste0('C', 1:80), G = paste0('G', 1:80))
bv  <- stats::setNames(rep('x', 82), c('P1', 'P2', paste0('P', rep(1:2, each = 40), '|C', 1:80)))
for (sz in list(c(640, 420), c(900, 600), c(1200, 800))) for (ty in c('circular', 'phylogram')) {
  w    <- sz[[1]] / 96
  h    <- sz[[2]] / 96
  f    <- drawn_figure(plot_tree(big, values = bv, clade_labels = 1:2, type = ty), w, h)
  p    <- f$panels[[1]]
  k    <- figure_marks(f, 'key', 'text')[[1]]
  rg   <- c(p$margins[[2]], w - p$margins[[4]], p$margins[[1]], h - p$margins[[3]])
  more <- grepl('^... and [0-9]+ more$', k$label)
  inf  <- paste(ty, sz[[1]])
  expect_identical(sum(!more) + sum(as.integer(gsub('[^0-9]', '', k$label[more]))), 80L, info = inf)
  expect_identical(which(more), if (any(more)) length(k$label) else integer(0), info = inf)
  expect_true(all(k$x > rg[[2]] & k$x < w & k$y > rg[[3]] & k$y < rg[[4]]), info = inf)
  expect_true(rg[[4]] - rg[[3]] >= h - 1.2, info = inf)
  if (ty == 'circular') expect_true(rg[[2]] - rg[[1]] >= (rg[[4]] - rg[[3]]) * 0.999, info = inf)
  else expect_true(rg[[2]] >= 0.6 * w - 1e-9, info = inf)
}
# All 80 at 1200 x 800; fewer, and how many more, at 480 x 320.
expect_identical(length(drawn_text(drawn_figure(plot_tree(big, values = bv, clade_labels = 1:2), 1200 / 96, 800 / 96), 'key')), 80L)
expect_true(any(grepl('more$', drawn_text(drawn_figure(plot_tree(big, values = bv, clade_labels = 1:2), 5, 320 / 96), 'key'))))
