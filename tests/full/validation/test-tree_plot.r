# (Validation tier. The build tier's tests/full/build/test-tree_plot.r has the rest.)

#test_that("plot_tree", {

  # plot_tree(): the layouts by hand, values and their sources, the
  # drawing on a null device, the circular layout and LEfSe's cladogram,
  # and errors. Every plot here goes to pdf(NULL), which is closed again.

  draw <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    v <- withVisible(plot_tree(...))
    attr(v$value, 'visible') <- v$visible
    v$value
  }

  # The title, subtitle and caption that a call draws, from the recorded
  # display list: the title is graphics::title()'s (the plot's own, empty,
  # then the left-aligned one drawn after it); the subtitle and caption
  # are graphics::text()'s, the subtitle in plain type over its baseline,
  # the caption grey, hanging from its top.
  titles <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot_tree(...)
    ttl <- list(main = NULL, sub = NULL, caption = NULL)
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (identical(a[[1]]$name, 'C_title') && is.character(a[[2]]) && any(nzchar(a[[2]])))
        ttl$main <- a[[2]]
      if (!identical(a[[1]]$name, 'C_text') || !is.character(a[[3]])) next
      adj <- as.numeric(a[[4]])
      if (identical(adj, c(0, 1)) && identical(a[[9]], 'grey30')) ttl$caption <- a[[3]]
      else if (identical(adj, c(0, 0)) && isTRUE(a[[10]] == 1)) ttl$sub <- a[[3]]
    }
    ttl
  }


  # -----------------------------------------------------------------------
  # Taxonomy tables, and LEfSe's cladogram.
  # -----------------------------------------------------------------------


  # lefse(taxonomy =) results.
  set.seed(3)
  grDevices::pdf(NULL)
  grDevices::dev.off()

  # Many clades: codes past z, and the legend's columns.
  big <- data.frame(P = rep(paste0('P', 1:2), each = 40), C = paste0('C', 1:80), G = paste0('G', 1:80))
  bv  <- stats::setNames(rep('x', 82), c('P1', 'P2', paste0('P', rep(1:2, each = 40), '|C', 1:80)))

  # The key of codes: in columns of at most `rows`, as many as fit; when
  # they don't all fit, those with the largest scores, in their order, and
  # a last row of how many more.
  kf <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    graphics::plot.new()
    tree_key_fit(...)
  }

  # Drawn: the key beside the tree, in the right margin, its rows within
  # the plot region's height and its columns within the figure; the tree
  # the plot region's full height, as wide as that needs (circular), or at
  # least 60% of the figure's width (phylogram). At 640 x 420, 900 x 600
  # and 1200 x 800 pixels (96 dpi).
  kp <- new.env()
  trace('tree_key_draw', where = asNamespace('mieco'), print = FALSE, tracer = bquote(
    assign('k', list(plan = plan, rg = plot_region(), fin = graphics::par('fin'),
                     usr = graphics::par('usr')), envir = .(kp)) ))
  keyed <- function (w, h, ...) {
    grDevices::pdf(NULL, width = w / 96, height = h / 96)
    on.exit(grDevices::dev.off())
    kp$k <- NULL
    plot_tree(...)
    kp$k
  }
  for (sz in list(c(640, 420), c(900, 600), c(1200, 800))) {
    for (ty in c('circular', 'phylogram')) {
      k   <- keyed(sz[[1]], sz[[2]], big, values = bv, clade_labels = 1:2, type = ty)
      f   <- k$plan$fit
      rg  <- k$rg
      inf <- paste(ty, sz[[1]])
      expect_true(all(tabulate(f$col) <= f$rows), info = inf)
      expect_identical(length(f$keep) + f$more, 80L, info = inf)
      expect_identical(length(f$lines), length(f$keep) + (f$more > 0L), info = inf)
      expect_true(rg[[4]] - k$plan$cat_h - 0.05 - f$rows * k$plan$rh >= rg[[3]] - 1e-9, info = inf)
      expect_true(rg[[2]] + TREE_KEY_PAD + k$plan$w <= k$fin[[1]] + 1e-9, info = inf)
      expect_true(k$plan$w > 0 && rg[[2]] < k$fin[[1]] - k$plan$w, info = inf)
      expect_true(rg[[4]] - rg[[3]] >= k$fin[[2]] - 1.2, info = inf)
      if (ty == 'circular') {
        expect_true(rg[[2]] - rg[[1]] >= (rg[[4]] - rg[[3]]) * 0.999, info = inf)
        expect_equal(diff(k$usr[3:4]) / (rg[[4]] - rg[[3]]), diff(k$usr[1:2]) / (rg[[2]] - rg[[1]]), info = inf)
      }
      else expect_true(rg[[2]] >= 0.6 * k$fin[[1]] - 1e-9, info = inf)
    }
  }
  # All 80 at 1200 x 800; fewer, and how many more, at 480 x 320.
  expect_identical(keyed(1200, 800, big, values = bv, clade_labels = 1:2)$plan$fit$more, 0L)

#})
