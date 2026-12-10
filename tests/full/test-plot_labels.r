#test_that("heatmaps' long category labels are not cut off or covered", {

  # Every text drawn: its box, in inches from the device's bottom-left
  # corner (horizontal and vertical text; other angles are left out).
  texts <- new.env()
  texts$l <- list()
  trace(
    'text.default', where = asNamespace('graphics'), print = FALSE,
    tracer = bquote({
      .e <- .(texts)
      if (length(labels) && (is.character(labels) || is.factor(labels))) {
        .lab <- as.character(labels)
        .xy  <- grDevices::xy.coords(x, y, recycle = TRUE)
        .cx  <- if (!is.null(cex)) cex else 1
        .d   <- list(...)
        .din <- graphics::par('din')
        .e$l[[length(.e$l) + 1L]] <- list(
          labels = .lab,
          x   = graphics::grconvertX(.xy$x, 'user', 'ndc') * .din[[1]],
          y   = graphics::grconvertY(.xy$y, 'user', 'ndc') * .din[[2]],
          w   = graphics::strwidth(.lab, 'inches', cex = .cx),
          h   = graphics::strheight(.lab, 'inches', cex = .cx),
          adj = if (is.null(adj)) c(0.5, 0.5) else rep_len(adj, 2),
          srt = if (is.null(.d$srt)) graphics::par('srt') else .d$srt,
          din = .din, plt = graphics::par('plt') )
      }
    }) )

  # The boxes of the texts drawn by `expr`: a data frame with the call,
  # the label, its edges, and whether it lies in the plot region.
  boxes <- function (expr) {
    texts$l <- list()
    force(expr)
    out <- list()
    for (k in seq_along(texts$l)) {
      b  <- texts$l[[k]]
      rg <- b$plt * rep(b$din, each = 2)
      for (i in seq_along(b$labels)) {
        x <- b$x[[(i - 1) %% length(b$x) + 1]]
        y <- b$y[[(i - 1) %% length(b$y) + 1]]
        w <- b$w[[i]]
        h <- b$h[[i]]
        if (is.na(x) || is.na(y) || !nzchar(b$labels[[i]])) next
        if (isTRUE(b$srt == 0)) {
          x0 <- x - b$adj[[1]] * w; y0 <- y - b$adj[[2]] * h; x1 <- x0 + w; y1 <- y0 + h
        }
        else if (isTRUE(b$srt == 90)) {
          y0 <- y - b$adj[[1]] * w; x0 <- x - (1 - b$adj[[2]]) * h; y1 <- y0 + w; x1 <- x0 + h
        }
        else next
        out[[length(out) + 1L]] <- data.frame(
          call = k, label = b$labels[[i]], x0 = x0, x1 = x1, y0 = y0, y1 = y1,
          w = b$din[[1]], h = b$din[[2]], left = rg[[1]],
          inplot = x0 >= rg[[1]] && x1 <= rg[[2]] && y0 >= rg[[3]] && y1 <= rg[[4]],
          stringsAsFactors = FALSE )
      }
    }
    do.call(rbind, out)
  }
  # Labels outside the device (cut off), and texts outside the plot region
  # of different calls that overlap (a label under an axis title).
  cut_off <- function (b) b$label[b$x0 < -0.01 | b$x1 > b$w + 0.01 | b$y0 < -0.01 | b$y1 > b$h + 0.01]
  overlaps <- function (b) {
    o <- b[!b$inplot, , drop = FALSE]
    hit <- character(0)
    for (i in seq_len(nrow(o))) for (j in seq_len(nrow(o))) {
      if (i >= j || o$call[[i]] == o$call[[j]]) next
      if (min(o$x1[[i]], o$x1[[j]]) - max(o$x0[[i]], o$x0[[j]]) > 0.005 &&
          min(o$y1[[i]], o$y1[[j]]) - max(o$y0[[i]], o$y0[[j]]) > 0.005)
        hit <- c(hit, paste(o$label[[i]], '/', o$label[[j]]))
    }
    hit
  }

  # Twelve classes with names of 30 characters.
  set.seed(1)
  G   <- 12
  n   <- G * 5
  cls <- rep(sprintf('%02d %s', seq_len(G), 'class with a long name, abcd'), each = 5)
  cts <- matrix(stats::rpois(n * 15, 8), n, 15, dimnames = list(paste0('S', seq_len(n)), sprintf('%02d %s', 1:15, 'feature with a long name, a')))
  for (g in seq_len(G)) cts[cls == unique(cls)[[g]], g] <- cts[cls == unique(cls)[[g]], g] + 40
  meta <- data.frame(row.names = rownames(cts), grp = cls, stringsAsFactors = FALSE)

  rf  <- suppressMessages(random_forest(cts, 'grp', meta, n_trees = 25, n_folds = 2, seed = 1))
  fit <- suppressMessages(ancombc(cts[cls %in% unique(cls)[1:4], ], groups = 'grp', data = meta))
  ap  <- suppressMessages(ancombc_pairwise(fit))

  grDevices::pdf(NULL, width = 7, height = 7)
  b <- boxes(plot_heatmap(rf))
  expect_identical(cut_off(b), character(0))
  expect_identical(overlaps(b), character(0))
  expect_true(all(unique(cls) %in% b$label))
  expect_true(all(c('Observed', 'Predicted') %in% b$label))
  # The y axis title is left of every class name, the x axis title under them.
  yt <- b[b$label == 'Observed', ]
  yl <- b[b$label %in% unique(cls) & b$x1 <= b$left + 0.01, ]
  expect_equal(nrow(yl), G)
  expect_true(yt$x1 < min(yl$x0))
  b <- boxes(plot_heatmap(ap))
  expect_identical(cut_off(b), character(0))
  expect_identical(overlaps(b), character(0))
  grDevices::dev.off()

  # A short class name: as before, nothing cut off or covered.
  grDevices::pdf(NULL, width = 7, height = 7)
  short <- suppressMessages(random_forest(cts[1:20, ], rep(c('a', 'b'), 10), n_trees = 25, n_folds = 2, seed = 1))
  b <- boxes(plot_heatmap(short))
  expect_identical(cut_off(b), character(0))
  expect_identical(overlaps(b), character(0))
  grDevices::dev.off()

  # A small figure: cross_assoc()'s heatmap draws (its margins shrink).
  grDevices::pdf(NULL, width = 4, height = 3)
  ca <- suppressMessages(cross_assoc(cts[, 1:12], stats::setNames(as.data.frame(matrix(stats::rnorm(n * 12), n)), unique(cls))))
  expect_silent(plot_heatmap(ca))
  grDevices::dev.off()

  untrace('text.default', where = asNamespace('graphics'))

#})
