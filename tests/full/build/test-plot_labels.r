#test_that("heatmaps' long category labels are not cut off or covered", {

source('../figure_parts.r', local = TRUE)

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
          adj = if (is.null(adj)) c(0.5, 0.5) else ifelse(is.na(rep_len(adj, 2)), 0.5, rep_len(adj, 2)),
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


#--------------------------------------------------
# Rank plots: the names of the bars stay inside the plot, clear of each
# other and of the bars, cut short with "..." only when longer than the
# room beside their bar.
#--------------------------------------------------
# The boxes of the marks `m` of names in the figure `f`, in inches: left, right, bottom,
# top. (A device of the same font measures them.)
boxes_of <- function (f, m) {
  p  <- f$panels[[1L]]
  w  <- p$window
  x0 <- p$margins[[2L]]; x1 <- f$width - p$margins[[4L]]; y0 <- p$margins[[1L]]; y1 <- f$height - p$margins[[3L]]
  do.call(rbind, lapply(m, function (m) {
    x <- if (m$units == 'data') x0 + (m$x - w[[1L]]) / (w[[2L]] - w[[1L]]) * (x1 - x0) else m$x
    y <- if (m$units == 'data') y0 + (m$y - w[[3L]]) / (w[[4L]] - w[[3L]]) * (y1 - y0) else m$y
    s <- rep_len(m$size, length(x))
    ww <- mapply(function (l, s) graphics::strwidth(l, 'inches', cex = s), m$label, s)
    hh <- mapply(function (l, s) graphics::strheight(l, 'inches', cex = s), m$label, s)
    cbind(x - m$h * ww, x + (1 - m$h) * ww, y - hh / 2, y + hh / 2)
  }))
}
region_of <- function (f) with(f$panels[[1L]], c(margins[[2L]], f$width - margins[[4L]], margins[[1L]], f$height - margins[[3L]]))
inside <- function (b, r, by = 0.02) all(b[, 1] >= r[[1L]] - by & b[, 2] <= r[[2L]] + by & b[, 3] >= r[[3L]] - by & b[, 4] <= r[[4L]] + by)
clear  <- function (b) {
  hit <- FALSE
  for (i in seq_len(nrow(b) - 1)) for (j in (i + 1):nrow(b))
    hit <- hit || (b[i, 1] < b[j, 2] && b[j, 1] < b[i, 2] && b[i, 3] < b[j, 4] && b[j, 3] < b[i, 4])
  !hit
}
grDevices::pdf(NULL, width = 5, height = 5)
graphics::plot.new()
long <- paste0('Lachnospiraceae_NK4A136_group:Metabolites of the gut, project ', 1:12)
bars <- function (effect, feature, ...) {
  x <- plot_input('rank', data.frame(feature = feature, effect = effect, p_value = 0.01, p_adjusted = 0.01, reject = TRUE, stringsAsFactors = FALSE))
  f <- figure_of(x, 'rank', w = 5, h = 5, ...)
  list(f = f, m = figure_marks(f, 'labels', 'text'))
}
b   <- bars(c(-6:-1, 1:5, 5.01), long, labels = 12)
at  <- boxes_of(b$f, b$m)
lab <- unlist(lapply(b$m, `[[`, 'label'))
expect_identical(length(lab), 12L)
expect_true(inside(at, region_of(b$f)) && clear(at))
expect_true(all(endsWith(lab[!lab %in% long], '...')) && any(!lab %in% long))
# Short names are drawn whole.
expect_identical(sort(unlist(lapply(bars(c(-1, 2, 3), c('a', 'b', 'c'))$m, `[[`, 'label'))), c('a', 'b', 'c'))
# With a legend below the plot.
cn <- matrix(rep_len(c(3, 9, 1, 4, 12, 7, 2), 80), 10, 8, dimnames = list(NULL, paste0('F', 1:8)))
o  <- pca(cn, cpus = 1)
expect_silent(plot_rank(o, numerator = 'F1', denominator = 'F2', legend = 'bottom'))
expect_silent(plot_rank(o, loadings = 0))
expect_identical(plot_ellipsize(character(0), 1), character(0))


#--------------------------------------------------
# The names of an ordination's arrows and centroids: inside the plot region,
# clear of each other, near what they name; long ones on two lines, smaller
# or cut short.
#--------------------------------------------------
set.seed(5)
taxa <- c('g__[Eubacterium] coprostanoligenes group', 'Christensenellaceae R-7 group', 'Prevotella', 'Lachnospiraceae_unclassified', 'Gut', 'Fasting glucose')
for (s in c(3.5, 5, 8)) {
  y  <- matrix(stats::rpois(20 * 6, rep(c(5, 9, 30, 4, 50, 12), each = 20)), 20, dimnames = list(NULL, taxa))
  f  <- figure_of(pca(y, norm = 'clr', pseudocount = 1, cpus = 1), w = s, h = s)
  at <- boxes_of(f, figure_marks(f, 'features', 'text'))
  expect_true(inside(at, region_of(f)) && clear(at), info = s)
}
grDevices::dev.off()

# In a small panel, the features whose names have room, the first first; as
# many as asked for otherwise.
set.seed(3)
cn  <- matrix(rpois(60 * 12, rep(exp(rnorm(12, 3)), each = 60)), 60, 12, dimnames = list(paste0('s', 1:60), paste('Lachnospiraceae NK4A136 group', 1:12)))
ds  <- data.frame(site = rep(c('a', 'b', 'c', 'd'), 15), row.names = rownames(cn))
sp  <- pca(cn, data = ds, split = 'site', cpus = 1)
arrows_drawn <- function (w, h, ...) {
  grDevices::pdf(NULL, width = w, height = h)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  plot_scatter(sp, ...)
  txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op)
    if (identical(op[[2]][[1]]$name, 'C_text')) Filter(is.character, as.list(op[[2]])[-1])))
  sum(grepl('Lachno', txt)) / 13   # (each with its halo)
}
big <- arrows_drawn(14, 14)
expect_true(arrows_drawn(5, 5) < big && big > 12L)
expect_true(arrows_drawn(5, 5, loadings = 12) > 40L)   # (but arrows too short to draw)

#--------------------------------------------------
# Subtitles: a statistic stays on one line, and distance_decay()'s has a line
# for each group where they don't fit one.
#--------------------------------------------------
grDevices::pdf(NULL, width = 4, height = 4)
graphics::plot.new()
two <- plot_fit_text('R-squared = 0.332, adj. R-squared = 0.0932, p < 0.001', 2.1)
expect_identical(two, 'R-squared = 0.332,\nadj. R-squared = 0.0932,\np < 0.001')
expect_true(grepl('\n= |=\n', plot_fit_text('statistic = 0.332', 0.5)))      # no room for it: at any space
# Whatever the width that holds a name and its value, they stay together: with
# "adj." on the line before, where the three have no room; after a colon too.
for (s in c('R-squared = 0.333, adj. R-squared = 0.0826', 'R-squared = 0.234, adj. R-squared = -0.0539', 'KL divergence = 0.31, p < 0.001 (99 permutations)',
            'healthy controls: -0.0215, p = 0.08; ill: 0.0225, p > 0.9', 'Procrustes sum of squares = 0.52 (symmetric)')) {
  parts <- regmatches(s, gregexpr('[^ (]+( [=<>] |: )[-0-9.]+', s))[[1]]
  expect_true(length(parts) >= 1L)
  for (w in seq(max(plot_text_w(parts, 1, 1)) + 0.12, 4, by = 0.1)) {
    lines <- strsplit(plot_fit_text(s, w), '\n', fixed = TRUE)[[1]]
    expect_true(all(vapply(parts, function (v) any(grepl(v, lines, fixed = TRUE)), NA)), info = paste(w, plot_fit_text(s, w)))
    expect_true(all(plot_text_w(lines, 1, 1) <= w + 1e-9), info = paste(w, s))
  }
}
expect_identical(plot_words('adj. R-squared = 0.0826', plot_text_w('R-squared = 0.0826', 1, 1) + 0.01), c('adj.', 'R-squared = 0.0826'))
grDevices::dev.off()
xy  <- matrix(stats::runif(120), 60, dimnames = list(rownames(cn), NULL))
ds$grp <- rep(c('healthy controls of the first cohort', 'ill'), each = 30)
dd  <- suppressWarnings(distance_decay(bray(cn, cpus = 1), stats::dist(xy), 'grp', data = ds, split = 'site', permutations = 19, cpus = 1))
grDevices::pdf(NULL, width = 8, height = 8)
grDevices::dev.control('enable')
plot_scatter(dd)
txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op)
  if (identical(op[[2]][[1]]$name, 'C_text')) Filter(is.character, as.list(op[[2]])[-1])))
sub <- grep('\nill: ', txt, value = TRUE, fixed = TRUE)
expect_identical(length(sub), 4L)
expect_true(all(grepl('^healthy.*\\.\\.\\.: -?[0-9.e-]+, p = [0-9.]+\nill: -?[0-9.e-]+, p = [0-9.]+$', sub)))
grDevices::dev.off()
