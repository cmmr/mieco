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


#--------------------------------------------------
# Rank plots: the names of the bars stay inside the plot, clear of each
# other and of the bars, cut short with "..." only when longer than the
# room beside their bar.
#--------------------------------------------------
# Over the bars above 0, under those below, each a step from the last.
expect_equal(rank_label_y(c(-3, -2.9, 1, 1.1, 5), 0.5, 1), c(-4.4, -3.4, 1.5, 2.5, 5.5))
expect_equal(rank_label_y(c(0, 0), 0.5, 1), c(0.5, 1.5))
# The range that holds them in 2 inches, at 0.2 inches a line.
eff <- c(-3, -2.9, 4, 4.1, 4.2)
lim <- rank_label_fit(eff, range(0, eff), 2, 0.2)
u   <- diff(lim) / 2
y   <- rank_label_y(eff, u * 0.1, u * 0.2)
expect_equal(lim, c(min(y) - u * 0.1, max(y) + u * 0.1), tolerance = 1e-6)
# With more names than lines the bars keep 30% of the height.
lim <- rank_label_fit(seq(1, 2, length.out = 60), c(0, 2), 2, 0.2)
expect_true(2 / diff(lim) > 0.2)

grDevices::pdf(NULL, width = 5, height = 5)
long <- paste0('Lachnospiraceae_NK4A136_group:Metabolites of the gut, project ', 1:12)
bars <- rank_layout(c(-6:-1, 1:5, 5.01), long, name_any = TRUE, labels = 12)
plot_rank_bars(bars, list(), 'main', 'ylab')
usr  <- graphics::par('usr')
at   <- rank_draw_labels(bars, 0.7)
expect_true(all(at$x - at$w / 2 >= usr[1] - 1e-9) && all(at$x + at$w / 2 <= usr[2] + 1e-9))
expect_true(all(at$y > usr[3]) && all(at$y < usr[4]))
expect_true(all(endsWith(at$labels[at$labels != long], '...')) && any(at$labels != long) && any(at$labels == long))
expect_true(all(diff(sort(at$y)) >= plot_line_h(0.7) * diff(usr[3:4]) / graphics::par('pin')[2] - 1e-6))
# Short names are drawn whole.
bars <- rank_layout(c(-1, 2, 3), c('a', 'b', 'c'), name_any = TRUE)
plot_rank_bars(bars, list(), 'main', 'ylab')
expect_identical(rank_draw_labels(bars, 0.7)$labels, c('a', 'b', 'c'))
# With a legend below the plot.
cn <- matrix(rep_len(c(3, 9, 1, 4, 12, 7, 2), 80), 10, 8, dimnames = list(NULL, paste0('F', 1:8)))
o  <- pca(cn, cpus = 1)
expect_silent(plot_rank(o, numerator = 'F1', denominator = 'F2', legend = 'bottom'))
expect_silent(plot_rank(o, loadings = 0))
grDevices::dev.off()
expect_identical(plot_ellipsize(character(0), 1), character(0))


#--------------------------------------------------
# The names of an ordination's arrows and centroids: inside the plot region,
# clear of each other, near what they name; long ones on two lines, smaller
# or cut short.
#--------------------------------------------------
grDevices::pdf(NULL, width = 5, height = 5)
graphics::plot(c(-1, 1), c(-1, 1), type = 'n')
rx  <- graphics::grconvertX(graphics::par('usr')[1:2], 'user', 'inches')
ry  <- graphics::grconvertY(graphics::par('usr')[3:4], 'user', 'inches')
inn <- function (b) all(b[, 1] >= rx[1] & b[, 2] <= rx[2] & b[, 3] >= ry[1] & b[, 4] <= ry[2])
clear <- function (b) {
  hit <- FALSE
  for (i in seq_len(nrow(b) - 1)) for (j in (i + 1):nrow(b))
    hit <- hit || (b[i, 1] < b[j, 2] && b[j, 1] < b[i, 2] && b[i, 3] < b[j, 4] && b[j, 3] < b[i, 4])
  !hit
}
long <- c('g__[Eubacterium] coprostanoligenes group', 'Christensenellaceae R-7 group', 'Prevotella')
a    <- cbind(c(-0.98, -0.95, 1), c(0.9, 0.88, -1))
pl   <- plot_place_labels(a[, 1], a[, 2], long, 0.8, tips = TRUE)
expect_true(inn(pl$boxes) && clear(pl$boxes) && all(pl$clear))
expect_identical(pl$far, c(FALSE, FALSE, FALSE))
# An arrow with room has its name beyond its tip, the way it points.
pl <- plot_place_labels(c(0.3, 0), c(0, -0.3), c('a', 'b'), tips = TRUE)
expect_true(pl$x[[1]] > 0.3 && abs(pl$y[[1]]) < 1e-9 && pl$y[[2]] < -0.3 && abs(pl$x[[2]]) < 1e-9)
# Clear of the boxes that are taken; many at one place lead back to it.
box <- plot_mark_boxes(0.34, 0, 0.2)
expect_true(clear(rbind(box, plot_place_labels(0.3, 0, 'a', tips = TRUE, taken = box)$boxes)))
pl <- plot_place_labels(rep(0, 12), rep(0, 12), rep('Prevotella', 12))
expect_true(all(pl$clear) && any(pl$far) && !all(pl$far))
expect_silent(plot_draw_placed(pl, 'black'))
expect_identical(is.na(plot_place_labels(c(NaN, 0), c(0, 0), c('a', 'b'))$x), c(TRUE, FALSE))
# Sizes: whole, on two lines, smaller, cut short.
expect_identical(plot_fit_names('Gut', 2, 0.8), list(labels = 'Gut', cex = 0.8))
expect_identical(plot_fit_names('Fasting glucose', 0.7, 0.8)$labels, 'Fasting\nglucose')
expect_true(plot_fit_names('Lachnospiraceae', 0.75, 0.8)$cex < 0.8)
tiny <- plot_fit_names(c(long[[1]], 'Lachnospiraceae_unclassified'), 0.6, 0.8)
expect_true(tiny$cex == 0.6 && all(endsWith(tiny$labels, '...')) && all(plot_text_w(tiny$labels, 0.6) <= 0.6))
# Taller than the plot: centred.
graphics::par(pin = c(2, 0.1))
graphics::plot(c(-1, 1), c(-1, 1), type = 'n')
expect_equal(plot_place_labels(0, 0.9, 'x')$y, 0, tolerance = 1e-6)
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
# (What fills more than a fifth of the plot is left out.)
grDevices::pdf(NULL, width = 5, height = 5)
graphics::plot(0:1, 0:1, type = 'n')
pin <- graphics::par('pin')
expect_identical(ord_loading_room(list(boxes = rbind(c(0, pin[1], 0, pin[2] * 0.1), c(0, 1, 0, 1), c(0, pin[1], 0, pin[2] * 0.09), c(0, pin[1], 0, pin[2] * 0.09)),
                                       clear = c(TRUE, FALSE, TRUE, TRUE), far = rep(FALSE, 4))), c(TRUE, FALSE, TRUE, FALSE))
grDevices::dev.off()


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
expect_identical(decay_sub(NULL, 'slope -0.1', list()), 'slope -0.1')
st  <- c('slope -0.0215, p = 0.08', 'slope -0.0225, p = 0.05')
expect_identical(decay_sub(c('a', 'b'), st, list(cex.sub = 0.5)), paste0('a: ', st[1], '; b: ', st[2]))
expect_identical(decay_sub(c('healthy', 'ill'), st, list()), paste0('healthy: ', st[1], '\nill: ', st[2]))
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
