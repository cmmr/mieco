# Plots laid out by the C core (plans/core_plots.md): the ordination scatter that
# base graphics draw from its display list is the one that R's own code drew, mark
# by mark; the ticks, windows, labels and colours are R's; and the SVG that the
# core writes has the marks that R's device draws. More of each in the validation
# tier.

source('../core_plots.r')
op <- options(mieco.plot_note = FALSE)
ns <- asNamespace('mieco')
scale_of <- function (...) .Call(ns$C_mieco_call, '.scale', list(...), ns$cpu_limits())
quiet    <- function (expr) suppressWarnings(suppressMessages(expr))

# The same marks: to 0.01 points, which is the last digit of the PDF.
agree <- function (name, draw, ...) {
  m <- lapply(c(TRUE, FALSE), function (old) quiet(pdf_marks(draw, old = old, ...)))
  d <- marks_differ(m[[1L]], m[[2L]])
  expect_true(length(m[[2L]]) > 0L && isTRUE(d < 0.0101), info = paste(name, format(as.vector(d)), attr(d, 'why'), attr(d, 'at')))
}


# Scales. ====

grDevices::pdf(NULL, 7, 5)
graphics::par(mai = rep(0.5, 4))
graphics::plot.new()
set.seed(1)
for (i in 1:300) {
  x   <- stats::rnorm(2) * 10 ^ stats::runif(1, -5, 5)
  y   <- stats::rnorm(2) * 10 ^ stats::runif(1, -5, 5)
  if (i %% 7 == 0)  x[] <- if (i %% 2) x[[1L]] else 0
  if (i %% 11 == 0) y[2] <- y[1]
  asp <- if (i %% 3) c(1, 2, 0.5)[[1L + i %% 2]]
  if (x[1] == x[2] && y[1] == y[2]) asp <- NULL
  graphics::plot.window(x, y, asp = asp %||% NA)
  u <- graphics::par('usr')
  w <- scale_of(what = 'window', xlim = x, ylim = y, asp = asp, w = 6, h = 4)
  expect_true(max(abs(u - w) / rep(abs(c(u[2] - u[1], u[4] - u[3])), each = 2)) < 1e-12, info = paste('window', i))
  a <- graphics::axTicks(1)
  b <- scale_of(what = 'ticks', lo = u[1], hi = u[2])
  expect_equal(b, a, tolerance = 1e-9, info = paste('ticks', i))
  n <- 2L + i %% 7L
  z <- sort(stats::rnorm(2)) * 10 ^ stats::runif(1, -8, 8)
  expect_equal(scale_of(what = 'pretty', lo = z[1], hi = z[2], n = n), pretty(z, n), tolerance = 1e-9, info = paste('pretty', i))
  v <- signif(stats::rnorm(1 + i %% 5) * 10 ^ stats::runif(1, -8, 8), 1 + i %% 6)
  expect_identical(scale_of(what = 'format', x = v), format(v, trim = TRUE), info = paste('format', i))
}
invisible(grDevices::dev.off())

for (k in c(1, 3, 8, 9, 12, 40)) expect_identical(scale_of(what = 'palette', n = k), plot_palette(k))
# (To one step of a channel: where R has no long double, its own ramp rounds
# a colour or two of a hundred the other way.)
near_colors <- function (a, b) length(a) == length(b) && all(abs(grDevices::col2rgb(a, alpha = TRUE) - grDevices::col2rgb(b, alpha = TRUE)) <= 1L)
for (g in c(GRADIENTS$id, '-viridis', '-Blues', '-batlow')) for (n in c(2L, 9L, 100L))
  expect_true(near_colors(scale_of(what = 'ramp', colors = g, n = n), gradient_colors(g, n)), info = paste(g, n))
expect_identical(scale_of(what = 'ramp', colors = c('red', '#00FF00', 'grey30'), n = 17L), grDevices::colorRampPalette(c('red', '#00FF00', 'grey30'))(17))
expect_null(scale_of(what = 'ramp', colors = 'no colour', n = 3L))
for (v in c(paste0('grey', c(0, 7, 50, 90, 100)), 'firebrick', 'maroon', '#ABC', '#11223344', 'green'))
  expect_identical(scale_of(what = 'color', colors = v), core_hex(if (v == '#ABC') '#AABBCC' else v), info = v)
expect_identical(core_colors(c(a = 'red', b = NA, c = 'x')), c(a = '#FF0000', b = NA, c = 'x'))
expect_identical(core_colors(factor(c('b', 'a'))), core_hex(2:1))


# The scatter, by the old code and the new. ====

dm  <- bray(iris[, 1:4])
cnt <- round(iris[, 1:4] * 10)
two <- droplevels(subset(iris, Species != 'setosa'))
ords <- list(
  pcoa = pcoa(dm, correction = 'cailliez'), nmds = nmds(dm), isomap = isomap(dm, n_neighbors = 50), tsne = quiet(tsne(dm, max_iters = 20)),
  capscale = capscale(dm, ~ Species + Sepal.Width, iris), rda = rda(cnt, ~ Species * Sepal.Length, iris, norm = 'hellinger'), cca = cca(cnt, 'Species', iris),
  ca = ca(cnt), dca = dca(cnt), pca = pca(iris[, 1:4], scale = TRUE), clr = pca(mieco::ex_counts, norm = 'clr', pseudocount = 1), plsda = plsda(cnt, 'Species', iris),
  oplsda = oplsda(round(two[, 1:4] * 10), 'Species', two), procrustes = procrustes(pcoa(dm, n_axes = 2), pca(iris[, 1:4], n_axes = 2)),
  lda1 = lda(two[, 1:4], 'Species', two), one = pca(iris[, 1:4], n_axes = 1) )
for (nm in names(ords)) {
  o <- ords[[nm]]
  g <- if (nrow(o) == 150) iris$Species else rep(c('b', 'a', 'c'), length.out = nrow(o))
  agree(nm, function () plot(o))
  agree(paste(nm, 'groups'), function () plot(o, g, ellipses = 'confidence', hulls = TRUE, spiders = TRUE, fill = 0.3, legend = 'bottom'), w = 6, h = 5)
}
o <- ords$pcoa
b <- ord_biplot(ords$clr, count_rollup(mieco::ex_counts, substr(colnames(mieco::ex_counts), 1, 3)))
calls <- list(
  gradient = quote(plot(o, 'Sepal.Length', iris, col = '-batlow', las = 1)), axes = quote(plot(o, iris$Species, axes = c(3, 1), pch = 1:3, cex = 1:3 / 2)),
  names = quote(plot(o, 'Species', iris, col = c(virginica = 'red', setosa = 'blue', versicolor = 'green'), legend = NULL)),
  missing = quote(plot(o, c(NA, as.character(iris$Species[-1])))), dates = quote(plot(o, as.Date('2020-01-01') + iris$Petal.Width %/% 1)), many = quote(plot(o, rep(LETTERS, length.out = 150))),
  text = quote(plot(o, main = 'A long title that has to be wrapped onto more than the one line it is written on', sub = 's', caption = 'c', xlab = 'x', cex.main = 1.5, font.lab = 2, col.lab = 'navy')),
  limits = quote(plot(o, xlim = c(1, -1), ylim = c(-0.2, 0.3), xaxt = 'n')), plain = quote(plot(o, ann = FALSE, asp = NA, bty = 'l', tck = 0.02)),
  letters = quote(plot(o, pch = c('a', 'b'), col = 2:4)), fill = quote(plot(o, pch = 21, bg = 'gold', lwd = 2)), none = quote(plot(o, type = 'n')),
  small = quote({ graphics::par(mfrow = c(2, 3), mar = c(2, 2, 2, 1)); for (k in 1:4) plot(ords[[k]], 'Species', iris, sub = '', legend = NULL) }),
  set = quote({ graphics::par(cex = 0.8, las = 1, mgp = c(2, 0.5, 0), bg = 'ivory', fg = 'grey20', ps = 11); plot(ords$capscale, iris$Species) }),
  added = quote({ plot(o, iris$Species); graphics::abline(h = 0); graphics::points(0, 0); plot(envfit(o, iris, permutations = 9), add = TRUE) }),
  covariance = quote(plot(ords$pca, scaling = 'covariance', links = c('Sepal.Length', 'Petal.Width', 'Sepal.Width'))), contribution = quote(plot(ords$clr, scaling = 'contribution', loadings = 20)),
  scaling = quote(plot(ords$cca, scaling = 1)), arrows = quote(plot(ords$clr, arrows = b)), 
  test = quote(plot(procrustes_test(pcoa(dm, n_axes = 2), pca(iris[, 1:4], n_axes = 2), permutations = 9, seed = 1), 'Species', iris)),
  coinertia = quote(plot(coinertia(iris[, 1:2], iris[, 3:4], permutations = 9, seed = 1), iris$Species)), plane = quote(plot(coinertia(iris[, 1:2], iris[, 3:4]), target = FALSE)) )
for (nm in names(calls)) agree(nm, function () eval(calls[[nm]]))
agree('narrow', function () plot(ords$capscale, 'Species', iris), w = 3, h = 4)


# A panel per level. ====

set.seed(8)
n    <- 54
meta <- data.frame(row.names = paste0('S', 1:n), site = rep(c('oral', 'gut', 'skin'), c(26, 26, 2)), diet = rep(c('b', 'a', 'c'), 18), ph = round(stats::rnorm(n, 7), 2))
cts  <- matrix(stats::rpois(n * 9, 9) + 1, n, 9, dimnames = list(rownames(meta), paste0('f', 1:9)))
cts[meta$diet == 'a', 1:3] <- cts[meta$diet == 'a', 1:3] * 4
half <- rep(c('u', 'v'), each = 27)
S <- quiet(list(
  pcoa = pcoa(bray(cts), data = meta, split = 'site'), pca = pca(cts, norm = 'clr', split = half), rda = rda(cts, 'diet', meta, norm = 'hellinger', split = half),
  lda = lda(cts[, 1:4], rep(c('x', 'y', 'y'), 18), split = half),
  test = procrustes_test(pcoa(bray(cts), n_axes = 2), pca(cts, n_axes = 2), permutations = 99, seed = 1, split = half),
  coinertia = coinertia(cts[, 1:4], cts[, 5:9], permutations = 99, seed = 1, split = half) ))
for (nm in names(S)) {
  agree(paste('split', nm), function () plot_scatter(S[[nm]], 'diet', meta), w = 9, h = 5)
  agree(paste('split', nm, 'shared'), function () plot_scatter(S[[nm]], 'ph', meta, shared_axes = 'both', main = 'M', legend = 'bottom'), w = 6, h = 6)
}
agree('split, small', function () plot_scatter(S$pcoa, 'diet', meta, ellipses = 'data', caption = ''), w = 3.2, h = 3)
agree('split, one', function () plot_scatter(S$pcoa, 'diet', meta, panels = 'gut', max_panels = 1))
agree('split, by sample', function () plot_scatter(S$pca, col = rep(c('red', 'blue'), 27), pch = rep(1:3, 18), axes = c(2, 1)))
agree('split, added', function () { plot_scatter(S$rda, 'diet', meta); plot_envfit(envfit(S$rda, meta['ph'], permutations = 99, seed = 1), add = TRUE) })


# What is refused leaves no page, in the words that it had. ====

pages <- function (expr) {
  file <- tempfile(fileext = '.pdf')
  grDevices::pdf(file, compress = FALSE)
  on.exit(unlink(file))
  err <- tryCatch({ expr; NULL }, error = identity)
  grDevices::dev.off()
  list(n = sum(grepl('/Type /Page ', readLines(file, warn = FALSE), fixed = TRUE)), err = err)
}
for (a in list(list(axes = c(1, 9)), list(ellipses = 's'), list(ellipses = 'data', conf_level = NULL), list(hulls = 1), list(legend = 'x'), list(scaling = 1),
               list(groups = 'x', data = iris), list(groups = 1:3), list(loadings = -1), list(fill = 2), list(links = 1:2), list(numerator = 1), list(col = 'nocolour'))) {
  new <- pages(do.call(plot, c(list(o), a)))
  expect_inherits(new$err, 'mieco_input_error', info = names(a)[[1L]])
  expect_identical(new$err$arg, utils::tail(names(a)[names(a) != 'data'], 1L), info = names(a)[[1L]])
  expect_identical(new$n, 0L, info = names(a)[[1L]])
  if (names(a)[[1L]] != 'col') expect_identical(conditionMessage(new$err), conditionMessage(tryCatch({ op2 <- options(mieco.old_plots = TRUE); do.call(plot, c(list(o), a)) }, error = identity, finally = options(op2))))
}
invisible(grDevices::graphics.off())


# The display list, and its SVG. ====

fig <- core_figure(ords$capscale, 'scatter', list(groups = iris$Species, ellipses = 'data'), list(width = 6, height = 5))
expect_inherits(fig, 'mieco_figure')
expect_identical(c(fig$width, fig$height, fig$pointsize), c(6, 5, 12))
p <- fig$panels[[1L]]
expect_identical(p$cell, c(0, 0, 1, 1))
expect_identical(sort(unique(vapply(p$marks, `[[`, '', 'role'))),
                 sort(c('samples', 'x-axis', 'y-axis', 'frame', 'x-title', 'y-title', 'title', 'subtitle', 'caption', 'ellipse', 'centroids', 'constraints', 'legend')))
s <- Filter(function (m) m$role == 'samples', p$marks)[[1L]]
expect_equal(cbind(s$x, s$y), unname(unclass(ords$capscale)[, 1:2]), check.attributes = FALSE)
expect_identical(s$color, plot_palette(3)[as.integer(iris$Species)])
# (On no device: nothing was opened.)
expect_identical(unname(grDevices::dev.cur()), 1L)

# Measured with the core's widths or by R's device, it is the same figure to a
# hundredth of an inch, where the PDF has type of that size (it has whole points).
grDevices::pdf(NULL, 6, 5, pointsize = 10)
own <- core_figure(o, 'scatter', list(groups = iris$Species), utils::modifyList(core_device(), list(width = 6, height = 5)))
pdf <- core_figure(o, 'scatter', list(groups = iris$Species))
invisible(grDevices::dev.off())
expect_equal(own$panels[[1L]]$margins, pdf$panels[[1L]]$margins, tolerance = 0.003)
expect_equal(own$panels[[1L]]$window, pdf$panels[[1L]]$window, tolerance = 0.003)

# The SVG of a figure has the marks that the PDF of it has: the same texts and
# symbols, at the same places (the capitals of the two fonts are as high to 0.03
# of their size).
svg_marks <- function (svg) {
  line <- strsplit(svg, '\n', fixed = TRUE)[[1L]]
  get  <- function (x, nm) as.numeric(sub(paste0('.* ', nm, '="([-0-9.]+)".*'), '\\1', x))
  txt  <- line[grepl('^<text', line) & !grepl(' stroke=', line) & !grepl('rotate', line) & !grepl('tspan', line)]
  dot  <- sub('".*', '', sub('<path d="', '', line[grepl('^<path d="M[^"]*A', line)]))
  xy   <- regmatches(dot, gregexpr('-?[0-9.]+', dot))
  list(
    text = data.frame(label = gsub('&amp;', '&', sub('</text>', '', sub('^[^>]*>', '', txt))), x = get(txt, 'x'), y = get(txt, 'y'),
                      h = ifelse(grepl('"middle"', txt), 0.5, ifelse(grepl('"end"', txt), 1, 0)), size = get(txt, 'font-size'), bold = grepl('bold', txt), stringsAsFactors = FALSE),
    dots = do.call(rbind, lapply(xy, function (v) { v <- as.numeric(v); c(v[[1L]] + v[[3L]], v[[2L]]) })) )
}
for (args in list(list(groups = iris$Species, main = 'A & B', las = 1), list(groups = iris$Sepal.Length, legend = 'bottom'))) {
  drawn <- pdf_marks(function () do.call(plot, c(list(o), args)), 6, 5, pointsize = 10)
  grDevices::pdf(NULL, 6, 5, pointsize = 10, useKerning = FALSE)
  got   <- svg_marks(core_svg(core_figure(o, 'scatter', args)))
  graphics::plot.new()
  got$text$x <- got$text$x - got$text$h * 72 * mapply(function (s, cex, b) graphics::strwidth(s, units = 'inches', cex = cex, font = 1 + b), got$text$label, got$text$size / 10, got$text$bold)
  invisible(grDevices::dev.off())
  txt <- Filter(function (m) startsWith(m$what, 'text') && m$at[[2L]] == 0, drawn)
  exp <- data.frame(label = gsub('\\\\([()])', '\\1', vapply(txt, function (m) sub('^text \\((.*)\\) Tj$', '\\1', m$what), '')), t(vapply(txt, function (m) m$at[5:6], c(0, 0))), stringsAsFactors = FALSE)
  exp$X2 <- 360 - exp$X2
  key <- function (d) d[order(d[[1L]], round(d[[2L]]), round(d[[3L]])), ]
  a <- key(got$text); b2 <- key(exp)
  expect_identical(a$label, b2$label)
  expect_true(max(abs(a$x - b2$X1)) < 0.1 && max(abs(a$y - b2$X2)) < 0.31, info = paste(max(abs(a$x - b2$X1)), max(abs(a$y - b2$X2))))
  dot <- Filter(function (m) grepl('^m c c c c', m$what), drawn)
  at  <- t(vapply(dot, function (m) c(mean(range(m$at[seq(1, length(m$at), 2)])), 360 - mean(range(m$at[seq(2, length(m$at), 2)]))), c(0, 0)))
  expect_identical(nrow(at), nrow(got$dots))
  expect_true(max(abs(at - got$dots)) < 0.02)
}
expect_error(core_svg(list(1)), 'must be a figure', class = 'mieco_input_error')

# Names as they are in XML, and lines of text one under the other.
s <- core_svg(core_figure(o, 'scatter', list(main = 'a <b> & "c"\nd'), list(width = 4, height = 4)))
expect_true(grepl('a &lt;b&gt; &amp; &quot;c&quot;</tspan>', s, fixed = TRUE) && startsWith(s, '<svg ') && endsWith(s, '</svg>\n'))

# What the core doesn't draw yet says so.
expect_error(core_figure(permanova(dm, 'Species', iris, permutations = 9), 'null'), "doesn't draw plot_null() of this result yet", fixed = TRUE, class = 'mieco_not_native')
options(op)
