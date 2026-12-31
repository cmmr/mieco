# Plots laid out by the C core (plans/core_plots.md): the ordination scatter that
# base graphics draw from its display list is the one that R's own code drew, mark
# by mark (tests/full/plot_marks.r); the ticks, windows, labels and colours are R's; and the SVG that the
# core writes has the marks that R's device draws. More of each in the validation
# tier.

source('../plot_marks.r', local = TRUE)
op <- options(mieco.plot_note = FALSE)
ns <- asNamespace('mieco')
scale_of <- function (...) .Call(ns$C_mieco_call, '.scale', list(...), ns$cpu_limits())
quiet    <- function (expr) suppressWarnings(suppressMessages(expr))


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
for (v in c(paste0('grey', c(0, 7, 50, 90, 100)), 'firebrick', '#ABC', '#11223344'))
  expect_identical(scale_of(what = 'color', colors = v), core_hex(if (v == '#ABC') '#AABBCC' else v), info = v)
# (Names of colours are CSS's in the core: R sends its own as hexadecimal.)
expect_identical(vapply(c('gray', 'green', 'maroon', 'purple'), function (v) scale_of(what = 'color', colors = v), ''), c(gray = '#808080', green = '#008000', maroon = '#800000', purple = '#800080'))
expect_identical(core_args(list(col = 'green', border = 'gray'))[c('col', 'border')], list(col = '#00FF00', border = '#BEBEBE'))
expect_identical(core_colors(c(a = 'red', b = NA, c = 'x')), c(a = '#FF0000', b = NA, c = 'x'))
expect_identical(core_colors(factor(c('b', 'a'))), core_hex(2:1))


# The scatter, alone and split: the marks that R's own code drew. ====

expect_marks('^(ord|split) ', by = 2L)
expect_refused(by = 2L)

# The same figure in every locale: a times sign too, which the "C" locale's text can't have but a figure can.
in_locale <- function (locale, expr) {
  old <- Sys.getlocale('LC_CTYPE')
  on.exit(Sys.setlocale('LC_CTYPE', old))
  suppressWarnings(Sys.setlocale('LC_CTYPE', locale))
  force(expr)
}
biplot <- pca(mieco::ex_counts, norm = 'clr', pseudocount = 1)
drawn  <- function () {
  file <- tempfile(fileext = '.pdf')
  on.exit(unlink(file))
  grDevices::pdf(file, 6, 5, compress = FALSE, encoding = 'ISOLatin1.enc')
  plot(biplot, scaling = 'contribution', loadings = 3)
  grDevices::dev.off()
  x <- readBin(file, 'raw', file.size(file))
  list(pdf = x[-seq_len(grepRaw('endobj', x))],   # (Before it is when it was drawn.)
       svg = core_svg(core_figure(biplot, 'scatter', list(scaling = 'contribution', loadings = 3), list(width = 6, height = 5))))
}
here <- in_locale('C', drawn())
expect_true(length(grepRaw(as.raw(c(0x73, 0x20, 0xd7, 0x20)), here$pdf, fixed = TRUE)) == 1L && grepl('feature coordinates \u00d7 ', here$svg, fixed = TRUE))
for (l in c('C.UTF-8', 'en_US.UTF-8')) expect_identical(in_locale(l, drawn()), here, info = l)

# Nor does one that is known only when the figure is laid out: whether an axis can be logarithmic.
for (e in expression(plot_heatmap(bray(iris[1:9, 1:4]), log = 'xy'), plot_forest(alpha_wilcoxon(iris[, 1], iris$Species, pairwise = TRUE), log = 'x'), plot_dotchart(simper(iris[, 1:4], iris$Species, permutations = 0), col = 'none such'))) {
  file <- tempfile(fileext = '.pdf')
  grDevices::pdf(file, compress = FALSE)
  expect_error(suppressWarnings(eval(e)), class = 'mieco_input_error')
  grDevices::dev.off()
  expect_false(any(grepl('/Type /Page ', readLines(file, warn = FALSE), fixed = TRUE)), info = deparse(e))
}


# What plot.default() and boxplot() took and the core doesn't. ====

dm   <- bray(iris[, 1:4])
o    <- pcoa(dm, correction = 'cailliez')
caps <- capscale(dm, ~ Species + Sepal.Width, iris)
says <- function (expr) { grDevices::pdf(NULL); on.exit(grDevices::dev.off()); tryCatch({ quiet(expr); NULL }, error = identity) }
refused <- function (expr, arg, words) {
  err <- says(expr)
  expect_inherits(err, 'mieco_input_error', info = words)
  expect_identical(err$arg, arg, info = words)
  expect_true(grepl(words, conditionMessage(err), fixed = TRUE), info = conditionMessage(err))
}
refused(plot(o, type = 'l'), 'type', '`type` of a plot_scatter() can be "p", points, or "n"')
refused(plot(o, type = 1), 'type', 'can be "p"')
refused(plot(o, log = 'x'), 'log', 'above and below 0')
refused(plot(o, log = 'z'), 'log', 'must be "x", "y" or "xy"')
refused(plot(o, panel.first = NULL), 'panel.first', 'To draw over a plot, do so after it.')
refused(core_check_args('box', list(1)), '...', 'has no name')
refused(plot(o, col = 'nocolour'), 'col', '"nocolour" is none')
expect_null(says(plot(o, type = 'p', log = '')))
al <- alpha_wilcoxon(alpha_div(mieco::ex_counts, 'shannon'), rep(c('a', 'b'), length.out = nrow(mieco::ex_counts)))
refused(plot_box(al, notch = TRUE), 'notch', 'is not an argument of plot_box()')
refused(plot_box(al, log = 'x'), 'log', 'has names, not numbers')
refused(plot_box(al, log = 'y', ylim = c(0, 5)), 'log', 'reaches 0 or below')
expect_null(says(plot_box(al, border = 'red', col = 'grey')))

# A logarithmic axis where the values allow one.
curve <- rarefaction_curve(mieco::ex_counts)
fig   <- core_figure(curve, 'curve', list(log = 'x'), list(width = 6, height = 5))
expect_identical(fig$panels[[1L]]$log, 'x')


# The display list, and its SVG. ====

invisible(grDevices::graphics.off())
fig <- core_figure(caps, 'scatter', list(groups = iris$Species, ellipses = 'data'), list(width = 6, height = 5))
expect_inherits(fig, 'mieco_figure')
expect_identical(c(fig$width, fig$height, fig$pointsize), c(6, 5, 12))
p <- fig$panels[[1L]]
expect_identical(p$cell, c(0, 0, 1, 1))
expect_identical(sort(unique(vapply(p$marks, `[[`, '', 'role'))),
                 sort(c('samples', 'x-axis', 'y-axis', 'frame', 'x-title', 'y-title', 'title', 'subtitle', 'caption', 'ellipse', 'centroids', 'constraints', 'legend')))
s <- Filter(function (m) m$role == 'samples', p$marks)[[1L]]
expect_equal(cbind(s$x, s$y), unname(unclass(caps)[, 1:2]), check.attributes = FALSE)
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

# Text beside a place by any part of its width, as in a network: SVG has a beginning, a middle and an end
# alone, so it is moved by its width ("AA" of 10 points: 13.34). And a line whose ends don't stick out.
s <- core_svg(list(width = 2, height = 2, pointsize = 10, marks = list(), panels = list(list(
  cell = c(0, 0, 1, 1), margins = c(0, 0, 0, 0), text_size = 1, window = c(0, 1, 0, 1), marks = list(
    list(type = 'text', role = 'names', units = 'inches', x = 1, y = 1, label = rep('AA', 5L), h = c(0, 0.2, 0.5, 0.7, 1), v = 0, color = '#000000'),
    list(type = 'lines', role = 'blocks', units = 'inches', x = c(0, 1), y = c(0, 1), color = '#000000', width = 8, cap = 'butt')) ))))
s <- strsplit(s, '\n', fixed = TRUE)[[1L]]
expect_identical(sub('^<text x="([0-9.]+)".*?( text-anchor="[a-z]+")?( fill.*)$', '\\1\\2', s[startsWith(s, '<text')], perl = TRUE),
                 c('72', '69.33', '72 text-anchor="middle"', '69.33 text-anchor="middle"', '72 text-anchor="end"'))
expect_true(any(startsWith(s, '<path') & grepl(' stroke-width="6" stroke-linecap="butt"/>', s, fixed = TRUE)))

# The figure as a file (core_file(); the command line's: test-cli.r): SVG is core_svg()'s, and a PDF and a
# PNG have the parts that their formats ask for. No device is opened.
fig  <- core_page(5, 4, function () plot(o, groups = iris$Species, main = 'Caf\u00e9 \u03b1'))
word <- function (b) sum(as.numeric(b) * 256 ^ (length(b):1 - 1))
expect_identical(c(fig$width, fig$height), c(5, 4))
expect_identical(core_file(fig, 'svg'), list(bytes = charToRaw(core_svg(fig)), lacks = NULL))
b <- core_file(fig, 'pdf')$bytes
s <- replace(b, b > as.raw(126) | b == as.raw(0), as.raw(1))
s <- rawToChar(s)
expect_true(startsWith(s, '%PDF-1.4\n') && endsWith(s, '%%EOF\n') && grepl('/MediaBox [0 0 360 288 ]', s, fixed = TRUE))
xref <- as.numeric(sub('^.*\nstartxref\n([0-9]+)\n.*$', '\\1', s))
rows <- strsplit(substring(s, xref + 1), '\n', fixed = TRUE)[[1L]]
expect_identical(rows[[1L]], 'xref')
n    <- as.integer(sub('^0 ', '', rows[[2L]]))
at   <- as.numeric(substr(rows[4:(n + 2L)], 1L, 10L))
expect_identical(vapply(seq_along(at), function (k) substr(s, at[[k]] + 1, at[[k]] + nchar(paste(k, '0 obj'))), ''), paste(seq_along(at), '0 obj'))
b <- core_file(fig, 'png', 60)$bytes
expect_identical(b[1:8], as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))
expect_identical(c(word(b[17:20]), word(b[21:24])), c(300, 240))
at <- 8; seen <- character()
while (at < length(b)) { seen <- c(seen, rawToChar(b[at + 5:8])); at <- at + 12 + word(b[at + 1:4]) }
expect_identical(at, as.numeric(length(b)))
expect_true(all(c('IHDR', 'pHYs', 'iTXt', 'IDAT') %in% seen) && identical(seen[[length(seen)]], 'IEND'))
expect_identical(core_file(fig, 'png', 60), core_file(fig, 'png', 60))
expect_identical(unname(grDevices::dev.cur()), 1L)

# Letters that the font of PDF and PNG lacks are named; and what is wrong is said.
fig <- core_page(4, 4, function () plot(o, main = '\u4e2d e\u0301 \u03b1'))
for (f in c('svg', 'pdf', 'png')) expect_identical(core_file(fig, f)$lacks, if (f != 'svg') '\u4e2d, \u0301')
expect_error(core_file(fig, 'gif'), '`format` must be', class = 'mieco_input_error')
expect_error(core_file(fig, 'png', 0.5), '`dpi` must be', class = 'mieco_input_error')
expect_error(core_file(fig, 'png', 1e5), 'A figure of 400000 by 400000 pixels is too large', class = 'mieco_input_error')
expect_error(core_file(list(1), 'pdf'), 'must be a figure', class = 'mieco_input_error')
# (An error in what draws leaves R's own devices in use again.)
expect_error(core_page(4, 4, function () stop('no')), 'no')
expect_null(PLOT_CORE$page)

# What the core doesn't draw yet says so.
expect_error(core_figure(structure(list(), .mieco = list(kind = 'other')), 'network'), "doesn't draw plot_network() of this result yet", fixed = TRUE, class = 'mieco_not_native')
options(op)
