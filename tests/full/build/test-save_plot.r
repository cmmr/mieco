# save_plot(): a result's plot as a file that the core writes, on no device.
ord <- pcoa(bray(iris[, 1:4]))
dir <- tempfile(); dir.create(dir)
at  <- function (name) file.path(dir, name)
png_size <- function (file) {
  b <- readBin(file, 'raw', 24L)
  expect_identical(b[1:8], as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))
  c(sum(as.integer(b[17:20]) * 256^(3:0)), sum(as.integer(b[21:24]) * 256^(3:0)))
}
devices <- grDevices::dev.list()

# A PNG at the resolutions of a screen and of print.
for (dpi in c(150, 300, 600)) {
  file <- at(sprintf('p%d.png', dpi))
  expect_identical(save_plot(ord, file, groups = 'Species', data = iris, dpi = dpi), file)
  expect_equal(png_size(file), c(7, 7) * dpi, info = dpi)
}
expect_equal(png_size(save_plot(ord, at('s.png'), width = 4, height = 2.5, dpi = 300)), c(1200, 750))

# A PDF and an SVG; the format by the file's ending, or as given.
expect_identical(readBin(save_plot(ord, at('p.pdf')), 'raw', 5L), charToRaw('%PDF-'))
expect_true(any(grepl('<svg', readLines(save_plot(ord, at('p.svg')), warn = FALSE), fixed = TRUE)))
expect_identical(readBin(save_plot(ord, at('p.out'), format = 'pdf'), 'raw', 5L), charToRaw('%PDF-'))
expect_identical(readBin(save_plot(ord, at('P.PDF')), 'raw', 5L), charToRaw('%PDF-'))

# No device is opened, and the same call writes the same bytes.
expect_identical(grDevices::dev.list(), devices)
again <- save_plot(ord, at('q.png'), groups = 'Species', data = iris, dpi = 150)
expect_identical(unname(tools::md5sum(again)), unname(tools::md5sum(at('p150.png'))))

# R's names of colours, and `type`.
expect_silent(save_plot(ord, at('c.png'), groups = 'Species', data = iris, col = c('skyblue3', 'tomato', 'green')))
a <- save_plot(ord, at('c1.svg'), groups = 'Species', data = iris, col = c('green', 'tomato', 'skyblue3'))
b <- save_plot(ord, at('c2.svg'), groups = 'Species', data = iris, col = c('#00FF00', '#FF6347', '#6CA6CD'))
expect_identical(readLines(a, warn = FALSE), readLines(b, warn = FALSE))
type <- attr(ord, '.mieco')$plots[[1L]]
expect_identical(unname(tools::md5sum(save_plot(ord, at('t.pdf'), type = type))), unname(tools::md5sum(at('p.pdf'))))

# Greek letters and the symbols of scientific text are in the font: no warning.
symbols <- '\u03b1 \u03b2 \u03bc \u03a9 \u03d5 \u00d7 \u00b1 \u00b0 \u2212 \u2264 \u2265 \u2260 \u2248 \u221e \u221a \u2211 \u220f \u2202 \u2206 \u222b \u2030 \u2032 \u2033 \u2020 \u2192 \u2103 \u212b \u2640 \u2642 \u00b9\u2070 \u2082'
expect_silent(save_plot(ord, at('g.pdf'), main = symbols))
expect_silent(save_plot(ord, at('g.png'), main = symbols, sub = symbols))
# One that it lacks: a warning for PDF and PNG, none for SVG.
expect_warning(save_plot(ord, at('h.pdf'), main = '\u4e2d'), 'lacks some letters')
expect_silent(save_plot(ord, at('h.svg'), main = '\u4e2d'))

# What is refused.
expect_error(save_plot(ord, at('x.tiff')), 'must end in', class = 'mieco_input_error')
expect_error(save_plot(ord, at('x')), 'must end in', class = 'mieco_input_error')
expect_error(save_plot(ord, at('x.png'), format = 'jpeg'), '`format`', class = 'mieco_input_error')
expect_error(save_plot(ord, at('x.png'), dpi = 0), '`dpi`', class = 'mieco_input_error')
expect_error(save_plot(ord, at('x.png'), width = -1), '`width`', class = 'mieco_input_error')
expect_error(save_plot(ord, at('x.png'), dpi = 6000), 'too large for a PNG', class = 'mieco_input_error')
expect_error(save_plot(iris, at('x.png')), 'mieco result', class = 'mieco_input_error')
expect_false(file.exists(at('x.png')))
unlink(dir, recursive = TRUE)
