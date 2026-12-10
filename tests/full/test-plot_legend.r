#test_that("legends of points have no lines; plot_scatter()'s is outside the plot", {

  # Every call of graphics::legend(): its arguments, and whether `lty` and
  # `lwd` were given (with either, it draws lines through the keys).
  calls <- new.env()
  calls$list <- list()
  trace(
    graphics::legend, print = FALSE,
    tracer = bquote({
      .a <- mget(c('x', 'y', 'legend', 'pch', 'ncol', 'cex', 'title', 'xjust', 'yjust', 'bty', 'xpd'))
      .a$lines <- !missing(lty) || !missing(lwd)
      .a$usr   <- graphics::par('usr')
      .e <- .(calls)
      .e$list[[length(.e$list) + 1L]] <- .a
    }) )
  last   <- function () calls$list[[length(calls$list)]]
  reset  <- function () calls$list <- list()


  # plot_legend(): points alone unless `lty` is given.
  grDevices::pdf(NULL)
  plot(1:3)
  reset()
  plot_legend('topright', c('a', 'b'), 1:2, 16)
  expect_false(last()$lines)
  plot_legend('topright', c('a', 'b'), 1:2, NA, lty = 1)
  expect_true(last()$lines)
  grDevices::dev.off()


  # plot_scatter(): the legend's keys are points, with or without the lines
  # of ellipses, hulls or spiders; it is outside the plot, at the right by
  # default, or below.
  set.seed(1)
  cts  <- matrix(stats::rpois(30 * 6, 30), 30, 6, dimnames = list(paste0('S', 1:30), paste0('F', 1:6)))
  meta <- data.frame(row.names = rownames(cts), site = rep(c('gut', 'oral', 'skin'), 10), stringsAsFactors = FALSE)
  ord  <- pcoa(bray(cts))
  grDevices::pdf(NULL, width = 7, height = 6)
  for (extra in list(list(), list(ellipses = 'confidence'), list(hulls = TRUE), list(spiders = TRUE))) {
    reset()
    do.call(plot_scatter, c(list(ord, groups = 'site', data = meta), extra))
    expect_identical(length(calls$list), 1L)
    a <- last()
    expect_false(a$lines)
    expect_identical(a$legend, c('gut', 'oral', 'skin'))
    expect_true(is.na(a$xpd))
    expect_identical(a$bty, 'n')
    expect_true(a$x > a$usr[[2]])           # right of the plot region
  }
  reset()
  plot_scatter(ord, groups = 'site', data = meta, legend = 'bottom')
  expect_true(last()$y < last()$usr[[3]])  # below it
  expect_false(last()$lines)
  # A gradient's legend, outside too.
  reset()
  plot_scatter(ord, groups = seq_len(30))
  expect_true(last()$x > last()$usr[[2]])
  # None.
  reset()
  plot_scatter(ord, groups = 'site', data = meta, legend = NULL)
  plot_scatter(ord, groups = 'site', data = meta, legend = FALSE)
  expect_identical(length(calls$list), 0L)
  # As plot_composition()'s: "right" or "bottom".
  expect_error(plot_scatter(ord, groups = 'site', data = meta, legend = 'topright'),
               '"right", "bottom"', class = 'mieco_input_error')
  # A rank plot's legend stays inside, by a keyword of graphics::legend().
  reset()
  plot_rank(pca(cts), numerator = 'F1', denominator = 'F2')
  expect_identical(last()$x, 'topleft')


  # Many groups, and long names: the legend is within the figure.
  inside <- function (a) {
    r <- graphics::legend(
      a$x, a$y, legend = a$legend, pch = a$pch, ncol = a$ncol, cex = a$cex, title = a$title,
      xjust = a$xjust, yjust = a$yjust, bty = 'n', plot = FALSE )$rect
    xs <- graphics::grconvertX(c(r$left, r$left + r$w), 'user', 'ndc')
    ys <- graphics::grconvertY(c(r$top - r$h, r$top), 'user', 'ndc')
    all(xs >= 0 & xs <= 1) && all(ys >= 0 & ys <= 1)
  }
  g12 <- paste('Group', rep(1:12, length.out = 30))
  reset()
  plot_scatter(ord, groups = g12)
  expect_identical(length(last()$legend), 12L)
  expect_true(inside(last()))
  long <- paste(meta$site, '(a sampling site with a long name)')
  reset()
  plot_scatter(ord, groups = long)
  expect_true(last()$x > last()$usr[[2]])
  expect_true(inside(last()))
  # Too wide for the right: below.
  longer <- paste(meta$site, strrep('and a very long name besides ', 3))
  reset()
  plot_scatter(ord, groups = longer)
  expect_true(last()$y < last()$usr[[3]])
  expect_true(inside(last()))
  for (side in c('right', 'bottom')) {
    reset()
    plot_scatter(ord, groups = g12, legend = side)
    expect_true(inside(last()), info = side)
  }
  grDevices::dev.off()

  # In a small figure, many groups on the right take more columns.
  grDevices::pdf(NULL, width = 7, height = 3)
  g40 <- paste('G', seq_len(30))
  reset()
  plot_scatter(ord, groups = g40)
  expect_true(last()$ncol > 1L)
  expect_true(inside(last()))
  grDevices::dev.off()

  untrace(graphics::legend)

#})
