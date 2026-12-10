#test_that("legends of points have no lines", {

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
  # of ellipses, hulls or spiders.
  set.seed(1)
  cts  <- matrix(stats::rpois(30 * 6, 30), 30, 6, dimnames = list(paste0('S', 1:30), paste0('F', 1:6)))
  meta <- data.frame(row.names = rownames(cts), site = rep(c('gut', 'oral', 'skin'), 10), stringsAsFactors = FALSE)
  ord  <- pcoa(bray(cts))
  grDevices::pdf(NULL, width = 7, height = 6)
  for (extra in list(list(), list(ellipses = 'confidence'), list(hulls = TRUE), list(spiders = TRUE))) {
    reset()
    do.call(plot_scatter, c(list(ord, groups = 'site', data = meta), extra))
    expect_identical(length(calls$list), 1L)
    expect_false(last()$lines)
    expect_identical(last()$legend, c('gut', 'oral', 'skin'))
  }
  grDevices::dev.off()

  untrace(graphics::legend)

#})
