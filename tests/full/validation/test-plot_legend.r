#test_that("legends of points have no lines; plot_scatter()'s is outside the plot", {

source('../figure_parts.r', local = TRUE)

  # The legend of a figure of the core's: its labels, whether its keys are lines, its
  # columns, where it is ("right" of the plot region or "bottom", below it), and whether it is on the page.
  key <- function (x, type = 'scatter', ..., w = 7, h = 6) {
    f <- figure_of(x, type, ..., w = w, h = h)
    m <- figure_marks(f, 'legend')
    if (!length(m)) return (NULL)
    txt <- Filter(function (m) m$type == 'text', m)
    lab <- txt[[length(txt)]]
    p   <- f$panels[[1L]]
    x1  <- lab$x + graphics::strwidth(lab$label, 'inches', cex = lab$size)
    list(labels = lab$label, lines = any(vapply(m, function (m) m$type %in% c('lines', 'segments'), NA)), columns = length(unique(round(lab$x, 6))),
         side = if (all(lab$x > w - p$margins[[4L]])) 'right' else if (all(lab$y < p$margins[[1L]])) 'bottom' else 'inside',
         inside = all(lab$x >= 0 & x1 <= w + 0.02 & lab$y >= 0 & lab$y <= h))
  }

  # plot_scatter(): the legend's keys are points, with or without the lines
  # of ellipses, hulls or spiders; it is outside the plot, at the right by
  # default, or below.
  set.seed(1)
  cts  <- matrix(stats::rpois(30 * 6, 30), 30, 6, dimnames = list(paste0('S', 1:30), paste0('F', 1:6)))
  meta <- data.frame(row.names = rownames(cts), site = rep(c('gut', 'oral', 'skin'), 10), stringsAsFactors = FALSE)
  ord  <- pcoa(bray(cts))
  grDevices::pdf(NULL, width = 7, height = 6)
  graphics::plot.new()
  for (extra in list(list(), list(ellipses = 'confidence'), list(hulls = TRUE), list(spiders = TRUE))) {
    a <- do.call(key, c(list(ord, groups = 'site', data = meta), extra))
    expect_identical(a, list(labels = c('gut', 'oral', 'skin'), lines = FALSE, columns = 1L, side = 'right', inside = TRUE))
  }
  site <- function (legend) key(ord, groups = 'site', data = meta, legend = legend)
  expect_identical(site('bottom')$side, 'bottom')
  expect_false(site('bottom')$lines)
  # A gradient's legend, outside too.
  expect_identical(key(ord, groups = seq_len(30))$side, 'right')
  # None.
  expect_null(site(NULL))
  expect_null(site(FALSE))
  # As plot_composition()'s: "right" or "bottom"; an old keyword of a
  # position inside the plot goes to the nearest side.
  expect_identical(site('topright')$side, 'right')
  expect_identical(site('bottomleft')$side, 'bottom')
  expect_error(plot_scatter(ord, groups = 'site', data = meta, legend = 'middle'),
               '"right", "bottom"', class = 'mieco_input_error')
  # A rank plot's legend is outside too.
  expect_identical(key(pca(cts), 'rank', numerator = 'F1', denominator = 'F2')$side, 'right')

  # Many groups, and long names: the legend is within the figure.
  g12 <- paste('Group', rep(1:12, length.out = 30))
  expect_identical(length(key(ord, groups = g12)$labels), 12L)
  expect_true(key(ord, groups = g12)$inside)
  a <- key(ord, groups = paste(meta$site, '(a sampling site with a long name)'))
  expect_true(a$side == 'right' && a$inside)
  # Too wide for the right: below.
  a <- key(ord, groups = paste(meta$site, strrep('and a very long name besides ', 3)))
  expect_true(a$side == 'bottom' && a$inside)
  for (side in c('right', 'bottom')) expect_true(key(ord, groups = g12, legend = side)$inside, info = side)

  # In a small figure, many groups on the right take more columns.
  a <- key(ord, groups = paste('G', seq_len(30)), h = 3)
  expect_true(a$columns > 1L && a$inside)
  grDevices::dev.off()

  # Every plot of every probe result (schema_probes.r) that draws a legend
  # draws it outside its plot region (or, with panels, beside them).
  local({
    source('../schema_probes.r', local = TRUE)
    fx <- schema_fixtures()
    n <- 0L
    for (fn in sort(names(SCHEMA_PROBES))) {
      r <- tryCatch(suppressWarnings(suppressMessages(eval(SCHEMA_PROBES[[fn]], fx))), error = function (e) NULL)
      if (is.null(r) || !length(mieco_kind(r))) next
      for (p in mieco_plots(r)) {
        extra <- if (identical(mieco_kind(r)[[1]], 'ord') && p == 'scatter') list(groups = 'grp', data = fx$meta)
                 else if (fn == 'assoc_cohesion') list(groups = rep(c('a', 'b'), length.out = nrow(r)))
        a <- tryCatch(suppressWarnings(suppressMessages(do.call(key, c(list(r, p), extra)))), error = function (e) NULL)
        if (is.null(a)) next
        n <- n + 1L
        # (Of a page divided, it is in margins of its own.)
        expect_true(a$side != 'inside' || length(do.call(figure_of, c(list(r, p), extra))$panels) > 1L, info = paste(fn, p))
      }
    }
    expect_true(n >= 40L)
  })

#})
