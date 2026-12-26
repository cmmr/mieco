# Plots laid out by the C core: the marks of every stored figure (tests/full/plot_marks.r,
# whose marks R's own drawing code drew before it went), and figures of random
# arguments, sizes of device and settings of par(): each is drawn, or refused by an
# error of mieco's, with every mark in place and an SVG of the same texts.

source('../plot_results.r', local = TRUE)
source('../plot_marks.r', local = TRUE)
op <- options(mieco.plot_note = FALSE)
ns <- asNamespace('mieco')

worst <- expect_marks('.')
cat(sprintf('core_charts: the stored figures, worst %.4f points\n', worst))
expect_refused()

set.seed(2027)

long <- 'A subtitle that is long enough to need two lines when the figure is as small as some are here'
pool <- list(
  main = list('M', 'A long title that has to be wrapped onto more than one line in a small figure, as this one'), sub = list('s', long), caption = list('cc'), xlab = list('X', ''),
  ylab = list('Y', 'two\nlines'), las = list(0, 1, 2, 3), cex = list(0.7, 2, c(1, 2)), pch = list(1, 3, 21, 'a'), col = list('red', 2:4, '#11223344'), cex.axis = list(0.8, 1.3),
  cex.lab = list(1.4), cex.main = list(0.9, 1.6), cex.sub = list(1.2), font.main = list(1, 3), lwd = list(2, 0.5), lty = list(1, 2, 3, 'dotdash'), legend = list('bottom', 'right', NULL),
  labels = list(0, 3, 30), letters = list(TRUE), metric = list(2, 'shannon'), ci = list(0, 1), spaghetti = list(FALSE), x_scale = list('sqrt', 'log'), ann = list(FALSE), axes = list(TRUE, FALSE), shared_axes = list('none', 'x', 'y', 'both'), panels = list(1, 2), p_max = list(0.5, 1), bg = list('yellow'),
  frame.plot = list(FALSE), xaxt = list('n'), bty = list('l') )
pars  <- list(list(), list(mar = c(5, 4, 4, 2)), list(mar = c(4, 4, 1, 1)), list(mgp = c(2, 0.6, 0)), list(las = 1), list(mfrow = c(1, 2)), list(mfrow = c(2, 2)), list(tcl = 0.3), list(cex.main = 1),
              list(fg = 'blue'))
sizes <- list(c(7, 7), c(5, 4), c(9, 5), c(4, 6), c(12, 9), c(3.5, 3.5))
pick  <- function (x) x[[sample.int(length(x), 1L)]]

jobs <- Filter(function (j) !j$type %in% 'map', plot_jobs())
runs <- 0L; no <- 0L
for (i in 1:3000) {
  j    <- pick(jobs)
  f    <- names(formals(mieco_method('plot', j$x)))
  nm   <- sample(setdiff(names(pool), setdiff(c('labels', 'letters', 'metric', 'ci', 'spaghetti', 'x_scale', 'legend', if (!is_mieco(j$x, 'split')) c('shared_axes', 'panels')), f)), sample.int(5L, 1L) - 1L)
  args <- lapply(pool[nm], pick)
  par  <- if (stats::runif(1) < 0.4) pick(pars) else list()
  wh   <- pick(sizes)
  info <- paste(i, j$name, paste(deparse(args, 500L), collapse = ''), paste(deparse(par), collapse = ''), paste(wh, collapse = 'x'))
  m    <- tryCatch(quiet(pdf_marks(function () { graphics::par(par); do.call(plot, c(list(j$x, type = j$type), args)) }, wh[[1L]], wh[[2L]])), error = identity)
  runs <- runs + 1L
  if (inherits(m, 'error')) {
    no <- no + 1L
    expect_inherits(m, 'mieco_input_error', info = paste(info, conditionMessage(m)))
    next
  }
  expect_true(length(m) > 0L && all(is.finite(unlist(lapply(m, `[[`, 'at')))), info = info)
  if (length(par)) next
  own <- ns$plot_name_args(mieco_method('plot', j$x), args)
  fig <- quiet(ns$core_figure(j$x, j$type, own, list(width = wh[[1L]], height = wh[[2L]])))
  svg <- strsplit(ns$core_svg(fig), '\n', fixed = TRUE)[[1L]]
  all <- c(fig$marks, unlist(lapply(fig$panels, `[[`, 'marks'), recursive = FALSE))
  says <- unlist(lapply(all, function (m) if (m$type == 'text') m$label[!is.na(m$label) & nzchar(m$label)] else if (m$type == 'axis') m$labels[nzchar(m$labels)]))
  expect_true(sum(startsWith(svg, '<text') & !grepl(' stroke="', svg, fixed = TRUE)) >= length(says), info = info)
  expect_false(any(grepl('nan|inf', tolower(gsub('>[^<]*<', '><', svg)))), info = info)
}
cat(sprintf('core_charts: %d random figures, %d refused\n', runs, no))
options(op)
