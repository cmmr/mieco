# Plots laid out by the C core against the drawing code in R that it replaces
# (options(mieco.old_plots = TRUE)): random arguments, sizes of device and settings
# of par(). plans/core_plots.md lists the differences that there are, which are left
# out here where each is named.

source('../plot_results.r', local = TRUE)
op <- options(mieco.plot_note = FALSE)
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

# Those of a differential abundance test have `labels`, a number, which others give
# to axis(). diablo()'s drew one plot() of base graphics with `...`. Whether the
# categories of abundance_classes() fit in the room made for them was a matter of
# rounding (so was whether core_features()'s groups are written level, with another
# `cex.axis`); and a rank plot's margins were shrunk twice in a figure too small for them.
# (Which labels across a logarithmic axis are left out depends on PDF's type, of whole points.)
# feature_volatility() shrank one panel's margins by the other's width; a correlogram of
# phylo_signal() didn't wrap its title. boxplot() left `bty` out, drew outliers in small
# type smaller again, and the names under boxes had fallen to the same rounding; first_differences()
# took no `main` or `ylab`; letters in panels were given the room of larger type.
jobs <- Filter(function (j) j$type != 'contour' && !is_mieco(j$x, 'abundance_classes'), plot_jobs())
runs <- 0L; worst <- 0
for (i in 1:4000) {
  j  <- pick(jobs)
  no <- c(if (!is_mieco(j$x, c('da', 'da_table')) || is_mieco(j$x, 'split') || !j$type %in% c('volcano', 'effect', 'ma', 'rank')) 'labels',
          setdiff(c('letters', 'metric', 'ci', 'spaghetti', 'x_scale'), c(names(formals(mieco_method('plot', j$x))), if (is_mieco(j$x, 'rarefaction_curve')) 'metric')),
          if (is_mieco(j$x, 'feature_volatility')) 'bty', if (j$type == 'box') c('bty', 'cex.axis', if (is_mieco(j$x, 'split')) c('letters', 'shared_axes', 'cex.sub')), if (is_mieco(j$x, c('first_differences', 'first_distances'))) c('main', 'ylab'),
          if (is_mieco(j$x, 'core_features') || is_mieco(j$x, 'split')) 'cex.axis', if (is_mieco(j$x, 'neutral_model')) 'las',
          if (is_mieco(j$x, 'diablo')) c('cex', 'pch', 'xlab', 'ylab', 'caption', 'main', 'sub'))
  nm   <- sample(setdiff(names(pool), no), sample.int(5L, 1L) - 1L)
  args <- lapply(pool[nm], pick)
  par  <- if (stats::runif(1) < 0.4 && !j$type %in% c('rank', 'box')) pick(pars) else list()
  wh   <- if (j$type == 'rank') c(7, 6) else if (is_mieco(j$x, c('feature_volatility', 'phylo_signal', 'diablo')) || j$type == 'box' && is_mieco(j$x, 'species_accumulation')) c(9, 7) else pick(sizes)
  d    <- charts_differ(j, args, par, w = wh[[1L]], h = wh[[2L]])
  runs <- runs + 1L
  if (!is.na(d) && j$type != 'prc') worst <- max(worst, d)
  # (The weights' names beside response curves are spread by a PDF's height of type, or the font's.)
  expect_true(isTRUE(d < if (j$type == 'prc') 1.5 else 0.0101), info = paste(i, j$name, paste(deparse(args, 500L), collapse = ''), paste(deparse(par), collapse = ''), paste(wh, collapse = 'x'), format(as.vector(d)), attr(d, 'why'), attr(d, 'at')))
}
cat(sprintf('core_charts: %d random figures, worst %.4f points\n', runs, worst))
options(op)
