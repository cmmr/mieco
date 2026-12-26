# Plots laid out by the C core against the drawing code in R that it replaces
# (options(mieco.old_plots = TRUE)): every ordination, argument, size of device and
# setting of par(), alone and split. The build tier's file says what is compared.

source('../core_plots.r')
op <- options(mieco.plot_note = FALSE)
quiet <- function (expr) suppressWarnings(suppressMessages(expr))
worst <- 0
runs  <- 0L

# The same marks, or the same error, and the same warnings.
agree <- function (name, draw, ...) {
  got <- lapply(c(TRUE, FALSE), function (old) {
    said <- character()
    m <- withCallingHandlers(
      tryCatch(pdf_marks(draw, old = old, ...), error = conditionMessage),
      warning = function (w) { said <<- c(said, conditionMessage(w)); invokeRestart('muffleWarning') } )
    list(m, sort(unique(said)))
  })
  a <- got[[1L]][[1L]]; b <- got[[2L]][[1L]]
  runs <<- runs + 1L
  if (is.character(a) || is.character(b)) return (expect_identical(b, a, info = name))
  d <- marks_differ(a, b)
  if (!is.na(d)) worst <<- max(worst, d)
  expect_true(isTRUE(d < 0.0101), info = paste(name, format(as.vector(d)), attr(d, 'why'), attr(d, 'at')))
  expect_identical(got[[2L]][[2L]], got[[1L]][[2L]], info = name)
}


# Every ordination, with every overlay and scaling. ====

dm  <- bray(iris[, 1:4])
cnt <- round(iris[, 1:4] * 10)
two <- droplevels(subset(iris, Species != 'setosa'))
ords <- quiet(list(
  pcoa = pcoa(dm, correction = 'cailliez'), mds = mds(dm), nmds = nmds(dm), isomap = isomap(dm, n_neighbors = 50), tsne = tsne(dm), umap = umap(dm),
  pacmap = pacmap(dm), phate = phate(dm), largevis = largevis(dm), diffusion_map = diffusion_map(dm), dbrda = dbrda(dm, 'Species', iris),
  capscale = capscale(dm, ~ Species + Sepal.Width, iris), capda = capda(dm, 'Species', iris), rda = rda(cnt, ~ Species + Sepal.Width, iris, norm = 'hellinger'),
  rda_plain = rda(cnt, norm = 'hellinger'), cca = cca(cnt, 'Species', iris), cca_more = cca(cnt, ~ Species * Sepal.Length + Petal.Width, iris), ca = ca(cnt), dca = dca(cnt),
  pca = pca(iris[, 1:4], scale = TRUE), rpca = rpca(cnt), rpca_phylo = rpca_phylo(mieco::ex_counts, mieco::ex_tree, n_axes = 2),
  clr = pca(mieco::ex_counts, norm = 'clr', pseudocount = 1), ca_wide = ca(mieco::ex_counts), lda = lda(iris[, 1:4], 'Species', iris), plsda = plsda(cnt, 'Species', iris),
  oplsda = oplsda(round(two[, 1:4] * 10), 'Species', two), procrustes = procrustes(pcoa(dm, n_axes = 2), pca(iris[, 1:4], n_axes = 2)),
  one = pca(iris[, 1:4], n_axes = 1), lda1 = lda(two[, 1:4], 'Species', two) ))
for (nm in names(ords)) {
  o <- ords[[nm]]
  n <- nrow(o)
  g <- if (n == 150) iris$Species else rep(c('b', 'a', 'c'), length.out = n)
  v <- seq_len(n) ^ 2
  agree(nm, function () plot(o))
  agree(paste(nm, 'groups'), function () plot(o, g))
  if (n == 150) agree(paste(nm, 'data'), function () plot(o, 'Species', iris, legend = 'bottom'))
  agree(paste(nm, 'numbers'), function () plot(o, v))
  agree(paste(nm, 'loadings'), function () plot(o, loadings = Inf, biplot = FALSE, centroids = FALSE, target = FALSE))
  for (k in PLOT_ELLIPSE_KINDS) agree(paste(nm, k), function () plot(o, g, ellipses = k, hulls = TRUE, spiders = 'median', fill = 0.3))
  agree(paste(nm, 'wide'), function () plot(o, g, spiders = TRUE), w = 5, h = 3)
  agree(paste(nm, 'small'), function () plot(o, g), w = 3, h = 3)
  agree(paste(nm, 'level'), function () plot(o, g, legend = NULL, las = 1), w = 10, h = 6)
  for (s in list(1, 2, 3, 'contribution')) agree(paste(nm, 'scaling', s), function () plot(o, g, scaling = s, loadings = 3))
  agree(paste(nm, 'links'), function () plot(o, scaling = 'cov', links = 1:3))
  agree(paste(nm, 'axes'), function () plot(o, axes = c(3, 1)))
}


# What `...` takes. ====

o   <- ords$pcoa
all <- list(
  list(main = NULL), list(main = ''), list(sub = 'S', caption = 'C'), list(ann = FALSE), list(xaxt = 'n'), list(yaxt = 'n'), list(xaxt = 'n', yaxt = 'n', xlab = '', ylab = ''),
  list(main = 'A <b> & title that is quite long, so that it has to be wrapped (p = 0.05, adj. R-squared = 0.3, KL: 0.2) onto more than one line'),
  list(xlim = c(-1, 1), ylim = c(-0.2, 0.3)), list(xlim = c(1, -1)), list(asp = NA), list(asp = 2), list(cex = 2), list(cex = 1:3 / 2), list(lwd = 3),
  list(pch = 21, bg = 'gold'), list(pch = c(0, 5, 24)), list(pch = 0:25), list(pch = 'A'), list(pch = c('a', 'b', 'c')), list(pch = '.'), list(pch = NA),
  list(col = 'red'), list(col = c('red', 'blue')), list(col = 2:4), list(col = '#11223344'), list(col = 0), list(col = NA), list(las = 2), list(las = 3),
  list(cex.main = 2, font.main = 3, col.main = 'blue'), list(cex.axis = 0.6, col.axis = 'grey40', font.axis = 2), list(cex.lab = 1.5, col.lab = 'red', font.lab = 2),
  list(cex.sub = 0.7, font.sub = 3, col.sub = 'green3'), list(family = 'serif'), list(bty = 'l'), list(tck = 0.02), list(mgp = c(2, 0.6, 0)), list(frame.plot = FALSE),
  list(type = 'n'), list(type = 'p'), list(type = 'l'), list(type = 'b'), list(xaxs = 'i', yaxs = 'i'), list(fg = 'red'), list(tcl = 0.3), list(lab = c(10, 10, 7)), list(lab = c(3, 8, 7)) )
for (a in all) for (g in list(NULL, iris$Species)) agree(paste(names(a), a, is.null(g), collapse = ' '), function () do.call(plot, c(list(o, groups = g), a)))

# Groups of every kind, on two axes and on one.
kinds <- list(
  as.character(iris$Species), factor(iris$Species, levels = c('x', 'virginica', 'setosa', 'versicolor')), c(NA, as.character(iris$Species[-1])), iris$Sepal.Length > 5.5,
  c(NA, iris$Sepal.Length[-1]), rep(3, 150), rep(NA_real_, 150), rep(NA_character_, 150), as.Date('2020-01-01') + iris$Sepal.Length * 10 %/% 8,
  addNA(factor(c(NA, rep(1:2, length.out = 149)))), rep(letters[1:15], 10), rep(LETTERS, length.out = 150), as.POSIXct('2020-01-01', tz = 'UTC') + 86400 * (1:150 %% 3),
  rep('one', 150), as.integer(iris$Species), paste('A long name of group', iris$Species, 'and more of it'), rep(c('a', 'b'), c(149, 1)), rep(c('a', 'b', 'c'), c(2, 2, 146)), ordered(iris$Species) )
for (i in seq_along(kinds)) for (a in list(list(), list(ellipses = 'data', hulls = TRUE, spiders = 'centroid', fill = TRUE), list(legend = 'bottom', col = c('red', 'blue', 'green'))))
  for (k in c('pcoa', 'one')) agree(paste('groups', i, k, length(a)), function () do.call(plot, c(list(ords[[k]], kinds[[i]]), a)))


# Devices. ====

for (wh in list(c(4, 4), c(3, 5), c(2, 2), c(12, 8), c(5, 2.2), c(20, 3))) for (nm in c('pcoa', 'capscale', 'pca', 'cca_more', 'clr', 'one', 'procrustes')) {
  q <- ords[[nm]]
  agree(paste(nm, wh[[1L]], wh[[2L]]), function () plot(q, if (nrow(q) == 150) iris$Species else rep(1:2, length.out = nrow(q)), main = nm), w = wh[[1L]], h = wh[[2L]])
}
cs <- ords$capscale
for (p in list(list(ps = 9), list(ps = 14, cex = 0.8), list(cex = 0.8), list(lab = c(3, 9, 7)), list(xaxs = 'i', tcl = -0.2, mex = 0.8, cex.axis = 0.8), list(mfrow = c(2, 2)), list(mfcol = c(1, 3), cex = 0.6),
               list(las = 1, mgp = c(2, 0.5, 0), cex.main = 0.9, font.main = 1, col.lab = 'navy', bg = 'ivory', fg = 'grey20')))
  agree(paste('par', names(p), collapse = ' '), function () { graphics::par(p); plot(cs, iris$Species, ellipses = 'sd', conf_level = NULL); plot(ords$one, iris$Species) })
agree('layout', function () { graphics::layout(matrix(c(1, 1, 2, 3), 2)); plot(o, iris$Species); plot(cs, 'Species', iris); plot(ords$pca) })
agree('pointsize', function () plot(cs, iris$Species), pointsize = 8)


# Split. ====

set.seed(8)
n    <- 54
site <- rep(c('oral', 'gut', 'skin'), each = 18)
meta <- data.frame(
  row.names = paste0('S', 1:n), `Body Site` = site, diet = rep(c('b', 'a', 'c'), 18), arm = rep(c('x', 'y'), each = 3, times = 9), ph = round(stats::rnorm(n, 7), 2),
  many = rep(1:9, 6), few = rep(c('a', 'b', 'c'), c(50, 2, 2)), fewer = rep(c('a', 'b', 'c'), c(50, 3, 1)), one = 'x', check.names = FALSE, stringsAsFactors = FALSE )
cts <- matrix(stats::rpois(n * 12, 9) + 1, n, 12, dimnames = list(rownames(meta), paste0('f', 1:12)))
cts[meta$diet == 'a', 1:3] <- cts[meta$diet == 'a', 1:3] * 4
bc <- bray(cts)
by <- 'Body Site'
S <- quiet(list(
  pcoa = pcoa(bc, data = meta, split = by), nine = pcoa(bc, data = meta, split = 'many'), few = pcoa(bc, data = meta, split = 'few'), fewer = pcoa(bc, data = meta, split = 'fewer'),
  dbrda = dbrda(bc, 'diet', meta, split = by), capscale = capscale(bc, ~ diet + ph, meta, split = by), pca = pca(cts, norm = 'clr', data = meta, split = by), values = pca(cts, split = site),
  rda = rda(cts, 'diet', meta, norm = 'hellinger', split = by), ca = ca(cts, data = meta, split = by), lda = lda(cts[, 1:4], 'arm', meta, split = by), plsda = plsda(cts, 'diet', meta, split = by),
  capda = capda(bc, 'diet', meta, permutations = 9, seed = 1, split = by), one = pcoa(bc, data = meta, split = 'one'), nmds = nmds(bc, n_starts = 1, data = meta, split = by),
  test = procrustes_test(pcoa(bc, n_axes = 2), pca(cts, n_axes = 2), permutations = 99, seed = 1, data = meta, split = by),
  coinertia = coinertia(cts[, 1:5], cts[, 6:12], permutations = 99, seed = 1, data = meta, split = by), untested = coinertia(cts[, 1:5], cts[, 6:12], data = meta, split = by) ))
half <- rep(c('red', 'blue'), 27)
for (nm in names(S)) {
  s <- S[[nm]]
  at <- function (what, ..., w = 7, h = 7) { a <- list(...); agree(paste('split', nm, what), function () do.call(plot_scatter, c(list(s), a)), w = w, h = h) }
  for (wh in list(c(7, 7), c(10, 4), c(4, 4), c(3, 3), c(12, 9))) at(paste(wh, collapse = ' x '), 'diet', meta, w = wh[[1L]], h = wh[[2L]])
  at('plain')
  at('texts', 'diet', meta, legend = 'bottom', main = 'M', caption = '')
  at('numbers', 'ph', meta, sub = 'S')
  for (k in c('both', 'x', 'y', 'none')) at(k, 'diet', meta, shared_axes = k)
  at('overlays', 'diet', meta, ellipses = 'data', hulls = TRUE, spiders = TRUE, fill = 0.2)
  at('one', 'diet', meta, panels = 1)
  at('most', 'diet', meta, max_panels = 2)
  at('two', 'diet', meta, panels = c(3, 1))
  at('by sample', col = half, pch = rep(1:3, 18), cex = rep(c(1, 2), 27))
  at('settings', 'diet', meta, las = 1, cex.main = 0.8, xlab = 'A', ylab = 'B', xlim = c(-1, 1))
  at('bare', 'diet', meta, ann = FALSE, axes = c(2, 1), loadings = 3, sub = '')
  for (p in list(list(mfrow = c(1, 2)), list(cex = 0.8), list(las = 1), list(mgp = c(2, 0.5, 0))))
    agree(paste('split', nm, names(p)), function () { graphics::par(p); plot_scatter(s, 'diet', meta) })
  for (a in list(list(axes = c(1, 30)), list(groups = 'zz', data = meta), list(panels = 'zz'), list(max_panels = 0), list(shared_axes = 'z'), list(ellipses = 's'))) do.call(at, c(list(names(a)[[1L]]), a))
}
arrows <- ord_biplot(S$pcoa, cts[, 1:4])
agree('split, arrows', function () plot_scatter(S$pcoa, arrows = arrows))
agree('split, wrong arrows', function () plot_scatter(S$pcoa, arrows = matrix(1:4, 2)))
fit <- envfit(S$pcoa, meta[c('diet', 'ph')], permutations = 99, seed = 1)
agree('split, added', function () { plot_scatter(S$pcoa, 'diet', meta); plot_envfit(fit, add = TRUE) })


# Errors, in the same words. ====

for (a in list(
  list(loadings = -1), list(loadings = 'a'), list(ellipses = 'x'), list(ellipses = 's'), list(ellipses = 1), list(ellipses = 'data', conf_level = 2), list(ellipses = 'data', conf_level = NULL), list(hulls = 1),
  list(spiders = 'x'), list(fill = 2), list(legend = 'x'), list(legend = 3), list(numerator = 1), list(biplot = NA), list(target = 'a'), list(axes = 1), list(axes = c(1, 99)), list(axes = c(1, 1)), list(scaling = 9),
  list(scaling = 'foo'), list(scaling = 1), list(links = 1:2), list(arrows = 1), list(groups = 'x'), list(groups = 1:3), list(groups = 'x', data = iris), list(groups = 'Species', data = iris[1:9, ]),
  list(groups = 'Species', data = 3), list(groups = list(1)), list(panels = 1) ))
  agree(paste('error', names(a), collapse = ' '), function () do.call(plot, c(list(o), a)))
for (a in list(
  list(links = 1:2), list(links = 1, scaling = 'cov'), list(links = c('a', 'b'), scaling = 'cov'), list(links = matrix(1:4, 1), scaling = 'cov'), list(links = c(1, 1), scaling = 'cov'),
  list(links = matrix(c(1, 2, 1, 3), 2), scaling = 'cov'), list(scaling = 'sym'), list(arrows = matrix(1:4, 2), links = 1:2), list(arrows = matrix(1:4, 2, dimnames = list(NULL, c('a', 'b')))),
  list(arrows = matrix(c(1, 2, 3, 5), 2)), list(arrows = matrix(1:4, 2), scaling = 'contr') ))
  agree(paste('error of a biplot', names(a), collapse = ' '), function () do.call(plot, c(list(ords$pca), a)))

cat(sprintf('core plots: %d figures compared, %.3f points the most\n', runs, worst))
options(op)
