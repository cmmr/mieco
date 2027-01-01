# Neighbours whose distances tie but for rounding (MI_TIE, src/core/mieco_core.h): the first
# sample wins, and not the one that rounding has nearer. Regular layouts, and tables whose samples are
# each other moved on by a feature, have such ties (plans/perturbation.md, "Tied neighbours").

turn  <- function (v) { n <- length(v); t(sapply(seq_len(n), function (k) v[(seq_len(n) - k) %% n + 1L])) }
named <- function (X) `dimnames<-`(X, list(sprintf('S%03d', seq_len(nrow(X))), sprintf('F%03d', seq_len(ncol(X)))))
wide  <- named(turn(c(90, 41, 17, 6, 2, rep(0, 32L), 3, 11, 38)))
set.seed(3)
ties <- list(
  turned = bray(named(turn(c(9, 5, 2, 1, 0, 0, 0, 0, 0, 1, 2, 5)))),
  wide   = bray(wide),
  logs   = jsd(wide),                       # (Made of logarithms, so that rounding parts the ties.)
  grid   = dist(expand.grid(1:10, 1:10)),
  cube   = dist(expand.grid(1:5, 1:5, 1:5)),
  same   = as.dist(1 - diag(9)),
  few    = jaccard(named(matrix(rbinom(60L * 12L, 1L, 0.4), 60L))) )
size   <- function (d) attr(d, 'Size')
jitter <- function (d, seed) { set.seed(seed); d[] <- as.vector(d) * (1 + sample(c(-1, 0, 1), length(d), TRUE) * 2^-52); d }
quiet  <- function (x) suppressWarnings(suppressMessages(x))


#--------------------------------------------------
# The neighbours: those of R's order() of the distances without their last digits.
#--------------------------------------------------
nearest <- function (d, k, cpus = 1L) .Call(C_umap_graph, as.double(d), size(d), as.integer(k), c(1, 1, 1), cpus)[c('idx', 'dist')]
by_hand <- function (d, k, digits) t(apply(as.matrix(d), 1L, function (v) order(if (is.null(digits)) v else signif(v, digits))[seq_len(k)]))
for (nm in names(ties)) for (seed in 0:3) {
  d <- if (seed) jitter(ties[[nm]], seed) else ties[[nm]]
  for (k in unique(pmin(c(2L, 5L, 9L, 16L, 40L, size(d)), size(d)))) {
    x <- nearest(d, k)
    expect_equal(x$idx, unname(by_hand(d, k, 12L)), info = paste(nm, seed, k))
    # (Each with its own distance, not the tie's.)
    expect_identical(as.vector(x$dist), as.matrix(d)[cbind(rep(seq_len(size(d)), k), as.vector(x$idx))], info = paste(nm, seed, k))
    expect_identical(nearest(d, k, 2L), x)
  }
}
# Without ties, the smallest numbers, as they are.
set.seed(4)
d <- dist(matrix(rnorm(300L * 4L), 300L))
for (k in c(2L, 15L, 300L)) expect_identical(nearest(d, k)$idx, unname(by_hand(d, k, NULL)))
# Numbers that differ by more than rounding are no tie.
d <- as.dist(matrix(c(0, 1 + 4e-13, 1, 1 + 4e-13, 0, 2, 1, 2, 0), 3L))
expect_identical(nearest(d, 2L)$idx[1L, ], c(1L, 3L))
d <- as.dist(matrix(c(0, 1 + 4e-15, 1, 1 + 4e-15, 0, 2, 1, 2, 0), 3L))
expect_identical(nearest(d, 2L)$idx[1L, ], c(1L, 2L))


#--------------------------------------------------
# isomap(): a radius that a distance ties with holds it, and components that are joined at
# one of several pairs as near are joined at the first.
#--------------------------------------------------
graph <- function (d, k = 0L, radius = NA_real_) .Call(C_isomap, as.double(d), size(d), k, radius, 1L, c(16 * 2^20, 10, 65536), TRUE)
flat  <- dist(expand.grid(1:6, 1:5))
expect_identical(nrow(graph(flat, radius = 1)$edges), 49L)
rows  <- dist(cbind(rep(1:5, 2L), rep(c(0, 30), each = 5L)))   # (Two rows of five, each pair of facing samples as near.)
for (seed in 1:3) {
  expect_identical(graph(jitter(flat, seed), radius = 1)$edges, graph(flat, radius = 1)$edges)
  expect_identical(graph(jitter(flat / 3, seed), radius = 1 / 3)$edges, graph(flat, radius = 1)$edges)
  g <- graph(jitter(rows, seed), 2L)
  expect_identical(g$components, 2L)
  expect_identical(g$edges[g$edges[, 1L] <= 5L & g$edges[, 2L] > 5L, ], c(1L, 6L))
}


#--------------------------------------------------
# pacmap(): its pairs, of scaled distances and of random candidates that tie.
#--------------------------------------------------
pairs <- function (d, cpus = 1L) {
  n <- size(d)
  .Call(C_pacmap_pairs, as.double(d), n, c(3L, min(53L, n - 1L), min(5L, n - 6L), min(6L, n - 4L)), 0L, NULL, cpus)
}
for (nm in names(ties)) {
  p <- pairs(ties[[nm]])
  for (seed in 1:3) expect_identical(pairs(jitter(ties[[nm]], seed), 1L + seed %% 2L), p, info = paste(nm, seed))
}


#--------------------------------------------------
# t-SNE's affinities: which are not 0, and what they are; also of samples with more nearest
# others than the perplexity, whose share no width of the Gaussian can lessen.
#--------------------------------------------------
affinities <- function (d, k, perplexity) .Call(C_tsne_p, as.double(d), size(d), perplexity, k, 0L, 1, 1L)
for (nm in names(ties)) for (k in c(0L, 7L)) {
  p <- affinities(ties[[nm]], k, 7 / 3)
  for (seed in 1:3) expect_equal(affinities(jitter(ties[[nm]], seed), k, 7 / 3), p, tolerance = 1e-9, info = paste(nm, k, seed))
}
expect_equal(as.vector(affinities(jitter(ties$same, 1L), 0L, 7 / 3)), rep(1 / 36 / 2, 36L), tolerance = 1e-9)


#--------------------------------------------------
# Moving the last bits of the distances moves only last bits of the layout: with a tie left to
# rounding, everything.
#--------------------------------------------------
moved <- function (a, b) max(abs(unclass(a)[] - unclass(b)[])) / max(abs(unclass(a)[]))
for (nm in names(ties)) for (fn in c('isomap', 'isomap_radius', 'largevis', 'pacmap')) {
  call  <- switch(fn,
    isomap        = isomap,
    isomap_radius = function (d) isomap(d, radius = min(d) * (1 + 1e-15)),
    largevis      = function (d) largevis(d, n_epochs = 200L),
    pacmap        = pacmap )
  plain <- quiet(call(ties[[nm]]))
  worst <- max(vapply(1:3, function (s) { x <- quiet(call(jitter(ties[[nm]], s))); if (identical(dim(x), dim(plain))) moved(plain, x) else Inf }, 0))
  expect_true(worst < 1e-9, info = sprintf('%s of %s: %.2g', fn, nm, worst))
}


#--------------------------------------------------
# tsne() amplifies a last bit of any distance, tied or not, into another layout. It takes them in
# single precision, and so there is none: the same bits, by either gradient and from either start.
#--------------------------------------------------
set.seed(5)
others <- list(
  norm   = dist(matrix(rnorm(60L * 6L), 60L)),
  counts = bray(named(matrix(rpois(20L * 15L, 9), 20L))),
  groups = dist(rbind(matrix(rnorm(75L), 25L), matrix(rnorm(75L, 6), 25L))),
  large  = dist(matrix(rnorm(501L * 3L), 501L)) )   # (Over 500 samples: Barnes-Hut.)
bits <- function (x) list(as.vector(unclass(x)), attr(x, 'kl_divergence'))
for (nm in names(c(ties, others))) for (how in list(list(), list(gradient = 'barnes_hut'), list(init = 'random', n_axes = 3L))) {
  d     <- c(ties, others)[[nm]]
  call  <- function (d) quiet(do.call(tsne, c(list(d, max_iters = 300L), how)))
  plain <- call(d)
  for (s in 1:3) expect_identical(bits(call(jitter(d, s))), bits(plain), info = paste(nm, deparse(how), s))
}
# Whole numbers beyond 2^24, every other one of which is halfway between two single ones: up,
# also where rounding has it below.
d    <- round(others$groups * 2^21)
expect_true(any(d %% 2 == 1 & d > 2^24))
last <- quiet(tsne(d, max_iters = 300L))
for (s in 1:3) expect_identical(bits(quiet(tsne(jitter(d, s), max_iters = 300L))), bits(last))
# Whatever the size of the distances: a power of 2 is no matter.
for (e in c(-900, -60, 300, 490)) expect_identical(bits(quiet(tsne(others$counts * 2^e, max_iters = 300L))), bits(quiet(tsne(others$counts, max_iters = 300L))))
# The others see the distances as they are.
expect_false(identical(bits(quiet(pcoa(jitter(others$norm, 1L)))), bits(quiet(pcoa(others$norm)))))


#--------------------------------------------------
# umap() amplifies a last bit of its start, which is taken in steps: the same bits. On a grid the last
# bits were seen in most runs, and in some of a table without ties once it has some hundred samples.
#--------------------------------------------------
layout <- function (x) as.vector(unclass(x))
grids  <- list(
  grid = ties$grid,
  rect = dist(expand.grid(1:12, 1:7)),
  cube = ties$cube,
  line = dist(1:30) )
set.seed(1)
many   <- dist(matrix(rnorm(600L * 6L), 600L))
for (nm in names(c(ties, others, grids[c('rect', 'line')]))) for (how in list(list(), list(init = 'pcoa', n_neighbors = 6L), list(n_axes = 3L))) {
  d     <- c(ties, others, grids)[[nm]]
  call  <- function (d, ...) quiet(do.call(umap, c(list(d, n_epochs = 100L, ...), how)))
  plain <- call(d)
  for (s in 1:3) expect_identical(layout(call(jitter(d, s))), layout(plain), info = paste('umap', nm, deparse(how), s))
}
plain <- quiet(umap(many, n_epochs = 20L))
for (s in 1:10) expect_identical(layout(quiet(umap(jitter(many, s), n_epochs = 20L))), layout(plain), info = paste('umap, 600 samples', s))
# (Its start is that of before to half a step, 2^-13. A matrix is used as it is.)
start <- quiet(umap(others$norm, n_epochs = 0L, init = 'pcoa'))
exact <- .Call(C_umap_scale, unclass(quiet(pcoa(others$norm, n_axes = 2L)))[, 1:2], 1e-4)
expect_true(max(abs(abs(unclass(start)[]) - abs(exact))) <= 1e-4 * 2^-12)
own   <- cbind(1:60 / 7, (1:60 / 7) %% 1)
expect_equal(abs(layout(quiet(umap(others$norm, n_epochs = 0L, init = own)))), as.vector(abs(scale(own, scale = FALSE))), tolerance = 1e-15)

# largevis() has the same optimizer, from a PCoA start of 1e-4 in size, whose last bits its first
# step swallows but for a few: the start itself has the same bits, and so has the layout of 1,500 samples
# without a tie that one of 12 tries moved.
for (nm in names(c(ties, others, grids[c('rect', 'line')]))) for (k in 1:3) {
  d     <- c(ties, others, grids)[[nm]]
  plain <- quiet(largevis(d, n_axes = k, n_epochs = 0L))
  if (attr(plain, 'init') != 'pcoa') next
  for (s in 1:3) expect_identical(layout(quiet(largevis(jitter(d, s), n_axes = k, n_epochs = 0L))), layout(plain), info = paste('largevis, start', nm, k, s))
}
set.seed(3)
more <- dist(matrix(rnorm(1500L * 6L), 1500L))
expect_identical(layout(quiet(largevis(jitter(more, 8L), n_epochs = 200L))), layout(quiet(largevis(more, n_epochs = 200L))))


#--------------------------------------------------
# phate(): its scaling leaves a start as symmetric as the data in the direction of the last bits, and
# so to another layout. The potential distances are taken in steps. And a distance that ties with
# the bandwidth is the bandwidth, whatever the power that `decay` takes it to.
#--------------------------------------------------
for (nm in names(c(ties, others[c('norm', 'counts', 'groups')], grids[c('rect', 'line')]))) for (how in list(list(), list(t = 4L), list(n_axes = 3L, n_neighbors = 3L), list(gamma = 0), list(decay = 3e9), list(decay = 1e300))) {
  d     <- c(ties, others, grids)[[nm]]
  call  <- function (d) quiet(do.call(phate, c(list(d), how)))
  plain <- call(d)
  for (s in 1:3) {
    x <- call(jitter(d, s))
    expect_true(moved(plain, x) < 1e-9 && identical(attr(x, 't'), attr(plain, 't')) && identical(attr(x, 'n_iters'), attr(plain, 'n_iters')), info = paste('phate', nm, deparse(how), s))
  }
}

# Also where the eigenvalues of its start all but tie, as on a grid that is a billionth longer than
# wide: the start is that of the rounded distances, and so the same bits. (Made of the distances as they
# are, and rounded after, the start turns by the last bits.)
for (more in c(1e-12, 1e-10, 1e-8)) {
  d     <- dist(cbind(rep(1:10, 10L), rep((1:10) * (1 + more), each = 10L)))
  plain <- quiet(phate(d))
  for (s in 1:3) expect_true(moved(plain, quiet(phate(jitter(d, s)))) < 1e-9, info = paste('phate, a grid stretched by', more, s))
}
# After a long walk the potential distances are of low rank, and in steps they have noise of 1e-9: the
# solver of its start needs some steps, where it took 10,000 (LZ_SMALL, src/core/lanczos.c).
for (t in c(40L, 60L, 130L)) for (k in c(5L, 15L)) for (h in c(0, 0.5, 1)) {
  v    <- .Call(C_phate, as.double(grids$rect), 84L, k, 40, t, 100L, h, 1L)$potential
  step <- 2^(floor(log2(max(v))) + 1 - 30)
  x    <- .Call(C_pcoa, floor(v / step + 0.5 + 1e-6) * step, 84L, 2L, 1L)
  expect_true(x$converged && x$steps <= 100L, info = paste('phate, t', t, k, h, x$steps))
}
# The distances are the caller's, and stay as they were; of a matrix the same layout.
for (fn in c('tsne', 'phate')) {
  call <- function (d) quiet(if (fn == 'tsne') tsne(d, max_iters = 50L) else phate(d))
  d    <- others$counts + 0
  was  <- as.vector(d) + 0
  m    <- as.matrix(d)
  kept <- m + 0
  expect_identical(layout(call(d)), layout(call(m)), info = fn)
  expect_identical(as.vector(d), was, info = fn)
  expect_identical(m, kept, info = fn)
}


#--------------------------------------------------
# mds() and nmds(): the distances of something symmetric are taken in steps, as the start is a saddle
# that the last bits leave. Any others are taken as they are: in steps they would move by some 1e-7, so
# that neither kind may be taken for the other by the last bits. And in nmds(), distances that tie
# within 1e-13 of the largest are a tie, where 1e-15 split them.
#--------------------------------------------------
nudge <- function (d, seed, ulps) { set.seed(seed); d[] <- as.vector(d) * (1 + sample(-ulps:ulps, length(d), TRUE) * 2^-52); d }
WAYS  <- list(
  mds    = list(list(), list(n_starts = 0L), list(n_axes = 1L), list(n_axes = 3L)),
  nmds   = list(list(), list(n_starts = 0L), list(n_axes = 1L), list(ties = 'secondary')) )
even   <- c(ties[c('turned', 'wide', 'logs', 'grid', 'cube', 'same')], grids[c('rect', 'line')], list(
  equal  = as.dist(1 - diag(30)),
  hyper  = dist(expand.grid(0:1, 0:1, 0:1, 0:1, 0:1)),
  nearly = dist(cbind(rep(1:10, 10L), rep((1:10) * (1 + 1e-10), each = 10L))) ))
uneven <- c(ties['few'], others[c('norm', 'counts', 'groups')], list(iris = bray(named(as.matrix(iris[c(1:30, 101:130), 1:4])))))
for (fn in names(WAYS)) for (how in WAYS[[fn]]) {
  call <- function (d) quiet(do.call(fn, c(list(d, cpus = 1L), how)))
  for (nm in names(even))   { plain <- call(even[[nm]]);   for (u in c(1L, 8L)) for (s in 1:2) expect_identical(layout(call(nudge(even[[nm]], s, u))), layout(plain), info = paste(fn, deparse(how), nm, u, s)) }
  for (nm in names(uneven)) { plain <- call(uneven[[nm]]); for (u in c(1L, 8L)) for (s in 1:2) expect_true(moved(plain, call(nudge(uneven[[nm]], s, u))) < 1e-9, info = paste(fn, deparse(how), nm, u, s)) }
}
# In steps or not: the coordinates of a plane to 7 digits, or to 13.
flat <- function (d) max(abs(as.vector(dist(unclass(mds(d, n_starts = 0L)))) - as.vector(d)))
expect_true(flat(ties$grid) > 1e-10 && flat(ties$grid) < 1e-6)
set.seed(8)
expect_true(flat(dist(matrix(rnorm(80L), 40L))) < 1e-12)
# The caller's distances stay as they were.
d <- ties$cube + 0; was <- as.vector(d) + 0; invisible(quiet(mds(d, n_starts = 0L))); expect_identical(as.vector(d), was)
expect_identical(layout(quiet(mds(as.matrix(d)))), layout(quiet(mds(d))))


#--------------------------------------------------
# All three: the same bits again, and for any number of threads (enough samples that there are several).
#--------------------------------------------------
wide_grid <- dist(expand.grid(1:30, 1:20))
for (nm in c('grid', 'norm', 'wide_grid', 'many')) {
  d <- switch(nm, grid = ties$grid, norm = others$norm, wide_grid = wide_grid, many = many)
  for (fn in c('umap', 'largevis', 'phate')) {
    call  <- function (cpus) quiet(switch(fn, umap = umap(d, n_epochs = 60L, cpus = cpus), largevis = largevis(d, n_epochs = 60L, cpus = cpus), phate = phate(d, cpus = cpus)))
    plain <- call(1L)
    for (cpus in c(1L, 2L, 4L)) expect_identical(call(cpus), plain, info = paste(fn, nm, cpus, 'threads'))
  }
}
