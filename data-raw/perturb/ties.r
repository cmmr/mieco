# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The ordinations that start from each sample's nearest neighbours, on distances that tie, and
# on five tables' that don't (plans/perturbation.md, "Tied neighbours", "t-SNE's distances",
# "UMAP's start", "PHATE's saddles", "MDS of symmetric data"):
#
#   Rscript data-raw/perturb/ties.r <dir of build.sh>
#
# From the root of the repository. Each call is made plainly, and then
#   library   under every perturbation of `VARIANTS`, distances and all (MIECO_VARIANTS=
#             near,clang for some of them): what another platform would give;
#   input     with the last bit of each distance moved, up, down or not at all, 8 times over; and for
#             mds() and nmds() by up to 8 last bits, as sums and logarithms do.
# It prints how many of the calls move by over 1e-9 of their size, and the largest move, and
# fails where a function of `KEPT` has one. (diffusion_map() is shown for what else moves it.)

arg <- commandArgs(TRUE)
source('data-raw/perturb/perturb.r')
perturb_load(arg[[1L]])
source('tests/full/helper.r')

turned <- function (v) `dimnames<-`(t(sapply(seq_along(v), function (k) v[(seq_along(v) - k) %% length(v) + 1L])), list(sprintf('S%03d', seq_along(v)), sprintf('F%03d', seq_along(v))))
profile <- function (n) c(90, 41, 17, 6, 2, rep(0, n - 8L), 3, 11, 38)
set.seed(1)
few <- `dimnames<-`(matrix(rbinom(60L * 12L, 1L, 0.4), 60L), list(sprintf('S%03d', 1:60), sprintf('F%03d', 1:12)))
counts <- `dimnames<-`(matrix(rpois(50L * 15L, 9), 50L), list(sprintf('S%03d', 1:50), sprintf('F%03d', 1:15)))
LAYOUTS <- list(
  ring12  = function () bray(turned(c(9, 5, 2, 1, 0, 0, 0, 0, 0, 1, 2, 5))),
  ring40  = function () bray(turned(profile(40L))),
  ring150 = function () bray(turned(profile(150L))),
  jsd     = function () jsd(turned(profile(40L))),
  logs    = function () aitchison(turned(profile(40L)), pseudocount = 1),
  grid    = function () dist(expand.grid(1:10, 1:10)),
  rect    = function () dist(expand.grid(1:12, 1:7)),
  cube    = function () dist(expand.grid(1:5, 1:5, 1:5)),
  hyper   = function () dist(expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1)),
  equal   = function () as.dist(1 - diag(9L)),
  few     = function () jaccard(few),
  bray    = function () bray(counts),
  jsd2    = function () jsd(counts),
  logs2   = function () aitchison(counts, pseudocount = 1),
  norm600 = function () { set.seed(1); dist(matrix(rnorm(600L * 6L), 600L)) },
  norm1500 = function () { set.seed(3); dist(matrix(rnorm(1500L * 6L), 1500L)) } )
# (The last is for the layouts in single precision, which moved more often the more samples there are.)
LARGE <- c('umap', 'umap_pcoa', 'largevis_200')
# (nmds() of 600 samples takes ten seconds, and has no ties to lose there.)
SMALL <- c('mds', 'mds_start', 'mds_line', 'nmds', 'nmds_start', 'nmds_line', 'nmds_secondary')
CALLS <- list(
  isomap        = function (d) isomap(d),
  isomap_radius = function (d) isomap(d, radius = min(d)),
  largevis      = function (d) largevis(d),
  largevis_200  = function (d) largevis(d, n_epochs = 200L),
  pacmap        = function (d) pacmap(d),
  umap          = function (d) umap(d),
  umap_pcoa     = function (d) umap(d, init = 'pcoa'),
  phate         = function (d) phate(d),
  phate_decay   = function (d) phate(d, decay = 1e300),
  mds           = function (d) mds(d),
  mds_start     = function (d) mds(d, n_starts = 0L),
  mds_line      = function (d) mds(d, n_axes = 1L),
  nmds          = function (d) nmds(d),
  nmds_start    = function (d) nmds(d, n_starts = 0L),
  nmds_line     = function (d) nmds(d, n_axes = 1L),
  nmds_secondary = function (d) nmds(d, ties = 'secondary'),
  diffusion_map = function (d) diffusion_map(d),
  tsne          = function (d) tsne(d),
  tsne_bh       = function (d) tsne(d, gradient = 'barnes_hut') )
KEPT <- c('isomap', 'isomap_radius', 'largevis', 'largevis_200', 'pacmap', 'tsne', 'tsne_bh', 'umap', 'umap_pcoa', 'phate', 'phate_decay', SMALL)

moves <- function (a, b) { m <- outcome_move(a, b); if (is.null(m)) 0 else if (length(m$what)) Inf else m$move }
last  <- function (d, seed, by = 1L) { set.seed(seed); d[] <- as.vector(d) * (1 + sample(-by:by, length(d), TRUE) * 2^-52); d }
bad   <- 0L
cat(sprintf('%-14s %-22s %-22s\n', '', 'library', 'input'))
for (fn in names(CALLS)) {
  res <- list(library = numeric(0), input = numeric(0))
  for (nm in names(LAYOUTS)) if ((nm != 'norm1500' || fn %in% LARGE) && !(nm == 'norm600' && fn %in% SMALL)) {
    d     <- LAYOUTS[[nm]]()
    plain <- call_outcome(CALLS[[fn]](d))
    # (`contract` is a platform that there isn't, and the x87's numbers are another arithmetic's.)
    for (v in setdiff(names(VARIANTS), c('contract', 'x87')))
      res$library[[paste(nm, v)]] <- moves(plain, perturbed(v, call_outcome(CALLS[[fn]](LAYOUTS[[nm]]()))))
    for (by in if (fn %in% SMALL) c(1L, 8L) else 1L) for (s in 1:8) res$input[[paste(nm, by, s)]] <- moves(plain, call_outcome(CALLS[[fn]](last(d, s, by))))
  }
  over <- lapply(res, function (x) x[x > 1e-9])
  if (fn %in% KEPT) bad <- bad + sum(lengths(over))
  cat(sprintf('%-14s %-22s %-22s %s\n', fn, sprintf('%d of %d, %.1e', length(over$library), length(res$library), max(res$library)),
              sprintf('%d of %d, %.1e', length(over$input), length(res$input), max(res$input)),
              paste(unique(sub(' .*', '', unlist(lapply(over, names)))), collapse = ' ')))
}
cat(bad, 'moves of a kept function\n')
quit(status = as.integer(bad > 0L))
