# Expected results for tests/full/{build,validation}/test-phylo_signal.r, from ape 5.8-1,
# vegan 2.7-8 and iCAMP 1.9.1 (GPL: run for their outputs only), on a
# simulated table whose taxa's pH optima follow a random tree. Run from the
# package root:
#
#     Rscript data-raw/expected/phylo_signal.r
#
# Writes tests/full/expected/phylo_signal.rds.
#
# * The optima by hand (base R): each taxon's mean of each variable over
#   the samples, weighted by its relative abundance in each.
# * ape::cophenetic.phylo(): the patristic distances, on the tree pruned to
#   the taxa present (the tree also has 5 tips that are not taxa of the
#   table, and the table a taxon absent from every sample).
# * vegan::mantel.correlog() of the optima's (standardized) Euclidean
#   distances against the patristic distances, with a supplied permutation
#   matrix (as data-raw/expected/mantel_correlogram.r does: vegan's
#   getPermuteMatrix() is made to return it), so that statistics and
#   p-values must match exactly.
# * iCAMP::dniche(method = 'niche.value', overalldist = TRUE): its overall
#   niche differences, which equal phylo_signal()'s with scale = TRUE on a
#   table whose samples all have the same total (iCAMP weights by counts,
#   phylo_signal() by relative abundances).

library(ape)
library(vegan)
library(iCAMP)

set.seed(111)

n_tax <- 40
tree  <- rtree(n_tax + 5, tip.label = paste0('otu', 1:(n_tax + 5)))
taxa  <- paste0('otu', 1:n_tax)

# pH optima that follow the tree: Brownian motion along its edges.
bm <- function (tree, sd = 1) {
  x <- numeric(Nnode(tree) + Ntip(tree))
  root <- Ntip(tree) + 1L
  for (e in seq_len(nrow(tree$edge))) {
    p <- tree$edge[e, 1]; c <- tree$edge[e, 2]
    x[c] <- x[p] + rnorm(1, sd = sd * sqrt(tree$edge.length[e]))
  }
  stats::setNames(x[seq_len(Ntip(tree))], tree$tip.label)
}
opt_true <- bm(tree)[taxa]

n    <- 30
meta <- data.frame(
  row.names = paste0('S', 1:n),
  pH       = runif(n, -2, 2),
  temp     = rnorm(n, 20, 5),
  moisture = runif(n, 0, 100),
  site     = rep(c('a', 'b', 'c'), length.out = n) )

# Equal totals (1000 per sample), as a rarefied table.
lambda <- sapply(opt_true, function (o) exp(-(meta$pH - o)^2)) + 0.01
lambda[, 7] <- 0   # otu7: absent from every sample
counts <- t(apply(lambda, 1, function (p) rmultinom(1, 1000, p)))
dimnames(counts) <- list(rownames(meta), taxa)
stopifnot(all(rowSums(counts) == 1000))

present <- colSums(counts) > 0
used    <- taxa[present]


# The optima, by hand.
optima <- function (vars) {
  a <- counts[, present] / rowSums(counts)
  t(a) %*% as.matrix(meta[vars]) / colSums(a)
}

# The niche differences: Euclidean distances on the optima of the
# variables divided by their standard deviations.
niche <- function (vars, scale) {
  o <- optima(vars)
  if (scale) o <- sweep(o, 2, apply(meta[vars], 2, sd), '/')
  dist(o)
}

phy <- as.dist(cophenetic(tree)[used, used])

p     <- length(used)
perms <- shuffleSet(p, 199)
attributes(perms) <- list(dim = dim(perms))
assignInNamespace('getPermuteMatrix', function (perm, N, strata = NULL) perms, 'vegan')

run <- function (vars, scale, ...) {
  res <- mantel.correlog(niche(vars, scale), phy, nperm = nrow(perms), ...)
  mr  <- res$mantel.res
  list(
    vars       = vars,
    scale      = scale,
    args       = list(...),
    breaks     = res$break.pts,
    class_mid  = unname(mr[, 'class.index']),
    n_dist     = unname(mr[, 'n.dist']),
    r          = unname(mr[, 'Mantel.cor']),
    p_value    = unname(mr[, 'Pr(Mantel)']),
    p_adjusted = if ('Pr(corrected)' %in% colnames(mr)) unname(mr[, 'Pr(corrected)']),
    n_tests    = res$n.tests )
}

cases <- list(
  run('pH', TRUE, n.class = 50),
  run(c('pH', 'temp', 'moisture'), TRUE, r.type = 'spearman', n.class = 10, mult = 'bonferroni'),
  run(c('pH', 'temp'), FALSE, r.type = 'kendall', break.pts = c(0, 0.5, 1, 2, 4, 8, 16),
      mult = 'BH', progressive = FALSE) )


# iCAMP's overall niche differences, on the taxa present.
nd <- dniche(
  meta[c('pH', 'temp', 'moisture')], counts[, present], method = 'niche.value',
  nworker = 1, bigmemo = FALSE, out.dist = FALSE, overalldist = TRUE )$nd$ALL
icamp_nd <- as.vector(as.dist(nd[used, used]))


saveRDS(
  object = list(
    counts   = counts,
    meta     = meta,
    tree     = unclass(tree),   # a plain list: tests don't load ape
    optima   = optima(c('pH', 'temp', 'moisture')),
    cophenetic = as.vector(phy),
    perms    = perms,
    cases    = cases,
    icamp_nd = icamp_nd,
    versions = list(
      ape   = as.character(packageVersion('ape')),
      vegan = as.character(packageVersion('vegan')),
      iCAMP = as.character(packageVersion('iCAMP')) ) ),
  file     = 'tests/full/expected/phylo_signal.rds',
  version  = 2 )
