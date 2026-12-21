# (Validation tier. The build tier's tests/full/build/test-philr.r has the rest.)

#test_that("philr", {

  # philr() and philr_distance(): philr 1.28.0's outputs for every
  # weighting (data-raw/expected/philr.r), scikit-bio 0.7.4's tree_basis()
  # (data-raw/expected/philr.py), identities with ilr() and aitchison(), the
  # tree handling (pruning, polytomies), input types, threads, and argument
  # checks.

  max_cpus <- 4L

  ref <- readRDS(file.path('..', 'expected', 'philr.rds'))

  # Relative difference, scaled by the largest value.
  rel   <- function (a, b) max(abs(a - b)) / max(1, max(abs(b)))
  plain <- function (m) { attributes(m) <- list(dim = dim(m)); m }


  # -----------------------------------------------------------------------
  # philr 1.28.0, every weighting
  # -----------------------------------------------------------------------

  # philr's pseudocount 0 is mieco's NULL (none, for a table without zeros).
  for (nm in names(ref))
    if (ref[[nm]]$pseudocount == 0) ref[[nm]]['pseudocount'] <- list(NULL)


  # -----------------------------------------------------------------------
  # The tree: pruning, polytomies, numbering
  # -----------------------------------------------------------------------


  # Two features: one coordinate, log(a / b) / sqrt(2).
  tr2 <- structure(list(edge = rbind(c(3L, 1L), c(3L, 2L)), edge.length = c(1, 1), tip.label = c('a', 'b'), Nnode = 1L), class = 'phylo')


  # -----------------------------------------------------------------------
  # Input types, orientation, pairs, threads
  # -----------------------------------------------------------------------

  cs <- ref$labelled
  pc <- 0.5
  x0 <- philr(cs$counts, cs$tree, pseudocount = pc, part_weights = 'enorm.x.gm.counts', ilr_weights = 'blw.sqrt', cpus = 1L)
  d0 <- philr_distance(cs$counts, cs$tree, pseudocount = pc, cpus = 1L)

  inputs <- list(slam = slam::as.simple_triplet_matrix(cs$counts))
  if (requireNamespace('Matrix', quietly = TRUE))
    inputs$dgC <- methods::as(methods::as(cs$counts, 'CsparseMatrix'), 'generalMatrix')
  for (nm in names(inputs)) {
    xs <- philr(inputs[[nm]], cs$tree, pseudocount = pc, part_weights = 'enorm.x.gm.counts', ilr_weights = 'blw.sqrt')
    expect_true(rel(plain(xs), plain(x0)) < 1e-14, info = nm)
    expect_identical(dimnames(xs), dimnames(x0), info = nm)
    expect_true(rel(as.vector(philr_distance(inputs[[nm]], cs$tree, pseudocount = pc)), as.vector(d0)) < 1e-14, info = nm)
  }

  # A tree attached to the counts.
  y <- cs$counts
  attr(y, 'tree') <- cs$tree
  expect_identical(plain(philr(y, pseudocount = pc)), plain(philr(cs$counts, cs$tree, pseudocount = pc)))

  for (cpus in seq_len(max_cpus)[-1]) {
    expect_identical(philr(cs$counts, cs$tree, pseudocount = pc, part_weights = 'enorm.x.gm.counts', ilr_weights = 'blw.sqrt', cpus = cpus), x0)
    expect_identical(philr_distance(cs$counts, cs$tree, pseudocount = pc, cpus = cpus), d0)
  }

  d <- philr_distance(cs$counts, cs$tree, pseudocount = pc, pairs = c(1, 5, 9))
  expect_identical(as.vector(d)[c(1, 5, 9)], as.vector(d0)[c(1, 5, 9)])
  expect_true(all(is.na(as.vector(d)[-c(1, 5, 9)])))
  expect_error(philr_distance(cs$counts, cs$tree, pseudocount = pc, pairs = 1:3, clust = 'average'), 'pairs')
  dc <- philr_distance(cs$counts, cs$tree, pseudocount = pc, clust = 'average')
  expect_identical(attr(dc, '.mieco')$clust, 'average')

  # Zeros: the shared rule.
  expect_message(x <- philr(cs$counts, cs$tree), 'pseudocount = ', class = 'mieco_auto')
  expect_identical(attr(x, 'pseudocount'), min(cs$counts[cs$counts > 0]) / 2)

  # Two samples.
  expect_identical(dim(philr(cs$counts[1:2, ], cs$tree, pseudocount = 1)), c(2L, 9L))
  expect_identical(attr(philr_distance(cs$counts[1:2, ], cs$tree, pseudocount = 1), 'Size'), 2L)


  # -----------------------------------------------------------------------
  # Errors
  # -----------------------------------------------------------------------

  m <- cs$counts
  tr <- cs$tree
  expect_error(philr(m, tree = list()), 'not a valid phylo object')
  expect_error(philr(unname(m), tr), 'must have feature names')
  m2 <- m; colnames(m2)[1] <- 'nope'
  expect_error(philr(m2, tr), '1 feature of `counts` is not in `tree`: "nope"')
  m2 <- m; colnames(m2)[1:7] <- paste0('nope', 1:7)
  m2 <- m; colnames(m2)[2] <- colnames(m2)[1]
  tr2 <- tr; tr2$tip.label[2] <- tr2$tip.label[1]
  tr2 <- tr; tr2$edge.length[1] <- -1
  expect_error(philr(m, tr2, pseudocount = 1), 'non-negative')
  tr2 <- tr; tr2$edge[1, 1] <- tr2$edge[1, 2]
  expect_error(philr(m, tr2, pseudocount = 1), 'malformed edge matrix')
  tr2 <- tr; tr2$edge[2, 2] <- tr2$edge[1, 2]
  expect_error(philr(m, tr2, pseudocount = 1), 'malformed edge matrix')
  expect_error(philr(m, tr, pseudocount = 1, ilr_weights = 'sum.children'), '`ilr_weights` must be one of')
  expect_error(philr(m, tr, pseudocount = 1, part_weights = NA), '`part_weights` must be one of')
  expect_error(philr(m, tr, pseudocount = 1, ilr_weights = c(node1 = 1)), 'no value for 8 coordinates')
  expect_error(philr(m, tr, pseudocount = -1), '`pseudocount` must be')

  # anorm of a feature with the same value in every sample is 0.
  m2 <- m; m2[, 3] <- 7
  expect_error(philr(m2, tr, pseudocount = 1, part_weights = 'anorm'), 'a weight of 0 to features')

  expect_error(philr_distance(m[1, , drop = FALSE], tr, pseudocount = 1), 'at least two samples')



  # Malformed trees: each of philr_tree()'s checks. ====

  tr3 <- read_tree('((a:1,b:2):1,c:3);')
  x3  <- matrix(c(5, 3, 1, 2, 4, 6, 1, 1, 8), 3, dimnames = list(paste0('s', 1:3), c('a', 'b', 'c')))
  bad <- function (...) {
    t <- tr3
    for (nm in names(list(...))) t[nm] <- list(list(...)[[nm]])
    t
  }
  phy <- function (edge, Nnode) structure(
    list(edge = edge, edge.length = rep(1, nrow(edge)), tip.label = c('a', 'b', 'c'), Nnode = Nnode),
    class = 'phylo' )
  expect_error(philr(x3, bad(edge.length = tr3$edge.length[-1])), 'it has 4 edges but 3 edge lengths')
  # An internal node without children, and a cycle cut off from the root.
  childless <- phy(cbind(c(4L, 4L, 4L, 4L), c(1L, 2L, 3L, 5L)), 2L)
  cycle     <- phy(cbind(c(4L, 4L, 4L, 5L, 6L), c(1L, 2L, 3L, 6L, 5L)), 3L)
  expect_error(philr(x3, childless), 'internal node 5 has no children')
  expect_error(philr(x3, cycle), 'not every node descends from the root')

#})
