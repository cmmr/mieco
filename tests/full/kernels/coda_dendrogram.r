# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/coda_dendrogram.r, for the tests alone: README.md, here.
# The partition as a tree, and where its balances are drawn: what the core has of its own
# (src/core/call_dendrogram.c), to hold it to.

sbp_tree <- function (sbp) {

  bad <- function (...) stop_input(
    '`basis` is not a sequential binary partition: ', ..., arg = 'basis' )

  nb   <- nrow(sbp)
  D    <- ncol(sbp)
  pos  <- sbp > 0
  neg  <- sbp < 0
  supp <- pos | neg
  size <- rowSums(supp)

  root <- which(size == D)
  if (length(root) != 1L)
    bad(if (length(root)) 'more than one row' else 'no row', ' splits every feature.')

  # In a nested partition, a row is known by its first feature and its size.
  key <- paste(cd_first(supp), size)
  dup <- anyDuplicated(key)
  if (dup) bad(sprintf('rows %d and %d overlap.', match(key[[dup]], key), dup))

  # Each group: a feature, or the row whose features it holds.
  kid <- function (grp, side) {
    m <- rowSums(grp)
    f <- cd_first(grp)
    k <- match(paste(f, m), key)
    multi <- which(m > 1L)
    miss  <- multi[is.na(k[multi])]
    if (!length(miss)) {
      km   <- k[multi]
      miss <- multi[rowSums(supp[km, , drop = FALSE] != grp[multi, , drop = FALSE]) > 0L]
    }
    if (length(miss))
      bad(sprintf('no row splits the %s of row %d.', side, miss[[1L]]))
    ifelse(m == 1L, f, D + k)
  }
  ch <- rbind(kid(pos, 'numerator'), kid(neg, 'denominator'))

  # Every row but the root is split off by exactly one other.
  n_par <- tabulate(ch[ch > D] - D, nb)
  odd   <- which(n_par != (seq_len(nb) != root))
  if (length(odd)) bad(sprintf('row %d is not split off by exactly one other row.', odd[[1L]]))   # nocov

  edge <- cbind(rep(D + seq_len(nb), each = 2L), as.vector(ch))
  storage.mode(edge) <- 'integer'
  dimnames(edge) <- NULL
  structure(
    list(edge = edge, Nnode = nb, tip.label = as.character(seq_len(D))),
    class = 'phylo' )
}


# The first TRUE column of each row of a logical matrix (each row has one).
cd_first <- function (m) {
  w <- which(t(m)) - 1L
  r <- w %/% ncol(m)
  w[!duplicated(r)] %% ncol(m) + 1L
}


# `phy`, with its internal nodes renumbered in preorder (node D + k is the
# k-th), and `ord`, the old numbers (minus D) in that order.
cd_renumber <- function (phy) {
  D   <- length(phy$tip.label)
  pre <- tree_walk(phy)$pre
  ord <- pre[pre > D] - D
  phy$edge[] <- c(seq_len(D), D + order(ord))[phy$edge]
  list(phy = phy, ord = ord)
}


# The SBP of a binary phylo object, one row per internal node (node D + k
# is row k): each node's first child is the numerator, as philr_tree() makes
# them.
sbp_from_phylo <- function (phy) {
  D   <- length(phy$tip.label)
  nb  <- as.integer(phy$Nnode)
  w   <- tree_walk(phy)
  ty  <- w$y[seq_len(D)]
  sbp <- matrix(0, nb, D, dimnames = list(phy$node.label, phy$tip.label))
  for (k in seq_len(nb)) {
    v  <- D + k
    f  <- w$first[[v]]
    sbp[k, ty >= w$lo[[v]] & ty <= w$hi[[v]]] <- -1
    sbp[k, ty >= w$lo[[f]] & ty <= w$hi[[f]]] <- 1
  }
  sbp
}


# The SBP of an hclust() merge matrix of D features: one row per merge, the
# second branch the numerator (as compositions' mergetree), rows in
# preorder, named b1, b2, ...
sbp_from_hclust <- function (merge, D) {
  nb   <- D - 1L
  kid  <- ifelse(merge < 0L, -merge, D + merge)
  edge <- cbind(rep(D + seq_len(nb), each = 2L), as.vector(t(kid[, 2:1, drop = FALSE])))
  storage.mode(edge) <- 'integer'
  phy <- structure(
    list(edge = edge, Nnode = nb, tip.label = as.character(seq_len(D))),
    class = 'phylo' )
  sbp <- sbp_from_phylo(cd_renumber(phy)$phy)
  dimnames(sbp) <- list(paste0('b', seq_len(nb)), NULL)
  sbp
}


#------------------------------------------------------------------------------
# The layout along the features (`p`, rows: 1 to D) and along the
# variances (`h`: 0 at the leaves, the root's bar ending at W). Returns
# list(leaf (each feature's row), lo, hi (each axis' denominator and
# numerator ends), p (where each balance's mean, clamped to the limits,
# meets its axis), h (each axis' height), top (the height its thick line
# runs to: its parent's axis, W for the root), parent (row, 0 for the
# root), W).
#------------------------------------------------------------------------------
cd_layout <- function (w, D, mean, var, u) {

  nb   <- D - 1L
  pre  <- w$pre[w$pre > D] - D
  par  <- pmax(w$parent[D + seq_len(nb)] - D, 0L)
  p    <- c(w$y[seq_len(D)], numeric(nb))
  lo   <- hi <- numeric(nb)
  frac <- (pmin(pmax(mean, -u), u) + u) / (2 * u)

  for (r in rev(pre)) {
    v <- D + r
    lo[[r]] <- p[[w$last[[v]]]]
    hi[[r]] <- p[[w$first[[v]]]]
    p[[v]]  <- lo[[r]] + frac[[r]] * (hi[[r]] - lo[[r]])
  }

  S <- numeric(nb)
  for (r in pre) S[[r]] <- var[[r]] + if (par[[r]] > 0L) S[[par[[r]]]] else 0
  W <- max(S)
  h <- W - S

  list(
    leaf = p[seq_len(D)], lo = lo, hi = hi, p = p[D + seq_len(nb)], h = h,
    top = h + var, parent = par, leaf_parent = w$parent[seq_len(D)] - D, W = W )
}
