# (Validation tier. The build tier's tests/full/build/test-root_midpoint.r has the rest.)

# root_midpoint(), and the warning that root-dependent functions give for a
# tree that looks unrooted (warn_unrooted()).
# Fixtures: data-raw/expected/root_midpoint.r (scikit-bio 0.7.4's
# TreeNode.root_at_midpoint(); phangorn's midpoint() for root positions).

fx <- readRDS(file.path('..', 'expected', 'root_midpoint.rds'))

# The canonical form of a rooted tree, as data-raw/expected/root_midpoint.r
# writes it: one row per node in preorder (children in order), with the row
# of its parent, the smallest tip number below it, its numbers of tips and
# of nodes below it, the length of the branch above it and its label.
canon <- function (tree) {
  ntip <- length(tree$tip.label)
  N    <- ntip + tree$Nnode
  kids <- split(seq_len(nrow(tree$edge)), factor(tree$edge[, 1], levels = seq_len(N)))
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])
  ord  <- integer(0); pe <- integer(N); pe[root] <- NA
  stack <- root
  while (length(stack)) {
    v <- stack[1]; stack <- stack[-1]
    ord <- c(ord, v)
    e <- kids[[v]]
    pe[tree$edge[e, 2]] <- e
    stack <- c(tree$edge[e, 2], stack)
  }
  row <- integer(N); row[ord] <- seq_along(ord)
  mt <- nt <- nn <- integer(N)
  for (v in rev(ord)) {
    if (v <= ntip) { mt[v] <- v; nt[v] <- 1L; nn[v] <- 1L }
    else {
      ch <- tree$edge[kids[[v]], 2]
      mt[v] <- min(mt[ch]); nt[v] <- sum(nt[ch]); nn[v] <- 1L + sum(nn[ch])
    }
  }
  par <- rep(0L, N)
  par[tree$edge[, 2]] <- row[tree$edge[, 1]]
  lab <- c(rep('', ntip), if (is.null(tree$node.label)) rep('', tree$Nnode) else tree$node.label)
  data.frame(
    row = row[ord], parent = par[ord], min_tip = mt[ord], n_tips = nt[ord],
    n_nodes = nn[ord],
    length = ifelse(is.na(pe[ord]), NA_real_, tree$edge.length[pe[ord]]),
    name = lab[ord], stringsAsFactors = FALSE )
}

# Each tip's distance from the root (edges in preorder).
tip_depths <- function (tr) {
  d <- numeric(length(tr$tip.label) + tr$Nnode)
  for (i in seq_len(nrow(tr$edge)))
    d[tr$edge[i, 2]] <- d[tr$edge[i, 1]] + tr$edge.length[i]
  setNames(d[seq_along(tr$tip.label)], tr$tip.label)
}

# Patristic distances, O(n^2), in plain R.
patristic <- function (tr) {
  ntip <- length(tr$tip.label)
  par  <- integer(ntip + tr$Nnode); len <- numeric(ntip + tr$Nnode)
  par[tr$edge[, 2]] <- tr$edge[, 1]; len[tr$edge[, 2]] <- tr$edge.length
  anc <- lapply(seq_len(ntip), function (t) {
    v <- t; d <- 0; nodes <- t; dist <- 0
    while (par[v] > 0) { d <- d + len[v]; v <- par[v]; nodes <- c(nodes, v); dist <- c(dist, d) }
    list(nodes = nodes, dist = dist)
  })
  m <- matrix(0, ntip, ntip, dimnames = list(tr$tip.label, tr$tip.label))
  for (i in seq_len(ntip)) for (j in seq_len(ntip)) if (i < j) {
    a <- match(anc[[i]]$nodes, anc[[j]]$nodes)
    f <- which(!is.na(a))[1]
    m[i, j] <- m[j, i] <- anc[[i]]$dist[f] + anc[[j]]$dist[a[f]]
  }
  m
}

# A random tree of n tips as a phylo list, without ape: pairs joined at
# random, numbered in the order made (so the root is the last node, not
# Ntip + 1); `rooted = FALSE` ends with a basal trichotomy.
rand_phylo <- function (n, rooted, seed) {
  set.seed(seed)
  on.exit(rm('.Random.seed', envir = globalenv()))
  pool <- seq_len(n); nxt <- n; edge <- NULL
  while (length(pool) > (if (rooted) 2L else 3L)) {
    ij <- sample.int(length(pool), 2L)
    nxt <- nxt + 1L
    edge <- rbind(edge, c(nxt, pool[ij[1]]), c(nxt, pool[ij[2]]))
    pool <- c(pool[-ij], nxt)
  }
  nxt  <- nxt + 1L
  edge <- rbind(edge, cbind(nxt, pool))
  structure(list(
    edge = unname(edge), edge.length = rexp(nrow(edge)),
    Nnode = nxt - n, tip.label = paste0('t', seq_len(n)),
    node.label = paste0('n', seq_len(nxt - n)) ), class = 'phylo')
}

check_rooted <- function (r, tr, info) {
  ntip <- length(tr$tip.label)
  expect_inherits(r, 'phylo', info = info)
  expect_identical(attr(r, 'order'), 'cladewise', info = info)
  expect_identical(r$tip.label, tr$tip.label, info = info)
  expect_identical(typeof(r$edge), 'integer', info = info)
  expect_identical(nrow(r$edge), ntip + r$Nnode - 1L, info = info)
  # The root is Ntip + 1, and the edges are in preorder: each parent is
  # the root or was a child on an earlier row.
  expect_identical(setdiff(r$edge[, 1], r$edge[, 2]), ntip + 1L, info = info)
  expect_true(all(match(r$edge[, 1], c(ntip + 1L, r$edge[, 2])) <= seq_len(nrow(r$edge))), info = info)
  # Internal nodes numbered in order of appearance.
  int <- unique(c(ntip + 1L, r$edge[r$edge[, 2] > ntip, 2]))
  expect_identical(int, seq.int(ntip + 1L, ntip + r$Nnode), info = info)
  # Distances between tips unchanged.
  p0 <- patristic(tr); p1 <- patristic(r)
  expect_equal(p1, p0[rownames(p1), colnames(p1)], tolerance = 1e-12, info = info)
  # The diameter's ends are D / 2 from the root, and no tip is farther.
  D <- max(p0)
  d <- tip_depths(r)
  expect_equal(max(d), D / 2, tolerance = 1e-12, info = info)
  ends <- which(p0 == D, arr.ind = TRUE)[1, ]
  expect_equal(unname(d[ends]), c(D, D) / 2, tolerance = 1e-12, info = info)
}


#________________________________________________________
# scikit-bio's results.
#________________________________________________________
for (key in names(fx$expected)) {
  nm   <- sub('/.*', '', key)
  mode <- sub('.*/', '', key)
  r    <- root_midpoint(read_tree(fx$trees[[nm]]), edge_labels = mode == 'edge')
  e    <- canon(r)
  x    <- fx$expected[[key]]
  expect_identical(e[, -6], x[, -6], info = key)
  ok <- !is.na(x$length)
  expect_identical(is.na(e$length), !ok, info = key)
  expect_true(all(abs(e$length[ok] - x$length[ok]) <= 1e-15 * pmax(abs(x$length[ok]), 1)), info = key)
}


#________________________________________________________
# Invariants on random trees, rooted and unrooted, whose
# root isn't node Ntip + 1.
#________________________________________________________
for (s in 1:6) {
  tr <- rand_phylo(c(5, 12, 30, 2, 3, 40)[s], rooted = s %% 2 == 0, seed = s)
  r  <- root_midpoint(tr)
  check_rooted(r, tr, info = paste('seed', s))
  # Idempotent: rooting again puts the root at the same place.
  expect_equal(tip_depths(root_midpoint(r)), tip_depths(r), tolerance = 1e-12, info = paste('seed', s))
  # Labels: a node's label stays with the node, so each input label is
  # used at most once, and an inserted root is "".
  lab <- r$node.label
  expect_true(all(lab[nzchar(lab)] %in% tr$node.label), info = paste('seed', s))
  expect_false(anyDuplicated(lab[nzchar(lab)]) > 0, info = paste('seed', s))
}

# A 100,000-tip caterpillar: no recursion, linear time.
n  <- 100000L
cat_tree <- structure(list(
  edge = cbind(c(rep(seq.int(n + 1L, 2L * n - 1L), each = 2L)),
               as.vector(rbind(seq_len(n - 1L), c(seq.int(n + 2L, 2L * n - 1L), n)))),
  edge.length = rep(c(1, 0.5), n - 1L),
  Nnode = n - 1L, tip.label = paste0('t', seq_len(n)) ), class = 'phylo')
tm <- system.time(r <- root_midpoint(cat_tree))[['elapsed']]
d <- tip_depths(r)
expect_equal(max(d), (1 + 0.5 * (n - 2) + 1) / 2)
