# (Validation tier. The build tier's tests/full/build/test-prune_tree.r has the rest.)

# prune_tree().
# Fixtures: data-raw/expected/prune_tree.r (ape 5.8.1's keep.tip(), with
# and without root.edge; picante 1.8.4's pd() and mpd(), and phyloseq
# 1.46.0's UniFrac(), on pruned trees).

fx <- readRDS(file.path('..', 'expected', 'prune_tree.rds'))

# The canonical form of a rooted tree, as data-raw/expected/prune_tree.r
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
  len <- if (is.null(tree$edge.length)) rep(NA_real_, N)
         else ifelse(is.na(pe[ord]), NA_real_, tree$edge.length[pe[ord]])
  data.frame(
    row = row[ord], parent = par[ord], min_tip = mt[ord], n_tips = nt[ord],
    n_nodes = nn[ord], length = len, name = lab[ord], stringsAsFactors = FALSE )
}

same_canon <- function (e, x, info) {
  expect_identical(e[, -6], x[, -6], info = info)
  ok <- !is.na(x$length)
  expect_identical(is.na(e$length), !ok, info = info)
  expect_true(all(abs(e$length[ok] - x$length[ok]) <= 1e-14 * pmax(abs(x$length[ok]), 1)), info = info)
}

# A valid tree as read_tree() numbers them: tips 1 .. Ntip, root Ntip + 1,
# edges in preorder, internal nodes numbered in order of appearance; every
# internal node but the root has two or more children.
check_tree <- function (r, info) {
  ntip <- length(r$tip.label)
  expect_inherits(r, 'phylo', info = info)
  expect_identical(attr(r, 'order'), 'cladewise', info = info)
  expect_identical(typeof(r$edge), 'integer', info = info)
  expect_identical(typeof(r$Nnode), 'integer', info = info)
  expect_identical(nrow(r$edge), ntip + r$Nnode - 1L, info = info)
  expect_identical(sort(r$edge[r$edge[, 2] <= ntip, 2]), seq_len(ntip), info = info)
  expect_identical(setdiff(r$edge[, 1], r$edge[, 2]), ntip + 1L, info = info)
  expect_true(all(match(r$edge[, 1], c(ntip + 1L, r$edge[, 2])) <= seq_len(nrow(r$edge))), info = info)
  int <- unique(c(ntip + 1L, r$edge[r$edge[, 2] > ntip, 2]))
  expect_identical(int, seq.int(ntip + 1L, ntip + r$Nnode), info = info)
  kids <- tabulate(r$edge[, 1], ntip + r$Nnode)
  expect_true(all(kids[seq.int(ntip + 2L, length.out = r$Nnode - 1L)] >= 2L), info = info)
  if (!is.null(r$edge.length)) expect_identical(length(r$edge.length), nrow(r$edge), info = info)
  if (!is.null(r$node.label))  expect_identical(length(r$node.label), r$Nnode, info = info)
}

# A tree whose root has one child, as a canonical form without the root:
# the stem's length and the rest.
drop_stem <- function (k) {
  stem <- k$length[2]
  k <- k[-1, ]
  k$row <- k$row - 1L; k$parent <- pmax(k$parent - 1L, 0L); k$length[1] <- NA
  rownames(k) <- NULL
  list(stem = stem, rest = k)
}


#________________________________________________________
# ape's keep.tip(): root = "mrca", and root = "keep"
# against keep.tip(root.edge =).
#________________________________________________________
for (key in names(fx$cases)) {
  cs <- fx$cases[[key]]
  tr <- read_tree(fx$trees[[cs$tree]])

  m <- prune_tree(tr, cs$tips)
  check_tree(m, key)
  expect_identical(m$tip.label, tr$tip.label[tr$tip.label %in% cs$tips], info = key)
  same_canon(canon(m), cs$mrca, key)

  if (is.null(cs$keep)) next
  k <- canon(prune_tree(tr, cs$tips, root = 'keep'))
  if (k$n_nodes[1] == k$n_nodes[2] + 1L) {
    s <- drop_stem(k)
    expect_equal(s$stem, cs$root_edge, tolerance = 1e-14, info = key)
    k <- s$rest
  }
  else expect_identical(cs$root_edge, 0, info = key)
  same_canon(k, cs$keep, key)
}


#________________________________________________________
# Diversity on pruned trees: picante's pd() and mpd(),
# phyloseq's UniFrac(); with root = "keep", the values on
# the whole tree.
#________________________________________________________
plain <- function (x) { x <- unclass(as.matrix(x)); attributes(x) <- attributes(x)[c('dim', 'dimnames')]; x }
alpha <- function (x) { x <- as.vector(unclass(x)); x }

for (nm in names(fx$downstream)) {
  d      <- fx$downstream[[nm]]
  full   <- read_tree(d$tree)
  counts <- d$counts
  tr     <- prune_tree(full, counts)
  expect_identical(sort(tr$tip.label), sort(colnames(counts)), info = nm)

  expect_equal(alpha(faith(counts, tr)), unname(d$pd), tolerance = 1e-12, info = nm)
  expect_equal(alpha(mpd(counts, tr)), unname(d$mpd), tolerance = 1e-12, info = nm)
  expect_equal(alpha(weighted_mpd(counts, tr)), unname(d$wmpd), tolerance = 1e-12, info = nm)
  if (!is.null(d$unweighted)) {
    expect_equal(plain(unweighted_unifrac(counts, tr)), d$unweighted, tolerance = 1e-12, info = nm)
    expect_equal(plain(weighted_unifrac(counts, tr)), d$weighted, tolerance = 1e-12, info = nm)
    expect_equal(plain(normalized_unifrac(counts, tr)), d$normalized, tolerance = 1e-12, info = nm)
  }

  # The root kept: the same as on the whole tree.
  kt <- prune_tree(full, counts, root = 'keep')
  for (f in c('faith', 'hill_phylo', 'shannon_phylo', 'mpd', 'weighted_mntd'))
    expect_equal(alpha(get(f)(counts, kt)), alpha(get(f)(counts, full)), tolerance = 1e-12, info = paste(nm, f))
  for (f in c('unweighted_unifrac', 'weighted_unifrac', 'normalized_unifrac',
              'generalized_unifrac', 'variance_adjusted_unifrac'))
    expect_equal(plain(get(f)(counts, kt)), plain(get(f)(counts, full)), tolerance = 1e-12, info = paste(nm, f))
}


#________________________________________________________
# Every mieco function that takes a tree takes a pruned
# one.
#________________________________________________________
d      <- fx$downstream$rand60_clade
full   <- read_tree(d$tree)
counts <- d$counts
for (root in c('mrca', 'keep')) {
  tr <- prune_tree(full, counts, root = root)
  for (f in c('faith', 'hill_phylo', 'shannon_phylo', 'bwpd'))
    expect_true(all(is.finite(alpha(get(f)(counts, tr)))), info = paste(root, f))
  for (f in c('unweighted_unifrac', 'weighted_unifrac', 'normalized_unifrac', 'generalized_unifrac',
              'variance_adjusted_unifrac'))
    expect_true(all(is.finite(get(f)(counts, tr))), info = paste(root, f))
  # Distances between tips don't depend on the root.
  for (f in c('mpd', 'mntd', 'weighted_mpd', 'weighted_mntd'))
    expect_equal(alpha(get(f)(counts, tr)), alpha(get(f)(counts, full)), tolerance = 1e-12, info = paste(root, f))
  for (f in c('weighted_unifrac', 'beta_mpd', 'beta_mntd', 'weighted_beta_mpd', 'weighted_beta_mntd'))
    expect_equal(plain(get(f)(counts, tr)), plain(get(f)(counts, full)), tolerance = 1e-12, info = paste(root, f))
  expect_equal(plain(dpcoa(counts, tr)), plain(dpcoa(counts, full)), tolerance = 1e-10, info = root)
  expect_true(all(is.finite(suppressMessages(philr(counts, tr)))), info = root)
  expect_true(all(is.finite(suppressMessages(philr_distance(counts, tr)))), info = root)
  expect_true(all(is.finite(rpca_phylo(counts, tr))), info = root)
  expect_inherits(root_midpoint(tr), 'phylo', info = root)
  expect_inherits(mpd_ses(counts, tr, n_draws = 9L), 'mieco', info = root)
  expect_inherits(beta_nti(counts, tr, n_draws = 9L), 'dist', info = root)
  grDevices::pdf(NULL)
  expect_silent(plot_tree(tr))
  expect_silent(suppressMessages(coda_dendrogram(counts, tree = tr)))
  grDevices::dev.off()
}


#________________________________________________________
# Edge cases.
#________________________________________________________
tr <- read_tree('((A:1,B:1)ab:1,(C:2,(D:1,E:3)de:1)cde:5)root;')

# Count tables of every kind: their feature names, all of them.
cnt <- matrix(c(0, 1, 2, 3), 2, dimnames = list(c('S1', 'S2'), c('D', 'A')))
ref <- prune_tree(tr, c('A', 'D'))
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(prune_tree(tr, Matrix::Matrix(cnt, sparse = TRUE)), ref)


#________________________________________________________
# Large trees, in linear time.
#________________________________________________________
big_tree <- function (n, seed) {
  set.seed(seed)
  on.exit(rm('.Random.seed', envir = globalenv()))
  pool <- seq_len(n); nxt <- n; par <- integer(0); ch <- integer(0)
  while (length(pool) > 2L) {
    pool <- sample(pool)
    m <- length(pool) %/% 2L
    new <- nxt + seq_len(m); nxt <- nxt + m
    par <- c(par, new, new); ch <- c(ch, pool[seq_len(m)], pool[m + seq_len(m)])
    pool <- c(new, pool[-seq_len(2L * m)])
  }
  nxt <- nxt + 1L
  structure(list(
    edge = cbind(c(par, nxt, nxt), c(ch, pool), deparse.level = 0),
    edge.length = rexp(length(ch) + 2L), Nnode = nxt - n,
    tip.label = paste0('t', seq_len(n)) ), class = 'phylo')
}
bt   <- big_tree(1e5, 1)
tips <- bt$tip.label[seq(1, 1e5, by = 3)]
secs <- system.time(r <- prune_tree(bt, tips))[['elapsed']]
expect_true(secs < 5, info = paste(secs, 'seconds'))
expect_identical(length(r$tip.label), length(tips))
expect_identical(r$tip.label, tips)
check_tree(r, 'big')
# Tip-to-root depths: kept with "keep", shortened by the same amount with
# "mrca".
depth <- function (t) {
  N   <- length(t$tip.label) + t$Nnode
  par <- integer(N); len <- numeric(N)
  par[t$edge[, 2]] <- t$edge[, 1]; len[t$edge[, 2]] <- t$edge.length
  v <- seq_along(t$tip.label); d <- numeric(length(v))
  while (any(v > 0L)) { up <- v > 0L; d[up] <- d[up] + len[v[up]]; v[up] <- par[v[up]] }
  d
}
d0 <- depth(bt)[seq(1, 1e5, by = 3)]
d1 <- depth(prune_tree(bt, tips, root = 'keep'))
expect_equal(d1, d0, tolerance = 1e-12)
d2 <- depth(prune_tree(bt, bt$tip.label[1:50]))
expect_true(all(d2 <= depth(bt)[1:50] + 1e-12))

# A caterpillar 1e5 deep.
n  <- 1e5
ce <- rbind(cbind(n + seq_len(n - 1), seq_len(n - 1)), cbind(n + seq_len(n - 2), n + 1 + seq_len(n - 2)), c(2 * n - 1, n))
ct <- structure(list(edge = ce, edge.length = rep(1, nrow(ce)), Nnode = n - 1, tip.label = paste0('c', 1:n)), class = 'phylo')
secs <- system.time(r <- prune_tree(ct, c('c10', 'c99999', 'c50000')))[['elapsed']]
expect_true(secs < 5, info = paste(secs, 'seconds'))
expect_identical(r$tip.label, c('c10', 'c50000', 'c99999'))
expect_identical(r$edge.length, c(1, 49990, 1, 50000))
r <- prune_tree(ct, c('c10', 'c99999', 'c50000'), root = 'keep')
expect_identical(r$edge.length, c(9, 1, 49990, 1, 50000))
