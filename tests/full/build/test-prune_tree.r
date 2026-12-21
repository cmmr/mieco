# (Build tier. The validation tier's tests/full/validation/test-prune_tree.r has the rest.)

# prune_tree().
# Fixtures: data-raw/expected/prune_tree.r (ape 5.8.1's keep.tip(), with
# and without root.edge; picante 1.8.4's pd() and mpd(), and phyloseq
# 1.46.0's UniFrac(), on pruned trees).

fx <- readRDS(file.path('..', 'expected', 'prune_tree.rds'))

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


#________________________________________________________
# Diversity on pruned trees: picante's pd() and mpd(),
# phyloseq's UniFrac(); with root = "keep", the values on
# the whole tree.
#________________________________________________________
plain <- function (x) { x <- unclass(as.matrix(x)); attributes(x) <- attributes(x)[c('dim', 'dimnames')]; x }
alpha <- function (x) { x <- as.vector(unclass(x)); x }

# The introduction's example, by hand.
tree   <- read_tree('((A:1,B:1):1,C:5);')
counts <- matrix(c(1, 0, 0, 1), 2, dimnames = list(c('S1', 'S2'), c('A', 'B')))
expect_equal(alpha(faith(counts, tree)), c(2, 2))
expect_equal(alpha(faith(counts, prune_tree(tree, counts))), c(1, 1))
expect_equal(alpha(faith(counts, prune_tree(tree, counts, root = 'keep'))), c(2, 2))
expect_equal(as.vector(unweighted_unifrac(counts, tree)), 2 / 3)
expect_equal(as.vector(unweighted_unifrac(counts, prune_tree(tree, counts))), 1)
expect_equal(as.vector(unweighted_unifrac(counts, prune_tree(tree, counts, root = 'keep'))), 2 / 3)
k <- prune_tree(tree, counts, root = 'keep')
expect_identical(k$edge, matrix(c(3L, 4L, 4L, 4L, 1L, 2L), 3L))
expect_identical(k$edge.length, c(1, 1, 1))


#________________________________________________________
# Every mieco function that takes a tree takes a pruned
# one.
#________________________________________________________
d      <- fx$downstream$rand60_clade
full   <- read_tree(d$tree)
counts <- d$counts
# rpca_phylo() and the root-dependent metrics agree with the whole tree only
# with the root kept.
expect_equal(plain(rpca_phylo(counts, prune_tree(full, counts, root = 'keep'))),
             plain(rpca_phylo(counts, full)), tolerance = 1e-10)


#________________________________________________________
# Edge cases.
#________________________________________________________
tr <- read_tree('((A:1,B:1)ab:1,(C:2,(D:1,E:3)de:1)cde:5)root;')

# Every tip: the tree itself (read_tree() numbers trees the same way).
for (nwk in c(fx$trees[c('doc', 'ex_tree', 'unrooted', 'polytomy', 'no_lengths', 'rand60', 'rand300_poly')])) {
  t0 <- read_tree(nwk)
  expect_identical(prune_tree(t0, t0$tip.label), t0, info = nwk)
  expect_identical(prune_tree(t0, rev(t0$tip.label), root = 'keep'), t0, info = nwk)
}
expect_identical(prune_tree(mieco::ex_tree, mieco::ex_counts), mieco::ex_tree)

# One tip: with "keep", the root and the tip's depth; with "mrca", ape's
# choice, the tip's parent and its own branch.
r <- prune_tree(tr, 'D')
check_tree(r, 'one tip')
expect_identical(r$edge, matrix(c(2L, 1L), 1L))
expect_identical(r$edge.length, 1)
expect_identical(r$node.label, 'de')
expect_identical(r$tip.label, 'D')
r <- prune_tree(tr, 'D', root = 'keep')
expect_identical(r$edge.length, 7)
expect_identical(r$node.label, 'root')

# Two tips: the MRCA, and its stem.
r <- prune_tree(tr, c('E', 'D'))
expect_identical(r$tip.label, c('D', 'E'))
expect_identical(r$edge.length, c(1, 3))
expect_identical(r$node.label, 'de')
r <- prune_tree(tr, c('E', 'D'), root = 'keep')
expect_identical(r$edge, matrix(c(3L, 4L, 4L, 4L, 1L, 2L), 3L))
expect_identical(r$edge.length, c(6, 1, 3))
expect_identical(r$node.label, c('root', 'de'))
r <- prune_tree(tr, c('A', 'D'))
expect_identical(r$edge.length, c(2, 7))
expect_identical(r$node.label, 'root')
expect_identical(prune_tree(tr, c('A', 'D'), root = 'keep'), r)

# Repeated labels in `tips` count once; a factor is fine.
expect_identical(prune_tree(tr, c('A', 'D', 'A', 'D')), prune_tree(tr, c('A', 'D')))
expect_identical(prune_tree(tr, factor(c('D', 'A'))), prune_tree(tr, c('A', 'D')))

# Multifurcations are kept, never resolved.
pt <- read_tree(fx$trees[['polytomy']])
r  <- prune_tree(pt, c('a', 'b', 'c', 'e', 'f', 'g'))
expect_identical(tabulate(r$edge[, 1])[-seq_len(6)], c(2L, 3L, 3L))
expect_identical(r$node.label, c('r', 'x', 'y'))
r  <- prune_tree(pt, c('a', 'b', 'd'))
expect_identical(r$edge.length, c(1, 2, 1))
expect_identical(r$node.label, 'x')

# An unrooted tree: the basal trichotomy stays when the tips are below all
# three of its children, and is left with two (no warning then) otherwise.
ut <- read_tree(fx$trees[['unrooted']])
expect_identical(sum(prune_tree(ut, c('a', 'c', 'e'))$edge[, 1] == 4L), 3L)
r <- prune_tree(ut, c('a', 'b', 'c'))
expect_identical(r$edge, matrix(c(4L, 5L, 5L, 4L, 5L, 1L, 2L, 3L), 4L))
expect_identical(r$node.label, c('r', 'x'))
cnt <- matrix(1, 1, 3, dimnames = list('s', c('a', 'b', 'c')))
expect_warning(faith(cnt, ut), 'unrooted')
expect_silent(faith(cnt, r))

# No branch lengths; zero lengths.
r <- prune_tree(read_tree(fx$trees[['no_lengths']]), c('c', 'd', 'e'))
expect_null(r$edge.length)
expect_identical(r$edge, matrix(c(4L, 4L, 5L, 5L, 1L, 5L, 2L, 3L), 4L))
expect_identical(r$node.label, c('z', 'y'))
r <- prune_tree(read_tree(fx$trees[['zero_len']]), c('a', 'b', 'd'), root = 'keep')
expect_identical(r$edge.length, c(0, 0, 1, 2))

# Nodes with one child are merged, with the lower node's label; a root with
# one child is kept only with root = "keep".
oc <- read_tree(fx$trees[['one_child']])
r  <- prune_tree(oc, oc$tip.label)
expect_identical(r$node.label, c('r', 'x'))
expect_identical(r$edge.length, c(1, 1, 3, 3, 2))
oc <- read_tree(fx$trees[['one_child_root']])
expect_identical(prune_tree(oc, oc$tip.label)$node.label, c('c', 'x', 'y'))
r <- prune_tree(oc, oc$tip.label, root = 'keep')
expect_identical(r, oc)
r <- prune_tree(oc, c('a', 'b'), root = 'keep')
expect_identical(r$edge.length, c(2, 1, 3))
expect_identical(r$node.label, c('o', 'x'))

# Count tables of every kind: their feature names, all of them.
cnt <- matrix(c(0, 1, 2, 3), 2, dimnames = list(c('S1', 'S2'), c('D', 'A')))
ref <- prune_tree(tr, c('A', 'D'))
expect_identical(prune_tree(tr, cnt), ref)
expect_identical(prune_tree(tr, t(cnt), margin = 2), ref)
expect_identical(prune_tree(tr, as.data.frame(cnt)), ref)
expect_error(prune_tree(tr, c(D = 0, A = 5)), 'tip labels', class = 'mieco_input_error')
if (requireNamespace('slam', quietly = TRUE))
  expect_identical(prune_tree(tr, slam::as.simple_triplet_matrix(cnt)), ref)
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(prune_tree(tr, structure(list(counts = Matrix::Matrix(t(cnt), sparse = TRUE)), class = 'rbiom')), ref)

# Errors.
expect_error(prune_tree(tr, character(0)), 'at least one tip', class = 'mieco_input_error')
expect_error(prune_tree(tr, c('A', 'Z', 'Y')), "2 of `tips` are not in `tree`: 'Z', 'Y'", class = 'mieco_input_error')
expect_error(prune_tree(tr, 'Z'), "1 of `tips` is not in `tree`", class = 'mieco_input_error')
expect_error(prune_tree(tr, c('A', NA)), 'missing', class = 'mieco_input_error')
expect_error(prune_tree(tr, 1:3), 'tip labels', class = 'mieco_input_error')
expect_error(prune_tree(tr, NULL), 'tip labels', class = 'mieco_input_error')
expect_error(prune_tree(tr, list(a = 1)), '`tips`', class = 'mieco_input_error')
expect_error(prune_tree(tr, matrix(1, 2, 2)), 'without feature names', class = 'mieco_input_error')
expect_error(prune_tree(tr, cnt, margin = 3), '`margin`', class = 'mieco_input_error')
expect_error(prune_tree(tr, 'A', root = 'midpoint'), '`root` must be', class = 'mieco_input_error')
expect_error(prune_tree(tr, 'A', root = TRUE), '`root` must be', class = 'mieco_input_error')
expect_error(prune_tree('((A,B),C);', 'A'), 'phylo object', class = 'mieco_input_error')
dt <- read_tree('((A:1,B:1):1,(A:2,C:1):1);')
expect_error(prune_tree(dt, c('A', 'B')), "duplicated tip labels: 'A'", class = 'mieco_input_error')
expect_identical(prune_tree(dt, c('B', 'C'))$tip.label, c('B', 'C'))
# Nodes 5 and 6 form a cycle, apart from the root: tree_check() can't see it.
bad <- structure(list(
  edge = rbind(c(4L, 1L), c(4L, 2L), c(5L, 6L), c(6L, 5L), c(5L, 3L)),
  Nnode = 3L, tip.label = c('a', 'b', 'c') ), class = 'phylo')
expect_error(prune_tree(bad, 'a'), 'descends from the root')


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

# A caterpillar 1e5 deep.
n  <- 1e5
ce <- rbind(cbind(n + seq_len(n - 1), seq_len(n - 1)), cbind(n + seq_len(n - 2), n + 1 + seq_len(n - 2)), c(2 * n - 1, n))
ct <- structure(list(edge = ce, edge.length = rep(1, nrow(ce)), Nnode = n - 1, tip.label = paste0('c', 1:n)), class = 'phylo')
r <- prune_tree(ct, c('c10', 'c99999', 'c50000'), root = 'keep')
expect_identical(r$edge.length, c(9, 1, 49990, 1, 50000))
