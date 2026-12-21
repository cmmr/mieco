# (Build tier. The validation tier's tests/full/validation/test-root_midpoint.r has the rest.)

# root_midpoint(), and the warning that root-dependent functions give for a
# tree that looks unrooted (warn_unrooted()).
# Fixtures: data-raw/expected/root_midpoint.r (scikit-bio 0.7.4's
# TreeNode.root_at_midpoint(); phangorn's midpoint() for root positions).

fx <- readRDS(file.path('..', 'expected', 'root_midpoint.rds'))

# Each tip's distance from the root (edges in preorder).
tip_depths <- function (tr) {
  d <- numeric(length(tr$tip.label) + tr$Nnode)
  for (i in seq_len(nrow(tr$edge)))
    d[tr$edge[i, 2]] <- d[tr$edge[i, 1]] + tr$edge.length[i]
  setNames(d[seq_along(tr$tip.label)], tr$tip.label)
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

# The docstring example: ((d:3,e:4)f:2,((a:1,b:1)c:2,g:1)h:3);
r <- root_midpoint(read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;'))
expect_identical(r$edge, matrix(c(6L,7L,7L,6L,8L,9L,9L,8L, 7L,3L,4L,8L,9L,1L,2L,5L), 8L))
expect_identical(r$edge.length, c(2, 3, 4, 3, 2, 1, 1, 1))
expect_identical(r$node.label, c('', 'f', 'h', 'c'))
expect_identical(r$Nnode, 4L)
expect_null(r$root.edge)

# With edge labels the labels move with their branches: h's branch to f,
# whose label is now on the branch above h.
r <- root_midpoint(read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;'), edge_labels = TRUE)
expect_identical(r$node.label, c('', 'f', 'f', 'c'))


#________________________________________________________
# Where phangorn puts the root (output only; no ties).
#________________________________________________________
for (nm in names(fx$phangorn)) {
  p <- fx$phangorn[[nm]]
  d <- tip_depths(root_midpoint(read_tree(fx$trees[[nm]])))
  expect_true(max(abs(d[names(p$depth)] - p$depth)) < 1e-12, info = nm)
}

# A tree without node labels gives none.
tr <- rand_phylo(9, rooted = FALSE, seed = 11)
tr$node.label <- NULL
expect_null(root_midpoint(tr)$node.label)
expect_null(root_midpoint(tr, edge_labels = TRUE)$node.label)

# Double edge numbers and integer lengths are accepted; root.edge dropped.
tr <- read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;')
tr2 <- tr
storage.mode(tr2$edge) <- 'double'
tr2$edge.length <- as.integer(tr2$edge.length)
tr2$root.edge <- 7
expect_identical(root_midpoint(tr2), root_midpoint(tr))


#________________________________________________________
# Edge cases.
#________________________________________________________

# Two tips: the root halfway, with both tips (two branches of D / 2).
r <- root_midpoint(read_tree('(a:1,b:3);'))
expect_identical(r$edge, matrix(c(3L, 3L, 2L, 1L), 2L))
expect_identical(r$edge.length, c(2, 2))
r <- root_midpoint(read_tree('(a:2,b:2);'))  # already at the midpoint
expect_identical(r$edge, matrix(c(3L, 3L, 1L, 2L), 2L))
expect_identical(r$edge.length, c(2, 2))
r <- root_midpoint(read_tree('((a:1)x:1,b:2);'))  # unrooted, then two tips
expect_identical(r$Nnode, 1L)
expect_equal(sort(r$edge.length), c(2, 2))

# Three tips, a star.
r <- root_midpoint(read_tree('(a:1,b:2,c:3);'))
expect_equal(tip_depths(r), c(a = 1.5, b = 2.5, c = 2.5))

# A root with one child: dropped with its branch.
r <- root_midpoint(read_tree('(((a:1,b:3)x:1,(e:2,f:1)y:2)c:1)o;'))
expect_identical(r$Nnode, 3L)
expect_equal(tip_depths(r), c(a = 2, b = 4, e = 4, f = 3))

# Case 1 with a three-child root: no unrooted warning from faith().
r <- root_midpoint(read_tree('((a:2,b:1)x:1,c:1,d:1)r;'))
expect_identical(sum(r$edge[, 1] == 5L), 3L)
cnt <- matrix(1:8, 2, dimnames = list(c('s1', 's2'), c('a', 'b', 'c', 'd')))
expect_silent(faith(cnt, tree = r))

# A 100,000-tip caterpillar: no recursion, linear time.
n  <- 100000L
cat_tree <- structure(list(
  edge = cbind(c(rep(seq.int(n + 1L, 2L * n - 1L), each = 2L)),
               as.vector(rbind(seq_len(n - 1L), c(seq.int(n + 2L, 2L * n - 1L), n)))),
  edge.length = rep(c(1, 0.5), n - 1L),
  Nnode = n - 1L, tip.label = paste0('t', seq_len(n)) ), class = 'phylo')
tm <- system.time(r <- root_midpoint(cat_tree))[['elapsed']]
expect_true(r$Nnode %in% c(n - 2L, n - 1L))
expect_identical(nrow(r$edge), n + r$Nnode - 1L)
expect_true(tm < 10)


#________________________________________________________
# Downstream: faith() and UniFrac on the rooted tree equal
# scikit-bio's on its rooted tree; root-invariant metrics
# don't change.
#________________________________________________________
tr  <- read_tree(fx$trees[['rand50']])
rt  <- root_midpoint(tr)
ds  <- fx$downstream
cnt <- fx$counts

f <- faith(cnt, tree = rt)
fr <- ds[ds$metric == 'faith_pd', ]
expect_equal(unname(f[fr$sample1]), fr$value, tolerance = 1e-14)

for (m in c('unweighted_unifrac', 'weighted_unifrac')) {
  d  <- as.matrix(get(m)(cnt, tree = rt))
  dm <- ds[ds$metric == m, ]
  expect_equal(d[cbind(dm$sample1, dm$sample2)], dm$value, tolerance = 1e-14, info = m)
}

expect_equal(as.vector(suppressWarnings(weighted_unifrac(cnt, tree = tr))),
             as.vector(weighted_unifrac(cnt, tree = rt)), tolerance = 1e-12)
expect_equal(mpd(cnt, tree = tr), mpd(cnt, tree = rt), tolerance = 1e-12)
expect_equal(as.vector(dpcoa(cnt, tree = tr, n_axes = 2)),
             as.vector(dpcoa(cnt, tree = rt, n_axes = 2)), tolerance = 1e-8)


#________________________________________________________
# The unrooted-tree warning.
#________________________________________________________
msg <- 'looks unrooted'
expect_warning(faith(cnt, tree = tr), msg)
expect_warning(unweighted_unifrac(cnt, tree = tr), msg)
expect_warning(normalized_unifrac(cnt, tree = tr), msg)
expect_warning(generalized_unifrac(cnt, tree = tr), msg)
expect_warning(variance_adjusted_unifrac(cnt, tree = tr), msg)
expect_warning(alpha_div(cnt, 'faith', tree = tr), msg)
expect_warning(beta_div(cnt, 'unweighted_unifrac', tree = tr), msg)
expect_silent(weighted_unifrac(cnt, tree = tr))
expect_silent(mpd(cnt, tree = tr))
expect_silent(faith(cnt, tree = rt))
expect_silent(unweighted_unifrac(cnt, tree = rt))
expect_silent(faith(mieco::ex_counts, tree = mieco::ex_tree))

# One warning per call, even when rarefied many times.
w <- character(0)
withCallingHandlers(
  alpha_div_rarefied(cnt, 'faith', tree = tr, depth = 5, times = 3),
  warning = function (x) { w <<- c(w, conditionMessage(x)); invokeRestart('muffleWarning') })
expect_identical(sum(grepl(msg, w)), 1L)

w <- character(0)
withCallingHandlers(
  rpca_phylo(cnt, tree = tr, min_sample_count = 0, min_feature_count = 0),
  warning = function (x) { w <<- c(w, conditionMessage(x)); invokeRestart('muffleWarning') })
expect_true(any(grepl(msg, w)))

w <- character(0)
withCallingHandlers(
  philr(cnt, tree = tr, pseudocount = 1),
  warning = function (x) { w <<- c(w, conditionMessage(x)); invokeRestart('muffleWarning') })
expect_true(any(grepl(msg, w)))
expect_silent(philr(cnt, tree = rt, pseudocount = 1))

# The midpoint test: a root with three children at the midpoint is
# rooted; a slightly shifted one isn't; no lengths, no check.
expect_silent(warn_unrooted(read_tree('(a:1,b:1,c:1);')))
expect_warning(warn_unrooted(read_tree('(a:1,b:1.001,c:1);')), msg)
expect_silent(warn_unrooted(read_tree('((a:1,b:2):1,c:1);')))
expect_silent(warn_unrooted(structure(list(edge = cbind(c(4L, 4L, 4L), 1:3), Nnode = 1L,
  tip.label = c('a', 'b', 'c')), class = 'phylo')))
expect_identical(.Call(C_root_balance, cbind(c(3L, 3L), 1:2), c(1, 2), 2L), c(2, 2, 1))


#________________________________________________________
# Errors.
#________________________________________________________
good <- read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;')
bad  <- function (f) { tr <- good; f(tr) }

expect_error(root_midpoint(good, edge_labels = NA), '`edge_labels` must be TRUE or FALSE')
expect_error(root_midpoint(good, edge_labels = 'yes'), '`edge_labels` must be TRUE or FALSE')
expect_error(root_midpoint(unclass(good)), 'must be a phylo object')
expect_error(root_midpoint(bad(function (t) { t$edge <- t$edge[, 1]; t })), 'two columns')
expect_error(root_midpoint(bad(function (t) { t$edge[1, 1] <- NA; t })), 'two columns')
expect_error(root_midpoint(read_tree('(a:1);')), 'at least two tips')
expect_error(root_midpoint(bad(function (t) { t$Nnode <- NULL; t })), '`Nnode`')
expect_error(root_midpoint(bad(function (t) { t$edge[1, 1] <- 99L; t })), 'outside 1 to Ntip')
expect_error(root_midpoint(bad(function (t) { t$edge[1, 2] <- 1.5; t })), 'outside 1 to Ntip')
expect_error(root_midpoint(bad(function (t) { t$edge[2, 2] <- t$edge[3, 2]; t })), 'more than one parent')
expect_error(root_midpoint(bad(function (t) { t$edge <- t$edge[-2, ]; t$edge.length <- t$edge.length[-2]; t })), 'one root; it has 2')
expect_error(root_midpoint(bad(function (t) { t$edge <- rbind(t$edge, c(7L, 6L)); t$edge.length <- c(t$edge.length, 1); t })), 'one root; it has 0')
expect_error(root_midpoint(bad(function (t) { t$edge[t$edge[, 1] == 7L, 1] <- 1L; t })), 'a tip')
expect_error(root_midpoint(bad(function (t) { t$Nnode <- 4L; t$edge[t$edge == 9L] <- 8L; t })), 'outside 1 to Ntip|without children|more than one parent|one root')
expect_error(root_midpoint(read_tree('((a,b),c);')), 'needs branch lengths')
expect_error(root_midpoint(bad(function (t) { t$edge.length <- t$edge.length[-1]; t })), 'one branch length per row')
expect_error(root_midpoint(bad(function (t) { t$edge.length[2] <- NA; t })), '1 missing or infinite')
expect_error(root_midpoint(bad(function (t) { t$edge.length[2:3] <- Inf; t })), '2 missing or infinite')
expect_error(root_midpoint(bad(function (t) { t$node.label <- 'x'; t })), 'one node label per internal node')
expect_error(root_midpoint(read_tree('((a:0,b:0):0,c:0);')), 'needs branch lengths')
expect_error(root_midpoint(bad(function (t) { t$edge.length[] <- 0; t })), 'positive tip-to-tip distance')

# A tip with no parent; an internal node without children.
t1 <- structure(list(edge = cbind(c(4L, 4L, 5L), c(2L, 5L, 3L)), edge.length = c(1, 1, 1),
  Nnode = 2L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t1), 'one root; it has 2|tip with no parent')
t2 <- structure(list(edge = cbind(c(1L, 4L, 4L), c(3L, 1L, 2L)), edge.length = c(1, 1, 1),
  Nnode = 1L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t2), 'a tip')
t3 <- structure(list(edge = cbind(c(4L, 4L, 4L, 4L), c(1L, 2L, 3L, 5L)), edge.length = c(1, 1, 1, 1),
  Nnode = 2L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t3), 'internal node without children')
# The root a tip: tip 1 has no parent, and nodes 4, 5 form a cycle.
t4 <- structure(list(edge = cbind(c(4L, 4L, 5L, 5L), c(2L, 5L, 3L, 4L)), edge.length = c(1, 1, 1, 1),
  Nnode = 2L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t4), 'tip with no parent')
# A cycle not reachable from the root.
t5 <- structure(list(
  edge = cbind(c(6L, 6L, 7L, 7L, 8L, 8L), c(1L, 2L, 3L, 8L, 4L, 7L)), edge.length = rep(1, 6),
  Nnode = 3L, tip.label = c('a', 'b', 'c', 'd', 'e')), class = 'phylo')
expect_error(root_midpoint(t5), 'one root|cycle')
t6 <- structure(list(
  edge = cbind(c(6L, 6L, 6L, 7L, 7L, 8L, 8L), c(1L, 2L, 5L, 3L, 8L, 4L, 7L)), edge.length = rep(1, 7),
  Nnode = 3L, tip.label = c('a', 'b', 'c', 'd', 'e')), class = 'phylo')
expect_error(root_midpoint(t6), 'cycle')
