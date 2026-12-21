# (Build tier. The validation tier's tests/full/validation/test-phylo_hill.r has the rest.)

# The alpha metrics' values as plain named vectors (their class and
# attributes are tested in test-alpha_values.r).
plain_alpha_metrics()

# hill_phylo(), shannon_phylo(), bwpd(), and Rao's Q as aliases of
# weighted_mpd().
# Fixtures: data-raw/expected/phylo_hill.r (scikit-bio 0.7.4's phydiv() and
# faith_pd(); entropart 1.6-16, iNEXT.3D 1.0.12, hilldiv 1.5.1, picante
# 1.8.4 and ade4 1.7-24, run as black boxes).

fx    <- readRDS(file.path('..', 'expected', 'phylo_hill.rds'))
trees <- lapply(fx$trees, read_tree)
sk    <- fx$skbio
cts   <- fx$counts
ex    <- mieco::ex_counts

table_for <- function (name) if (name == 'ex_tree') ex else cts

# Edges x tips: which tips are below each edge.
below <- function (tr) {
  ntip <- length(tr$tip.label)
  M    <- matrix(0, nrow(tr$edge), ntip, dimnames = list(NULL, tr$tip.label))
  for (j in seq_len(ntip)) {
    v <- j
    repeat {
      e <- which(tr$edge[, 2] == v)
      if (!length(e)) break
      M[e, j] <- 1
      v <- tr$edge[e, 1]
    }
  }
  M
}

# Each tip's distance from the root.
tip_depths <- function (tr) {
  M <- below(tr)
  setNames(drop(crossprod(M, tr$edge.length)), tr$tip.label)
}

# A random tree of n tips t1 .. tn (rooted: two children at the root).
rand_newick <- function (n) {
  nodes <- paste0('t', seq_len(n))
  while (length(nodes) > 2L) {
    ij    <- sample.int(length(nodes), 2L)
    nodes <- c(nodes[-ij], sprintf('(%s:%.6f,%s:%.6f)',
      nodes[ij[1]], rexp(1), nodes[ij[2]], rexp(1)))
  }
  sprintf('(%s:%.6f,%s:%.6f);', nodes[1], rexp(1), nodes[2], rexp(1))
}


# ---- scikit-bio: bwpd() and faith() ---------------------------------------

for (name in names(trees)) {
  x <- table_for(name)
  for (w in c('0', '0.25', '0.5', '1')) {
    s <- sk[sk$tree == name & sk$metric == paste0('bwpd_', w), ]
    v <- suppressWarnings(bwpd(x, trees[[name]], theta = as.numeric(w)))
    expect_equal(unname(v[s$sample]), s$value, tolerance = 1e-14, info = paste(name, w))
  }
  if (name != 'unrooted') {
    for (m in c('faith_pd', 'rooted_pd')) {
      s <- sk[sk$tree == name & sk$metric == m, ]
      expect_equal(unname(faith(x, trees[[name]])[s$sample]), s$value, tolerance = 1e-14, info = paste(name, m))
    }
  }
}

# A star tree with branches of length L: L * hill(), L * shannon().
local({
  star <- read_tree('(OTU1:0.7,OTU2:0.7,OTU3:0.7,OTU4:0.7,OTU5:0.7);')
  x    <- nz_counts
  for (q in c(0, 0.5, 1, 2, 3, Inf))
    expect_equal(suppressWarnings(hill_phylo(x, star, q = q)), 0.7 * hill(x, q = q), tolerance = 1e-14, info = q)
  expect_equal(suppressWarnings(shannon_phylo(x, star)), 0.7 * shannon(x), tolerance = 1e-14)
})

# bwpd(theta = 0) is the unrooted PD: Faith's PD less the root path.
local({
  tr <- trees$nonultra
  M  <- below(tr)[, colnames(cts)]
  rp <- apply(cts, 1, function (v) { n <- drop(M %*% (v > 0)); sum(tr$edge.length[n == sum(v > 0)]) })
  expect_equal(bwpd(cts, tr, theta = 0), faith(cts, tr) - rp, tolerance = 1e-13)
})

# bwpd() doesn't depend on the root; hill_phylo() and shannon_phylo() do.
local({
  a <- bwpd(cts, trees$nonultra)
  expect_equal(suppressWarnings(bwpd(cts, trees$unrooted)), a, tolerance = 1e-13)
  expect_equal(bwpd(cts, root_midpoint(trees$nonultra)), a, tolerance = 1e-13)
  expect_equal(bwpd(cts, root_midpoint(trees$unrooted)), a, tolerance = 1e-13)
  rr <- root_midpoint(trees$unrooted)
  expect_false(isTRUE(all.equal(hill_phylo(cts, rr), hill_phylo(cts, trees$nonultra))))
  expect_false(isTRUE(all.equal(shannon_phylo(cts, rr), shannon_phylo(cts, trees$nonultra))))
})

# Root warnings: as faith(), not bwpd().
expect_warning(hill_phylo(cts, trees$unrooted), 'root')
expect_warning(shannon_phylo(cts, trees$unrooted), 'root')
expect_silent(bwpd(cts, trees$unrooted))


# ---- Through the wrappers -------------------------------------------------

local({
  tr <- trees$nonultra
  expect_identical(alpha_div(cts, 'hill_phylo', tree = tr, q = 1), hill_phylo(cts, tr, q = 1))
  expect_identical(alpha_div(cts, 'qPD', tree = tr), hill_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'Phylogenetic Hill', tree = tr, q = 0), faith(cts, tr))
  expect_identical(match_metric('c', div = 'alpha')$id, 'chao1')
  expect_identical(alpha_div(cts, 'shannon_phylo', tree = tr), shannon_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'AllenH', tree = tr), shannon_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'Phylogenetic Entropy', tree = tr), shannon_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'bwpd', tree = tr, theta = 0.25), bwpd(cts, tr, theta = 0.25))
  expect_identical(alpha_div(cts, 'bwpd', tree = tr), bwpd(cts, tr, theta = 0.5))
  expect_identical(alpha_div(cts, 'Balance-Weighted', tree = tr), bwpd(cts, tr))

  # Exact names still win; the prefixes 'shan' and 'hil' are ambiguous.
  expect_identical(match_metric('shannon')$id, 'shannon')
  expect_identical(match_metric('hill')$id, 'hill')
  expect_error(match_metric('shan', div = 'alpha'), 'multiple')
  expect_error(match_metric('hil', div = 'alpha'), 'multiple')

  m <- match_metric('bwpd')
  expect_true(m$phylo && m$weighted && !m$int_only && m$div == 'alpha')
  expect_identical(m$name, 'Balance-Weighted Phylogenetic Diversity (BWPD)')

  r1 <- alpha_div_rarefied(cts, 'bwpd', depth = 15, times = 3, tree = tr, theta = 0)
  r2 <- alpha_div_rarefied(cts, 'bwpd', depth = 15, times = 3, tree = tr, theta = 1)
  expect_true(is.numeric(r1) && all(r1 >= 0, na.rm = TRUE) && !identical(r1, r2))
  expect_error(alpha_div_rarefied(cts, 'bwpd', depth = 15, tree = tr, theta = 2), 'theta')

  rc <- rarefaction_curve(cts, c('hill_phylo', 'bwpd'), depths = c(5, 15), times = 2, tree = tr, q = 1, theta = 0.25)
  expect_true(is_mieco(rc, 'rarefaction_curve') && setequal(unique(rc$metric), c('hill_phylo', 'bwpd')))
  expect_error(rarefaction_curve(cts, 'bwpd', tree = tr, theta = -1), 'theta')
})


# ---- Edge cases -----------------------------------------------------------

local({
  tr <- trees$nonultra
  h  <- tip_depths(tr)
  x  <- cts[1:3, ]
  x[1, ] <- 0                      # empty
  x[2, ] <- 0; x[2, 't6'] <- 3     # one taxon
  for (f in list(hill_phylo, shannon_phylo, bwpd)) expect_true(is.na(f(x, tr)[[1]]))
  for (q in c(0, 0.5, 1, 2, Inf))
    expect_equal(hill_phylo(x, tr, q = q)[[2]], h[['t6']], tolerance = 1e-14, info = q)
  expect_identical(shannon_phylo(x, tr)[[2]], 0)
  expect_identical(bwpd(x, tr)[[2]], 0)
  expect_identical(bwpd(x, tr, theta = 0)[[2]], 0)

  # Every present tip at the root: NA for q > 0; Faith's 0 at q = 0.
  flat <- read_tree('(((OTU1:0,OTU2:0):0,(OTU3:0,(OTU4:0,OTU5:0):0):0):0,OTU6:1);')
  expect_true(all(is.na(hill_phylo(nz_counts, flat))))
  expect_true(all(is.na(hill_phylo(nz_counts, flat, q = Inf))))
  expect_identical(hill_phylo(nz_counts, flat, q = 0), faith(nz_counts, flat))
  expect_identical(unname(shannon_phylo(nz_counts, flat)), rep(0, 4))

  # A zero-length tip branch (t9 in nonultra): its tip is at its parent.
  expect_true(any(tr$edge.length == 0))

  # Missing branch lengths give NA, as in faith().
  na_tree <- tree
  na_tree$edge.length[1] <- NA
  expect_identical(is.na(hill_phylo(nz_counts, na_tree, q = 1)), is.na(faith(nz_counts, na_tree)))
  expect_true(all(is.na(shannon_phylo(nz_counts, na_tree))))
})

# Invalid arguments.
for (q in list(-1, c(1, 2), NA, 'a'))
  expect_error(hill_phylo(cts, trees$nonultra, q = q), '`q` must be a single number', info = paste(q))
for (th in list(-0.1, 1.5, NA, c(0, 1), 'a'))
  expect_error(bwpd(cts, trees$nonultra, theta = th), '`theta` must be a single number between 0 and 1', info = paste(th))
expect_error(alpha_div(cts, 'bwpd', tree = trees$nonultra, theta = 2), 'theta')
expect_error(hill_phylo(cts), 'tree')
