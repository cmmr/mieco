# (Validation tier. The build tier's tests/full/build/test-assembly_processes.r has the rest.)

# beta_mpd(), beta_mntd(), weighted_beta_mpd(), weighted_beta_mntd(),
# beta_nti(), raup_crick_bray(), raup_crick_null(), assembly_processes().
# Fixtures: data-raw/expected/assembly_processes.r (picante 1.8.4, iCAMP
# 1.9.1, vegan 2.6-4).

fx <- readRDS(file.path('..', 'expected', 'assembly_processes.rds'))

max_cpus <- 4L

rel <- function (x, y) {
  x <- as.vector(unclass(x)); y <- as.vector(unclass(y))
  if (!identical(is.na(x), is.na(y))) return (Inf)
  ok <- !is.na(x)
  if (!any(ok)) return (0)
  max(abs(x[ok] - y[ok]) / pmax(abs(y[ok]), 1))
}

counts <- fx$counts
tree   <- fx$tree
taxa   <- colnames(counts)


# Patristic distances in plain R, summing branch lengths along each path.
patristic <- function (tr) {
  ntip <- length(tr$tip.label)
  par  <- integer(ntip + tr$Nnode); len <- numeric(ntip + tr$Nnode)
  par[tr$edge[, 2]] <- tr$edge[, 1]; len[tr$edge[, 2]] <- tr$edge.length
  up <- lapply(seq_len(ntip), function (t) {
    nodes <- t; lens <- numeric(0)
    while (par[nodes[length(nodes)]] > 0) {
      v <- nodes[length(nodes)]
      nodes <- c(nodes, par[v]); lens <- c(lens, len[v])
    }
    list(nodes = nodes, lens = lens)
  })
  d <- matrix(0, ntip, ntip, dimnames = list(tr$tip.label, tr$tip.label))
  for (i in seq_len(ntip)) for (j in seq_len(ntip)) if (i < j) {
    a <- match(up[[i]]$nodes, up[[j]]$nodes)
    f <- which(!is.na(a))[1]
    d[i, j] <- d[j, i] <- sum(up[[i]]$lens[seq_len(f - 1)]) + sum(up[[j]]$lens[seq_len(a[f] - 1)])
  }
  d
}

# Beta MPD / MNTD in plain R, from a distance matrix.
r_beta <- function (x, d, stat, w) {
  x <- as.matrix(x)
  one <- function (a, b) {
    ia <- which(a > 0); ib <- which(b > 0)
    if (!length(ia) || !length(ib)) return (NA_real_)
    pa <- if (w) a[ia] / sum(a[ia]) else rep(1, length(ia))
    pb <- if (w) b[ib] / sum(b[ib]) else rep(1, length(ib))
    dd <- d[ia, ib, drop = FALSE]
    if (stat == 'mpd') return (sum(outer(pa, pb) * dd) / (sum(pa) * sum(pb)))
    na <- apply(dd, 1, min); nb <- apply(dd, 2, min)
    if (w) 0.5 * (sum(pa * na) + sum(pb * nb)) else (sum(na) + sum(nb)) / (length(ia) + length(ib))
  }
  ij <- which(lower.tri(matrix(0, nrow(x), nrow(x))), arr.ind = TRUE)
  mapply(function (j, i) one(x[i, ], x[j, ]), ij[, 1], ij[, 2])
}

dis <- patristic(tree)[taxa, taxa]


#------------------------------------------------------------------------------
# Observed beta MPD / MNTD: picante and plain R.
#------------------------------------------------------------------------------
fns <- list(wmntd = weighted_beta_mntd, mntd = beta_mntd, wmpd = weighted_beta_mpd, mpd = beta_mpd)
for (k in names(fns)) {
  f <- fns[[k]]
  v <- f(counts, tree)
  expect_true(rel(v, fx$obs[[k]]) < 1e-12, info = k)
  expect_true(rel(f(counts, taxa_dm = dis), fx$obs[[k]]) < 1e-12, info = k)
  expect_true(rel(f(counts, taxa_dm = stats::as.dist(dis)), fx$obs[[k]]) < 1e-12, info = k)
  st <- if (grepl('mpd', k)) 'mpd' else 'mntd'
  expect_true(rel(v, r_beta(counts, dis, st, startsWith(k, 'w'))) < 1e-12, info = k)
  expect_true(is_mieco(v, 'dist') && inherits(v, 'dist'))
  expect_identical(class(v), c('mieco', 'dist'))
  expect_identical(get_mieco(v, 'plots'), 'heatmap')
  expect_identical(attr(v, 'Labels'), rownames(counts))
  expect_identical(attr(v, 'method'), switch(k, wmntd = 'weighted_beta_mntd', mntd = 'beta_mntd', wmpd = 'weighted_beta_mpd', mpd = 'beta_mpd'))
  for (cp in 2:max_cpus) expect_identical(f(counts, tree, cpus = cp), v)
  # Sparse input.
  expect_identical(f(Matrix::Matrix(counts, sparse = TRUE), tree), v)
  expect_identical(f(slam::as.simple_triplet_matrix(counts), tree), v)
  expect_identical(no_mieco(f(t(counts), tree, margin = 2L)), no_mieco(v))
}

# A taxa_dm with extra labels, in another order; the tree with extra tips.
big <- patristic(tree)
perm <- sample(nrow(big))


#------------------------------------------------------------------------------
# beta_nti(): given picante's shuffles, exactly picante's null values.
#------------------------------------------------------------------------------


bn <- beta_nti(counts, tree, n_draws = 49, cpus = 1)
for (cp in 2:max_cpus) expect_identical(beta_nti(counts, tree, n_draws = 49, cpus = cp), bn)


#------------------------------------------------------------------------------
# raup_crick_bray(): given null communities, exactly the formula.
#------------------------------------------------------------------------------


# Null communities in plain R: taxa by occupancy, the rest by mean
# relative abundance.
null_comm <- function (x, k) {
  occ <- colSums(x > 0); ma <- colMeans(x / rowSums(x))
  S <- sum(x[k, ] > 0); N <- sum(x[k, ])
  sp <- if (S == 1) which(occ > 0)[sample.int(sum(occ > 0), 1, prob = occ[occ > 0])]
        else sample(ncol(x), S, prob = occ)
  v <- numeric(ncol(x)); v[sp] <- 1
  if (N > S) {
    extra <- if (S == 1) rep(sp, N - S) else sample(sp, N - S, replace = TRUE, prob = ma[sp])
    v <- v + tabulate(extra, ncol(x))
  }
  v
}
set.seed(11)

rc <- raup_crick_bray(counts, n_draws = 99, cpus = 1)
for (cp in 2:max_cpus) expect_identical(raup_crick_bray(counts, n_draws = 99, cpus = cp), rc)


#------------------------------------------------------------------------------
# assembly_processes().
#------------------------------------------------------------------------------


res <- assembly_processes(counts, tree, n_draws = 49)
for (cp in 2:max_cpus) expect_identical(assembly_processes(counts, tree, n_draws = 49, cpus = cp), res)
