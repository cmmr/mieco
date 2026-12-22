# (Validation tier. The build tier's tests/full/build/test-phylo_structure.r has the rest.)

# The alpha metrics' values as plain named vectors (their class and
# attributes are tested in test-alpha_values.r).
plain_alpha_metrics()

# mpd(), mntd(), weighted_mpd(), weighted_mntd(), mpd_ses(), mntd_ses().
# Fixtures: data-raw/expected/phylo_structure.r (picante 1.8.4).

fx <- readRDS(file.path('..', 'expected', 'phylo_structure.rds'))

max_cpus <- 4L

rel  <- function (x, y) {
  x <- unname(x); y <- unname(y)
  if (!identical(is.na(x), is.na(y))) return (Inf)
  ok <- !is.na(x)
  if (!any(ok)) return (0)
  max(abs(x[ok] - y[ok]) / pmax(abs(y[ok]), 1))
}

# Patristic distances between the tips of a phylo list, in plain R, by
# summing branch lengths along each path (no depth differences).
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

# MPD and MNTD in plain R, from a distance matrix.
r_four <- function (x, d) {
  x <- as.matrix(x)
  one <- function (v, stat, w) {
    sp <- colnames(x)[v > 0]
    if (length(sp) < 2) return (NA_real_)
    dd <- d[sp, sp]; a <- v[v > 0]
    if (stat == 'mpd') {
      if (w) sum(outer(a, a) * dd) / sum(a)^2 else mean(dd[lower.tri(dd)])
    } else {
      diag(dd) <- Inf; m <- apply(dd, 1, min)
      if (w) sum(a * m) / sum(a) else mean(m)
    }
  }
  list(
    mpd   = apply(x, 1, one, 'mpd', FALSE),  wmpd  = apply(x, 1, one, 'mpd', TRUE),
    mntd  = apply(x, 1, one, 'mntd', FALSE), wmntd = apply(x, 1, one, 'mntd', TRUE) )
}


#--------------------------------------------------------------------
# Observed values against picante.
#--------------------------------------------------------------------
samp <- fx$samp; tree <- fx$tree; dis <- fx$dis

big <- fx$big


#--------------------------------------------------------------------
# Invariances and input types.
#--------------------------------------------------------------------

y  <- matrix(c(1, 2, 0, 1, 5, 1,  0, 1, 1, 1, 0, 3,  2, 0, 0, 0, 1, 1), 3, 6, byrow = TRUE,
             dimnames = list(c('p', 'q', 'r'), LETTERS[1:6]))

# Sparse, dense, transposed; any cpus.
for (k in names(fx$obs)) {
  f  <- switch(k, mpd = mpd, wmpd = weighted_mpd, mntd = mntd, wmntd = weighted_mntd)
  d0 <- f(big$counts, big$tree, cpus = 1L)
  expect_identical(f(t(big$counts), big$tree, margin = 2L, cpus = 1L), d0, info = k)
  for (cpus in 2:max_cpus) expect_identical(f(big$counts, big$tree, cpus = cpus), d0, info = k)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(f(Matrix::Matrix(big$counts, sparse = TRUE), big$tree, cpus = 1L), d0, info = k)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(f(slam::as.simple_triplet_matrix(big$counts), big$tree, cpus = 1L), d0, info = k)
}


#--------------------------------------------------------------------
# Results: columns, attributes, title, determinism.
#--------------------------------------------------------------------
models <- c('taxa_labels', 'richness', 'frequency', 'sample_pool',
            'phylogeny_pool', 'independent_swap', 'trial_swap')


#--------------------------------------------------------------------
# Exact moments.
#--------------------------------------------------------------------
# Against every ordered draw of S of the 7 tips of a small tree.
small <- read_tree('(((t1:1,t2:2.5):0.5,t3:1.25):1,((t4:0.5,t5:0.75):2,(t6:1,t7:3):0.25):0.5);')
sx <- matrix(c(3, 1, 0, 0, 0,  1, 2, 5, 0, 0,  1, 1, 1, 7, 0,  2, 1, 4, 1, 3), 4, 5, byrow = TRUE,
             dimnames = list(paste0('s', 1:4), paste0('t', 1:5)))
pd7 <- patristic(small)
perms <- function (v) if (length(v) == 1) list(v) else
  do.call(c, lapply(seq_along(v), function (i) lapply(perms(v[-i]), function (p) c(v[i], p))))
enum <- function (a, w) {
  S <- length(a); vals <- c()
  cb <- utils::combn(7, S)
  for (k in seq_len(ncol(cb))) for (p in perms(cb[, k])) {
    dd <- pd7[p, p]
    vals <- c(vals, if (w) sum(outer(a, a) * dd) / sum(a)^2 else mean(dd[lower.tri(dd)]))
  }
  c(mean(vals), sqrt(mean((vals - mean(vals))^2)))
}
for (w in c(FALSE, TRUE)) {
  e  <- t(sapply(1:4, function (i) enum(sx[i, sx[i, ] > 0], w)))
  r  <- mpd_ses(sx, small, weighted = w, null_model = 'exact')
  r2 <- mpd_ses(sx, taxa_dm = pd7, weighted = w, null_model = 'exact')
  expect_true(rel(r$null_mean, e[, 1]) < 1e-13 && rel(r$null_sd, e[, 2]) < 1e-13, info = w)
  expect_true(rel(r2$null_mean, e[, 1]) < 1e-13 && rel(r2$null_sd, e[, 2]) < 1e-13, info = w)
  expect_true(all(is.na(r$rank)) && all(is.na(r$p_value)) && all(is.na(r$n_draws)))
  expect_identical(r$z, (r$obs - r$null_mean) / r$null_sd)
  expect_identical(attr(r, 'n_draws'), NA_integer_)
}


#--------------------------------------------------------------------
# Null distributions (statistical).
#--------------------------------------------------------------------

N  <- 9999L
nm <- c(taxa.labels = 'taxa_labels', phylogeny.pool = 'phylogeny_pool',
        independentswap = 'independent_swap', trialswap = 'trial_swap')
for (model in names(nm)) {
  s <- fx$stats[[model]]
  for (k in c('mpd', 'wmpd', 'mntd')) {
    f <- if (k == 'mntd') mntd_ses else mpd_ses
    r <- f(samp, tree, weighted = k == 'wmpd', null_model = nm[[model]], n_draws = N, seed = 11L)
    se <- sqrt((s[[k]][[2]]^2 + r$null_sd^2) / N)
    expect_true(max(abs(r$null_mean - s[[k]][[1]]) / se) < 4.5, info = paste(model, k))
    expect_true(max(abs(r$null_sd / s[[k]][[2]] - 1)) < 0.08, info = paste(model, k))
  }
}

# richness and sample_pool (picante's shuffles for these aren't
# uniform): the exact moments over the table's own taxa.
dtab <- dis[colnames(samp), colnames(samp)]

# frequency: against a uniform shuffle of each taxon's column, in R.
set.seed(1)
M  <- 4000L
v  <- replicate(M, {
  z <- apply(samp, 2, sample)
  dimnames(z) <- dimnames(samp)
  unlist(r_four(z, dtab)[c('mpd', 'mntd')])
})
rm <- rowMeans(v, na.rm = TRUE)
rs <- apply(v, 1, stats::sd, na.rm = TRUE)
a  <- mpd_ses(samp, tree, null_model = 'frequency', n_draws = N, seed = 15L)
b  <- mntd_ses(samp, tree, null_model = 'frequency', n_draws = N, seed = 15L)
se <- sqrt(rs^2 / M + c(a$null_sd, b$null_sd)^2 / N)
expect_true(max(abs(c(a$null_mean, b$null_mean) - rm) / se) < 4.5)
