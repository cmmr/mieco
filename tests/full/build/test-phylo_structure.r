# (Build tier. The validation tier's tests/full/validation/test-phylo_structure.r has the rest.)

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

e_four <- function (x, tree = NULL, taxa_dm = NULL, ...) list(
  mpd   = mpd(x, tree, taxa_dm, ...),          wmpd  = weighted_mpd(x, tree, taxa_dm, ...),
  mntd  = mntd(x, tree, taxa_dm, ...),         wmntd = weighted_mntd(x, tree, taxa_dm, ...) )


#--------------------------------------------------------------------
# Observed values against picante.
#--------------------------------------------------------------------
samp <- fx$samp; tree <- fx$tree; dis <- fx$dis

got <- e_four(samp, tree)
for (k in names(got)) {
  expect_true(rel(got[[k]], fx$obs[[k]]) < 1e-12, info = k)
  expect_identical(names(got[[k]]), rownames(samp), info = k)
}
got <- e_four(samp, taxa_dm = dis)
for (k in names(got)) expect_true(rel(got[[k]], fx$obs[[k]]) < 1e-12, info = paste('dm', k))
got <- e_four(samp, taxa_dm = stats::as.dist(dis))
for (k in names(got)) expect_true(rel(got[[k]], fx$obs[[k]]) < 1e-12, info = paste('dist', k))

big <- fx$big
got <- e_four(big$counts, big$tree, cpus = 1L)
for (k in names(got)) expect_true(rel(got[[k]], big$obs[[k]]) < 1e-12, info = paste('big', k))
expect_true(all(is.na(sapply(got, `[`, 1:2))))   # one taxon; empty

got <- e_four(samp, taxa_dm = fx$traits$taxa_dm)
for (k in names(got)) expect_true(rel(got[[k]], fx$traits$obs[[k]]) < 1e-12, info = paste('traits', k))

# Against plain R on path sums.
pd  <- patristic(tree)
ref <- r_four(samp, pd)
got <- e_four(samp, tree)
for (k in names(got)) expect_true(rel(got[[k]], ref[[k]]) < 1e-12, info = paste('R', k))

# Deep tree with short tips: depths near 1e6, tip distances near 1e-3.
deep <- read_tree(paste0(
  '(((a:0.001,b:0.002):0.0005,(c:0.003,d:0.001):0.002):1000000,',
  '((e:0.002,f:0.004):1e-4,(g:0.001,(h:0.0007,i:0.0009):0.0002):3e-4):999999.5);' ))
x <- matrix(c(1, 2, 0, 3, 1, 1, 0, 2, 5,
              0, 1, 4, 1, 0, 2, 1, 1, 1), 2, 9, byrow = TRUE,
            dimnames = list(c('u', 'v'), letters[1:9]))
ref <- r_four(x, patristic(deep))
got <- e_four(x, deep)
for (k in names(got)) expect_true(rel(got[[k]], ref[[k]]) < 1e-10, info = paste('deep', k))
expect_true(max(abs(got$mntd - ref$mntd) / ref$mntd) < 1e-6)  # relative to the tiny values


#--------------------------------------------------------------------
# alpha_div() and METRICS.
#--------------------------------------------------------------------
expect_true(all(c('mpd', 'mntd', 'weighted_mpd', 'weighted_mntd') %in% list_metrics('alpha', 'id')))
expect_identical(alpha_div(samp, 'mpd', tree = tree), mpd(samp, tree))
expect_identical(alpha_div(samp, 'weighted_mntd', tree = tree), weighted_mntd(samp, tree))
expect_identical(alpha_div(samp, 'wmpd', taxa_dm = dis), weighted_mpd(samp, taxa_dm = dis))
expect_identical(match_metric('mnnd')$id, 'mntd')
expect_identical(match_metric('Mean Pairwise Distance')$id, 'mpd')
expect_true(all(list_metrics('alpha', 'phylo', nm = 'id')[c('mpd', 'mntd', 'weighted_mpd', 'weighted_mntd')]))
expect_identical(unname(list_metrics('alpha', 'weighted', nm = 'id')[c('mpd', 'mntd', 'weighted_mpd', 'weighted_mntd')]), c(FALSE, FALSE, TRUE, TRUE))


#--------------------------------------------------------------------
# Invariances and input types.
#--------------------------------------------------------------------
# Scaling a sample; proportions.
expect_true(rel(weighted_mpd(samp * 7.5, tree), weighted_mpd(samp, tree)) < 1e-14)
expect_true(rel(weighted_mntd(samp / rowSums(samp), tree), weighted_mntd(samp, tree)) < 1e-14)
expect_identical(mpd(samp > 0, tree), mpd(samp, tree))

# Polytomies, single-child nodes and extra tips don't change values.
t1 <- read_tree('((A:1,B:2,C:0.5):1,(D:1,(E:2):0.5):0.25,F:3);')
t2 <- read_tree('(((A:1,B:2):0,C:0.5):1,((D:1,E:2.5):0.25,F:3):0);')
t3 <- read_tree('((A:1,B:2,C:0.5,X:4):1,(D:1,(E:2):0.5,Y:0.1):0.25,F:3);')
y  <- matrix(c(1, 2, 0, 1, 5, 1,  0, 1, 1, 1, 0, 3,  2, 0, 0, 0, 1, 1), 3, 6, byrow = TRUE,
             dimnames = list(c('p', 'q', 'r'), LETTERS[1:6]))
a <- e_four(y, t1); b <- e_four(y, t2); cc <- e_four(y, t3)
for (k in names(a)) {
  expect_true(rel(a[[k]], b[[k]]) < 1e-14, info = k)
  expect_true(rel(a[[k]], cc[[k]]) < 1e-14, info = k)
}
ref <- r_four(y, patristic(t1))
for (k in names(a)) expect_true(rel(a[[k]], ref[[k]]) < 1e-14, info = paste('poly', k))

# An embedded tree.
z <- samp; attr(z, 'tree') <- tree
expect_identical(mpd(z), mpd(samp, tree))
expect_identical(mpd(z, taxa_dm = dis), mpd(samp, taxa_dm = dis))


#--------------------------------------------------------------------
# SES given picante's random communities (internal hook).
#--------------------------------------------------------------------
for (model in names(fx$hook)) {
  h <- fx$hook[[model]]
  for (wn in c('unweighted', 'weighted')) for (st in 0:1) {
    pr  <- if (st == 0L) 'mpd' else 'mntd'
    p   <- h$ses[[wn]][[pr]]
    for (route in c('tree', 'dm')) {
      r <- mieco:::phylo_ses(
        samp, if (route == 'tree') tree, if (route == 'dm') dis, st, wn == 'weighted',
        'taxa_labels', 20L, 0L, 1L, 0L, 2L, null_tables = h$tables )
      info <- paste(model, wn, pr, route)
      expect_true(rel(r$obs,       p[[paste0(pr, '.obs')]])       < 1e-12, info = info)
      expect_true(rel(r$null_mean, p[[paste0(pr, '.rand.mean')]]) < 1e-12, info = info)
      expect_true(rel(r$null_sd,   p[[paste0(pr, '.rand.sd')]])   < 1e-12, info = info)
      expect_true(rel(r$z,         p[[paste0(pr, '.obs.z')]])     < 1e-12, info = info)
      expect_true(rel(r$rank,      p[[paste0(pr, '.obs.rank')]])  < 1e-12, info = info)
      expect_true(rel(r$p_value,   p[[paste0(pr, '.obs.p')]])     < 1e-12, info = info)
      expect_identical(r$n_taxa, as.integer(p$ntaxa), info = info)
    }
  }
}


#--------------------------------------------------------------------
# Results: columns, attributes, title, determinism.
#--------------------------------------------------------------------
models <- c('taxa_labels', 'richness', 'frequency', 'sample_pool',
            'phylogeny_pool', 'independent_swap', 'trial_swap')

r <- mpd_ses(samp, tree, n_draws = 99L)
expect_true(is_mieco(r, 'mpd_ses') && is.data.frame(r))
expect_identical(class(r), c('mieco', 'data.frame'))
expect_identical(attr(r, '.mieco')$plots, 'dotchart')
expect_identical(attr(r, '.mieco')$fn, 'mpd_ses')
expect_identical(attr(r, '.mieco')$history[[1]]$args, list(n_draws = 99L))
expect_identical(names(r), c('sample', 'n_taxa', 'obs', 'null_mean', 'null_sd', 'z', 'nri', 'rank', 'p_value', 'n_draws'))
expect_identical(r$sample, rownames(samp))
expect_identical(r$nri, -r$z)
expect_identical(r$p_value, r$rank / (r$n_draws + 1))
expect_identical(attr(r, 'method'), 'mpd_ses')
expect_identical(attr(r, 'null_model'), 'taxa_labels')
expect_identical(attr(r, 'n_draws'), 99L)
expect_identical(attr(r, 'weighted'), FALSE)
expect_null(attr(r, 'n_swaps'))
expect_identical(attr(r, '.mieco')$title, 'Net Relatedness Index (NRI)')
r2 <- mntd_ses(samp, tree, weighted = TRUE, null_model = 'independentswap', n_draws = 9L, n_swaps = 50L)
expect_identical(names(r2)[[7]], 'nti')
expect_identical(attr(r2, 'null_model'), 'independent_swap')
expect_identical(attr(r2, 'n_swaps'), 50L)
expect_identical(attr(r2, 'weighted'), TRUE)
expect_identical(attr(r2, '.mieco')$title, 'Nearest Taxon Index (NTI)')
expect_identical(attr(r2, '.mieco')$kind, 'mntd_ses')
expect_identical(attr(r2, '.mieco')$plots, 'dotchart')
expect_identical(attr(mpd_ses(samp, tree, null_model = 'taxa.labels', n_draws = 5L), 'null_model'), 'taxa_labels')
expect_identical(attr(mpd_ses(samp, tree, null_model = 'Phylogeny.Pool', n_draws = 5L), 'null_model'), 'phylogeny_pool')

# Identical for any cpus, with tree or taxa_dm, sparse or dense; the seed.
x <- big$counts[3:40, ]
for (model in models) for (st in c('mpd', 'mntd')) {
  f  <- if (st == 'mpd') mpd_ses else mntd_ses
  a  <- f(x, big$tree, weighted = TRUE, null_model = model, n_draws = 25L, n_swaps = 200L, seed = 3L, cpus = 1L)
  for (cpus in 2:max_cpus)
    expect_identical(f(x, big$tree, weighted = TRUE, null_model = model, n_draws = 25L, n_swaps = 200L, seed = 3L, cpus = cpus), a, info = paste(model, st, cpus))
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(f(Matrix::Matrix(x, sparse = TRUE), big$tree, weighted = TRUE, null_model = model, n_draws = 25L, n_swaps = 200L, seed = 3L, cpus = 2L), a, info = paste(model, st, 'sparse'))
  expect_identical(no_mieco(f(t(x), big$tree, weighted = TRUE, null_model = model, n_draws = 25L, n_swaps = 200L, seed = 3L, margin = 2L)), no_mieco(a), info = paste(model, st, 'margin'))
  b <- f(x, big$tree, weighted = TRUE, null_model = model, n_draws = 25L, n_swaps = 200L, seed = 4L, cpus = 2L)
  expect_false(identical(a$null_mean, b$null_mean), info = paste(model, st, 'seed'))
}
# The taxa_dm route draws the same communities as the tree route.
for (model in models) {
  a <- mntd_ses(samp, tree,         null_model = model, n_draws = 30L, n_swaps = 100L, seed = 5L)
  b <- mntd_ses(samp, taxa_dm = dis, null_model = model, n_draws = 30L, n_swaps = 100L, seed = 5L)
  expect_true(rel(a$null_mean, b$null_mean) < 1e-12 && rel(a$z, b$z) < 1e-12, info = model)
  expect_identical(a$rank, b$rank, info = model)
}


#--------------------------------------------------------------------
# Exact moments.
#--------------------------------------------------------------------

expect_error(mntd_ses(samp, tree, null_model = 'exact'), 'No exact null moments are implemented for MNTD')


#--------------------------------------------------------------------
# Null distributions (statistical).
#--------------------------------------------------------------------

N  <- 9999L

# phylogeny_pool and taxa_labels against the exact moments.
e <- mpd_ses(samp, tree, null_model = 'exact')
for (model in c('phylogeny_pool', 'taxa_labels')) {
  r <- mpd_ses(samp, tree, null_model = model, n_draws = N, seed = 12L)
  expect_true(max(abs(r$null_mean - e$null_mean) / (e$null_sd / sqrt(N))) < 4.5, info = model)
  expect_true(max(abs(r$null_sd / e$null_sd - 1)) < 0.05, info = model)
}
ew <- mpd_ses(samp, tree, weighted = TRUE, null_model = 'exact')
r  <- mpd_ses(samp, tree, weighted = TRUE, null_model = 'phylogeny_pool', n_draws = N, seed = 13L)
expect_true(max(abs(r$null_mean - ew$null_mean) / (ew$null_sd / sqrt(N))) < 4.5)

# richness and sample_pool (picante's shuffles for these aren't
# uniform): the exact moments over the table's own taxa.
dtab <- dis[colnames(samp), colnames(samp)]
for (w in c(FALSE, TRUE)) {
  e <- mpd_ses(samp, taxa_dm = dtab, weighted = w, null_model = 'exact')
  for (model in c('richness', 'sample_pool')) {
    r <- mpd_ses(samp, tree, weighted = w, null_model = model, n_draws = N, seed = 14L)
    expect_true(max(abs(r$null_mean - e$null_mean) / (e$null_sd / sqrt(N))) < 4.5, info = paste(model, w))
    expect_true(max(abs(r$null_sd / e$null_sd - 1)) < 0.05, info = paste(model, w))
  }
}
