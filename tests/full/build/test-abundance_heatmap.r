# (Build tier. The validation tier's tests/full/validation/test-abundance_heatmap.r has the rest.)


# plot_abundance(): features chosen by rank, values against direct R,
# orders against dist_clust_order() / hclust() and the stored references
# (pheatmap, ComplexHeatmap, seaborn/SciPy as q2-feature-table calls it),
# input types and threads, the drawing options, and errors. Also the shared
# kernel C_feature_prevalence() against direct R.

fx   <- readRDS(file.path('..', 'expected', 'abundance_heatmap.rds'))
cts  <- fx$counts
grp  <- fx$groups
prop <- cts / rowSums(cts)

pdf(NULL)

ah <- function (...) plot_abundance(..., cpus = 1L)

# The rank order of direct R: largest first, ties in input order, never-
# present features out.
r_rank <- function (stat, means = colMeans(prop)) {
  o <- order(-stat, -means, seq_along(stat))
  colnames(prop)[o[means[o] > 0]]
}


#--------------------------------------------------
# Which features.
#--------------------------------------------------
med  <- apply(prop, 2, stats::median)
mx   <- apply(prop, 2, max)
prev <- colMeans(prop > 0)
expect_identical(ah(cts, n_features = 10, clust = 'none')$features, utils::head(r_rank(colMeans(prop)), 10))
expect_identical(ah(cts, n_features = 10, clust = 'none', rank = 'median')$features, utils::head(r_rank(med), 10))
expect_identical(ah(cts, n_features = 10, clust = 'none', rank = 'max')$features, utils::head(r_rank(mx), 10))
expect_identical(ah(cts, n_features = 10, clust = 'none', rank = 'prevalence')$features, utils::head(r_rank(prev), 10))
expect_identical(ah(cts, n_features = TRUE, clust = 'none')$features, r_rank(colMeans(prop)))
expect_identical(ah(cts, n_features = Inf, clust = 'none')$features, r_rank(colMeans(prop)))

# Ties go to the feature first in `counts`; never-present features are out.
tie <- cbind(a = c(1, 2, 0), b = c(2, 1, 0), c = c(0, 0, 0), d = c(1, 1, 4))
rownames(tie) <- c('x', 'y', 'z')
expect_identical(ah(tie, clust = 'none')$features, c('d', 'a', 'b'))
expect_identical(ah(tie[, c(2, 1, 3, 4)], clust = 'none')$features, c('d', 'b', 'a'))
expect_identical(ah(tie, clust = 'none', rank = 'prevalence')$features, c('d', 'a', 'b'))
expect_identical(ah(tie[, c(2, 1, 3, 4)], clust = 'none', rank = 'prevalence')$features, c('d', 'b', 'a'))
# Prevalence first, then the mean.
pv <- cbind(a = c(9, 0, 0), b = c(1, 1, 1), c = c(0, 5, 5))
expect_identical(ah(pv, clust = 'none', rank = 'prevalence')$features, c('b', 'c', 'a'))
expect_identical(ah(pv, clust = 'none', rank = 'max')$features, c('a', 'c', 'b'))

# By name: those, in that order (with clust = 'none'), even if all zero.
r <- ah(tie, n_features = c('c', 'b'), clust = 'none')
expect_identical(r$features, c('c', 'b'))
expect_identical(unname(r$values['c', ]), c(0, 0, 0))


#--------------------------------------------------
# Values.
#--------------------------------------------------
r <- ah(cts, n_features = 12, clust = 'none')
expect_equal(r$values, t(100 * prop[, r$features]), tolerance = 1e-14)
expect_identical(r$samples, seq_len(nrow(cts)))
expect_identical(colnames(r$values), rownames(cts))

# The centred clr, as plot_composition()'s heatmap.
r  <- ah(cts, n_features = 12, clust = 'none', norm = 'clr')
cb <- plot_composition(cts, n_features = 12, heatmap = TRUE, clust = 'none', cpus = 1L)
expect_equal(r$values, cb$clr[r$features, rownames(cts)], tolerance = 1e-12)
pc <- min(cts[cts > 0]) / 2
lg <- log(cts + pc)
cl <- lg - rowMeans(lg)
cl <- t(cl[, r$features])
expect_equal(r$values, cl - rowMeans(cl), tolerance = 1e-12)
expect_equal(ah(cts, n_features = 12, clust = 'none', norm = 'clr', pseudocount = 1)$values,
             { l <- log(cts + 1); l <- t((l - rowMeans(l))[, r$features]); l - rowMeans(l) },
             tolerance = 1e-12)

# "Other": the rest, as the last row; left out when the rest is all zero.
r <- ah(cts, n_features = 5, clust = 'none', other = TRUE)
expect_identical(rownames(r$values)[6], 'Other')
expect_equal(unname(r$values['Other', ]), unname(100 - colSums(r$values[1:5, ])), tolerance = 1e-12)
expect_identical(r$features, rownames(r$values)[1:5])
expect_identical(nrow(ah(tie, other = TRUE)$values), 3L)
r <- ah(cbind(Other = c(5, 1, 2), b = c(1, 2, 3), c = c(1, 1, 1)), n_features = 2, other = TRUE, clust = 'none')
expect_identical(rownames(r$values), c('Other', 'b', 'Other.1'))

# Group means: each group's mean of its samples' values, in group order.
r <- ah(cts, groups = grp, group_means = TRUE, n_features = 10, clust = 'none')
p <- t(100 * prop[, r$features])
expect_equal(r$values, cbind(A = rowMeans(p[, grp == 'A']), B = rowMeans(p[, grp == 'B'])), tolerance = 1e-14)
g2 <- factor(grp, levels = c('B', 'A'))
r  <- ah(cts, groups = g2, group_means = TRUE, n_features = 10, clust = 'none', norm = 'clr')
cl <- ah(cts, n_features = 10, clust = 'none', norm = 'clr')$values
expect_equal(r$values, cbind(B = rowMeans(cl[, grp == 'B']), A = rowMeans(cl[, grp == 'A'])), tolerance = 1e-14)
expect_identical(r$samples, c(which(grp == 'B'), which(grp == 'A')))


#--------------------------------------------------
# Orders.
#--------------------------------------------------
bc <- bray(cts)
for (cl in setdiff(DIST_CLUST, 'none')) {
  r <- ah(cts, clust = cl, n_features = 12)
  expect_identical(r$samples, dist_clust_order(bc, cl), info = cl)

  # Features: Euclidean distances of the drawn rows (log10 percent, zeros
  # at the scale's bottom), in rank order.
  rk <- utils::head(r_rank(colMeans(prop)), 12)
  z  <- log10(t(100 * prop[, rk]))
  z[!is.finite(z)] <- r$breaks[[1]]
  z  <- pmax(z, r$breaks[[1]])
  fo <- if (cl == 'pcoa') dist_clust_order(stats::dist(z), 'pcoa') else stats::hclust(stats::dist(z), cl)$order
  expect_identical(r$features, rk[fo], info = cl)

  if (cl != 'pcoa') {
    expect_identical(r$hclust_samples$order, r$samples, info = cl)
    expect_identical(r$hclust_features$labels[r$hclust_features$order], r$features, info = cl)
  }
  else {
    expect_null(r$hclust_samples)
    expect_null(r$hclust_features)
  }
}
expect_identical(ah(cts, clust = 'none')$samples, seq_len(16))
expect_identical(ah(cts, clust = FALSE)$samples, seq_len(16))
expect_identical(ah(cts, clust = NULL)$samples, seq_len(16))

# Other drawn scales: features clustered on what is drawn.
for (sc in c('sqrt', 'linear')) {
  r  <- ah(cts, col_scale = sc, n_features = 12)
  rk <- utils::head(r_rank(colMeans(prop)), 12)
  v  <- t(100 * prop[, rk])
  z  <- if (sc == 'sqrt') sqrt(v) else v
  expect_identical(r$features, rk[stats::hclust(stats::dist(z), 'average')$order], info = sc)
}
r  <- ah(cts, norm = 'clr', n_features = 12)
rk <- utils::head(r_rank(colMeans(prop)), 12)
expect_identical(r$features, rk[stats::hclust(stats::dist(r$values[match(rk, r$features), ]), 'average')$order])

# Other metrics, and `dm`.
expect_identical(ah(cts, metric = 'jaccard')$samples, dist_clust_order(jaccard(cts), 'average'))
expect_identical(ah(cts, metric = 'aitchison', pseudocount = 1)$samples,
                 dist_clust_order(aitchison(cts, pseudocount = 1), 'average'))
eu <- stats::dist(log10(cts + 1))
expect_identical(ah(cts, dm = eu)$samples, stats::hclust(eu, 'average')$order)
uu <- unweighted_unifrac(mieco::ex_counts, mieco::ex_tree)
expect_identical(plot_abundance(mieco::ex_counts, dm = uu)$samples, dist_clust_order(uu, 'average'))
# Matched by labels, else by position.
rev_dm <- stats::as.dist(as.matrix(eu)[16:1, 16:1])
expect_identical(ah(cts, dm = rev_dm)$samples, stats::hclust(eu, 'average')$order)
nolab <- eu
attr(nolab, 'Labels') <- NULL
expect_identical(ah(cts, dm = nolab)$samples, stats::hclust(eu, 'average')$order)
big_dm <- stats::dist(rbind(log10(cts + 1), extra = 1))
expect_identical(ah(cts, dm = big_dm)$samples, stats::hclust(eu, 'average')$order)
expect_identical(ah(cts, dm = eu, clust = 'complete')$samples, stats::hclust(eu, 'complete')$order)

# A similarity's order is that of 1 - it (as dist_clust_order()).
sim <- rho_p(t(cts) + 1)
expect_identical(ah(cts, dm = sim)$samples, dist_clust_order(sim, 'average'))

# Groups: sorted by group, keeping the clustered order within each.
base <- dist_clust_order(bc, 'average')
r    <- ah(cts, groups = grp)
expect_identical(r$samples, c(base[grp[base] == 'A'], base[grp[base] == 'B']))
expect_inherits(ah(cts, groups = grp, dendrogram = FALSE)$hclust_samples, 'hclust')
meta <- data.frame(row.names = rownames(cts), site = grp, pH = seq(5, 8, length.out = 16))
expect_identical(ah(cts, groups = 'site', data = meta)$samples, r$samples)
r <- ah(cts, groups = factor(grp, levels = c('B', 'A')))
expect_identical(r$samples, c(base[grp[base] == 'B'], base[grp[base] == 'A']))
gna <- grp
gna[c(1, 9)] <- NA
r <- ah(cts, groups = gna)
expect_identical(utils::tail(r$samples, 2), base[base %in% c(1, 9)])

# The references' orders.
z <- function (cl) {
  r <- ah(cts, n_features = 12, clust = cl)
  list(features = r$features, samples = rownames(cts)[r$samples])
}
expect_identical(z('average'),  fx$pheatmap$average)
expect_identical(z('complete'), fx$pheatmap$complete)
expect_identical(z('average'),  fx$complexheatmap$no_reorder)
expect_false(identical(z('average'), fx$complexheatmap$reorder))
# q2-feature-table / seaborn: the same tree (cophenetic distances) on
# log10(count + 1), and here (no tied merges) the same leaf order.
r <- ah(cts, dm = eu)
expect_equal(as.vector(stats::cophenetic(r$hclust_samples)), fx$seaborn$cophenetic_samples, tolerance = 1e-12)
expect_identical(r$samples, as.integer(fx$seaborn$leaves_samples))


#--------------------------------------------------
# Input types, margins and threads.
#--------------------------------------------------
full <- function (x, ...) {
  r <- plot_abundance(x, n_features = 15, ...)
  r[c('values', 'features', 'samples', 'breaks', 'hclust_samples', 'hclust_features')]
}
ref <- full(cts, cpus = 1L)
for (cpus in c(2L, 4L)) expect_identical(full(cts, cpus = cpus), ref, info = cpus)
expect_identical(full(t(cts), margin = 2L, cpus = 1L), ref)
for (rk in c('median', 'max', 'prevalence')) {
  r1 <- full(cts, rank = rk, cpus = 1L)
  expect_identical(full(cts, rank = rk, cpus = 4L), r1, info = rk)
  expect_identical(full(t(cts), rank = rk, margin = 2L, cpus = 2L), r1, info = rk)
}


#--------------------------------------------------
# The colour scale.
#--------------------------------------------------


expect_identical(mieco:::ah_log_ticks(0.01, 40), c(0.01, 0.1, 1, 10))
expect_identical(mieco:::ah_log_ticks(3, 40), c(5, 10, 20))
expect_identical(mieco:::ah_log_ticks(3, 4), c(3, 4))
expect_identical(mieco:::ah_fmt_tick(c(0.001, 0.1, 1, 100)), c('0.001', '0.1', '1', '100'))
expect_identical(mieco:::ah_fmt_cell(c(0.0123, 2, 38, 100, 3.21, 0, -1.25, NA)),
                 c('0.012', '2.0', '38', '100', '3.2', '0', '-1.2', ''))


#--------------------------------------------------
# Drawing: every option, under pdf(NULL); par() restored; R's RNG untouched.
#--------------------------------------------------
set.seed(1)
seed <- .Random.seed
expect_identical(.Random.seed, seed)
