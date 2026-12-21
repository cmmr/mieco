# core_features() and core_abundance(): the core microbiome.
#
# References (data-raw/expected/core_features.r and .py, folded into
# expected/core_features.rds):
#   * microbiome 1.24.0 (BSD-2): prevalence() over mieco's default
#     detections, core_members() and core_abundance() (strict, and with
#     include.lowest = TRUE, on relative abundances and counts, each with
#     the core_features() arguments that state its rule: filter_features()'
#     rule, inclusive, a fraction or a count by its value), and
#     plot_core()'s heatmap data, for all 60 samples and for each group's 30;
#   * q2-feature-table 2026.10.1 (BSD-3): _get_core_features() at its 11
#     fractions (core sets, and seven-number summaries of the counts' relative
#     frequencies), for all 60 samples and for group A's.

# core_abundance()'s values: the named vector, without the result's class
# and attributes (a result since atima's item 5).
ca_values <- function (v) {
  v <- mieco_plain(v)
  attributes(v) <- list(names = names(v))
  v
}

E <- readRDS(file.path('expected', 'core_features.rds'))

A    <- function (x, nm) attr(x, nm, exact = TRUE)
rel  <- function (a, b) max(c(0, abs(a - b) / pmax(abs(b), 1e-300)))
fp   <- function (...) .Call(mieco:::C_feature_prevalence, ...)
PROBS <- c(0.02, 0.09, 0.25, 0.5, 0.75, 0.91, 0.98)

counts <- E$counts
groups <- E$groups
subsets <- list(all = seq_len(nrow(counts)), A = which(groups == 'A'), B = which(groups == 'B'))

# The result's value of column `col` for each of `features` (0 for those
# without a row: absent from every sample).
by_feature <- function (res, col, features) {
  v <- res[[col]][match(features, res$feature)]
  v[is.na(v)] <- 0
  v
}


#--------------------------------------------------
# microbiome: prevalence, core members, core abundance, the heatmap.
#--------------------------------------------------
for (nm in names(subsets)) {

  M <- E$microbiome[[nm]]
  x <- counts[subsets[[nm]], , drop = FALSE]
  n <- nrow(x)

  # mieco's default grid is the one the references were run at.
  res <- core_features(x)
  expect_true(rel(A(res, 'detections'), M$detections) < 1e-14, info = nm)
  expect_identical(A(res, 'n_absent'), sum(colSums(x) == 0), info = nm)

  # prevalence() at each detection: the grid, as ratios of integers.
  res  <- core_features(x, detections = M$detections)
  expect_identical(A(res, 'detections'), M$detections, info = nm)
  grid <- matrix(0, ncol(x), length(M$detections), dimnames = list(colnames(x), NULL))
  grid[res$feature, ] <- A(res, 'n_present_grid') / n
  expect_equal(grid, M$prevalence, tolerance = 1e-15, info = nm)

  # plot_core()'s heatmap: the same grid, and the same order of the rows
  # (by the sum of prevalences; ties may be in another order).
  # (plot_core() is strict, so not at a detection equal to a value.)
  hp <- M$heatmap$prevalence
  tc <- !M$heatmap$ties
  expect_equal(grid[rownames(hp), tc], hp[, tc], tolerance = 1e-15, info = nm)
  # (At a tie, plot_core()'s strict count stands in for mieco's.)
  P    <- A(res, 'n_present_grid') / n
  P[, !tc] <- hp[match(res$feature, rownames(hp)), !tc]
  top  <- mieco:::core_detection_rows(P, 30L)
  ref  <- rev(rowSums(hp))[seq_along(top)]
  expect_equal(unname(rowSums(P)[top]), unname(ref), tolerance = 1e-14, info = nm)
  expect_identical(length(top), min(30L, nrow(res)), info = nm)

  # core_members() and core_abundance().
  P <- x / rowSums(x)
  for (pr in M$members) {
    what <- sprintf('%s: %s, detection %s, prevalence %s, include.lowest %s',
                    nm, pr$on, pr$detection, pr$prevalence, pr$include_lowest)
    r <- core_features(x, detection = pr$mieco$detection, prevalence = pr$mieco$prevalence)
    expect_identical(sort(r$feature[r$core]), sort(pr$members), info = what)
    cab <- A(r, 'core_abundance')
    if (length(pr$members) == 0) {
      expect_true(is.null(pr$abundance) || all(is.na(pr$abundance)), info = what)
      expect_true(all(cab == 0), info = what)
    }
    else if (!is.null(pr$abundance)) {
      expect_equal(cab, pr$abundance[names(cab)], tolerance = 1e-12, info = what)
    }
    else {
      expect_equal(cab, rowSums(P[, pr$members, drop = FALSE]), tolerance = 1e-14, info = what)
    }
    ca <- core_abundance(x, detection = pr$mieco$detection, prevalence = pr$mieco$prevalence)
    expect_identical(ca_values(ca), cab, info = what)
    # filter_features() keeps the same features by the same arguments.
    ff <- filter_features(x, detection = pr$mieco$detection, prevalence = pr$mieco$prevalence,
                          value = 'names')
    expect_identical(sort(ff), sort(pr$members), info = what)
  }
  expect_true(any(vapply(M$members, function (pr) pr$on == 'counts', logical(1))), info = nm)
}

# With groups: each group's results are the reference's for its samples.
rg <- core_features(counts, groups, detections = E$microbiome$A$detections)
for (g in c('A', 'B')) {
  rows <- rg$group == g
  r1   <- core_features(counts[subsets[[g]], ], detections = E$microbiome$A$detections)
  expect_identical(rg$feature[rows], r1$feature, info = g)
  for (col in c('n_present', 'prevalence', 'mean_abundance', 'median_abundance', 'core'))
    expect_identical(rg[[col]][rows], r1[[col]], info = paste(g, col))
  expect_identical(A(rg, 'n_present_grid')[rows, ], A(r1, 'n_present_grid'), info = g)
  expect_identical(A(rg, 'quantiles')[rows, ], A(r1, 'quantiles'), info = g)
  expect_identical(A(rg, 'core_sizes')[[g]], A(r1, 'core_sizes'), info = g)
  expect_identical(A(rg, 'core_abundance')[[g]], A(r1, 'core_abundance'), info = g)
}
expect_identical(A(rg, 'n_samples'), c(A = 30L, B = 30L))
expect_identical(levels(rg$group), c('A', 'B'))
grid_g <- matrix(0, ncol(counts), length(E$microbiome$A$detections), dimnames = list(colnames(counts), NULL))
grid_g[rg$feature[rg$group == 'A'], ] <- A(rg, 'n_present_grid')[rg$group == 'A', ] / 30
expect_equal(grid_g, E$microbiome$A$prevalence, tolerance = 1e-15)


#--------------------------------------------------
# q2-feature-table: core sets at its 11 fractions (on the counts), and the
# seven-number summaries (of relative frequencies, q2's
# relative_frequency(): mieco's summaries are always relative abundances).
#--------------------------------------------------
for (nm in names(E$q2)) {

  Q <- E$q2[[nm]]
  x <- counts[subsets[[nm]], , drop = FALSE]
  n <- nrow(x)

  # q2's fraction 1 (every sample) is a number of samples here.
  expect_identical(Q$fractions[[11]], 1)
  pv  <- c(Q$fractions[-11], n)
  res <- core_features(x, prevalences = pv)
  expect_identical(A(res, 'prevalences'), pv, info = nm)
  expect_identical(A(core_features(x), 'prevalences'), Q$fractions[-11], info = nm)
  expect_identical(Q$min_count, Q$fractions * n, info = nm)

  nz <- by_feature(res, 'n_present', colnames(x))
  for (i in seq_along(Q$fractions)) {
    what <- sprintf('%s, fraction %s', nm, Q$fractions[[i]])
    # q2's own rule, non-zero in at least fraction * n samples in floating
    # point, gives its sets exactly.
    expect_identical(sort(colnames(x)[nz >= Q$min_count[[i]]]), sort(Q$core[[i]]), info = what)
    # mieco's rule rounds fraction * n, so it differs only where q2's
    # floating point lands above a whole number (0.85 * 60).
    r    <- core_features(x, prevalence = pv[[i]])
    mine <- sort(r$feature[r$core])
    k    <- mieco:::fr_need(pv[[i]], n)
    if (ceiling(Q$min_count[[i]]) == k) {
      expect_identical(mine, sort(Q$core[[i]]), info = what)
      expect_identical(A(res, 'core_sizes')[1, i], length(Q$core[[i]]), info = what)
    }
    else {
      expect_true(nm == 'all' && abs(Q$fractions[[i]] - 0.85) < 1e-12, info = what)
      expect_identical(k, 51)
      expect_identical(setdiff(mine, Q$core[[i]]), sort(colnames(x)[nz == 51]), info = what)
      expect_true(length(setdiff(mine, Q$core[[i]])) > 0, info = what)
      expect_identical(A(res, 'core_sizes')[1, i], length(mine), info = what)
    }
  }

  # The seven-number summaries of relative frequencies: R's
  # quantile(type = 7) and pandas' linear interpolation agree to rounding.
  qs <- A(res, 'quantiles')
  expect_identical(colnames(qs), colnames(Q$summary_rel))
  expect_identical(sort(rownames(Q$summary_rel)), sort(Q$core[[1]]), info = nm)
  qf <- qs[match(rownames(Q$summary_rel), res$feature), , drop = FALSE]
  expect_true(rel(qf, Q$summary_rel) < 1e-14, info = nm)
  expect_equal(res$median_abundance[match(rownames(Q$summary_rel), res$feature)],
               unname(Q$summary_rel[, '50%']), tolerance = 1e-14, info = nm)
  # q2's order: by the median, descending.
  med <- res$median_abundance[match(rownames(Q$summary_rel), res$feature)]
  expect_false(is.unsorted(rev(med)), info = nm)
}


#--------------------------------------------------
# Direct formulas on a dense table.
#--------------------------------------------------
set.seed(1)
x <- matrix(rpois(25 * 30, 2) * rbinom(25 * 30, 1, 0.4), 25, 30,
            dimnames = list(paste0('S', 1:25), paste0('F', 1:30)))
x[1, ]  <- x[1, ] + 1   # no empty sample
x[, 30] <- 0            # absent
x[, 29] <- 1:25         # in every sample
P <- x / rowSums(x)

d   <- c(0, 0.01, 0.05, 0.2)
res <- core_features(x, detection = 0.01, prevalence = 0.4, detections = d)
f   <- res$feature
expect_identical(A(res, 'detections'), d)
ge  <- function (t) if (t == 0) P > 0 else P >= t   # detected: inclusive, 0 non-zero
grid <- unname(sapply(d, function (t) colSums(ge(t))))[match(f, colnames(x)), ]
storage.mode(grid) <- 'integer'
expect_identical(A(res, 'n_present_grid'), grid)
expect_identical(res$n_present, as.integer(colSums(P >= 0.01)[f]))
expect_equal(res$prevalence, unname(colSums(P >= 0.01)[f]) / 25, tolerance = 1e-15)
expect_equal(res$mean_abundance, unname(colMeans(P)[f]), tolerance = 1e-14)
expect_equal(res$median_abundance, unname(apply(P, 2, stats::median)[f]), tolerance = 1e-15)
q <- t(apply(P[, f], 2, stats::quantile, probs = PROBS, names = FALSE))
expect_true(rel(unname(A(res, 'quantiles')), q) < 1e-14)
expect_identical(res$core, res$n_present >= 10)   # 0.4 * 25 = 10, inclusive
expect_identical(A(res, 'n_absent'), 1L)
expect_false('F30' %in% f)
expect_identical(nrow(res), 29L)
expect_equal(A(res, 'core_abundance'), rowSums(P[, f[res$core]]), tolerance = 1e-15)
# Order: core first, then prevalence and mean abundance, descending.
o <- order(!res$core, -res$prevalence, -res$mean_abundance)
expect_identical(o, seq_len(nrow(res)))
# core_sizes: detections x prevalences, from the grid.
cs <- A(res, 'core_sizes')
expect_identical(dim(cs), c(4L, 11L))
pv <- A(res, 'prevalences')
expect_identical(pv, sort(c(seq(0.5, 1, length.out = 11)[-11], 0.4)))
for (t in seq_along(d)) for (p in seq_along(pv)) {
  need <- max(1, ceiling(round(pv[[p]] * 25, 9)))
  expect_identical(cs[t, p], sum(colSums(ge(d[[t]])) >= need))
}
# A grid of fractions and numbers of samples: each asks for its own.
rm  <- core_features(x, prevalences = c(0.5, 20, 25, 0.1))
expect_identical(A(rm, 'prevalences'), c(0.1, 0.5, 20, 25))
expect_identical(A(rm, 'core_sizes')[1, ], vapply(c(3, 13, 20, 25), function (k) sum(colSums(x > 0) >= k), integer(1)))

# The inclusive boundary: present in exactly k of n samples is core at
# prevalence k / n.
for (k in c(5, 10, 13, 20, 25)) {
  r <- core_features(x, prevalence = if (k < 25) k / 25 else k)   # 1 would be one sample
  expect_identical(r$core, r$n_present >= k, info = k)
}
expect_identical(mieco:::fr_need(0.1, 3), 1)
# filter_features()' rule: 0 is none, a fraction rounded, 1 or more a count.
expect_identical(mieco:::fr_need(c(0, 0.5, 0.55, 0.85, 1, 7), 20), c(0, 10, 11, 17, 1, 7))
expect_identical(mieco:::fr_need(0.85, 60), 51)
expect_identical(mieco:::fr_need(0.1, c(3, 30, 31)), c(1, 3, 4))

# The inclusive detection: a feature exactly at `detection` is detected.
tt <- matrix(c(1, 3, 0, 2, 2, 0, 5, 5, 0), 3, 3, byrow = TRUE, dimnames = list(NULL, c('u', 'v', 'w')))
# u: 0.25, 0.5, 0.5;  v: 0.75, 0.5, 0.5.
rt <- core_features(tt, detection = 0.5, prevalence = 2)
expect_identical(sort(rt$feature[rt$core]), c('u', 'v'))
rt <- core_features(tt, detection = 0.5, prevalence = 3)
expect_identical(rt$feature[rt$core], 'v')
rt <- core_features(tt, detection = 5, prevalence = 1)
expect_identical(sort(rt$feature[rt$core]), c('u', 'v'))
rt <- core_features(tt, detection = 2, prevalence = 2 / 3)
expect_identical(sort(rt$feature[rt$core]), c('u', 'v'))
rt <- core_features(tt, detection = 3, prevalence = 2)
expect_identical(rt$feature[rt$core], 'v')

# The defaults: any read in at least half the samples.
r <- core_features(x)
expect_identical(A(r, 'detection'), 0)
expect_identical(A(r, 'prevalence'), 0.5)
expect_null(A(r, 'norm'))
expect_identical(r$core, r$n_present >= 13)
expect_identical(A(r, 'method'), 'core_features')
expect_identical(A(r, '.mieco')$title, 'Core features')
expect_identical(class(r), c('mieco', 'data.frame'))
expect_identical(A(r, '.mieco')$kind, c('core_features', 'features'))
expect_identical(A(r, '.mieco')$fn, 'core_features')
expect_identical(A(r, '.mieco')$plots, c('detection', 'curve', 'scatter'))
expect_identical(A(r, '.mieco')$norm, 'percent')
expect_identical(A(core_features(x, rep(c('a', 'b'), length.out = nrow(x))), '.mieco')$plots, c('groups', 'detection', 'curve', 'scatter'))
expect_identical(A(core_features(x, prevalence = 0.25), '.mieco')$history[[1]]$args, list(prevalence = 0.25))
expect_identical(names(r), c('feature', 'n_present', 'prevalence', 'mean_abundance', 'median_abundance', 'core'))
# The default grid: 0, then 19 values log-spaced from 0.001 to the
# largest relative abundance.
expect_equal(A(r, 'detections'), c(0, 10 ^ seq(-3, log10(max(P)), length.out = 19)), tolerance = 1e-15)
rc <- core_features(x, detection = 1)
expect_equal(A(rc, 'detections'), c(0, 10 ^ seq(0, log10(max(x)), length.out = 19)), tolerance = 1e-15)
expect_identical(by_feature(rc, 'n_present', colnames(x)), by_feature(r, 'n_present', colnames(x)))
# The summaries are of relative abundances whatever the kind of `detection`
# (a count here: the kernel's second pass).
expect_equal(rc$mean_abundance, unname(colMeans(P)[rc$feature]), tolerance = 1e-14)
expect_equal(rc$median_abundance, unname(apply(P, 2, stats::median)[rc$feature]), tolerance = 1e-15)
expect_true(rel(unname(A(rc, 'quantiles')), t(apply(P[, rc$feature], 2, stats::quantile, probs = PROBS, names = FALSE))) < 1e-14)
expect_identical(rc[c('mean_abundance', 'median_abundance')], r[c('mean_abundance', 'median_abundance')])
# Proportions give the counts' results with a share as `detection`.
rp <- core_features(P, detection = 0.05, detections = d)
r5 <- core_features(x, detection = 0.05, detections = d)
expect_identical(rp$feature, r5$feature)
expect_identical(rp$n_present, r5$n_present)
expect_equal(rp$mean_abundance, r5$mean_abundance, tolerance = 1e-14)
# `norm` is gone (2026-12-17): the abundances are always relative.
expect_false('norm' %in% names(formals(core_features)))
expect_error(core_features(x, norm = 'none'), 'unused argument')
expect_error(core_features(x, norm = 'percent'), 'unused argument')


#--------------------------------------------------
# The kernel: every output, against R; groups, negative detections and
# negative values (which the R functions never pass), an empty group.
#--------------------------------------------------
y <- x
y[2, 3] <- -2; y[5, 3] <- -0.5; y[7, 4] <- -1
grp <- rep(c(0L, 1L, -1L, 1L, 0L), 5)
det <- c(-1, 0, 1, 3, -0.6)
k   <- fp(y, 1L, 0L, grp, 3L, det, c(0, PROBS, 1), 1L)
expect_identical(names(k), c('n_present', 'sum', 'median', 'max', 'quantiles', 'n_samples'))
expect_identical(k$n_samples, c(10L, 10L, 0L))
for (g in 0:1) {
  yg <- y[grp == g, ]
  for (t in seq_along(det))
    expect_identical(k$n_present[g + 1, , t], as.integer(colSums(yg > det[[t]])), info = paste(g, t))
  expect_equal(k$sum[g + 1, ], unname(colSums(yg)), tolerance = 1e-15)
  expect_identical(k$median[g + 1, ], unname(apply(yg, 2, stats::median)))
  expect_identical(k$max[g + 1, ], unname(apply(yg, 2, max)))
  qg <- apply(yg, 2, stats::quantile, probs = c(0, PROBS, 1), names = FALSE)
  expect_identical(k$quantiles[g + 1, , ], unname(t(qg)))
}
expect_true(all(k$n_present[3, , ] == 0L))
expect_true(all(is.nan(k$median[3, ])) && all(is.nan(k$max[3, ])) && all(is.nan(k$quantiles[3, , ])))
expect_true(all(k$sum[3, ] == 0))
# An odd number of samples, and no quantiles.
k1 <- fp(y[1:7, ], 1L, 0L, rep(0L, 7), 1L, 0, numeric(0), 1L)
expect_identical(k1$median[1, ], unname(apply(y[1:7, ], 2, stats::median)))
expect_identical(dim(k1$quantiles), c(1L, 30L, 0L))
# Percent: each sample's share of its total.
k2 <- fp(x, 1L, 1L, rep(0L, 25), 1L, c(0, 0.05), numeric(0), 1L)
expect_identical(k2$n_present[1, , 2], as.integer(colSums(P > 0.05)))


#--------------------------------------------------
# Identical for any cpus, dense or sparse, either margin.
#--------------------------------------------------
set.seed(2)
big <- matrix(rpois(300 * 400, 0.5) * rbinom(300 * 400, 1, 0.6), 300, 400,
              dimnames = list(paste0('S', 1:300), paste0('F', 1:400)))
big[, 1] <- big[, 1] + 1L
bg  <- rep(c('a', 'b', 'c', NA), 75)
ref <- core_features(big, bg, detection = 0.01, cpus = 1L)
for (cpus in c(2L, 4L))
  expect_identical(core_features(big, bg, detection = 0.01, cpus = cpus), ref, info = cpus)
kref <- fp(big, 1L, 1L, rep(0:2, 100), 3L, c(0, 0.01, 0.1), PROBS, 1L)
for (cpus in c(2L, 4L))
  expect_identical(fp(big, 1L, 1L, rep(0:2, 100), 3L, c(0, 0.01, 0.1), PROBS, cpus), kref, info = cpus)
expect_identical(no_mieco(core_features(t(big), bg, detection = 0.01, margin = 2L, cpus = 2L)), no_mieco(ref))
expect_identical(fp(t(big), 2L, 1L, rep(0:2, 100), 3L, c(0, 0.01, 0.1), PROBS, 2L), kref)

if (requireNamespace('Matrix', quietly = TRUE)) {
  for (sp in list(
      Matrix::Matrix(big, sparse = TRUE),
      methods::as(Matrix::Matrix(big, sparse = TRUE), 'TsparseMatrix'),
      Matrix::t(Matrix::Matrix(big, sparse = TRUE)) )) {
    mg <- if (nrow(sp) == 300) 1L else 2L
    expect_identical(no_mieco(core_features(sp, bg, detection = 0.01, margin = mg, cpus = 2L)), no_mieco(ref), info = class(sp)[[1]])
    expect_identical(fp(sp, mg, 1L, rep(0:2, 100), 3L, c(0, 0.01, 0.1), PROBS, 2L), kref, info = class(sp)[[1]])
  }
}
if (requireNamespace('slam', quietly = TRUE)) {
  sl <- slam::as.simple_triplet_matrix(big)
  expect_identical(core_features(sl, bg, detection = 0.01, cpus = 2L), ref)
  expect_identical(fp(sl, 1L, 1L, rep(0:2, 100), 3L, c(0, 0.01, 0.1), PROBS, 2L), kref)
}
e <- stats::setNames(rep(NA_real_, 300), rownames(big))
u <- unlist(unname(A(ref, 'core_abundance')))
e[names(u)] <- u
expect_identical(ca_values(core_abundance(big, bg, detection = 0.01, cpus = 4L)), e[!is.na(bg)])
expect_identical(sum(!is.na(e)), 225L)


#--------------------------------------------------
# Groups: metadata, NA groups, a group of one sample.
#--------------------------------------------------
meta <- data.frame(row.names = rownames(x), site = rep(c('gut', 'skin', NA, 'oral', 'gut'), 5),
                   stringsAsFactors = FALSE)   # R < 4.0 would make a factor without 'nose'
meta$site[[3]] <- 'nose'   # one sample
r <- core_features(x, 'site', meta)
expect_identical(levels(r$group), c('gut', 'nose', 'oral', 'skin'))
expect_identical(A(r, 'n_samples'), c(gut = 10L, nose = 1L, oral = 5L, skin = 5L))
expect_identical(A(r, 'n_left_out'), 4L)
expect_identical(names(A(r, 'n_absent')), levels(r$group))
cab <- A(r, 'core_abundance')
expect_identical(names(cab), levels(r$group))
expect_identical(lengths(cab), c(gut = 10L, nose = 1L, oral = 5L, skin = 5L))
expect_identical(names(cab$nose), 'S3')
nose <- r[r$group == 'nose', ]
expect_true(all(nose$core) && all(nose$prevalence == 1))
expect_equal(cab$nose[[1]], 1, tolerance = 1e-15)
expect_identical(names(A(r, 'core_sizes')), levels(r$group))
# The same groups given as a vector, by name, in another order.
v <- stats::setNames(meta$site, rownames(meta))
expect_identical(no_mieco(core_features(x, rev(v))), no_mieco(r))
ca <- ca_values(core_abundance(x, 'site', meta))
expect_identical(names(ca), rownames(x)[!is.na(meta$site)])
expect_warning(core_abundance(x, 'site', meta), class = 'mieco_na_dropped')
expect_identical(ca[!is.na(ca)], unlist(unname(cab))[names(ca)[!is.na(ca)]])
expect_error(core_features(x, rep(NA, 25)), 'Every sample has a missing value')
expect_error(core_features(x, 'site', data.frame(row.names = rownames(x), site = rep(NA, 25))), "missing value (NA) in `data` column 'site'", fixed = TRUE)
expect_error(core_features(x, 'site', 'meta'), 'data.frame')
# `data` without row names: matched by position.
expect_identical(core_features(x, 'site', data.frame(site = meta$site)), r)


#--------------------------------------------------
# Edge cases.
#--------------------------------------------------
# One sample.
r <- core_features(x[1, , drop = FALSE])
expect_identical(nrow(r), sum(x[1, ] > 0))
expect_true(all(r$core) && all(r$prevalence == 1))
expect_identical(A(r, 'n_samples'), 1L)

# prevalence = 0: every feature is core; 1: those in one sample; 25: every sample.
r0 <- core_features(x, prevalence = 0)
expect_true(all(r0$core))
expect_equal(unname(A(r0, 'core_abundance')), rep(1, 25), tolerance = 1e-15)
r1 <- core_features(x, prevalence = 1)
expect_true(all(r1$core))
r25 <- core_features(x, prevalence = 25)
expect_identical(r25$feature[r25$core], names(which(colSums(x > 0) == 25)))
r26 <- core_features(x, prevalence = 26)   # more than the samples: no core
expect_false(any(r26$core))

# A detection at or above the largest value: an empty core.
re <- suppressWarnings(core_features(x, detection = 0.999))
expect_false(any(re$core))
expect_true(all(re$n_present == 0))
expect_true(all(A(re, 'core_abundance') == 0))
expect_true(any(grepl('0 of 29 features, >= 99.9% of the sample in >= 50% of samples (13 of 25)', capture.output(print(re)), fixed = TRUE)))
expect_true(all(core_abundance(x, detection = 0.999) == 0))

# Zero-total samples are left out, with a warning.
xz <- x
xz[c(4, 9), ] <- 0
rz <- suppressWarnings(core_features(xz))
expect_warning(core_features(xz), "Left out 2 samples whose values are all 0: 'S4', 'S9'.", fixed = TRUE)
expect_identical(A(rz, 'n_samples'), 23L)
expect_identical(A(rz, 'n_left_out'), 2L)
expect_true(all(is.na(A(rz, 'core_abundance')[c('S4', 'S9')])))
expect_identical(rz$n_present, core_features(x[-c(4, 9), ])$n_present)
xz1 <- xz
xz1[4, ] <- x[4, ]
expect_warning(core_features(xz1), 'Left out 1 sample whose')
xz0 <- x
xz0[] <- 0
expect_error(core_features(xz0), 'Every sample in `counts` is empty')
# A group whose samples are all empty: no rows for it.
gz <- rep('a', 25); gz[c(4, 9)] <- 'b'
rg_empty <- suppressWarnings(core_features(xz, gz))
expect_warning(core_features(xz, gz), 'Left out 2')
expect_identical(A(rg_empty, 'n_samples'), c(a = 23L, b = 0L))
expect_false('b' %in% rg_empty$group)
expect_identical(A(rg_empty, 'core_abundance')$b, c(S4 = NA_real_, S9 = NA_real_))
expect_true(all(A(rg_empty, 'core_sizes')$b == 0L))
# Unnamed samples and features.
xu <- unname(x)
ru <- suppressWarnings(core_features(rbind(xu, 0)))
expect_warning(core_features(rbind(xu, 0)), "Left out 1 sample whose values are all 0: '26'.", fixed = TRUE)
expect_identical(ru$feature[[1]], '29')
expect_null(names(A(ru, 'core_abundance')))
# Logical tables.
expect_identical(by_feature(core_features(x > 0), 'n_present', colnames(x)), by_feature(core_features(x), 'n_present', colnames(x)))

# Invalid arguments.
expect_error(core_features(x, detection = -0.1), '`detection` must be a single number of at least 0')
expect_error(core_features(x, detection = c(0, 0.1)), '`detection` must be')
expect_error(core_features(x, detection = NA), '`detection` must be')
expect_error(core_features(x, detection = -1), 'of at least 0')
expect_error(core_features(x, prevalence = 1.5), 'whole number of samples')
expect_error(core_features(x, prevalence = -0.5), '`prevalence` must be a single number of at least 0')
expect_error(core_features(x, prevalence = '0.5'), '`prevalence` must be')
expect_error(core_features(x, detections = c(0, -2)), '`detections` must be NULL or numbers of at least 0')
expect_error(core_features(x, detections = c(0.5, 2)), '`detections` mixes fractions')
expect_error(core_features(x, detection = 0.01, detections = c(0, 5)), 'must be of one kind')
expect_error(core_features(x, detection = 5, detections = c(0, 0.5)), 'must be of one kind')
expect_error(core_features(x, detections = numeric(0)), '`detections` must be')
expect_error(core_features(x, prevalences = c(0.5, 2.5)), '`prevalences` must be NULL or numbers of at least 0')
expect_error(core_features(x, prevalences = 'a'), '`prevalences` must be')
xn <- x; xn[1] <- NA
expect_error(core_features(xn), 'NA, NaN, or infinite')
xn[1] <- -1
expect_error(core_features(xn), 'negative')
expect_error(core_features(matrix(letters[1:4], 2)), 'numeric')
expect_error(core_features(x, margin = 3), '`margin`')
expect_error(core_abundance(x, detection = -2), '`detection`')
expect_error(core_abundance(x, prevalence = 2.5), '`prevalence`')
# core_abundance() has no `norm` (its values are always shares).
expect_false('norm' %in% names(formals(core_abundance)))
expect_error(core_abundance(x, norm = 'none'), 'unused argument')
# Detections given: sorted and with `detection` added.
r <- core_features(x, detection = 0.02, prevalence = 0.3, detections = c(0.1, 0), prevalences = c(1, 0.2))
expect_identical(A(r, 'detections'), c(0, 0.02, 0.1))
expect_identical(A(r, 'prevalences'), c(0.2, 0.3, 1))
# Equal tables with no values above 0.001 (or 1, for counts): the grid is 0
# and `detection`.
expect_identical(A(core_features(x > 0, detection = 1), 'detections'), c(0, 1))
# Shares of 1 are counts: the grid ends below 1.
expect_identical(A(core_features(diag(2000)[1:3, ]), 'detections'), c(0, 10 ^ seq(-3, log10(mieco:::ac_below(1)), length.out = 19)))


#--------------------------------------------------
# Printing.
#--------------------------------------------------
r   <- core_features(x, detection = 0.01)
out <- capture.output(print(r))
expect_true(grepl(sprintf('Core features: %d of 29 features, >= 1%% of the sample in >= 50%% of samples (13 of 25)', sum(r$core)),
                  paste(out, collapse = '\n'), fixed = TRUE))
out <- capture.output(print(core_features(x, 'site', meta, prevalence = 0.25, detection = 2)))
expect_true(any(grepl('Core features, >= 2 in >= 25% of samples:', out, fixed = TRUE)))
expect_true(any(grepl('  nose: [0-9]+ of [0-9]+ \\(1 sample\\)', out)))
expect_true(any(grepl('  gut: [0-9]+ of [0-9]+ \\(10 samples\\)', out)))
attr(r, '.mieco')$title <- 'My core'
expect_true(any(grepl('My core: ', capture.output(print(r)), fixed = TRUE)))
# Without its attributes: the title alone.
expect_identical(mieco:::core_features_label(r[1:3, ]), 'My core: 1 of 3 features, >= 1% of the sample in >= 50% of samples (13 of 25)')
r0 <- r
attr(r0, 'prevalence') <- NULL
expect_identical(mieco:::core_features_label(r0), 'My core')
attr(r0, '.mieco') <- NULL
expect_identical(mieco:::core_features_label(r0), 'Core features')
expect_identical(mieco:::core_pct(0.125), '12.5%')
expect_identical(mieco:::fr_det_label(c(0, 0.0012, 3, 2.5)), c('0', '0.12%', '3', '2.5'))


#--------------------------------------------------
# Plots.
#--------------------------------------------------
titles <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  v <- withVisible(plot(x, ...))
  expect_identical(v$value, x)
  expect_false(v$visible)
  txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
    a <- unlist(op[[2]], recursive = TRUE)
    a[vapply(a, is.character, logical(1))]
  }))
  gsub('\n', ' ', unique(unlist(txt)))
}

r  <- core_features(x, detection = 0.01)
rg <- core_features(x, 'site', meta)
expect_true('Core features' %in% titles(r))
expect_true('Core features' %in% titles(r, 'curve'))
expect_true('Core features' %in% titles(r, 'scatter'))
expect_true('Core features' %in% titles(rg))
expect_true('Core features' %in% titles(rg, 'detection', group = 'oral'))
expect_true('Core features' %in% titles(rg, 'detection', group = 2))
expect_true('Core features' %in% titles(rg, 'curve'))
expect_true('Core features' %in% titles(rg, 'scatter'))
expect_true(any(grepl('4 samples left out', titles(rg, 'scatter'))))
expect_true(any(grepl('1 sample left out', titles(suppressWarnings(core_features(xz1)), 'scatter'))))
expect_true(any(grepl('group oral', titles(rg, 'detection', group = 'oral'))))
expect_true(any(grepl('core (bold): >= 1% of the sample in >= 50% of samples (13 of 25)', titles(r), fixed = TRUE)))
expect_identical(sum(colnames(mieco::ex_counts) %in% titles(core_features(mieco::ex_counts), n_features = 2)), 2L)
expect_true('x' %in% titles(r, main = 'x'))
expect_true('Detection limit (share of the sample)' %in% titles(core_features(x)))
expect_true('Detection limit' %in% titles(rc))
expect_true('Detected: > 0' %in% titles(rg, 'curve'))
expect_true(any(grepl('>= 1%', titles(r, 'curve'), fixed = TRUE)))
expect_true('Prevalence threshold (share of samples)' %in% titles(r, 'curve'))
expect_true(length(titles(core_features(x, prevalences = c(0.5, 25)), 'curve')) > 0)
expect_true(any(grepl('Core \\(dots\\)', titles(rg))))
expect_true(length(titles(core_features(x, detections = 0.5), 'curve')) > 0)
expect_true(length(titles(r, col = grDevices::gray.colors(10))) > 0)
attr(r, '.mieco')$title <- 'My core'
expect_true('My core' %in% titles(r))

# Statistics in the subtitle, notes in the caption (grey): the texts the
# plot draws with text() or mtext(), sorted by colour.
heads <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  plot(x, ...)
  out <- list(sub = character(0), caption = character(0))
  for (cl in grDevices::recordPlot()[[1]]) {
    a  <- cl[[2]]
    nm <- a[[1]]$name
    if (!nm %in% c('C_text', 'C_mtext')) next
    lab <- if (nm == 'C_text') a[[3]] else a[[2]]
    col <- if (nm == 'C_text') a[[9]] else a[[10]]
    k   <- if (identical(col, 'grey30')) 'caption' else 'sub'
    if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
  }
  out
}
# No statistics: no subtitle; the samples, the core's definition and the
# samples left out in the caption.
h <- heads(rg, 'detection', group = 'oral')
expect_true(any(grepl('^[0-9]+ samples; group oral; .*core [(]bold[)]: > 0 in >= 50% of samples', h$caption)))
expect_true(any(grepl('^Core [(]dots[)]: > 0 in >= 50% of samples', heads(rg)$caption)))
expect_true(any(grepl('4 samples left out', heads(rg, 'scatter')$caption)))
expect_true(any(grepl('4 samples left out', heads(rg, 'curve')$caption)))
expect_true('Mine' %in% heads(rg, caption = 'Mine')$caption)

grDevices::pdf(NULL)
expect_error(plot(r[1:3, ]), 'lost the attributes')
expect_error(plot_groups(r), 'cannot draw')
expect_error(mieco:::plot_mieco_core_features(r, 'groups'), 'only for a result made with `groups`')
expect_identical(plot_groups(rg), rg)
expect_identical(plot_detection(rg, group = 'oral'), rg)
expect_identical(plot_curve(r), r)
expect_identical(plot_scatter(r), r)
expect_error(plot(r, 'bars'))
expect_error(mieco:::plot_mieco_core_features(r, 'bars'), "'arg' should be one of")
expect_error(plot(r, group = 'a'), 'only for a result made with `groups`')
expect_error(plot(rg, group = 'mouth'), '`group` must name one group')
expect_error(plot(rg, group = 1:2), '`group` must name one group')
expect_error(plot(r, n_features = 0), '`n_features` must be at least 1')
expect_error(plot(rg_empty, 'detection', group = 'b'), "no features to plot in group 'b'")
expect_error(plot(core_features(x, 'site', meta, detection = 0.999)), 'no core features')
grDevices::dev.off()


# Tests of core abundance name it, in titles and the methods paragraph.
ca  <- core_abundance(mieco::ex_counts)
grp <- rep(c('a', 'b'), length.out = length(ca))
ka  <- alpha_kruskal(ca, grp)
expect_identical(get_mieco(ka, 'title'), 'Kruskal-Wallis Test of Core Abundance')
expect_true(grepl('Core Abundance was tested by Kruskal-Wallis Test', methods_text(ka)[['text']], fixed = TRUE))
expect_identical(get_mieco(alpha_test(ca, 'wilcoxon', grp), 'title'), 'Wilcoxon Rank-Sum Test of Core Abundance')
