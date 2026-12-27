# (Validation tier. The build tier's tests/full/build/test-core_features.r has the rest.)
source('../figure_parts.r', local = TRUE)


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

E <- readRDS(file.path('..', 'expected', 'core_features.rds'))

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
  expect_true(rel(A(res, 'detections'), M$detections) < 1e-9, info = nm)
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
  own  <- res
  attr(own, 'n_present_grid') <- P * n
  rows <- figure_marks(figure_of(own, 'detection', n_features = 30), 'y-axis', 'text')[[1]]
  top  <- match(rows$label[order(-rows$y)], res$feature)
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
ge  <- function (t) if (t == 0) P > 0 else P >= t   # detected: inclusive, 0 non-zero
# core_sizes: detections x prevalences, from the grid.
cs <- A(res, 'core_sizes')
pv <- A(res, 'prevalences')
for (t in seq_along(d)) for (p in seq_along(pv)) {
  need <- max(1, ceiling(round(pv[[p]] * 25, 9)))
  expect_identical(cs[t, p], sum(colSums(ge(d[[t]])) >= need))
}
# A grid of fractions and numbers of samples: each asks for its own.
rm  <- core_features(x, prevalences = c(0.5, 20, 25, 0.1))


#--------------------------------------------------
# The kernel: every output, against R; groups, negative detections and
# negative values (which the R functions never pass), an empty group.
#--------------------------------------------------
y <- x
y[2, 3] <- -2; y[5, 3] <- -0.5; y[7, 4] <- -1
grp <- rep(c(0L, 1L, -1L, 1L, 0L), 5)
det <- c(-1, 0, 1, 3, -0.6)
k   <- fp(y, 1L, 0L, grp, 3L, det, c(0, PROBS, 1), 1L)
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
