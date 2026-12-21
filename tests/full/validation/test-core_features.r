# (Validation tier. The build tier's tests/full/build/test-core_features.r has the rest.)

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
rc <- core_features(x, detection = 1)
expect_true(rel(unname(A(rc, 'quantiles')), t(apply(P[, rc$feature], 2, stats::quantile, probs = PROBS, names = FALSE))) < 1e-14)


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


#--------------------------------------------------
# Groups: metadata, NA groups, a group of one sample.
#--------------------------------------------------
meta <- data.frame(row.names = rownames(x), site = rep(c('gut', 'skin', NA, 'oral', 'gut'), 5),
                   stringsAsFactors = FALSE)   # R < 4.0 would make a factor without 'nose'
meta$site[[3]] <- 'nose'   # one sample


#--------------------------------------------------
# Edge cases.
#--------------------------------------------------


# Zero-total samples are left out, with a warning.
xz <- x
xz[c(4, 9), ] <- 0
xz1 <- xz
xz1[4, ] <- x[4, ]


#--------------------------------------------------
# Printing.
#--------------------------------------------------
r   <- core_features(x, detection = 0.01)
attr(r, '.mieco')$title <- 'My core'
expect_true(any(grepl('My core: ', capture.output(print(r)), fixed = TRUE)))
# Without its attributes: the title alone.
expect_identical(mieco:::core_features_label(r[1:3, ]), 'My core: 1 of 3 features, >= 1% of the sample in >= 50% of samples (13 of 25)')
r0 <- r
attr(r0, 'prevalence') <- NULL
attr(r0, '.mieco') <- NULL
expect_identical(mieco:::core_features_label(r0), 'Core features')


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
expect_true('Core features' %in% titles(rg, 'curve'))
expect_true(any(grepl('4 samples left out', titles(rg, 'scatter'))))
expect_true(any(grepl('1 sample left out', titles(suppressWarnings(core_features(xz1)), 'scatter'))))
expect_true(any(grepl('group oral', titles(rg, 'detection', group = 'oral'))))
expect_true(any(grepl('core (bold): >= 1% of the sample in >= 50% of samples (13 of 25)', titles(r), fixed = TRUE)))
expect_identical(sum(colnames(mieco::ex_counts) %in% titles(core_features(mieco::ex_counts), n_features = 2)), 2L)
expect_true('x' %in% titles(r, main = 'x'))
expect_true('Detection limit (share of the sample)' %in% titles(core_features(x)))
expect_true('Detected: > 0' %in% titles(rg, 'curve'))
expect_true(any(grepl('>= 1%', titles(r, 'curve'), fixed = TRUE)))
expect_true('Prevalence threshold (share of samples)' %in% titles(r, 'curve'))
expect_true(length(titles(core_features(x, prevalences = c(0.5, 25)), 'curve')) > 0)
expect_true(any(grepl('Core \\(dots\\)', titles(rg))))
expect_true(length(titles(core_features(x, detections = 0.5), 'curve')) > 0)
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
expect_true('Mine' %in% heads(rg, caption = 'Mine')$caption)
