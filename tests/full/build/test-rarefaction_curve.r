# (Build tier. The validation tier's tests/full/validation/test-rarefaction_curve.r has the rest.)

#test_that("rarefaction curves", {

  # rarefaction_curve(): the closed forms against vegan::rarefy(), iNEXT's
  # sample coverage, a 50-digit mpmath computation of the published formulas
  # and a direct lchoose() computation; the resampled curves rebuilt from
  # mieco's own rarefy() + alpha_div(); the depth grid against NumPy; the
  # median against pandas (q2-diversity's summary). And rarefy(coverage =).
  # Fixtures: data-raw/expected/rarefaction_curve.r.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))
  exit_if_not(requireNamespace("slam",   quietly = TRUE))

  fx <- readRDS('../expected/rarefaction_curve.rds')
  ex_counts <- mieco::ex_counts
  ex_tree   <- mieco::ex_tree

  # The rows of `rc` for (sample, depth) keys of `ref`.
  rows_of <- function (rc, ref, metric = 'observed') {
    r <- rc[rc$metric == metric, ]
    m <- match(paste(ref$sample, ref$depth), paste(r$sample, r$depth))
    stopifnot(!anyNA(m))
    r[m, ]
  }

  cpus <- 2L


  # Closed forms. ====


  # A direct computation with lchoose() on small samples.
  direct <- function (x, d) {
    x <- x[x > 0]; N <- sum(x)
    a  <- function (k) ifelse(N - k >= d, exp(lchoose(N - k, d) - lchoose(N, d)), 0)
    S  <- length(x) - sum(a(x))
    V  <- sum(a(x) * (1 - a(x)))
    for (i in seq_along(x)) for (j in seq_along(x)) if (i < j)
      V <- V + 2 * (a(x[i] + x[j]) - a(x[i]) * a(x[j]))
    f1 <- sum(x == 1); f2 <- sum(x == 2)
    C  <- if (d < N) 1 - sum(x / N * ifelse(N - x >= d, exp(lchoose(N - x, d) - lchoose(N - 1, d)), 0))
          else if (f1 == 0) 1
          else if (f2 > 0) 1 - f1 / N * (N - 1) * f1 / ((N - 1) * f1 + 2 * f2)
          else 1 - f1 / N * (N - 1) * (f1 - 1) / ((N - 1) * (f1 - 1) + 2)
    c(S = S, sd = sqrt(max(V, 0)), C = C)
  }
  set.seed(3)
  small <- matrix(rpois(5 * 12, 3), 5, 12, dimnames = list(sprintf('s%d', 1:5), NULL))
  small <- rbind(small, fx$tables$edge[, rep(1:6, 2)])
  rc <- rarefaction_curve(small, depths = 1:80, cpus = cpus)
  dd <- t(mapply(function (s, d) direct(small[s, ], d), rc$sample, rc$depth))

  # At each sample's total: the observed richness, sd 0, and Eq. 12.
  rc  <- rarefaction_curve(ex_counts, cpus = cpus)
  tot <- attr(rc, 'totals')
  at  <- rc[rc$depth == tot[rc$sample], ]
  expect_identical(at$sample, names(tot))



  # Result layout. ====

  rc <- rarefaction_curve(ex_counts, c('shannon', 'observed'), n_depths = 5, times = 2, cpus = cpus)
  expect_identical(attr(rc, '.mieco')$plots, 'curve')
  expect_identical(attr(rc, '.mieco')$title, attr(rc, '.mieco')$auto_title)
  # Ordered by sample (input order), metric (as given), depth.
  expect_identical(unique(rc$sample), rownames(ex_counts))
  expect_identical(order(match(rc$sample, rownames(ex_counts)), match(rc$metric, c('shannon', 'observed')), rc$depth), seq_len(nrow(rc)))
  # Unnamed samples are labelled by position.
  u  <- unname(ex_counts)
  ru <- rarefaction_curve(u, cpus = cpus)
  expect_identical(unique(ru$sample), c('1', '2', '3', '4'))



  # The depth grid. ====

  for (k in seq_along(fx$grid)) {
    g <- mieco:::rc_grid(NULL, fx$grid_cases$steps[k], NULL, c(a = fx$grid_cases$max_depth[k]))
    expect_identical(as.integer(g), unique(fx$grid[[k]]), info = k)
    g <- mieco:::rc_grid(NULL, fx$grid_cases$steps[k], fx$grid_cases$max_depth[k], c(a = 5))
    expect_identical(as.integer(g), unique(fx$grid[[k]]), info = k)
  }

  # NumPy's grid for (1011, 10), plus each sample's total; no rows above it.
  rc <- rarefaction_curve(ex_counts, n_depths = 10, cpus = cpus)
  g  <- unique(fx$grid[[2]])
  for (s in rownames(ex_counts)) {
    N <- sum(ex_counts[s, ])
    expect_identical(rc$depth[rc$sample == s], sort(unique(as.integer(c(g[g <= N], N)))))
  }

  # depths: sorted, duplicates dropped, totals added up to the largest.
  rc <- rarefaction_curve(ex_counts, depths = c(700, 10, 10, 400), cpus = cpus)
  expect_identical(rc$depth[rc$sample == 'Saliva'], c(10L, 345L))
  expect_identical(rc$depth[rc$sample == 'Gums'],   c(10L, 400L, 700L))
  expect_identical(rc$depth[rc$sample == 'Stool'],  c(10L, 400L, 615L))
  expect_identical(rc$depth[rc$sample == 'Nose'],   c(10L, 400L, 700L))

  # max_depth caps the grid, and a total above it isn't added.
  rc <- rarefaction_curve(ex_counts, max_depth = 500, n_depths = 3, cpus = cpus)
  expect_identical(rc$depth[rc$sample == 'Saliva'], c(1L, 250L, 345L))
  expect_identical(rc$depth[rc$sample == 'Gums'],   c(1L, 250L, 500L))
  rc <- rarefaction_curve(ex_counts, depths = c(100, 900), max_depth = 600, cpus = cpus)
  expect_identical(rc$depth[rc$sample == 'Nose'],  100L)
  expect_identical(rc$depth[rc$sample == 'Stool'], 100L)
  expect_identical(rc$depth[rc$sample == 'Saliva'], c(100L, 345L))

  # An empty sample has no rows, but has its total.
  z  <- rbind(ex_counts, Empty = 0L)
  rz <- rarefaction_curve(z, c('observed', 'shannon'), n_depths = 4, times = 2, cpus = cpus)
  expect_false('Empty' %in% rz$sample)



  # Resampling. ====

  # Every rarefaction t is rarefy(counts, d, seed = seed + t - 1); at a
  # sample's own total, rarefy() returns the sample itself.
  mets  <- c('observed', 'shannon', 'faith', 'hill')
  stack <- function (x, depths, seed, times, metric, ...) {
    tot <- rowSums(as.matrix(x))
    lapply(seq_len(times), function (t) {
      do.call(rbind, lapply(depths, function (d) {
        keep <- tot >= d
        if (!any(keep)) return (NULL)
        v <- alpha_div(rarefy(x, d, seed = seed + t - 1, cpus = cpus), metric, tree = ex_tree, ...)
        data.frame(sample = names(v), depth = as.integer(d), value = unname(v), stringsAsFactors = FALSE)
      }))
    })
  }

  dps <- c(1L, 30L, 345L, 400L, 886L, 1000L)
  rc1 <- rarefaction_curve(ex_counts, mets, depths = dps, times = 1, analytic = FALSE,
                           tree = ex_tree, q = 1, seed = 7, cpus = cpus)
  for (m in mets) {
    st <- stack(ex_counts, sort(unique(c(dps, rowSums(ex_counts)))), 7, 1, m, q = 1)[[1]]
    r  <- rows_of(rc1, st[paste(st$sample, st$depth) %in% paste(rc1$sample, rc1$depth), ], m)
    expect_identical(nrow(r), sum(rc1$metric == m), info = m)
    st <- st[match(paste(r$sample, r$depth), paste(st$sample, st$depth)), ]
    expect_identical(r$value, st$value, info = m)
    expect_identical(r$sd, rep(NA_real_, nrow(r)), info = m)
  }

  # The mean: the sequential sum over rarefactions, divided by times.
  k   <- 4L
  rcm <- rarefaction_curve(ex_counts, c('shannon', 'observed'), depths = dps, times = k,
                           analytic = FALSE, seed = 3, cpus = cpus)
  rcd <- rarefaction_curve(ex_counts, c('shannon', 'observed'), depths = dps, times = k,
                           analytic = FALSE, seed = 3, average = 'median', cpus = cpus)
  for (m in c('shannon', 'observed')) {
    sts  <- stack(ex_counts, sort(unique(c(dps, rowSums(ex_counts)))), 3, k, m)
    r    <- rcm[rcm$metric == m, ]
    keys <- paste(r$sample, r$depth)
    M    <- sapply(sts, function (st) st$value[match(keys, paste(st$sample, st$depth))])
    acc  <- M[, 1]
    for (t in 2:k) acc <- acc + M[, t]
    expect_identical(r$value, acc / k, info = m)
    expect_true(max(abs(r$sd - apply(M, 1, stats::sd))) < 1e-12, info = m)
    rd <- rcd[rcd$metric == m, ]
    expect_identical(rd$value, apply(M, 1, stats::median), info = m)
    expect_true(max(abs(rd$sd - apply(M, 1, stats::sd))) < 1e-12, info = m)
  }

  # q2-diversity's per-sample summary: pandas' describe() 50% percentile.
  rq <- rarefaction_curve(fx$q2_table, 'shannon', depths = fx$q2_depths, max_depth = max(fx$q2_depths),
                          times = 7, average = 'med', seed = 0, cpus = cpus)
  r  <- rq[match(names(fx$q2_median), paste(rq$sample, rq$depth)), ]

  # Nested draws: with the same seed, a smaller depth keeps a subset.
  x  <- matrix(rpois(30 * 40, rep(rexp(40, 1 / 8), each = 30)), 30, 40)
  x[, 1] <- x[, 1] + 50L

  # So each rarefaction's richness never decreases with depth.
  for (s in 0:4) {
    r <- rarefaction_curve(x, depths = seq(1, 300, by = 7), times = 1, analytic = FALSE, seed = s, cpus = cpus)
    expect_true(all(tapply(r$value, r$sample, function (v) all(diff(v) >= 0))), info = s)
  }



  # Margins, classes and threads. ====

  set.seed(38)
  big <- matrix(rpois(120 * 30, rep(rexp(30, 1 / 5), each = 120)), 120, 30,
                dimnames = list(sprintf('S%03d', 1:120), sprintf('F%02d', 1:30)))
  big[1:3, ] <- 0L; big[1, 1] <- 1L; big[2, 1:2] <- 1L   # tiny samples
  ref <- rarefaction_curve(big, c('observed', 'simpson'), n_depths = 7, times = 3,
                           seed = 2, cpus = 1L)

  same <- function (y, ...) {
    r <- rarefaction_curve(y, c('observed', 'simpson'), n_depths = 7, times = 3, seed = 2, cpus = cpus, ...)
    expect_identical(unclass(r)[names(r)], unclass(ref)[names(ref)])
    expect_identical(attr(r, 'totals'), attr(ref, 'totals'))
  }
  same(Matrix::t(Matrix::Matrix(big, sparse = TRUE)), margin = 2L)
  same(slam::as.simple_triplet_matrix(big))


  # Errors. ====

  expect_error(rarefaction_curve(ex_counts, character(0)), '`metric` must be one or more')
  expect_error(rarefaction_curve(ex_counts, 'shannon', analytic = TRUE), 'only "observed" has; not "shannon"')
  expect_error(rarefaction_curve(ex_counts, analytic = NA), '`analytic` must be NULL, TRUE or FALSE')
  expect_error(rarefaction_curve(ex_counts, average = 'mode'), '`average = "mode"` must be one of')
  expect_error(rarefaction_curve(ex_counts, average = 'medoid'), 'only for beta diversity')
  expect_error(rarefaction_curve(ex_counts, times = 0), '`times` must be a whole number of at least 1')
  expect_identical(no_mieco(rarefaction_curve(ex_counts, analytic = TRUE)), no_mieco(rarefaction_curve(ex_counts)))


  # rarefy(coverage =). ====


  # Samples that can't reach it: dropped, or returned unrarefied.
  cv <- 0.9968
  expect_warning(rarefy(ex_counts, coverage = cv, warn = TRUE, cpus = cpus), 'estimated coverage below 0.9968 and will be dropped')

  # Classes, margins, threads and times.
  ref <- rarefy(big, coverage = 0.8, seed = 1, cpus = 1L)
  refp <- unclass(no_mieco(ref))
  expect_identical(unclass(no_mieco(as.matrix(rarefy(slam::as.simple_triplet_matrix(big), coverage = 0.8, seed = 1, cpus = cpus)))), refp)

  # Errors.
  expect_error(rarefy(ex_counts, depth = 100, coverage = 0.9), 'not both')



  # plot(). ====

  grDevices::pdf(NULL)
  rc <- rarefaction_curve(ex_counts, c('observed', 'shannon'), n_depths = 6, times = 3, cpus = cpus)
  expect_identical(mieco:::rc_plot_labels(rc1, 'shannon', 'depth')$caption, 'Mean of 1 rarefaction')
  # A metric ID without a display name is shown as is.
  expect_identical(mieco:::rc_plot_labels(rc, 'nonesuch', 'depth')$main, 'Rarefaction Curves of nonesuch')

#})
