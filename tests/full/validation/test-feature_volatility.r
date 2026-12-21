# (Validation tier. The build tier's tests/full/build/test-feature_volatility.r has the rest.)

# feature_volatility(), against q2-longitudinal 2026.10.0's and
# q2-sample-classifier 2026.10.0's own functions (fixtures from
# data-raw/expected/feature_volatility.py, with scikit-learn 1.9.1) and
# direct R implementations.

E    <- readRDS(file.path('..', 'expected', 'feature_volatility.rds'))
meta <- E$meta
cnt  <- E$counts
fv_details <- mieco:::feature_volatility_details

max_cpus <- 4L

rel_diff <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300))



#--------------------------------------------------
# q2's pipeline, with and without RFE, given its random_state: the same
# split, RFECV scores and selection, forest importances and held-out
# predictions, exactly; the same top features and statistics.
#--------------------------------------------------
for (cs in E$cases) {

  rfe  <- !is.null(cs$rfe)
  info <- paste('random_state', cs$random_state, if (rfe) 'RFE')
  fv <- fv_details(cnt, 'subject', 'state', 'group', data = meta, n_features = Inf,
                   norm = 'none', rfe = rfe, numpy_random_state = cs$random_state, cpus = 1L)
  smp <- rownames(cnt)

  # RFECV: its scores for each number of features, each fold's exactly, and
  # the features it keeps (ranking 1).
  if (rfe) {
    expect_identical(fv$rfe$ranking, cs$rfe$ranking, info = info)
    sc <- fv$rfe$scores
    expect_identical(names(sc), names(cs$rfe$scores), info = info)
    expect_identical(sc$n_features, cs$rfe$scores$n_features, info = info)
    for (k in names(sc)[-1])
      expect_equal(sc[[k]], cs$rfe$scores[[k]], tolerance = 1e-12, info = paste(info, k))
    expect_identical(sort(fv$features$feature), names(which(cs$rfe$ranking == 1L)), info = info)
    imp <- fv$forest$importance
    expect_true(all(imp$impurity[cs$rfe$ranking[imp$feature] > 1L] == 0), info = info)
    # The same from a sparse table (a CSC forest, as scikit-learn grows from q2's).
    fs <- fv_details(cnt, 'subject', 'state', 'group', data = meta, n_features = Inf,
                     norm = 'none', rfe = TRUE, numpy_random_state = cs$random_state, sparse = TRUE, cpus = 2L)
    expect_identical(fs$rfe, fv$rfe, info = info)
    expect_identical(fs$features, fv$features, info = info)
  }
  else {
    expect_null(fv$rfe)
  }

  expect_identical(smp[fv$split$train], cs$train, info = info)
  expect_identical(smp[fv$split$test], cs$test, info = info)

  # Importances, in q2's order.
  ft <- fv$features
  expect_identical(ft$feature, names(cs$importance), info = info)
  expect_equal(ft$importance, unname(cs$importance), tolerance = 1e-12, info = info)

  # The held-out samples' predictions and accuracy.
  pr <- fv$predictions
  expect_identical(sort(pr$sample), sort(cs$test), info = info)
  expect_identical(pr$sample, smp[sort(match(cs$test, smp))], info = info)
  expect_equal(pr$predicted[match(cs$test, pr$sample)], cs$predicted, tolerance = 1e-12, info = info)
  expect_equal(pr$observed, meta[pr$sample, 'state'], info = info)
  pf <- fv$performance
  expect_equal(pf[['mse']], cs$accuracy[['mse']], tolerance = 1e-12, info = info)
  expect_equal(pf[['r']], cs$accuracy[['r']], tolerance = 1e-12, info = info)
  expect_equal(pf[['r']]^2, cs$accuracy[['r2']], tolerance = 1e-12, info = info)
  expect_equal(pf[['slope']], cs$accuracy[['slope']], tolerance = 1e-12, info = info)
  expect_equal(pf[['intercept']], cs$accuracy[['intercept']], tolerance = 1e-12, info = info)

  # _importance_filtering() and _summarize_feature_stats(): all features, and the top 10.
  for (k in c('all', '10')) {
    ref <- cs[[paste0('stats_', k)]]
    res <- if (k == 'all') ft else
      fv_details(cnt, 'subject', 'state', 'group', data = meta, n_features = 10,
                 norm = 'none', rfe = rfe, numpy_random_state = cs$random_state, cpus = 1L)$features
    expect_identical(names(res), names(ref), info = info)
    expect_identical(res$feature, ref$feature, info = paste(info, k))
    for (col in names(ref)[-1])
      expect_true(rel_diff(res[[col]], ref[[col]]) < 1e-12, info = paste(info, k, col))
  }
}



#--------------------------------------------------
# The PCG result, without RFE.
#--------------------------------------------------
fv <- feature_volatility(cnt, 'subject', 'state', 'group', data = meta, n_features = 8,
                         rfe = FALSE, cpus = 1L)

# The split: ceiling(0.2 * 78) = 16 held out.
s <- fv$samples
expect_identical(s$sample, rownames(cnt))
expect_identical(sort(fv$forest$predictions$sample), sort(s$sample[s$set == 'train']))
expect_identical(fv$predictions$sample, s$sample[s$set == 'test'])

# Relative abundances of the kept features.
rel <- cnt / rowSums(cnt)

# The statistics, as R computes them.
for (f in fv$features$feature) {
  v  <- rel[, f]
  sm <- tapply(v, meta$state, mean)
  d  <- diff(sm[order(as.numeric(names(sm)))])
  r  <- fv$features[fv$features$feature == f, ]
  expect_equal(r$cumulative_avg_decrease, sum(d[d < 0]), tolerance = 1e-12, info = f)
  expect_equal(r$cumulative_avg_increase, sum(d[d > 0]), tolerance = 1e-12, info = f)
  expect_equal(r$net_avg_change, unname(sm[['28']] - sm[['0']]), tolerance = 1e-12, info = f)
  expect_equal(r$global_variance, var(v), tolerance = 1e-12, info = f)
  expect_equal(r$global_mean, mean(v), tolerance = 1e-14, info = f)
  expect_identical(r$global_median, median(v), info = f)
  expect_equal(r$global_sd, sd(v), tolerance = 1e-12, info = f)
  expect_equal(r$global_cv, sd(v) / mean(v), tolerance = 1e-12, info = f)
}

# The chart's means: volatility()'s numbers per feature (its own intervals
# use other streams).
m <- fv$means

# Vega's bootstrapCI() in R, on the same uniforms: cell k of feature j
# (both 1-based) draws from stream 2^52 + (j - 1) * cells + k - 1.
boot_ci <- function (v, u, nres, alpha) {
  n  <- length(v)
  mu <- colSums(matrix(v[floor(u * n) + 1], n, nres)) / n
  stats::quantile(sort(mu), c(alpha / 2, 1 - alpha / 2), type = 7, names = FALSE)
}
for (row in c(1L, 7L, 34L, 80L)) {
  j <- match(m$feature[[row]], fv$features$feature)
  k <- row - (j - 1L) * 10L
  i <- which(meta$group == m$group[[row]] & meta$state == m$state[[row]])
  u <- .Call(mieco:::C_rng_dist, as.integer(length(i) * 1000L), 1L, 0, 0L, 2^52 + (j - 1) * 10 + k - 1)
  expect_equal(c(m$lower[[row]], m$upper[[row]]), boot_ci(rel[i, m$feature[[row]]], u, 1000L, 0.05),
               tolerance = 1e-14, info = row)
}



#--------------------------------------------------
# Determinism: any cpus, input types and seeds.
#--------------------------------------------------
for (cpus in 2:max_cpus)
  expect_identical(feature_volatility(cnt, 'subject', 'state', 'group', data = meta, n_features = 8, rfe = FALSE, cpus = cpus),
                   fv, info = cpus)
# Without the results' (and their forests') records of how they were made.
no_mieco2 <- function (x) { x <- no_mieco(x); x$forest <- no_mieco(x$forest); x }
st <- structure(
  list(i = row(cnt)[cnt > 0], j = col(cnt)[cnt > 0], v = as.double(cnt[cnt > 0]),
       nrow = nrow(cnt), ncol = ncol(cnt), dimnames = dimnames(cnt)),
  class = 'simple_triplet_matrix' )
fs <- feature_volatility(st, 'subject', 'state', 'group', data = meta, n_features = 25, rfe = FALSE, cpus = 2L)
fd <- feature_volatility(cnt, 'subject', 'state', 'group', data = meta, n_features = 25, rfe = FALSE, cpus = 2L)
expect_identical(fs$samples, fd$samples)
o <- match(fd$features$feature, fs$features$feature)
expect_equal(fs$abundances[, o], fd$abundances, tolerance = 1e-15)
expect_equal(fs$features[o, -2], fd$features[, -2], tolerance = 1e-15, check.attributes = FALSE)
expect_true(cor(fs$features$importance[o], fd$features$importance) > 0.99)
fm <- feature_volatility(Matrix::Matrix(cnt, sparse = TRUE), 'subject', 'state', 'group', data = meta,
                         n_features = 25, rfe = FALSE, cpus = 2L)
expect_identical(fm$samples, fd$samples)
o <- match(fd$features$feature, fm$features$feature)
expect_equal(fm$abundances[, o], fd$abundances, tolerance = 1e-15)
fm2 <- feature_volatility(Matrix::Matrix(t(cnt), sparse = TRUE), 'subject', 'state', 'group', data = meta,
                          margin = 2L, n_features = 25, rfe = FALSE, cpus = 2L)
expect_identical(no_mieco2(fm2), no_mieco2(fm))



#--------------------------------------------------
# Options.
#--------------------------------------------------
# No hold-out: every sample trains; accuracy only out of bag.
f0 <- feature_volatility(cnt, 'subject', 'state', data = meta, test_size = 0, n_features = Inf,
                         n_trees = 20, rfe = FALSE, cpus = 1L)
expect_identical(f0$forest$predictions$sample, rownames(cnt))

# Unnamed samples and features.
cu <- unname(cnt)
f2 <- feature_volatility(cu, states = meta$state, n_features = 3, n_trees = 20, rfe = FALSE, cpus = 1L)
expect_identical(f2$samples$sample, as.character(seq_len(nrow(cnt))))



#--------------------------------------------------
# Recursive feature elimination (PCG).
#--------------------------------------------------
fr <- feature_volatility(cnt, 'subject', 'state', 'group', data = meta, n_trees = 30, rfe = TRUE, cpus = 1L)
for (cpus in 2:max_cpus)
  expect_identical(feature_volatility(cnt, 'subject', 'state', 'group', data = meta, n_trees = 30, rfe = TRUE, cpus = cpus),
                   fr, info = cpus)


#--------------------------------------------------
# print() and plot().
#--------------------------------------------------


had_seed <- exists('.Random.seed', envir = globalenv())
seed0    <- if (had_seed) get('.Random.seed', envir = globalenv())
grDevices::pdf(NULL)
grDevices::dev.off()
expect_identical(exists('.Random.seed', envir = globalenv()), had_seed)
