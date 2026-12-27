# (Build tier. The validation tier's tests/full/validation/test-metric_values.r has the rest.)

#test_that("metrics refuse the norms they aren't defined for", {

  # The registries: what each metric needs, and what each norm gives.
  expect_true(all(METRICS$values %in% c('counts', 'presence', 'nonneg', 'any')))
  expect_identical(METRICS$values[METRICS$id == 'bray'], 'nonneg')
  expect_identical(METRICS$values[METRICS$id == 'euclidean'], 'any')
  expect_identical(METRICS$values[METRICS$id == 'jaccard'], 'presence')
  expect_identical(METRICS$values[METRICS$id == 'chao1'], 'counts')
  expect_identical(NORMS$id[NORMS$negative], c('clr', 'rclr', 'log'))
  expect_identical(list_norms()$negative, NORMS$negative)
  expect_identical(match_metric('bray')$values, 'nonneg')

  # The metrics that take a `norm` and need non-negative values are those
  # that refuse the norms with negative values (divergence() takes a
  # `norm` but compares proportions whatever it is).
  beta  <- list_metrics('beta', val = 'id')
  takes <- beta[vapply(beta, function (m) 'norm' %in% names(formals(get(m))), TRUE)]
  partition <- c('bray_balanced', 'bray_gradient', 'soergel_balanced', 'soergel_gradient')
  expect_identical(
    sort(takes[METRICS$values[match(takes, METRICS$id)] == 'nonneg']),
    sort(c(schema_source_env()$METRICS_NONNEG_NORM, partition, 'divergence')) )

  # Every metric that takes a `norm`, with every norm, on a table with no
  # zeros (so that every normalization is defined): beta_div() refuses
  # exactly what mieco_check() refuses, with an input error of `norm`, and
  # otherwise gives finite, non-negative distances with no warning.
  set.seed(4)
  x <- matrix(rpois(12 * 8, 20) + 1, 12, 8, dimnames = list(paste0('S', 1:12), paste0('F', 1:8)))

  # The reason, in the error and in the schema's rule.
  e <- tryCatch(beta_div(x, 'bray', norm = 'clr'), error = function (e) e)
  expect_true(grepl("Bray-Curtis Dissimilarity needs non-negative values; `norm = 'clr'` gives negative ones", conditionMessage(e), fixed = TRUE))
  expect_true(grepl("metric = 'aitchison'", conditionMessage(e), fixed = TRUE))
  expect_true(grepl("robust_aitchison", conditionMessage(tryCatch(bray(x, norm = 'rclr'), error = function (e) e)), fixed = TRUE))
  ch <- mieco_resolve('beta_div', list(metric = 'bray'))$choices$norm
  expect_true(grepl('when `metric` is "bray": Bray-Curtis Dissimilarity needs non-negative values', ch$clr, fixed = TRUE))
  expect_null(ch$percent)
  ch <- mieco_resolve('beta_div', list(norm = 'clr'))$choices$metric
  expect_true(grepl('needs non-negative values', ch$canberra, fixed = TRUE))
  expect_null(ch$euclidean)
  expect_null(ch$aitchison)
  r <- Find(function (r) identical(r$when[[1]]$is, 'bray'), mieco_schema('beta_div')$rules)
  expect_identical(r$forbids[[1]]$is, c('clr', 'rclr', 'log'))
  expect_true(grepl('needs non-negative values', r$why, fixed = TRUE))
  # The metric's own function offers only the norms it takes.
  nb <- Find(function (p) identical(p$name, 'norm'), mieco_schema('bray')$params)
  expect_false(any(c('clr', 'rclr', 'log') %in% vapply(nb$choices, `[[`, '', 'id')))

  # A table with negative values, for a metric of abundances.
  xn <- x - 25
  e  <- tryCatch(bray(xn), error = function (e) e)
  expect_true(inherits(e, 'mieco_input_error'))
  expect_identical(e$arg, 'counts')
  expect_true(inherits(bray(xn, norm = 'binary'), 'dist'))
  expect_true(inherits(euclidean(xn), 'dist'))


  # -----------------------------------------------------------------------
  # The safety net: distances that aren't finite, or are negative.
  # -----------------------------------------------------------------------

  z <- rbind(x[1:4, ], E1 = 0, E2 = 0)
  w <- tryCatch(bray(z), warning = function (w) w)
  expect_true(inherits(w, 'mieco_invalid_distances'))
  expect_identical(w$samples, c('E1', 'E2'))
  expect_true(grepl("1 distance of Bray-Curtis Dissimilarity is not finite (NaN or infinite), between 'E1' and 'E2'", conditionMessage(w), fixed = TRUE))
  # Morisita's can be negative; no warning for it. Rounding error is not
  # a negative distance.
  dn <- structure(c(0.5, -0.2, 0.3), Size = 3L, class = 'dist')
  expect_silent(dist_values_check(dn, 'morisita'))
  expect_warning(dist_values_check(dn, 'bray'), 'is negative', class = 'mieco_invalid_distances')
  expect_silent(dist_values_check(structure(c(0.5, -1e-17, 0.3), Size = 3L, class = 'dist'), 'bray'))
  ij <- which(lower.tri(matrix(0, 6, 6)), arr.ind = TRUE)
  expect_identical(dist_pair_samples(seq_len(15), 6L), cbind(as.character(ij[, 2]), as.character(ij[, 1])))

  # Clustering: a clear input error, naming the samples, not hclust()'s.
  di <- bray(x[1:5, ])
  di[3] <- Inf
  grDevices::pdf(NULL)
  e <- tryCatch(plot_heatmap(di), error = function (e) e)
  grDevices::dev.off()
  expect_true(inherits(e, 'mieco_input_error'))
  expect_true(grepl("between 'S1' and 'S4'", conditionMessage(e), fixed = TRUE))
  expect_identical(sort(e$samples), c('S1', 'S4'))
  e <- tryCatch(dist_clust(di, 'average'), error = function (e) e)
  expect_identical(e$arg, 'clust')


  # -----------------------------------------------------------------------
  # Normalizations undefined for the data: input errors of `norm`, by
  # whichever function they are reached.
  # -----------------------------------------------------------------------

  # No feature in every sample: RLE is undefined.
  xr <- x
  for (j in 1:8) xr[j, j] <- 0
  ord <- pcoa(bray(xr))
  for (f in list(function () beta_div(xr, 'euclidean', norm = 'rle'),
                 function () ord_biplot(ord, xr, norm = 'rle'),
                 function () normalize(xr, 'rle'))) {
    e <- tryCatch(f(), error = function (e) e)
    expect_true(inherits(e, 'mieco_input_error'))
    expect_identical(e$arg, 'norm')
    expect_true(grepl('RLE normalization is undefined', conditionMessage(e), fixed = TRUE))
  }
  # A sample sharing too few features: GMPR is undefined.
  xg <- x
  xg[12, 3:8] <- 0
  for (f in list(function () beta_div(xg, 'euclidean', norm = 'gmpr'),
                 function () ord_biplot(pcoa(bray(xg)), xg, norm = 'gmpr'))) {
    e <- tryCatch(f(), error = function (e) e)
    expect_true(inherits(e, 'mieco_input_error'))
    expect_identical(e$arg, 'norm')
    expect_identical(e$samples, 'S12')
    expect_true(grepl("Sample 'S12' shares fewer than 4 features", conditionMessage(e), fixed = TRUE))
  }
  # Other errors from C about the data are input errors too.
  xa <- x
  xa[1, 1] <- NA
  e <- tryCatch(pca(xa), error = function (e) e)
  expect_true(inherits(e, 'mieco_input_error'))
  e <- tryCatch(mahalanobis_distance(x[1:5, ]), error = function (e) e)
  expect_true(inherits(e, 'mieco_input_error'))
  expect_identical(e$arg, 'counts')

#})


# The messages' corners, called directly.
expect_true(grepl("such as 'percent'", metric_values_instead('log'), fixed = TRUE))
expect_true(grepl('needs non-negative values', metric_norm_why('bray'), fixed = TRUE))
expect_null(metric_values_check('bray', list2env(list(norm = NULL, counts = matrix(1)))))
expect_null(dist_values_check(structure(numeric(0), Size = 1L, class = 'dist'), 'bray'))
d1 <- structure(c(1, NaN, 2), Size = 3L, Labels = c('a', 'b', 'c'), class = 'dist')
expect_warning(dist_values_check(d1, 'no_such_metric'), "1 distance of the metric is not finite (NaN or infinite), between 'a' and 'c'", fixed = TRUE)
expect_error(dist_finite_check(d1), '1 distance is not finite', fixed = TRUE)
