# (Validation tier. The build tier's tests/full/build/test-metric_values.r has the rest.)

#test_that("metrics refuse the norms they aren't defined for", {

  # The registries: what each metric needs, and what each norm gives.

  # The metrics that take a `norm` and need non-negative values are those
  # that refuse the norms with negative values (divergence() takes a
  # `norm` but compares proportions whatever it is).
  beta  <- list_metrics('beta', val = 'id')
  takes <- beta[vapply(beta, function (m) 'norm' %in% names(formals(get(m))), TRUE)]
  partition <- c('bray_balanced', 'bray_gradient', 'soergel_balanced', 'soergel_gradient')

  # Every metric that takes a `norm`, with every norm, on a table with no
  # zeros (so that every normalization is defined): beta_div() refuses
  # exactly what mieco_check() refuses, with an input error of `norm`, and
  # otherwise gives finite, non-negative distances with no warning.
  set.seed(4)
  x <- matrix(rpois(12 * 8, 20) + 1, 12, 8, dimnames = list(paste0('S', 1:12), paste0('F', 1:8)))
  refused <- character(0)
  for (m in takes) {
    for (nm in NORMS$id) {
      info <- paste(m, nm)
      sch  <- inherits(try(mieco_check('beta_div', list(metric = m, norm = nm)), silent = TRUE), 'try-error')
      res  <- tryCatch(beta_div(x, m, norm = nm, cpus = 1L), error = function (e) e, warning = function (w) w)
      if (sch) {
        refused <- c(refused, info)
        expect_true(inherits(res, 'mieco_input_error'), info = info)
        expect_identical(res$arg, 'norm', info = info)
      }
      # (Presence/absence of a table with no zeros: all ones, whose
      # covariance is singular, by the data.)
      else if (!(m == 'mahalanobis_distance' && nm == 'binary')) {
        expect_true(inherits(res, 'dist'), info = info)
        if (inherits(res, 'dist')) expect_true(all(is.finite(res) & res > -1e-12), info = info)
      }
    }
  }
  # The refused table: the log-ratio norms for every metric of abundances,
  # and the Mahalanobis distance's singular ones.
  want <- c(
    as.vector(outer(c(schema_source_env()$METRICS_NONNEG_NORM, partition), c('clr', 'rclr', 'log'), paste)),
    paste('mahalanobis_distance', c('percent', 'clr', 'rclr', 'chisq')) )
  expect_identical(sort(refused), sort(want))

#})
