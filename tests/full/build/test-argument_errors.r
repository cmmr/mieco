# Argument checks and their messages that no method's own file makes, on
# the probes' small data (../schema_probes.r). Each is one input error a
# user can make; the message names what to fix.

source('../schema_probes.r', local = TRUE)
fx <- schema_fixtures()
parent.env(fx) <- environment()   # the checks below, run in fx, are this file's

err <- function (expr, msg) expect_error(suppressWarnings(expr), msg, fixed = TRUE)

local(envir = fx, {

  # Ordinations and tests that take a formula or, as shorthand, one
  # variable: not both.
  both <- 'Give `groups` or `formula`, not both.'
  err(capscale(dm, 'grp', meta, groups = 'x'), both)
  err(dbrda(dm, 'grp', meta, groups = 'x'), both)
  err(cca(counts, 'grp', meta, groups = 'x'), both)
  err(rda(counts, 'grp', meta, groups = 'x'), both)
  err(permanova(dm, 'grp', meta, groups = 'x', permutations = 9), both)
  err(permanova(dm, 'grp ~', meta, permutations = 9), '`formula` must be a formula, such as `~ treatment + ph`.')

  err(batch_correct(counts, 'combat'), '`batch` is required: the batch of each sample, or the name of a column of `data`.')
  err(random_forest(counts, NULL), '`y` is required: one value per sample, or a column name of `data`.')
  err(envfit(ord, data.frame(row.names = rownames(meta), z = rep(NA_real_, 20))),
      'Every sample has a missing value (NA) in `data` column \'z\', so none are left to analyse.')
  err(subject_summary(shan, 'day', 'day', meta), '`subjects` and `states` must be different columns.')

  # Non-finite values that aren't missing values.
  minf <- meta; minf$x[2] <- Inf
  err(mantel(dm, 'x', minf), '`y` must not contain NA, NaN, or infinite values.')
  err(mantel_regression(dm, z = cbind(c(Inf, meta$x[-1]), meta$day)), 'Term \'z\' must not contain NA, NaN, or infinite values.')
  err(moran_i(shan, cbind(meta$x, c(Inf, meta$day[-1]))), 'Coordinates (`space`) must not contain NA, NaN, or infinite values.')
  err(moran_i(c(Inf, shan[-1]), cbind(meta$x, meta$day)), '`x` must not contain NA, NaN, or infinite values.')
  err(moran_i('x', cbind(meta$x, meta$day), data = minf), '`data` column \'x\' must not contain NA, NaN, or infinite values.')

  # ord_biplot(): coordinates it can't fit.
  o <- ord; o[, ] <- NA
  err(ord_biplot(o, counts), 'Every sample has a missing coordinate (NA) in `ord`.')
  err(ord_biplot(ord[c(1, NA), , drop = FALSE], counts), 'At least 2 samples are needed.')
  o <- ord; o[, ] <- 1
  err(ord_biplot(o, counts), 'All samples have the same coordinates in `ord`.')

  # Permutations given as a matrix can't be drawn per group.
  pm <- 'A `permutations` matrix needs `groups = NULL`.'
  err(species_accumulation(counts, 'random', groups = 'grp', data = meta, permutations = matrix(1:20, 1)), pm)
  err(species_pool_accumulation(counts, groups = 'grp', data = meta, permutations = matrix(1:20, 1)), pm)

  # titan(): limits.
  err(titan(counts, 'x', meta, permutations = 1e7), '`permutations` must be at most 1e6.')
  err(titan(counts, 'x', meta, n_bootstraps = 1e7), '`n_bootstraps` must be at most 1e6.')
  err(titan(counts, 'x', meta, index = NA), '`index` must be \'indval_g\' or \'indval\'.')
})
