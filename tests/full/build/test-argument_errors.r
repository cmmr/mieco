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
      '`data` has no variables to fit: \'z\' has no values. Name one in `formula` to fit it anyway.')
  err(envfit(ord, data.frame(row.names = rownames(meta), z = rep(NA_real_, 20)), formula = 'z'),
      'Every sample has a missing value (NA) in `data` column \'z\', so none are left to analyse.')
  err(subject_summary(shan, 'day', 'day', meta), '`subjects` and `states` must be different columns.')
  err(alpha_lm(adiv, ~ grp + s(x), meta), 'smooth terms (s(), te(), ti(), t2()) are mgcv\'s')
  err(alpha_lm(adiv, ~ grp + x, meta, term = rep(c('a', 'b'), 10)), '`term` must name the term of interest')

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

  # What only the data show to be wrong names the argument to change, so
  # that a form can show it there.
  arg_of <- function (expr) tryCatch({ suppressWarnings(suppressMessages(expr)); 'none' }, mieco_input_error = function (e) e$arg %||% 'NULL')
  one <- meta; one$own <- rownames(one); one$k <- 'same'
  expect_identical(arg_of(alpha_lm(adiv, ~ x + (1 | own), one)), 'formula')
  expect_identical(arg_of(alpha_lm(adiv, ~ x + (1 | k), one)), 'formula')
  expect_identical(arg_of(da_lm(counts, ~ x + k, one, term = 'x')), 'formula')
  expect_identical(arg_of(combat(counts, 'own', one)), 'batch')
  expect_identical(arg_of(combat(counts, 'grp', ~ grp, data = one)), 'formula')
  expect_identical(arg_of(anosim(dm, 'own', one, permutations = 9)), 'groups')
  expect_identical(arg_of(capda(dm, 'grp', one, n_pcoa_axes = 19, permutations = 9)), 'n_pcoa_axes')
  expect_identical(arg_of(first_differences('x', 'subj', 'day', transform(one, day = rep(c(0, 0, 3, 7), 5)))), 'replicates')
  expect_identical(arg_of(maaslin2(counts, 'grp', one, min_abundance = 1e9)), 'min_prevalence')
  expect_identical(arg_of(mirkat(dm, rep(1, 20))), 'groups')
  expect_identical(arg_of(shared_features(counts, 'k', one)), 'groups')
  expect_identical(arg_of(moran_i('x', cbind(meta$x, meta$day), data = minf)), 'x')
  expect_identical(arg_of(sourcetracker(counts, ifelse(meta$grp == 'a', 'Unknown', NA))), 'sources')
  expect_identical(arg_of(feast(counts, ifelse(meta$grp == 'a', 'Unknown', NA), environments = TRUE)), 'sources')
  err(sourcetracker(counts, ifelse(meta$grp == 'a', 'Unknown', NA)),
      'A source can\'t be called "Unknown": the result gives that name to the unknown source. Rename it in `sources`.')

  # Results that can't be drawn as asked.
  grDevices::pdf(NULL)
  err(plot(assoc_pairs(assoc, threshold = 0.999)),
      'There are no pairs to plot: give assoc_pairs() a lower `threshold` or a higher `alpha`.')
  s <- suppressWarnings(spiec_easi_mb(counts[, 1:8], n_subsamples = 2L, n_lambdas = 3L, cpus = 1L))
  attr(s, 'lambda') <- NULL
  err(plot(s, type = 'curve'), 'plot_curve() needs the StARS path of a spiec_easi_mb() or spiec_easi_glasso() result.')
  t <- titan(counts, 'x', meta, permutations = 9, n_bootstraps = 0, cpus = 1L)
  attr(t, 'sumz') <- NULL
  err(plot(t, type = 'curve'), 'This TITAN result has lost its sums of z (subsetting drops them).')
  err(plot(ord, arrows = matrix(1, 3, 1)), '`arrows` must have a column for each axis of the ordination.')
  grDevices::dev.off()

  # Column names that can't be written in a formula.
  mb <- meta; names(mb)[names(mb) == 'x'] <- '`x`'
  err(alpha_test(adiv, 'alpha_lm', groups = 'grp', given = '`x`', data = mb), 'Column names with a backtick can\'t be used in `given`.')
  # Pair labels that aren't one per pair of groups.
  err(cld_combn_levels(c('a-b', 'a-c')), 'The pairwise table\'s rows are not one per pair of groups.')
})
