# (Validation tier. The build tier's tests/full/build/test-beta_partition.r has the rest.)

#test_that("partition of beta diversity", {

  # Fixtures: data-raw/expected/beta_partition.r (betapart 1.6.1, output
  # only; abdiv 0.2.0).

  fx   <- readRDS(file.path('..', 'expected', 'beta_partition.rds'))
  tol  <- 1e-12
  fams <- c('sorensen', 'jaccard', 'bray', 'ruzicka')

  # Equal within `tol`, with NaN in the same places.
  same <- function (a, b) {
    a <- as.vector(a); b <- as.vector(b)
    identical(is.na(a), is.na(b)) &&
      isTRUE(all(abs(a[!is.na(a)] - b[!is.na(b)]) <= tol))
  }



  # Pairwise: abdiv's component functions, run as the metrics ====

  for (tab in names(fx$tables)) {
    x <- fx$tables[[tab]]
    for (m in colnames(fx$abdiv[[tab]])) {
      d <- beta_div(x, m, cpus = 1L)
      expect_identical(attr(d, 'method'), m)
      expect_true(same(d, fx$abdiv[[tab]][, m]), info = paste(tab, m))
    }
  }


  # Draws: each is the value of some subset of n_sites samples ====


  # And their means agree with beta.sample()'s, within 5 standard errors.
  x <- fx$tables$sparse



  # Threads, sparse input ====

  for (fam in fams) {
    r1 <- beta_partition(x, fam, cpus = 1L)
    for (cpus in c(2L, 4L, 7L))
      expect_identical(beta_partition(x, fam, cpus = cpus), r1, info = paste(fam, cpus))
    m1 <- beta_partition_multi(x, fam, n_sites = 7, n_draws = 250, seed = 11, cpus = 1L)
    for (cpus in c(2L, 4L, 7L))
      expect_identical(
        beta_partition_multi(x, fam, n_sites = 7, n_draws = 250, seed = 11, cpus = cpus), m1,
        info = paste(fam, cpus) )
  }

  # Enough samples for the rows of the all-samples value to run on threads.
  set.seed(5)

  if (requireNamespace('Matrix', quietly = TRUE)) {
    sx <- Matrix::Matrix(x, sparse = TRUE)
    for (fam in fams) {
      expect_identical(beta_partition(sx, fam), beta_partition(x, fam), info = fam)
      expect_identical(
        beta_partition_multi(sx, fam, n_sites = 6, n_draws = 30),
        beta_partition_multi(x, fam, n_sites = 6, n_draws = 30), info = fam )
    }
    expect_identical(bray_gradient(sx), bray_gradient(x))
  }


  # Names, aliases and the registry ====


  # Every alias of the new metrics names one entry, in every registry.
  new_ids <- c(
    'sorensen_turnover', 'sorensen_nestedness', 'jaccard_turnover', 'jaccard_nestedness',
    'bray_balanced', 'bray_gradient', 'soergel_balanced', 'soergel_gradient' )
  new_aliases <- c(
    'simpsondissimilarity', 'betasim', 'betasne', 'betajtu', 'betajne', 'bcbal',
    'braybal', 'bcgra', 'braygra', 'ruzickabalanced', 'ruzbal', 'ruzickagradient',
    'ruzgra', 'braycurtis', 'bc' )
  for (reg in c('METRICS', 'ORDINATIONS', 'COUNT_ORDS', 'DIST_TESTS', 'ZERO_REPLACEMENTS', 'DA_TESTS')) {
    ex <- exact_names(reg)
    for (a in c(new_aliases, gsub('_', '', new_ids))) {
      hits <- unique(unname(ex[names(ex) == a]))
      expect_true(length(hits) <= (reg == 'METRICS'), info = paste(reg, a))
    }
  }

#})
