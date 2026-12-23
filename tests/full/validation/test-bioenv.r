# (Validation tier. The build tier's tests/full/build/test-bioenv.r has the rest.)

#test_that("bioenv", {

  # Threads compared for identical results.
  max_cpus <- 4L


  # Stored results from vegan::bioenv() and scikit-bio's bioenv(), on
  # varespec and varechem. ====


  ref <- readRDS(file.path('..', 'expected', 'bioenv.rds'))

  # Distances equal but for rounding are tied, whatever the last bits of
  # scale()'s long double sums, so the results are the same on every
  # platform. In vegan's, some come apart: of one variable (varechem's Al,
  # with 252 distinct distances, by Mahalanobis' whitening and the scaling
  # to unit range; K, by scale()). That moves its rank correlations at size
  # 1 by up to 6e-5. There, bioenv()'s are those of the variable's exact
  # distances: varechem has one decimal, so ten times it is whole numbers.

  for (cs in ref$cases) {
    info <- paste(cs$method, cs$metric, cs$max_vars, cs$partial, !is.null(cs$env))
    b <- bioenv(
      ref$dm, if (is.null(cs$env)) ref$env else cs$env,
      method = cs$method, metric = cs$metric, max_vars = cs$max_vars,
      given = if (cs$partial) ref$given, cpus = max_cpus )
    ex <- cs$expected

    expect_identical(b$size, ex$size, info = info)
    expect_identical(b$variables, ex$variables, info = info)

    if (cs$method == 'pearson') {
      expect_equal(b$correlation, ex$correlation, tolerance = 1e-10, info = info)
      next
    }
    expect_equal(b$correlation[-1], ex$correlation[-1], tolerance = 1e-10, info = info)
    env   <- if (is.null(cs$env)) ref$env else cs$env
    apart <- cs$metric != 'euclidean' || !is.null(cs$env)
    expect_equal(b$correlation[1], ex$correlation[1], tolerance = if (apart) 5e-4 else 1e-10, info = info)
    if (!cs$partial) {
      whole <- stats::dist(round(10 * env[[b$variables[1]]]))
      expect_equal(b$correlation[1], stats::cor(ref$dm, whole, method = cs$method), tolerance = 1e-12, info = info)
    }
  }



  # A direct computation, for every option, including Kendall with
  # `given` (which vegan refuses). ====

  set.seed(11)



  # Results are identical for any number of threads. ====

  set.seed(5)
  n2   <- 40
  env2 <- as.data.frame(matrix(rnorm(n2 * 9), n2, 9, dimnames = list(NULL, letters[1:9])))
  dm2  <- dist(matrix(rnorm(n2 * 3), n2, 3) + as.matrix(env2[, 1:3]))
  for (method in c('spearman', 'pearson', 'kendall'))
    for (metric in c('euclidean', 'mahalanobis', 'manhattan')) {
      b1 <- bioenv(dm2, env2, method = method, metric = metric, given = dist(env2$i), cpus = 1)
      for (cpus in 2:max_cpus)
        expect_identical(
          bioenv(dm2, env2, method = method, metric = metric, given = dist(env2$i), cpus = cpus),
          b1, info = paste(method, metric, cpus) )
    }
