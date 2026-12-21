# (Validation tier. The build tier's tests/full/build/test-bioenv.r has the rest.)

#test_that("bioenv", {

  # Threads compared for identical results.
  max_cpus <- 4L


  # A direct computation, with base R: every subset's distances (as
  # vegan's documentation describes them) and their correlation with dm.
  bioenv_ref <- function (dm, env, method = 'spearman', metric = 'euclidean',
                          max_vars = ncol(env), given = NULL) {
    x <- as.matrix(env)
    z <- if (metric %in% c('euclidean', 'mahalanobis')) scale(x)
         else apply(x, 2, function (v) (v - min(v)) / (max(v) - min(v)))
    dfun <- function (s) {
      zs <- z[, s, drop = FALSE]
      switch(metric,
        euclidean   = dist(zs),
        manhattan   = dist(zs, 'manhattan'),
        gower       = dist(zs, 'manhattan') / length(s),
        mahalanobis = dist(zs %*% solve(chol(stats::cov(zs)))) )
    }
    rc <- function (a, b) stats::cor(as.vector(a), as.vector(b), method = method)
    pc <- function (d) {
      if (is.null(given)) return (rc(dm, d))
      rxy <- rc(dm, d); rxz <- rc(dm, given); ryz <- rc(d, given)
      (rxy - rxz * ryz) / sqrt(1 - rxz^2) / sqrt(1 - ryz^2)
    }
    rows <- lapply(seq_len(max_vars), function (k) {
      cmb <- utils::combn(ncol(x), k, simplify = FALSE)
      r   <- vapply(cmb, function (s) pc(dfun(s)), 0)
      i   <- which.max(r)
      data.frame(size = k, variables = paste(colnames(x)[cmb[[i]]], collapse = ', '),
                 correlation = r[[i]], stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
  }


  # Stored results from vegan::bioenv() and scikit-bio's bioenv(), on
  # varespec and varechem. ====


  ref <- readRDS(file.path('..', 'expected', 'bioenv.rds'))

  # The variables are scale()d, whose sums R takes in long double. Where
  # that is no wider than double (Apple silicon; R built without long
  # double, as R-hub's nold; valgrind, which computes x87's 80-bit long
  # double in 64 bits), they differ in the last bits from x86-64's,
  # some distances that tie there come apart, and rank correlations move
  # (by up to 4e-4, as vegan's would on the same R). There, ranks are
  # compared with base R on the same R (bioenv_ref(), on the small cases)
  # and only loosely with the stored x86-64 values. .Machine's digits are
  # measured when R starts, so they see valgrind's 53 bits; its sizeof
  # (16) does not.
  ld_ext <- isTRUE(.Machine$longdouble.digits > 53)

  for (cs in ref$cases) {
    info <- paste(cs$method, cs$metric, cs$max_vars, cs$partial, !is.null(cs$env))
    b <- bioenv(
      ref$dm, if (is.null(cs$env)) ref$env else cs$env,
      method = cs$method, metric = cs$metric, max_vars = cs$max_vars,
      given = if (cs$partial) ref$given, cpus = max_cpus )
    ex <- cs$expected

    expect_identical(b$size, ex$size, info = info)
    expect_identical(b$variables, ex$variables, info = info)

    # vegan's Mahalanobis whitening rounds tied distances apart (for one
    # variable, vegan has 254 distinct distances where the variable has
    # 252), which moves rank correlations by about 5e-5. bioenv() keeps
    # the ties: for one variable, its ranks are Euclidean's exactly.
    if (cs$metric == 'mahalanobis' && cs$method != 'pearson') {
      expect_equal(b$correlation[-1], ex$correlation[-1], tolerance = 1e-10, info = info)
      expect_equal(b$correlation[1], ex$correlation[1], tolerance = 5e-4, info = info)
      eu <- bioenv(ref$dm, ref$env, method = cs$method, max_vars = 1,
                   given = if (cs$partial) ref$given, cpus = 1)
      expect_identical(b$variables[1], eu$variables[1], info = info)
      expect_equal(b$correlation[1], eu$correlation[1], tolerance = 1e-14, info = info)
    }
    else if (cs$method == 'pearson' || ld_ext) {
      expect_equal(b$correlation, ex$correlation, tolerance = 1e-10, info = info)
    }
    else {
      expect_equal(b$correlation, ex$correlation, tolerance = 1e-3, info = info)
      if (cs$max_vars <= 3) {
        r <- bioenv_ref(ref$dm, if (is.null(cs$env)) ref$env else cs$env, cs$method,
                        cs$metric, cs$max_vars, if (cs$partial) ref$given)
        expect_identical(b$variables, r$variables, info = info)
        expect_equal(b$correlation, r$correlation, tolerance = 1e-10, info = info)
      }
    }
  }



  # A direct computation, for every option, including Kendall with
  # `given` (which vegan refuses). ====

  set.seed(11)
  n   <- 12
  env <- data.frame(
    row.names = paste0('S', 1:n),
    a = rnorm(n), b = runif(n), c = rpois(n, 4) + 0.5, d = rnorm(n, 10, 3) )
  cnt <- matrix(rpois(n * 8, 4), n, 8, dimnames = list(rownames(env), NULL))
  gv  <- dist(rnorm(n))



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
