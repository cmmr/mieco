# (Validation tier. The build tier's tests/full/build/test-mirkat.r has the rest.)

#test_that("mirkat", {

  ex     <- readRDS('../expected/mirkat.rds')
  counts <- ex$counts
  meta   <- ex$meta

  dms <- list(
    bray    = bray(counts),
    jaccard = jaccard(counts),
    euclid  = euclidean(sqrt(counts)) )



  # The same p-values as MiRKAT::MiRKAT(), for a continuous and a binary
  # outcome, with and without covariates, one kernel and three. ====
  #
  # 'davies': MiRKAT calls CompQuadForm::davies() with acc = 1e-6, so its
  # p-values are only that accurate; mirkat()'s are exact (see the mixture
  # tests below). 'moment': to rounding. 'permutation', and the permutation
  # omnibus test: MiRKAT's permutations, given as a matrix, give the same
  # p-values exactly.

  for (cs in ex$cases) {

    info <- paste(cs$groups, cs$covs, cs$method)
    tol  <- if (cs$method == 'davies') 1e-6 else 1e-10

    one <- mirkat(
      dms$bray, cs$groups, meta, formula = cs$formula, p_method = cs$method,
      permutations = ex$perms, cpus = 1 )
    expect_equal(one$p_value, cs$p_one, tolerance = tol, scale = 1, info = info)
    expect_identical(one$outcome, if (cs$groups == 'bmi') 'continuous' else 'binary', info = info)

    multi <- mirkat(
      dms, cs$groups, meta, formula = cs$formula, p_method = cs$method,
      permutations = ex$perms, cpus = 2 )
    expect_equal(multi$kernels$p_value, cs$p_kernels, tolerance = tol, scale = 1, info = info)
    expect_equal(multi$p_value, cs$p_omnibus, tolerance = 1e-12, scale = 1, info = info)
    expect_identical(multi$kernels$metric, names(dms), info = info)

    if (!is.null(cs$p_cauchy)) {
      ca <- mirkat(
        dms, cs$groups, meta, formula = cs$formula, p_method = cs$method,
        omnibus = 'cauchy', cpus = 1 )
      expect_equal(ca$p_value, cs$p_cauchy, tolerance = tol, scale = 1, info = info)
      expect_identical(ca$n_perm, 0L, info = info)
      expect_identical(ca$omnibus, 'cauchy', info = info)
    }
  }

#})
