# (Validation tier. The build tier's tests/full/build/test-mrpp.r has the rest.)

#test_that("mrpp", {

  ex   <- readRDS('../expected/mrpp.rds')
  d    <- bray(ex$counts)
  meta <- ex$meta



  # Same results as vegan::mrpp() and summary(vegan::permustats()), given
  # the same permutations: stored results, so at home only. Every permuted
  # delta, and so the p-value and z, match. ====

  if (at_home()) {
    for (cs in ex$cases) {

      info <- paste(cs$groups, cs$weight_type)
      res  <- mrpp(
        d, cs$groups, meta, weights = cs$weight_type,
        permutations = ex$perms, cpus = 1 )

      expect_equal(res$statistic[['delta']],          cs$delta,   tolerance = 1e-12, info = info)
      expect_equal(res$expected_delta, cs$E_delta, tolerance = 1e-12, info = info)
      expect_equal(res$A,              cs$A,       tolerance = 1e-12, info = info)
      expect_equal(unname(res$class_delta), unname(cs$classdelta), tolerance = 1e-12, info = info)
      expect_identical(names(res$class_delta), names(cs$classdelta), info = info)
      expect_identical(res$class_n, cs$n, info = info)
      expect_equal(attr(res, 'delta_perm'), cs$boot_deltas, tolerance = 1e-12, info = info)
      expect_identical(res$p_value, cs$p, info = info)
      expect_equal(res$z, cs$z, tolerance = 1e-10, info = info)
    }

    # Free permutation within blocks: the same p-value up to sampling error.
    res <- mrpp(d, 'trt', meta, permutations = 9999, strata = 'block', cpus = 1)
    expect_true(abs(res$p_value - ex$strata_p) < 0.01)
  }


  # Deterministic: the same for any number of cpus, and from run to run. ====


  # More threads, at home only. Large enough for run_parallel() to start
  # threads.
  if (at_home()) {
    big <- bray(big_mtx)
    bg  <- rep(c('a', 'b', 'c', 'd'), 26)
    r1  <- mrpp(big, bg, permutations = 999, cpus = 1)
    r4  <- mrpp(big, bg, permutations = 999, cpus = 4)
    expect_identical(r1, r4)
    r1  <- mrpp(big, bg, permutations = 999, strata = rep(1:8, 13), cpus = 1)
    r4  <- mrpp(big, bg, permutations = 999, strata = rep(1:8, 13), cpus = 4)
    expect_identical(r1, r4)
  }

#})
