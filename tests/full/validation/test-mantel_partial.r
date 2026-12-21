# (Validation tier. The build tier's tests/full/build/test-mantel_partial.r has the rest.)

#test_that("mantel_partial", {

  ex <- readRDS('../expected/mantel.rds')
  x  <- ex$x



  # Same statistics as vegan::mantel.partial(), given the same permutations:
  # stored results, so at home only. Every permuted statistic, and so every
  # p-value, matches. (test-mantel.r has mantel()'s.) ====

  if (at_home()) {
    for (cs in ex$cases) {
      if (is.null(cs$z)) next

      res <- mantel_partial(
        x, ex[[cs$y]], given = ex[[cs$z]], method = cs$method,
        permutations = ex$perms, cpus = 1 )

      info <- paste(cs$method, cs$y, cs$z)
      expect_equal(res$statistic[["r"]], cs$statistic, tolerance = 1e-12, info = info)
      expect_identical(res$p_value, cs$signif, info = info)
      expect_equal(attr(res, 'r_perm'), cs$perm, tolerance = 1e-12, info = info)
    }
  }

#})
