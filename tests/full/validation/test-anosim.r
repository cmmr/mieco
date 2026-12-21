# (Validation tier. The build tier's tests/full/build/test-anosim.r has the rest.)

#test_that("anosim", {

  ex   <- readRDS('../expected/anosim.rds')
  d    <- bray(ex$counts)
  meta <- ex$meta
  n    <- nrow(meta)



  # Same statistics as the reference, given the same permutations: stored
  # results, so at home only. Every p-value matches exactly; R and every
  # permuted R to the last bit or so (R's mean() rounds in long double). ====

  if (at_home()) {
    for (nm in names(ex$cases)) {
      cs  <- ex$cases[[nm]]
      res <- anosim(cs$dm, cs$groups, permutations = ex$perms, cpus = 1)
      expect_equal(res$statistic[['R']], cs$statistic, tolerance = 1e-14, info = nm)
      expect_identical(res$p_value, cs$signif, info = nm)
      expect_equal(attr(res, 'r_perm'), cs$perm, tolerance = 1e-14, info = nm)
      rk <- res$ranks
      expect_identical(rownames(rk), cs$ranks$class, info = nm)
      expect_equal(rk$pairs[!is.na(cs$ranks$pairs)], cs$ranks$pairs[!is.na(cs$ranks$pairs)], info = nm)
      expect_equal(rk$mean_rank, cs$ranks$mean_rank, tolerance = 1e-14, info = nm)
    }

    # The same p-value as the reference with strata, up to sampling error.
    res <- anosim(d, meta$site, permutations = 9999, strata = meta$block, cpus = 1)
    expect_true(abs(res$p_value - ex$strata_p) < 0.02)
  }


  # Same statistics as ANOSIM written out in base R, on stored inputs. ====


  # More samples than one tile of rows (512) in C, with ties; an odd number,
  # so that columns are left over from the pairs.
  set.seed(1)
  ij  <- which(lower.tri(diag(n)), arr.ind = TRUE)
  gi  <- as.character(meta$trt[ij[, 1]])
  gj  <- as.character(meta$trt[ij[, 2]])
  cls <- factor(ifelse(gi == gj, gi, 'Between'), c('Between', levels(meta$trt)))
  res <- anosim(d, meta$trt, permutations = 0)$ranks
  expect_equal(res$pairs, as.vector(table(cls)))



  # Result format. ====

  res <- anosim(d, 'trt', meta, permutations = 99, cpus = 1)
  expect_identical(attr(res, '.mieco')$title, 'Analysis of similarities (ANOSIM) of Bray-Curtis Dissimilarity')


  # Deterministic: the same for any number of cpus, and from run to run. ====


  # Large enough for run_parallel() to start threads.
  big <- bray(big_mtx)
  bg  <- rep(c('a', 'b', 'c', 'd'), 26)
  r1  <- anosim(big, bg, permutations = 999, cpus = 1)
  if (at_home()) {
    expect_identical(r1, anosim(big, bg, permutations = 999, cpus = 4))
    expect_identical(r1, anosim(big, bg, permutations = 999, cpus = 7))
  }


  # The result as mieco records it. ====

  r9  <- anosim(bray(ex$counts), 'trt', ex$meta, permutations = 9, cpus = 1)
  inf <- attr(r9, '.mieco')
  expect_identical(inf$plots, 'null')

#})
