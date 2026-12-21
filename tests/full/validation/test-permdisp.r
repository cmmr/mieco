# (Validation tier. The build tier's tests/full/build/test-permdisp.r has the rest.)

#test_that("permdisp", {

  ex   <- readRDS('../expected/permdisp.rds')
  meta <- ex$meta
  dms  <- list(bray = bray(ex$counts), euclidean = stats::dist(ex$counts))



  # The same results as betadisper() + permutest(), given the same
  # permutations: stored results. ====

  for (cs in ex$cases) {

    info <- paste(cs$dist, cs$type, cs$bias, cs$groups)
    run  <- function () permdisp(
      dms[[cs$dist]], meta[[cs$groups]], type = cs$type, bias_adjust = cs$bias,
      pairwise = TRUE, permutations = ex$perms, cpus = 1 )

    # A group of one sample: its pairs have no t, as in permutest().
    if (cs$groups == 'solo') expect_warning(res <- run(), 'could not be tested', info = info)
    else res <- run()

    tbl <- unname(as.matrix(res$table))

    # Medians: betadisper()'s optimizer stops early, so compare with it
    # loosely, and with the exact spatial medians to rounding.
    tol <- if (cs$type == 'median') 1e-3 else 1e-10

    expect_equal(unname(res$distances), cs$distances, tolerance = tol, info = info)
    expect_equal(res$dispersions, c(cs$dispersions), tolerance = tol, info = info)
    expect_equal(tbl[, 1:5], cs$table[, 1:5], tolerance = tol, info = info)
    expect_equal(unname(attr(res, 'f_perm')), cs$f_perm, tolerance = tol, info = info)

    pw <- res$pairwise
    expect_equal(pw$t, cs$t_obs, tolerance = tol, info = info)
    expect_equal(pw$p_value, unname(cs$pairwise$observed), tolerance = tol, info = info)
    if (!is.null(cs$t_perm))
      expect_equal(unname(attr(res, 't_perm')), cs$t_perm, tolerance = tol, info = info)

    if (is.null(cs$exact)) {
      # Exact: identical p-values.
      expect_identical(tbl[, 6], cs$table[, 6], info = info)
      expect_identical(pw$p_value_perm, unname(cs$pairwise$permuted), info = info)
    }
    else {
      expect_equal(unname(res$distances), cs$exact, tolerance = 1e-10, info = info)
    }
  }


  # Deterministic: the same for any number of cpus, and from run to run. ====


  # Large enough for threads: the medians' Weiszfeld steps and the
  # permutations (n = 400), and the centroids' sums (n = 3000).
  sim <- function (n) {
    m <- matrix(((seq_len(n * 12) * 7919) %% 23) * (seq_len(n * 12) %% 3 > 0), n, 12)
    m[, 1] <- m[, 1] + 1
    bray(m)
  }
  big <- sim(400)
  bg  <- rep(c('a', 'b', 'c', 'd'), 100)
  cpus_list <- c(2L, 3L, 4L, 8L)
  for (type in c('median', 'centroid')) {
    r1 <- permdisp(big, bg, type = type, pairwise = TRUE, permutations = 2999, cpus = 1)
    for (cpus in cpus_list)
      expect_identical(r1, permdisp(
        big, bg, type = type, pairwise = TRUE, permutations = 2999, cpus = cpus ),
        info = paste(type, cpus) )
  }
  big <- sim(3000)
  bg  <- rep(c('a', 'b', 'c'), 1000)
  r1  <- permdisp(big, bg, type = 'centroid', permutations = 99, cpus = 1)
  for (cpus in c(2L, 4L, 8L))
    expect_identical(r1, permdisp(big, bg, type = 'centroid', permutations = 99, cpus = cpus))

#})
