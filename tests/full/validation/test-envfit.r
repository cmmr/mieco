# (Validation tier. The build tier's tests/full/build/test-envfit.r has the rest.)

#test_that("envfit", {

  ex <- readRDS('../expected/envfit.rds')



  # Same arrows, r2, centroids as vegan::envfit(), and identical p-values
  # given the same permutations: stored results. ====

  for (nm in names(ex$cases)) {

    cs    <- ex$cases[[nm]]
    data  <- ex[[cs$data]]
    perms <- if (isTRUE(cs$args$na.rm)) ex$perms_na else ex$perms

    input <- if (cs$data == 'counts') list(counts = data) else list(data = data)
    res   <- do.call(envfit, c(
      list(ex[[cs$ord]]), input,
      list(axes = cs$axes, permutations = perms, cpus = 1), cs$args ))

    vec <- is.na(res$level)

    if (!is.null(cs$r)) {
      # vegan gives p = 1 for constant variables; envfit() gives NA.
      const <- is.na(res$p_value[vec])
      expect_identical(res$variable[vec], names(cs$r), info = nm)
      expect_equal(unname(as.matrix(res[vec, -c(1:2, ncol(res) - 2:0)][!const, ])),
                   unname(cs$arrows[!const, , drop = FALSE]), tolerance = 1e-10, info = nm)
      expect_equal(res$r2[vec], unname(cs$r), tolerance = 1e-10, info = nm)
      expect_identical(res$p_value[vec][!const], unname(cs$pvals[!const]), info = nm)
      expect_true(all(cs$pvals[const] == 1), info = nm)
    }

    if (!is.null(cs$f_r)) {
      lev <- res[!vec, ]
      expect_identical(rownames(lev), rownames(cs$centroids), info = nm)
      expect_equal(unname(as.matrix(lev[, -c(1:2, ncol(lev) - 2:0)])),
                   unname(cs$centroids), tolerance = 1e-10, info = nm)
      r2 <- tapply(lev$r2, factor(lev$variable, unique(lev$variable)), `[`, 1)
      p  <- tapply(lev$p_value,  factor(lev$variable, unique(lev$variable)), `[`, 1)
      expect_equal(as.vector(r2), unname(cs$f_r), tolerance = 1e-10, info = nm)
      expect_identical(as.vector(p), unname(cs$f_pvals), info = nm)
    }
  }



  # Result format. ====

  ord <- ex$pco
  env <- ex$env



  # Count tables: dense, sparse (Matrix, slam), samples in columns. ====

  cnt <- ex$counts
  r1  <- envfit(ord, counts = cnt, permutations = 99, cpus = 1)

  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(cnt, sparse = TRUE)
    expect_equal(no_mieco(envfit(ord, counts = sp, permutations = 99, cpus = 1)), no_mieco(r1), tolerance = 1e-12)
    expect_equal(no_mieco(envfit(ord, counts = Matrix::t(sp), margin = 2, permutations = 99, cpus = 1)), no_mieco(r1), tolerance = 1e-12)
  }


  # Deterministic: the same for any number of cpus, and from run to run. ====


  set.seed(2)
  big  <- matrix(rpois(300 * 400, 0.4), 300, 400)
  bord <- matrix(rnorm(600), 300)
  bf <- data.frame(g = sample(letters[1:5], 300, TRUE), x = rnorm(300))



  # A supplied permutation matrix: row k permutes the samples, as
  # vegan's P[perm[k, ], ]. ====

  set.seed(7)
  pm <- t(replicate(19, sample(24)))


  # Edge cases. ====


  # More than 16 axes: the permutations' scatter sums of any width.
  set.seed(3)


  # The result as mieco records it: titled for `ord`, with `norm` recorded
  # after the ordination's. ====

  cnt <- ex$counts
  e1  <- envfit(ord, counts = cnt, norm = 'hellinger', permutations = 9, cpus = 1)
  inf <- attr(e1, '.mieco')
  expect_identical(inf$plots, 'envfit')
  on_ <- attr(ord, '.mieco')$title
  expect_identical(inf$title, if (is.null(on_)) 'Fitted variables' else paste('Fitted variables on', on_))
  expect_identical(attr(envfit(unname(as.matrix(ord)), env, permutations = 9), '.mieco')$title, 'Fitted variables')

#})
