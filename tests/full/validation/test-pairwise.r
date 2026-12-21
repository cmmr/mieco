# (Validation tier. The build tier's tests/full/build/test-pairwise.r has the rest.)

#test_that("pairwise", {

  # pairwise = TRUE in permanova(), anosim() and mrpp(): each pair of groups
  # tested on its own, with adjusted p-values. permdisp()'s pairwise t tests
  # are in test-permdisp.r.

  ex   <- readRDS('../expected/pairwise.rds')
  meta <- ex$meta
  dms  <- list(bray = bray(ex$counts), euclidean = stats::dist(ex$counts))
  g    <- meta$grp
  labs <- c('a-b', 'a-c', 'a-d', 'b-c', 'b-d', 'c-d')

  # The same pairs, as each test computes them by hand on the pair's
  # samples. `idx` are the pair's samples.
  pair_dm <- function (d, idx) stats::as.dist(as.matrix(d)[idx, idx])



  # The same results as vegan on each pair's samples, given the
  # permutations the full matrix induces on them: stored results, so at
  # home only. ====

  if (at_home()) {
    for (cs in ex$cases) {

      info <- paste(cs$dist, cs$perms)
      d    <- dms[[cs$dist]]
      pm   <- ex$perms[[cs$perms]]
      tbl  <- cs$table

      res <- permanova(d, g, pairwise = TRUE, permutations = pm, cpus = 1)$pairwise
      expect_identical(rownames(res), labs, info = info)
      expect_identical(res$n, as.integer(tbl$n), info = info)
      expect_equal(res$F,  tbl$F,   tolerance = 1e-10, info = info)
      expect_equal(res$R2, tbl$R2,  tolerance = 1e-10, info = info)
      expect_equal(res$z,  tbl$F_z, tolerance = 1e-8,  info = info)
      expect_identical(res$p_value, tbl$F_p, info = info)

      res <- anosim(d, g, pairwise = TRUE, permutations = pm, cpus = 1)$pairwise
      expect_equal(res$R, tbl$R,   tolerance = 1e-10, info = info)
      expect_equal(res$z, tbl$R_z, tolerance = 1e-8,  info = info)
      expect_identical(res$p_value, tbl$R_p, info = info)

      res <- mrpp(d, g, pairwise = TRUE, permutations = pm, cpus = 1)$pairwise
      expect_equal(res$delta, tbl$delta1,   tolerance = 1e-10, info = info)
      expect_equal(res$A,     tbl$A1,       tolerance = 1e-10, info = info)
      expect_equal(res$z,     tbl$delta1_z, tolerance = 1e-8,  info = info)
      expect_identical(res$p_value, tbl$delta1_p, info = info)

      res <- mrpp(d, g, weights = 'n(n-1)', pairwise = TRUE, permutations = pm, cpus = 1)$pairwise
      expect_equal(res$delta, tbl$delta3, tolerance = 1e-10, info = info)
      expect_equal(res$A,     tbl$A3,     tolerance = 1e-10, info = info)
      expect_identical(res$p_value, tbl$delta3_p, info = info)

      # The induced permutations, as the fixture wrote them with a loop.
      if (!is.null(cs$induced)) for (k in seq_along(labs)) {
        idx <- which(g %in% strsplit(labs[[k]], '-')[[1]])
        expect_identical(mieco:::induced_perms(pm, idx), unname(cs$induced[[k]]), info = labs[[k]])
      }
    }

    # RVAideMemoire's pairwise.perm.manova(), with its own random
    # permutations: the same p-values, up to sampling error, and the same
    # Holm adjustment.
    res <- permanova(dms$bray, g, pairwise = TRUE, permutations = 9999)$pairwise
    expect_true(all(abs(res$p_value - ex$rva$none) < 0.015))
    expect_true(all(abs(res$p_adjusted - ex$rva$holm) < 0.03))
    expect_equal(unname(stats::p.adjust(ex$rva$none, "holm")), unname(ex$rva$holm))
  }



  # Identities that hold without the references. ====

  d  <- dms$bray
  pm <- ex$perms$free

  # Each pair is the test run by hand on the pair's samples, with its own
  # seed and the permutations the full matrix induces.
  tests <- list(
    permanova = function (...) permanova(...),
    anosim    = function (...) anosim(...),
    mrpp      = function (...) mrpp(...) )

  for (nm in names(tests)) {
    f <- tests[[nm]]
    for (k in c(1, 6)) {
      idx  <- which(g %in% strsplit(labs[[k]], '-')[[1]])
      full <- f(d, g, pairwise = TRUE, permutations = 49, seed = 3, cpus = 1)
      one  <- f(pair_dm(d, idx), g[idx], permutations = 49, seed = mieco:::pair_seed(3L, k), cpus = 1)
      expect_identical(full$pairwise$p_value[[k]], one$p_value, info = nm)
      expect_identical(full$pairwise$z[[k]], one$z, info = nm)
      expect_equal(full$pairwise[[1]][[k]], one$statistic[[1]], tolerance = 1e-14, info = nm)

      full <- f(d, g, pairwise = TRUE, permutations = pm, cpus = 1)
      one  <- f(pair_dm(d, idx), g[idx], permutations = mieco:::induced_perms(pm, idx), cpus = 1)
      expect_identical(full$pairwise$p_value[[k]], one$p_value, info = nm)
    }

    # The overall result is unchanged.
    r0 <- f(d, g, permutations = 49, seed = 3, cpus = 1)
    r1 <- f(d, g, pairwise = TRUE, permutations = 49, seed = 3, cpus = 1)
    r1$pairwise <- r1$p_adjust <- r0$pairwise <- r0$p_adjust <- NULL
    expect_identical(no_mieco(r0), no_mieco(r1), info = nm)

    # Pairs have their own permutations: equal-sized pairs don't share them.
    expect_true(mieco:::pair_seed(3L, 1L) != mieco:::pair_seed(3L, 2L))
  }



  # Deterministic: the same for any number of cpus, and from run to run. ====

  for (nm in names(tests)) {
    f  <- tests[[nm]]
    r1 <- f(d, g, pairwise = TRUE, permutations = 199, seed = 7, cpus = 1)
    for (cpus in if (at_home()) c(2, 3, 4, 8) else 2) {
      r2 <- f(d, g, pairwise = TRUE, permutations = 199, seed = 7, cpus = cpus)
      expect_identical(r1, r2, info = paste(nm, cpus))
    }
    expect_identical(r1, f(d, g, pairwise = TRUE, permutations = 199, seed = 7, cpus = 1), info = nm)
    expect_false(identical(r1$pairwise, f(d, g, pairwise = TRUE, permutations = 199, seed = 8, cpus = 1)$pairwise))
  }

#})
