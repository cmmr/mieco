# (Validation tier. The build tier's tests/full/build/test-moran_i.r has the rest.)

#test_that("moran_i", {

  ex <- readRDS('../expected/moran_i.rds')

  styles <- c(r = 'row', b = 'binary', v = 'variance', o = 'none')



  # Same statistics as esda's Moran (esda 2.10.0), for every case and
  # transformation, and the same permuted statistics given the same
  # permutations: stored results. ====

  for (cs in names(ex)) {
    k <- ex[[cs]]
    for (i in seq_len(nrow(k$esda))) {

      e     <- k$esda[i, ]
      style <- styles[[e$style]]
      info  <- paste(cs, style)

      # esda's one-tailed analytic p-values are in the direction of z.
      alt <- if (is.finite(e$z_norm) && e$z_norm < 0) 'less' else 'greater'

      res <- suppressWarnings(moran_i(
        k$x, k$w, style = style, alternative = alt,
        permutations = k$perms, cpus = 1 ))

      expect_equal(res$statistic[['I']], e$I, tolerance = 1e-12, info = info)
      expect_equal(res$expected, e$EI, tolerance = 1e-14, info = info)
      expect_equal(attr(res, 'i_perm'), k$sims[, e$style], tolerance = 1e-12, info = info)

      # With binary weights between every pair of the idw case's samples,
      # I is the same for every arrangement (esda's variances are 0 to
      # rounding error, its p-values 0): mieco gives NA, and counts
      # every permuted I as a tie.
      if (cs == 'idw' && style == 'binary') {
        expect_identical(res$sd_norm, NA_real_, info = info)
        expect_identical(res$sd_rand, NA_real_, info = info)
        expect_identical(res$p_value_norm, NA_real_, info = info)
        expect_identical(res$p_value, 1, info = info)
        next
      }

      expect_equal(res$sd_norm, sqrt(e$VI_norm), tolerance = 1e-12, info = info)
      expect_equal(res$sd_rand, sqrt(e$VI_rand), tolerance = 1e-12, info = info)
      expect_equal(res$p_value_norm, e$p_norm, tolerance = 1e-10, info = info)
      expect_equal(res$p_value_rand, e$p_rand, tolerance = 1e-10, info = info)

      # esda's p_sim is from the smaller tail, as mieco's p-value from
      # that side, unless a permuted I ties with the observed one (esda
      # counts ties in the upper tail only, mieco within rounding).
      ip <- attr(res, 'i_perm')
      i0 <- res$statistic[['I']]
      if (!any(abs(ip - i0) < 1e-10)) {
        side <- if (sum(ip >= i0) <= length(ip) / 2) 'greater' else 'less'
        p    <- suppressWarnings(moran_i(
          k$x, k$w, style = style, alternative = side, permutations = k$perms, cpus = 1 ))$p_value
        expect_identical(p, e$p_sim, info = info)
      }

      # Two-tailed analytic p-values.
      res2 <- suppressWarnings(moran_i(
        k$x, k$w, style = style, alternative = 'two.sided', permutations = 0 ))
      expect_equal(res2$p_value_norm, e$p_norm2, tolerance = 1e-10, info = info)
      expect_equal(res2$p_value_rand, e$p_rand2, tolerance = 1e-10, info = info)

      # libpysal's sums of the transformed weights.
      sp <- mieco:::moran_space(k$w, NULL)
      wt <- suppressWarnings(mieco:::moran_weights(sp, style))
      expect_equal(c(wt$s0, wt$s1, wt$s2), c(e$s0, e$s1, e$s2), tolerance = 1e-12, info = info)
    }
  }



  # ape's Moran.I() (ape 5.7.1): row-standardised weights, the standard
  # deviation under randomisation. spdep's moran.test() (spdep 1.3.1), for
  # each style, under randomisation and normality. Outputs only. ====

  sp_style <- c(W = 'row', B = 'binary', S = 'variance', U = 'none')
  for (cs in names(ex)) {
    k <- ex[[cs]]

    res <- suppressWarnings(moran_i(k$x, k$w, alternative = 'two.sided', permutations = 0))
    expect_equal(res$statistic[['I']], k$ape$observed, tolerance = 1e-12, info = cs)
    expect_equal(res$expected, k$ape$expected, tolerance = 1e-14, info = cs)
    expect_equal(res$sd_rand, k$ape$sd, tolerance = 1e-12, info = cs)
    expect_equal(res$p_value_rand, k$ape$p_two_sided, tolerance = 1e-10, info = cs)
    res <- suppressWarnings(moran_i(k$x, k$w, permutations = 0))
    expect_equal(res$p_value_rand, k$ape$p_greater, tolerance = 1e-10, info = cs)

    for (i in seq_len(nrow(k$spdep))) {
      s    <- k$spdep[i, ]
      info <- paste(cs, s$style, s$randomisation)
      res  <- suppressWarnings(moran_i(k$x, k$w, style = sp_style[[s$style]], permutations = 0))
      expect_equal(res$statistic[['I']], s$I, tolerance = 1e-12, info = info)
      expect_equal(res$expected, s$expectation, tolerance = 1e-14, info = info)
      if (cs == 'idw' && s$style == 'B') next  # variance 0 (see above)
      sd <- if (s$randomisation) res$sd_rand else res$sd_norm
      p  <- if (s$randomisation) res$p_value_rand else res$p_value_norm
      expect_equal(sd^2, s$variance, tolerance = 1e-12, info = info)
      expect_equal(p, s$p_greater, tolerance = 1e-10, info = info)
    }
  }

#})
