# (Validation tier. The build tier's tests/full/build/test-titan.r has the rest.)

#test_that("titan", {

  # titan() against TITAN2 2.4.4's titan() (outputs only: it is GPL-2).
  # Fixture: data-raw/expected/titan.r (simulated data). The comparison on
  # TITAN2's own example data is data-raw/expected/titan_glades.r.


  ref <- readRDS(file.path('..', 'expected', 'titan.rds'))
  b   <- ref$b


  # The bootstrap: purity, reliability, quantiles, against TITAN2's. ====

  mb <- titan(b$x, b$env, permutations = 100, n_bootstraps = 200, seed = 1, cpus = 2)
  tb <- list(b$boot1$sppmax, b$boot2$sppmax)
  pur_t <- (tb[[1]][, 'purity'] + tb[[2]][, 'purity']) / 2
  rel_t <- (tb[[1]][, 'reliability'] + tb[[2]][, 'reliability']) / 2
  tol   <- function (p) 4 * sqrt(pmax(p * (1 - p), 0.01) / 200) + 0.03
  # Purity is measured against the observed direction, which for a taxon
  # without a clear one depends on the permutations: compare the taxa
  # whose observed direction is TITAN2's in both its runs.
  same  <- ifelse(is.na(mb$group), 0L, as.integer(mb$group)) == tb[[1]][, 'maxgrp'] &
           tb[[1]][, 'maxgrp'] == tb[[2]][, 'maxgrp']
  expect_true(sum(same) >= 18)
  expect_true(all(abs(mb$purity - pur_t)[same] <= tol(pur_t)[same]))
  expect_true(all(abs(mb$reliability - rel_t)[same] <= tol(rel_t)[same]))

  # Indicators: the same on taxa clear-cut in both TITAN2 runs.
  ind_t <- tb[[1]][, 'filter']
  clear <- ind_t == tb[[2]][, 'filter'] &
    ((pmin(tb[[1]][, 'purity'], tb[[2]][, 'purity']) >= 0.99 &
      pmin(tb[[1]][, 'reliability'], tb[[2]][, 'reliability']) >= 0.99) |
     pmax(tb[[1]][, 'reliability'], tb[[2]][, 'reliability']) < 0.9)
  expect_identical(
    unname(ifelse(mb$indicator, as.integer(mb$group), 0L)[clear]),
    as.integer(unname(ind_t[clear])) )

  # Change-point quantiles: the medians close, the 5%-95% widths alike.
  ind <- which(ind_t > 0)
  q50_t <- (tb[[1]][, '50%'] + tb[[2]][, '50%']) / 2
  expect_true(stats::median(abs(mb$q50[ind] - q50_t[ind])) < 2)
  w_t <- mean(c(tb[[1]][ind, '95%'] - tb[[1]][ind, '5%'], tb[[2]][ind, '95%'] - tb[[2]][ind, '5%']))
  w_m <- mean(mb$q95[ind] - mb$q05[ind])
  expect_true(w_m > 0.7 * w_t && w_m < 1.3 * w_t)

  # Community change points within TITAN2's bootstrap ranges.
  cm <- attr(mb, 'community')
  for (rr in c('sumz-', 'sumz+')) {
    lo <- min(b$boot1$sumzcp[rr, '0.05'], b$boot2$sumzcp[rr, '0.05'])
    hi <- max(b$boot1$sumzcp[rr, '0.95'], b$boot2$sumzcp[rr, '0.95'])
    expect_true(cm[rr, 'change_point'] >= lo && cm[rr, 'change_point'] <= hi, info = rr)
    expect_true(cm[rr, 'q50'] >= lo && cm[rr, 'q50'] <= hi, info = rr)
  }

  # permute = 'gradient': narrower change-point intervals (less Monte Carlo
  # noise where z peaks), the same indicators on the clear-cut taxa.
  mg <- titan(b$x, b$env, permutations = 100, permute = 'gradient', n_bootstraps = 200, seed = 1, cpus = 2)
  expect_true(mean(mg$q95[ind] - mg$q05[ind]) < w_m)


  # The result's own consistency. ====

  expect_identical(attr(mb, 'n_bootstraps'), 200L)
  expect_identical(attr(mb, 'permute'), 'split')
  z   <- attr(mb, 'z')
  grp <- attr(mb, 'groups')
  sz  <- attr(mb, 'sumz')
  zz  <- z; zz[is.na(zz) | is.na(grp) | grp != 1L] <- 0
  expect_equal(sz$sumz_minus, unname(colSums(zz)))
  zz  <- z; zz[is.na(zz) | is.na(grp) | grp != 2L] <- 0
  expect_equal(sz$sumz_plus, unname(colSums(zz)))
  f1 <- mb$indicator & mb$group %in% 'z-'
  expect_equal(sz$fsumz_minus, unname(colSums(z[f1, , drop = FALSE])))
  expect_equal(cm['sumz-', 'change_point'], sz$split[which.max(sz$sumz_minus)])
  k  <- apply(z, 1, which.max)
  expect_equal(mb$change_point, attr(mb, 'splits')[k])
  expect_equal(mb$z, z[cbind(seq_along(k), k)])
  bcp <- attr(mb, 'boot_change_points')
  expect_equal(mb$q50, unname(apply(bcp, 1, stats::median)))
  expect_identical(dim(attr(mb, 'boot_sumz')), c(200L, 4L))
  expect_true(all(mb$p_value > 0 & mb$p_value <= 1))
  expect_identical(mb$indicator, mb$purity >= 0.95 & mb$reliability >= 0.95 & !is.na(mb$group))
  expect_true(is_mieco(mb, 'features'))


  # Threads, table types, margin. ====

  r1 <- titan(b$x, b$env, permutations = 30, n_bootstraps = 10, seed = 3, cpus = 2)
  strip <- function (x) { attr(x, '.mieco') <- NULL; x }
  expect_identical(strip(r1), strip(titan(Matrix::Matrix(b$x, sparse = TRUE), b$env, permutations = 30, n_bootstraps = 10, seed = 3, cpus = 2)))


  # Edge cases. ====

  set.seed(3)


  # Printing and plots. ====

  out <- capture.output(print(mb))
  expect_true(any(grepl('Community change points', out)))
  expect_true(any(grepl('pure and reliable', out)))
  expect_true(any(grepl('fsumz+', out, fixed = TRUE)))

  grDevices::pdf(NULL)
  expect_silent(plot_forest(mb))
  expect_silent(plot_curve(mb))
  grDevices::dev.off()

#})
