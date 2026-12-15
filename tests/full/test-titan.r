#test_that("titan", {

  # titan() against TITAN2 2.4.4's titan() (outputs only: it is GPL-2).
  # Fixture: data-raw/expected/titan.r (simulated data). The comparison on
  # TITAN2's own example data is data-raw/expected/titan_glades.r.

  max_cpus <- 4L

  ref <- readRDS(file.path('expected', 'titan.rds'))
  a   <- ref$a
  b   <- ref$b

  # The gradient nudged within ties into TITAN2's order of tied samples
  # (`ord`, the samples along the gradient): the same splits as TITAN2's.
  nudge <- function (env, ord) {
    env[ord] <- env[ord] + (seq_along(ord) - 1) * 1e-9
    env
  }
  rel_diff <- function (x, y) max(abs(x - y) / pmax(1, abs(y)))


  # Deterministic parts: IndVal, groups, IndVal maxima. ====

  for (v in c('main', 'total', 'imax', 'ms3')) {
    r  <- a[[v]]
    ms <- if (v == 'ms3') 3L else 5L
    m  <- titan(
      a$x, nudge(a$env, r$order), min_split = ms, permutations = 20,
      n_bootstraps = 0, index = if (v == 'total') 'indval' else 'indval_g',
      change_point = if (v == 'imax') 'indval' else 'z', cpus = 1 )
    iv <- attr(m, 'indval')
    expect_identical(dim(iv), dim(r$iv), info = v)
    expect_true(rel_diff(iv, r$iv) < 1e-10, info = v)
    expect_identical(as.vector(attr(m, 'groups')), as.vector(as.integer(r$grp)), info = v)
    ki <- apply(iv, 1, which.max)
    expect_identical(unname(ki), unname(apply(r$iv, 1, which.max)), info = v)
    # Split values: midpoints of the sorted gradient (TITAN2's ienv.cp);
    # the nudge moves them by less than 1e-7.
    expect_true(max(abs(attr(m, 'splits')[ki] - r$sppmax[, 'ienv.cp'])) < 1e-6, info = v)
    expect_equal(attr(m, 'gradient'), sort(nudge(a$env, r$order)), info = v)
    expect_equal(m$n_present, unname(r$sppmax[, 'freq']), info = v)
    if (v == 'imax') {
      # Change points by IndVal: TITAN2's sppmax, whose IndVal it rounds.
      expect_true(max(abs(m$change_point - r$sppmax[, 'ienv.cp'])) < 1e-6)
      expect_identical(ifelse(is.na(m$group), 0L, as.integer(m$group)), as.integer(r$sppmax[, 'maxgrp']))
      expect_equal(round(m$indval, 2), unname(r$sppmax[, 'IndVal']))
    }
  }


  # z and p exactly, with TITAN2's own permutations of three splits. ====

  r   <- a$main
  e   <- nudge(a$env, r$order)
  n   <- length(e)
  ord <- r$order
  for (j in names(ref$draws$groups)) {
    k  <- as.integer(j)
    g1 <- 5L + k - 1L
    gm <- ref$draws$groups[[j]]
    # Sample ord[i] takes the abundances of TITAN2's permuted group 1 for
    # the first g1 positions along the gradient, group 2 for the rest.
    pmat <- t(apply(gm, 1, function (gp) {
      p <- integer(n)
      p[ord[seq_len(g1)]] <- which(gp == 1)
      p[ord[(g1 + 1):n]]  <- which(gp == 2)
      p
    }))
    m   <- titan(a$x, e, permutations = pmat, permute = 'gradient', n_bootstraps = 0, cpus = 1)
    expect_true(max(abs(attr(m, 'z')[, k] - r$z[, k])) < 1e-10, info = j)
    cnt <- round(attr(m, 'p_values')[, k] * (nrow(pmat) + 1) - 1)
    expect_identical(as.vector(cnt), as.vector(as.numeric(ref$draws$n_ge[[j]])), info = j)
    # TITAN2's own count (its p is (1 + count) / n_perm) counts ties by
    # rounding noise: between the strict and the tied counts.
    tc <- round(r$p[, k] * nrow(pmat) - 1)
    expect_true(all(tc >= ref$draws$n_gt[[j]] & tc <= ref$draws$n_ge[[j]]), info = j)
  }


  # z over seeds: the same distribution as TITAN2's. ====

  zt <- simplify2array(b$z)
  zm <- simplify2array(lapply(1:10, function (s)
    attr(titan(b$x, b$env, permutations = 100, n_bootstraps = 0, seed = s, cpus = 2), 'z') ))
  d  <- (apply(zm, 1:2, mean) - apply(zt, 1:2, mean)) /
        sqrt((apply(zt, 1:2, stats::var) + apply(zm, 1:2, stats::var)) / 10)
  d  <- d[is.finite(d)]
  expect_true(mean(abs(d) > 3) < 0.03)
  expect_true(abs(stats::median(d)) < 0.2)
  sdr <- stats::median(apply(zm, 1:2, stats::sd) / apply(zt, 1:2, stats::sd), na.rm = TRUE)
  expect_true(sdr > 0.85 && sdr < 1.15)

  # Without ties, IndVals and groups don't depend on the seed; z does.
  m1 <- titan(b$x, b$env, permutations = 30, n_bootstraps = 0, seed = 1, cpus = 1)
  m2 <- titan(b$x, b$env, permutations = 30, n_bootstraps = 0, seed = 2, cpus = 1)
  expect_identical(attr(m1, 'indval'), attr(m2, 'indval'))
  expect_identical(attr(m1, 'groups'), attr(m2, 'groups'))
  expect_false(identical(attr(m1, 'z'), attr(m2, 'z')))
  # With ties, the order drawn for tied samples changes some splits.
  t1 <- titan(a$x, a$env, permutations = 20, n_bootstraps = 0, seed = 1, cpus = 1)
  t2 <- titan(a$x, a$env, permutations = 20, n_bootstraps = 0, seed = 2, cpus = 1)
  expect_false(identical(attr(t1, 'indval'), attr(t2, 'indval')))
  expect_identical(attr(t1, 'splits'), attr(t2, 'splits'))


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
  expect_true(sum(clear) >= 15)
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
  expect_identical(
    unname(ifelse(mg$indicator, as.integer(mg$group), 0L)[clear]),
    as.integer(unname(ind_t[clear])) )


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

  for (pm in c('split', 'gradient')) {
    r1 <- titan(b$x, b$env, permutations = 30, permute = pm, n_bootstraps = 20, seed = 3, cpus = 1)
    for (cpus in 2:max_cpus)
      expect_identical(r1, titan(b$x, b$env, permutations = 30, permute = pm, n_bootstraps = 20, seed = 3, cpus = cpus), info = pm)
  }
  # The bootstraps' filtered sums: from their kept z profiles, or (when
  # those would take too much memory) by running them again: the same.
  for (pm in c('split', 'gradient')) {
    r1 <- titan(b$x, b$env, permutations = 30, permute = pm, n_bootstraps = 20, seed = 3, cpus = 2)
    expect_true(any(r1$indicator))
    op <- options(mieco.titan_store = 0)
    expect_identical(r1, titan(b$x, b$env, permutations = 30, permute = pm, n_bootstraps = 20, seed = 3, cpus = 2), info = pm)
    options(op)
  }
  r1 <- titan(b$x, b$env, permutations = 30, n_bootstraps = 10, seed = 3, cpus = 2)
  strip <- function (x) { attr(x, '.mieco') <- NULL; x }
  expect_identical(strip(r1), strip(titan(t(b$x), b$env, margin = 2, permutations = 30, n_bootstraps = 10, seed = 3, cpus = 2)))
  expect_identical(strip(r1), strip(titan(Matrix::Matrix(b$x, sparse = TRUE), b$env, permutations = 30, n_bootstraps = 10, seed = 3, cpus = 2)))
  expect_identical(strip(r1), strip(titan(slam::as.simple_triplet_matrix(b$x), b$env, permutations = 30, n_bootstraps = 10, seed = 3, cpus = 2)))

  # The gradient as a column of `data`, matched by sample name.
  meta <- data.frame(row.names = rev(rownames(b$x)), tp = rev(b$env), other = 1)
  expect_identical(strip(r1), strip(titan(b$x, 'tp', meta, permutations = 30, n_bootstraps = 10, seed = 3, cpus = 2)))

  # Missing gradient values: those samples are left out, with a warning.
  env_na <- b$env
  env_na[c(2, 9)] <- NA
  expect_warning(rn <- titan(b$x, env_na, permutations = 10, n_bootstraps = 0, cpus = 1), class = 'mieco_na_dropped')
  expect_equal(attr(rn, 'gradient'), sort(b$env[-c(2, 9)]))


  # Edge cases. ====

  set.seed(3)
  ge <- seq(1, 30)
  xe <- cbind(
    dec   = rpois(30, ifelse(ge < 15, 6, 0.5)),
    rare  = replace(rep(0, 30), c(3, 20), 2),    # 2 samples: left out
    const = rep(2, 30),                         # the same everywhere
    none  = rep(0, 30) )                        # absent
  re <- titan(xe, ge, permutations = 20, n_bootstraps = 10, cpus = 1)
  expect_identical(re$n_present, c(sum(xe[, 1] > 0), 2L, 30L, 0L))
  expect_true(all(is.na(unlist(re[2, -(1:2)]))))
  expect_true(all(is.na(unlist(re[4, -(1:2)]))))
  expect_true(is.na(re$group[[3]]))                   # equal IndVals: no group
  expect_true(all(attr(re, 'z')[3, ] == 0))           # sd 0: z 0
  expect_true(all(attr(re, 'groups')[3, ] == 0L))
  expect_equal(re$indval[[3]], 50)
  expect_identical(as.character(re$group[[1]]), 'z-')
  expect_true(re$change_point[[1]] > 10 && re$change_point[[1]] < 20)

  # Change points by IndVal; IndVal (total abundance) by either name.
  ri <- titan(xe, ge, permutations = 20, n_bootstraps = 0, change_point = 'indval', cpus = 1)
  expect_equal(ri$indval[[1]], max(attr(ri, 'indval')[1, ]))
  expect_identical(attr(ri, 'change_point'), 'indval')
  expect_identical(
    attr(titan(xe, ge, permutations = 5, n_bootstraps = 0, index = 'IndVal', cpus = 1), 'indval'),
    attr(titan(xe, ge, permutations = 5, n_bootstraps = 0, index = 'indval', cpus = 1), 'indval') )
  expect_identical(attr(titan(xe, ge, permutations = 5, n_bootstraps = 0, index = 'IndVal.g', cpus = 1), 'index'), 'indval_g')

  # No bootstraps: their columns NA, the filtered sums NA.
  r0 <- titan(xe, ge, permutations = 5, n_bootstraps = 0, cpus = 1)
  expect_true(all(is.na(r0$purity)) && all(is.na(r0$indicator)))
  expect_true(all(is.na(attr(r0, 'community')[c('fsumz-', 'fsumz+'), ])))
  expect_true(all(is.na(attr(r0, 'community')$q50)))
  expect_identical(nrow(attr(r0, 'boot_sumz')), 0L)

  # The smallest table: two splits of 2.
  rs <- titan(xe[1:5, c(1, 3)] + 1, 1:5, min_split = 2, permutations = 5, n_bootstraps = 3, cpus = 1)
  expect_identical(length(attr(rs, 'splits')), 2L)

  # Errors.
  expect_error(titan(xe, ge[-1], cpus = 1))
  expect_error(titan(xe, ge, min_split = 16, cpus = 1), 'too few')
  expect_error(titan(xe, ge, min_split = 0, cpus = 1), 'min_split')
  expect_error(titan(xe, ge, permutations = 1, cpus = 1), 'at least 2')
  expect_error(titan(xe, ge, permutations = matrix(1:30, 2, 30, byrow = TRUE), cpus = 1), "permute = 'gradient'")
  expect_error(titan(xe, ge, n_bootstraps = -1, cpus = 1), 'n_bootstraps')
  expect_error(titan(xe, rep(letters, length.out = 30), cpus = 1), 'numeric')
  expect_error(titan(xe, replace(ge, 3, Inf), cpus = 1), 'finite')
  expect_error(titan(xe, ge, index = 'r', cpus = 1), 'index')
  expect_error(titan(xe, ge, change_point = 'p', cpus = 1), 'change_point')
  expect_error(titan(xe, ge, permute = 'x', cpus = 1), 'permute')
  expect_error(titan(xe, ge, alpha = 1, cpus = 1), 'alpha')
  expect_error(titan(xe, ge, min_purity = 2, cpus = 1), 'min_purity')
  expect_error(titan(xe, cpus = 1), 'gradient')
  expect_error(titan(xe, 'tp', list(tp = ge), cpus = 1), 'data.frame')
  expect_error(titan(-xe, ge, cpus = 1), 'negative')


  # Printing and plots. ====

  out <- capture.output(print(mb))
  expect_true(any(grepl('Community change points', out)))
  expect_true(any(grepl('pure and reliable', out)))
  expect_true(any(grepl('fsumz+', out, fixed = TRUE)))
  expect_true(length(capture.output(print(mb[1:3, ]))) > 0)

  grDevices::pdf(NULL)
  expect_silent(plot_forest(mb))
  expect_silent(plot_curve(mb))
  expect_silent(plot_curve(mb, filter = TRUE, col = c('black', 'grey')))
  expect_silent(plot_forest(r0))
  expect_silent(plot_forest(mb, n_features = 3))
  expect_silent(plot_forest(titan(xe[, 3:4], ge, permutations = 5, n_bootstraps = 2, cpus = 1)))
  expect_silent(plot_curve(r0))
  expect_error(plot_curve(r0, filter = TRUE), 'filtered')
  expect_error(plot_curve(mb, filter = NA), 'filter')
  expect_error(plot_forest(mb, n_features = 0), 'n_features')
  grDevices::dev.off()

#})
