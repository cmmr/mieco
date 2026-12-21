# (Validation tier. The build tier's tests/full/build/test-icamp.r has the rest.)

#test_that("icamp", {

  PROC <- c('homogeneous_selection', 'heterogeneous_selection',
            'homogenizing_dispersal', 'dispersal_limitation', 'drift')

  # A tree whose bins are known: cut at depth 1.05 (diameter 4.3,
  # max_distance 2.2), the strict bins are {a1}, {a2}, {b1, b2}, {t}, {z1},
  # {z2}. With min_bin_size 2, a1 and a2 unite at X, z1 and z2 at Z; at P,
  # the tip t joins the bin whose node is nearest its own, X's {a1, a2}
  # (node depth 0.8), not Y's {b1, b2} (depth 1.1), although b1 is t's
  # nearest relative.
  tree7 <- read_tree('((((a1:1.5,a2:1.5):0.2,(b1:0.2,b2:0.2):0.5):0.1,t:0.3):0.5,(z1:1,z2:1):1);')
  set.seed(3)
  cm7 <- matrix(rpois(8 * 7, 6), 8, 7, dimnames = list(paste0('S', 1:8), tree7$tip.label))

  # Detail: every slot's values (the internal hook).
  icd <- function (...) mieco:::icamp_core(..., detail = TRUE)



  # taxa_dm. ====

  # On an ultrametric tree, its patristic distances give the same bins
  # (their UPGMA tree is the tree; numbered in the order of their first
  # taxon) and the same values.
  ut  <- read_tree('(((A:1,B:1):1,(C:0.5,D:0.5):1.5):1,((E:1.5,F:1.5):1,G:2.5):0.5);')
  set.seed(5)
  cmu <- matrix(rpois(6 * 7, 8), 6, 7, dimnames = list(paste0('S', 1:6), ut$tip.label))


  # The result. ====


  # Plots.
  grDevices::pdf(NULL)
  grDevices::dev.off()



  # iCAMP's bins. ====

  ex <- readRDS('../expected/icamp.rds')
  for (case in ex$bins) {
    tr <- read_tree(case$newick)
    cm <- matrix(1L, 2, length(tr$tip.label), dimnames = list(c('x', 'y'), tr$tip.label))
    b  <- mieco:::icamp_bins_tree(mieco:::tree_check(tr), tr$tip.label, rep(TRUE, length(tr$tip.label)), case$ds, case$lim)
    expect_identical(b$bin, case$bins$bin)
  }
  # A tree pruned to the table's taxa: the bins of ape::keep.tip()'s tree.
  pr <- ex$pruned
  tr <- read_tree(pr$newick)
  b  <- mieco:::icamp_bins_tree(mieco:::tree_check(tr), pr$taxa, rep(TRUE, length(pr$taxa)), pr$ds, pr$lim)
  t1 <- table(b$bin, pr$bins$bin)
  expect_true(all(rowSums(t1 > 0) == 1) && all(colSums(t1 > 0) == 1))



  # iCAMP's icamp.big(). ====

  ic   <- ex$icamp
  tr   <- structure(ic$tree, class = 'phylo')
  ij   <- which(lower.tri(matrix(0, 10, 10)), arr.ind = TRUE)
  for (index in c('confidence', 'ses_rc')) {
    run <- ic$runs[[if (index == 'confidence') 'Confidence' else 'SES.RC']]
    nd  <- 3999L
    res <- icd(ic$comm, tr, NULL, NULL, NULL, 0.2, 5L, index, 1.96, 0.95, 0.975, nd, 1L, 1L, 2L)
    expect_identical(res$taxa$bin, run$bins)
    d   <- attr(res, 'detail')
    sl  <- run$slots
    key <- match(paste(d$pair, d$bin), paste(sl$pair, sl$bin))
    expect_false(anyNA(key))
    sl  <- sl[key, ]
    # Deterministic: exactly.
    expect_equal(d$mpd_obs, sl$mpd_obs, tolerance = 1e-12)
    expect_equal(d$bc_obs, sl$bc_obs, tolerance = 1e-12)
    expect_equal(d$w, sl$w, tolerance = 1e-14)
    # Slots that neither sample holds have no weight in iCAMP.
    expect_identical(sum(run$slots$w[-key] > 0), 0L)
    # Null means within Monte Carlo error.
    z1 <- (d$mpd_mean - sl$mpd_mean) / sqrt(sl$mpd_sd^2 / run$n_draws + d$mpd_sd^2 / nd)
    z1 <- z1[is.finite(z1)]
    expect_true(max(abs(z1)) < 4.5 && mean(z1^2) < 1.5)
    z2 <- (d$bc_mean - sl$bc_mean) / (sl$bc_sd * sqrt(1 / run$n_draws + 1 / nd))
    z2 <- z2[is.finite(z2)]
    expect_true(max(abs(z2)) < 4.5 && mean(z2^2) < 1.5)
    # The importances: close (iCAMP's from 200 draws, so a bin near a
    # threshold may fall either side: 0.018 to 0.023 and 0.013 to 0.028
    # with three seeds).
    expect_true(mean(abs(as.matrix(res$pairs[PROC]) - run$importance)) < 0.04)
    expect_true(max(abs(colMeans(res$pairs[PROC]) - colMeans(run$importance))) < 0.05)

    # iCAMP's own indices, by the documented rules, give its importances:
    # the rules icamp() applies (checked above on its own detail).
    W <- matrix(0, 45, 6)
    W[cbind(run$slots$pair, run$slots$bin)] <- run$slots$w
    A <- B <- matrix(0, 45, 6)
    A[cbind(run$slots$pair, run$slots$bin)] <- run$slots$mpd_index
    B[cbind(run$slots$pair, run$slots$bin)] <- run$slots$bc_index
    cut1 <- if (index == 'confidence') 0.975 else 1.96
    cut2 <- if (index == 'confidence') 0.975 else 0.95
    cls  <- ifelse(A < -cut1, 1, ifelse(A > cut1, 2, ifelse(B < -cut2, 3, ifelse(B > cut2, 4, 5))))
    imp  <- sapply(1:5, function (k) rowSums(W * (cls == k)))
    expect_equal(imp, run$importance, tolerance = 1e-12)
  }

  # icamp.bins(): Pt, Ptk and BPtk by group, from iCAMP's classes.
  run <- ic$runs$Confidence
  grp <- rep(c('a', 'b'), each = 5)
  pg  <- grp[ij[, 2]]
  within <- pg == grp[ij[, 1]]
  W <- A <- B <- matrix(0, 45, 6)
  W[cbind(run$slots$pair, run$slots$bin)] <- run$slots$w
  A[cbind(run$slots$pair, run$slots$bin)] <- run$slots$mpd_index
  B[cbind(run$slots$pair, run$slots$bin)] <- run$slots$bc_index
  cls <- ifelse(A < -0.975, 1, ifelse(A > 0.975, 2, ifelse(B < -0.975, 3, ifelse(B > 0.975, 4, 5))))
  icn <- c('HoS', 'HeS', 'HD', 'DL', 'DR')
  for (g in c('a', 'b')) {
    sel <- within & pg == g
    pt  <- run$Pt[run$Pt$Group == g, icn]
    expect_equal(as.numeric(unlist(pt)), colMeans(run$importance[sel, ]), tolerance = 1e-12)
    for (k in 1:5) {
      ptk  <- run$Ptk[run$Ptk$Group == g & run$Ptk$Index == icn[k], paste0('bin', 1:6)]
      bptk <- run$BPtk[run$BPtk$Group == g & run$BPtk$Process == icn[k], paste0('bin', 1:6)]
      sw   <- colSums(W[sel, ])
      swk  <- colSums(W[sel, ] * (cls[sel, ] == k))
      expect_equal(as.numeric(unlist(ptk)), swk / sw, tolerance = 1e-12)
      expect_equal(as.numeric(unlist(bptk)), swk / sum(sel), tolerance = 1e-12)
    }
  }



  # Larger: cpus 1, 2 and 4, and chunks of pairs. ====

  set.seed(9)
  n  <- 40
  D  <- 300
  tr <- read_tree(paste0(local({
    nw <- function (tips) {
      if (length(tips) == 1) return (tips)
      h <- sample.int(length(tips) - 1, 1)
      sprintf('(%s:%.3f,%s:%.3f)', nw(tips[1:h]), runif(1, 0, 0.1), nw(tips[-(1:h)]), runif(1, 0, 0.1))
    }
    nw(paste0('T', 1:D))
  }), ';'))
  lam <- matrix(rgamma(n * D, 0.3, 0.03), n, D)
  big <- matrix(rpois(n * D, lam), n, D, dimnames = list(paste0('S', 1:n), paste0('T', 1:D)))
  for (index in c('confidence', 'ses_rc')) {
    a <- icamp(big, tr, min_bin_size = 12, index = index, n_draws = 99, cpus = 1)
    b <- icamp(big, tr, min_bin_size = 12, index = index, n_draws = 99, cpus = 2)
    c <- icamp(big, tr, min_bin_size = 12, index = index, n_draws = 99, cpus = 4)
    expect_identical(a, b)
    expect_identical(a, c)
    expect_equal(rowSums(a$pairs[PROC]), rep(1, n * (n - 1) / 2), tolerance = 1e-12)
  }
  g4 <- rep(1:4, each = 10)
  a  <- icamp(big, tr, groups = g4, min_bin_size = 12, n_draws = 99, cpus = 1)
  b  <- icamp(big, tr, groups = g4, min_bin_size = 12, n_draws = 99, cpus = 4)
  expect_identical(a, b)
  # A pair's values don't depend on which other pairs are analysed.
  full <- icamp(big, tr, min_bin_size = 12, n_draws = 99, cpus = 2)
  key  <- paste(full$pairs$sample_1, full$pairs$sample_2)
  expect_identical(
    unname(as.matrix(a$pairs[PROC])),
    unname(as.matrix(full$pairs[match(paste(a$pairs$sample_1, a$pairs$sample_2), key), PROC])) )

#})
