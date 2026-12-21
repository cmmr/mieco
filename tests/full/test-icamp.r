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
  cm7[cm7 == 0] <- 1L
  cm7[2, ] <- c(9L, 0L, 0L, 0L, 3L, 1L, 0L)

  # Detail: every slot's values (the internal hook).
  icd <- function (...) mieco:::icamp_core(..., detail = TRUE)

  # importances, group means, bins and contributions from a result's
  # detail, by the documented rules (Ning et al. 2020, eqs. 11-14).
  by_hand <- function (res) {
    d  <- attr(res, 'detail')
    P  <- nrow(res$pairs)
    pr <- match(d$pair, sort(unique(d$pair)))
    imp <- matrix(0, P, 5)
    for (k in 1:5) imp[, k] <- tapply(d$w * (d$class == k), factor(pr, seq_len(P)), sum)
    imp
  }



  # Bins. ====

  r7 <- icd(cm7, tree7, NULL, NULL, NULL, 2.2, 2L, 'confidence', 1.96, 0.95, 0.975, 9L, 1L, 0L, 1L)
  expect_identical(r7$taxa$feature, tree7$tip.label)
  expect_identical(r7$taxa$bin, c(1L, 1L, 2L, 2L, 1L, 3L, 3L))
  expect_equal(attr(r7, 'cut'), 1.05, tolerance = 1e-14)
  expect_identical(r7$bins$n_taxa, c(3L, 2L, 2L))
  # min_bin_size 1: the strict bins, in their nodes' order (tips first).
  r1 <- icamp(cm7, tree7, max_distance = 2.2, min_bin_size = 1, n_draws = 2, cpus = 1)
  expect_identical(r1$taxa$bin, c(1L, 2L, 6L, 6L, 3L, 4L, 5L))
  # Large bins: united up to the root.
  r9 <- icamp(cm7, tree7, max_distance = 2.2, min_bin_size = 9, n_draws = 2, cpus = 1)
  expect_identical(r9$taxa$bin, rep(1L, 7))
  # A distance limit beyond the diameter: one bin.
  r0 <- icamp(cm7, tree7, max_distance = 10, min_bin_size = 1, n_draws = 2, cpus = 1)
  expect_identical(r0$taxa$bin, rep(1L, 7))
  expect_equal(attr(r0, 'cut'), -2.85, tolerance = 1e-14)

  # Taxa absent from every sample are in no bin, and the tree is pruned to
  # the others first: without b2, b1 hangs from Q.
  cm7b <- cm7
  cm7b[, 'b2'] <- 0L
  rb <- icamp(cm7b, tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 2, cpus = 1)
  expect_identical(rb$taxa$bin[4], NA_integer_)
  expect_identical(sum(rb$bins$n_taxa), 6L)



  # The values of a slot. ====

  # Observed beta MPD and Bray-Curtis per bin, on relative abundances of
  # the whole sample; weights the bin's mean share of the two samples.
  d  <- attr(r7, 'detail')
  p  <- cm7 / rowSums(cm7)
  cp <- matrix(0, 7, 7, dimnames = list(tree7$tip.label, tree7$tip.label))
  cp[lower.tri(cp)] <- unclass(mieco:::ps_phylo_dist(tree7, NULL, tree7$tip.label, 7L, rep(TRUE, 7), 1L))
  cp <- cp + t(cp)
  ij <- which(lower.tri(matrix(0, 8, 8)), arr.ind = TRUE)
  for (s in seq_len(nrow(d))) {
    i  <- ij[d$pair[s], 2]; j <- ij[d$pair[s], 1]
    tx <- r7$taxa$feature[r7$taxa$bin %in% d$bin[s]]
    expect_equal(d$mpd_obs[s], sum(outer(p[i, tx], p[j, tx]) * cp[tx, tx]), tolerance = 1e-14)
    expect_equal(d$bc_obs[s], sum(abs(p[i, tx] - p[j, tx])) / 2, tolerance = 1e-14)
    expect_equal(d$w[s], (sum(p[i, tx]) + sum(p[j, tx])) / 2, tolerance = 1e-14)
  }
  # Sample S2 lacks bin 2: its beta MPD is 0 in every draw.
  s2 <- d$pair %in% which(ij[, 2] == 2 | ij[, 1] == 2) & d$bin == 2
  expect_true(all(d$mpd_obs[s2] == 0 & d$mpd_mean[s2] == 0 & d$mpd_lt[s2] == 0 & d$mpd_gt[s2] == 0))

  # The confidence index and the classes, from the tallies.
  n  <- 9
  cm <- ifelse(d$mpd_lt >= d$mpd_gt, d$mpd_lt / n, -d$mpd_gt / n)
  cb <- ifelse(d$bc_lt >= d$bc_gt, d$bc_lt / n, -d$bc_gt / n)
  expect_equal(d$mpd_index, cm, tolerance = 1e-15)
  expect_equal(d$bc_index, cb, tolerance = 1e-15)
  cl <- ifelse(cm > 0.975, 2L, ifelse(cm < -0.975, 1L, ifelse(cb > 0.975, 4L, ifelse(cb < -0.975, 3L, 5L))))
  expect_identical(d$class, cl)

  # The SES and RC indices.
  rs <- icd(cm7, tree7, NULL, NULL, NULL, 2.2, 2L, 'ses_rc', 1.5, 0.5, 0.975, 19L, 1L, 0L, 1L)
  ds <- attr(rs, 'detail')
  z  <- (ds$mpd_obs - ds$mpd_mean) / ds$mpd_sd
  z[ds$mpd_sd == 0] <- 0
  expect_equal(ds$mpd_index, z, tolerance = 1e-12)
  expect_equal(ds$bc_index, 2 * (ds$bc_lt + (19 - ds$bc_lt - ds$bc_gt) / 2) / 19 - 1, tolerance = 1e-15)
  cl <- ifelse(z > 1.5, 2L, ifelse(z < -1.5, 1L, ifelse(ds$bc_index > 0.5, 4L, ifelse(ds$bc_index < -0.5, 3L, 5L))))
  expect_identical(ds$class, cl)

  # The pairs' importances: the weights of each class's bins, adding up to 1.
  expect_equal(unname(as.matrix(r7$pairs[PROC])), by_hand(r7), tolerance = 1e-14)
  expect_equal(unname(as.matrix(rs$pairs[PROC])), by_hand(rs), tolerance = 1e-14)
  expect_equal(rowSums(r7$pairs[PROC]), rep(1, 28), tolerance = 1e-14)



  # Groups, bins and contributions. ====

  grp <- rep(c('a', 'b'), c(3, 5))
  rg  <- icd(cm7, tree7, NULL, grp, NULL, 2.2, 2L, 'confidence', 1.96, 0.95, 0.6, 29L, 1L, 0L, 1L)
  expect_identical(nrow(rg$pairs), 3L + 10L)
  expect_identical(rg$pairs$group, rep(c('a', 'b'), c(3, 10)))
  expect_identical(rg$groups$group, c('all', 'a', 'b'))
  expect_identical(rg$groups$n_pairs, c(13L, 3L, 10L))
  expect_equal(unname(unlist(rg$groups[1, PROC])), unname(colMeans(rg$pairs[PROC])), tolerance = 1e-14)
  expect_equal(unname(unlist(rg$groups[3, PROC])), unname(colMeans(rg$pairs[rg$pairs$group == 'b', PROC])), tolerance = 1e-14)
  dg <- attr(rg, 'detail')
  for (g in c('all', 'a', 'b')) {
    pairs <- if (g == 'all') unique(dg$pair) else
      sort(unique(dg$pair))[rg$pairs$group == g]
    m  <- length(pairs)
    bg <- rg$bins[rg$bins$group == g, ]
    cg <- rg$contributions[rg$contributions$group == g, ]
    for (b in 1:3) {
      sel <- dg$pair %in% pairs & dg$bin == b
      sw  <- sum(dg$w[sel])
      expect_equal(bg$abundance[b], sw / m, tolerance = 1e-14)
      for (k in 1:5) {
        swk <- sum(dg$w[sel] * (dg$class[sel] == k))
        expect_equal(bg[[PROC[k]]][b], swk / sw, tolerance = 1e-14)
        expect_equal(cg[[PROC[k]]][b], swk / m, tolerance = 1e-14)
      }
      expect_identical(as.character(bg$process[b]), PROC[which.max(unlist(bg[b, PROC]))])
    }
    # Contributions add up to the group's importances.
    expect_equal(unname(colSums(cg[PROC])), unname(unlist(rg$groups[rg$groups$group == g, PROC])), tolerance = 1e-14)
  }

  # Groups from `data`, and a missing group: that sample is left out.
  meta <- data.frame(row.names = rownames(cm7), site = grp)
  expect_identical(
    icamp(cm7, tree7, groups = 'site', data = meta, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)$pairs,
    icamp(cm7, tree7, groups = grp, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)$pairs )
  meta$site[1] <- NA
  expect_warning(
    rm1 <- icamp(cm7, tree7, groups = 'site', data = meta, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1),
    'missing' )
  expect_identical(nrow(rm1$pairs), 1L + 10L)

  # An empty sample: its pairs have no importances.
  cme <- cm7
  cme[3, ] <- 0L
  re <- icamp(cme, tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)
  ep <- re$pairs$sample_1 == 'S3' | re$pairs$sample_2 == 'S3'
  expect_true(all(is.na(re$pairs$drift[ep])) && !anyNA(re$pairs$drift[!ep]))
  expect_identical(re$groups$n_pairs, 21L)



  # One bin: the whole community. ====

  # With equal totals, the bin's Bray-Curtis is the community's, its null
  # communities those of raup_crick_bray() (same seed): the same RC; and
  # its beta MPD the weighted beta MPD.
  ec <- rarefy(mieco::ex_counts, depth = 300, seed = 1)
  ec <- ec[, colSums(ec) > 0]
  r1b <- icd(ec, mieco::ex_tree, NULL, NULL, NULL, 1e9, 1L, 'ses_rc', 1.96, 0.95, 0.975, 99L, 1L, 7L, 1L)
  d1  <- attr(r1b, 'detail')
  expect_identical(unique(r1b$taxa$bin), 1L)
  rc  <- raup_crick_bray(ec, n_draws = 99, seed = 7, cpus = 1)
  expect_equal(d1$bc_index, as.vector(unclass(rc)), tolerance = 1e-14)
  expect_equal(d1$bc_obs, attr(rc, 'bray'), tolerance = 1e-14)
  expect_equal(d1$mpd_obs, as.vector(unclass(weighted_beta_mpd(ec, mieco::ex_tree, cpus = 1))), tolerance = 1e-14)
  expect_equal(d1$w, rep(1, 6))



  # taxa_dm. ====

  # On an ultrametric tree, its patristic distances give the same bins
  # (their UPGMA tree is the tree; numbered in the order of their first
  # taxon) and the same values.
  ut  <- read_tree('(((A:1,B:1):1,(C:0.5,D:0.5):1.5):1,((E:1.5,F:1.5):1,G:2.5):0.5);')
  set.seed(5)
  cmu <- matrix(rpois(6 * 7, 8), 6, 7, dimnames = list(paste0('S', 1:6), ut$tip.label))
  pdu <- matrix(0, 7, 7, dimnames = list(ut$tip.label, ut$tip.label))
  pdu[lower.tri(pdu)] <- unclass(mieco:::ps_phylo_dist(ut, NULL, ut$tip.label, 7L, rep(TRUE, 7), 1L))
  pdu <- stats::as.dist(pdu)
  for (md in c(0.5, 1.5, 2.5)) for (mb in c(1, 2, 3)) {
    a <- icd(cmu, ut, NULL, NULL, NULL, md, as.integer(mb), 'confidence', 1.96, 0.95, 0.975, 9L, 1L, 0L, 1L)
    b <- icd(cmu, NULL, pdu, NULL, NULL, md, as.integer(mb), 'confidence', 1.96, 0.95, 0.975, 9L, 1L, 0L, 1L)
    expect_identical(b$taxa$bin, match(a$taxa$bin, unique(a$taxa$bin)))
    expect_equal(attr(a, 'cut'), attr(b, 'cut'), tolerance = 1e-14)
    da <- attr(a, 'detail')
    db <- attr(b, 'detail')
    da$bin <- match(da$bin, unique(a$taxa$bin))
    da <- da[order(da$pair, da$bin), ]
    expect_equal(db$mpd_obs, da$mpd_obs, tolerance = 1e-14)
    expect_equal(db$bc_obs, da$bc_obs, tolerance = 1e-14)
  }
  # A taxa_dm without labels: the taxa in order; one present taxon: one bin.
  r1t <- icamp(cbind(cmu, H = 3L), taxa_dm = stats::dist(1:8), max_distance = 1.5, min_bin_size = 2, n_draws = 9, cpus = 1)
  expect_identical(r1t$taxa$bin, c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L))
  one <- cmu
  one[, -2] <- 0L
  expect_identical(icamp(one, ut, n_draws = 2, cpus = 1)$taxa$bin, c(NA, 1L, NA, NA, NA, NA, NA))
  expect_identical(icamp(one, taxa_dm = pdu, n_draws = 2, cpus = 1)$taxa$bin, c(NA, 1L, NA, NA, NA, NA, NA))



  # Inputs. ====

  base <- icamp(cm7, tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)
  same <- function (r) expect_identical(r[c('pairs', 'bins', 'taxa')], base[c('pairs', 'bins', 'taxa')])
  same(icamp(t(cm7), tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 9, margin = 2, cpus = 1))
  same(icamp(Matrix::Matrix(cm7, sparse = TRUE), tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1))
  if (requireNamespace('slam', quietly = TRUE))
    same(icamp(slam::as.simple_triplet_matrix(cm7), tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1))
  # Presence: TRUE is one individual.
  rl <- icamp(cm7 > 2, tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)
  expect_identical(rl$pairs, icamp((cm7 > 2) * 1L, tree7, max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)$pairs)
  expect_error(icamp(matrix(letters[1:4], 2, 2, dimnames = list(1:2, c('a1', 'a2'))), tree7), 'numeric')
  # No sample names: positions.
  cmr <- cm7
  rownames(cmr) <- NULL
  expect_identical(icamp(cmr, tree7, n_draws = 2, cpus = 1)$pairs$sample_1[1], '1')
  # Groups as a factor keep its levels' order.
  rf <- icamp(cm7, tree7, groups = factor(grp, c('b', 'a')), max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)
  expect_identical(rf$groups$group, c('all', 'b', 'a'))
  # A group whose only pair has an empty sample: no abundances.
  rz <- icamp(cme, tree7, groups = c('x', 'x', 'y', 'y', rep('z', 4)), max_distance = 2.2, min_bin_size = 2, n_draws = 9, cpus = 1)
  expect_identical(rz$groups$n_pairs[rz$groups$group == 'y'], 0L)
  expect_true(all(is.na(rz$bins$abundance[rz$bins$group == 'y'])))
  # One taxon: no tree to speak of.
  expect_error(icamp(cm7[, 'a1', drop = FALSE], tree7, n_draws = 9, cpus = 1), 'at least two')
  # taxa_dm without taxa names, and with a taxon absent.
  cmn <- unname(cmu)
  cmn[, 3] <- 0L
  rn <- icamp(cmn, taxa_dm = stats::as.dist(unname(as.matrix(pdu))), max_distance = 1.5, min_bin_size = 2, n_draws = 9, cpus = 1)
  expect_identical(rn$taxa$feature, as.character(1:7))
  expect_identical(rn$taxa$bin[3], NA_integer_)



  # The result. ====

  expect_identical(class(r7), 'mieco')
  expect_identical(attr(r7, '.mieco')$kind, 'icamp')
  expect_identical(attr(r7, '.mieco')$fn, 'icamp')
  expect_identical(attr(r7, '.mieco')$plots, c('bar', 'heatmap'))
  expect_identical(attr(r7, '.mieco')$title, 'Community Assembly by Phylogenetic Bin (iCAMP)')
  expect_identical(names(r7), c('pairs', 'groups', 'bins', 'contributions', 'taxa'))
  expect_identical(names(r7$pairs), c('sample_1', 'sample_2', PROC))
  expect_identical(names(r7$bins), c('group', 'bin', 'n_taxa', 'abundance', 'process', PROC))
  expect_identical(levels(r7$bins$process), PROC)
  expect_identical(attr(r7, 'index'), 'confidence')
  expect_identical(attr(r7, 'n_draws'), 9L)
  expect_identical(attr(r7, 'min_bin_size'), 2L)
  expect_identical(attr(r7, 'max_distance'), 2.2)
  expect_identical(result_parts(r7), c('pairs', 'groups', 'bins', 'contributions', 'taxa'))
  expect_identical(as.data.frame(r7), r7$pairs)
  expect_identical(as.data.frame(r7, part = 'taxa'), r7$taxa)
  expect_identical(as.data.frame(r7, part = 'contributions'), r7$contributions)
  expect_true(any(grepl('iCAMP', methods_text(r1))))
  # iCAMP's spellings of the index.
  expect_identical(attr(icamp(cm7, tree7, index = 'SES.RC', n_draws = 2, cpus = 1), 'index'), 'ses_rc')

  out <- capture.output(print(r7))
  expect_true(any(grepl('3 bins \\(max_distance 2.2, at least 2 taxa\\); confidence above 0.975; 9 draws', out)))
  expect_true(any(grepl('Pairs ($pairs): 28', out, fixed = TRUE)))
  out <- capture.output(print(rs))
  expect_true(any(grepl('betaNRI beyond 1.5, RC beyond 0.5', out)))
  out <- capture.output(print(r9))
  expect_true(any(grepl('^1 bin ', out)))

  # Plots.
  grDevices::pdf(NULL)
  expect_identical(plot(rg), rg)
  expect_identical(plot_bar(r7), r7)
  expect_identical(plot_heatmap(rg), rg)
  expect_identical(plot_heatmap(rg, group = 'b', n_bins = 2, main = 'B'), rg)
  expect_identical(plot_heatmap(rs, col = 'roma'), rs)
  expect_identical(plot_bar(rs), rs)
  expect_error(plot_heatmap(rg, group = 'c'), 'must be one of "all", "a", "b"')
  expect_error(plot_heatmap(rg, n_bins = 0), 'at least 1')
  grDevices::dev.off()



  # Arguments. ====

  expect_error(icamp(cm7, tree7, taxa_dm = pdu), 'not both')
  expect_error(icamp(cm7), '`tree` or `taxa_dm` is required')
  expect_error(icamp(cm7 / 2, tree7), 'whole numbers')
  expect_error(icamp(cm7[1, , drop = FALSE], tree7), 'at least two samples')
  expect_error(icamp(cm7 * 0L, tree7), 'no taxon present')
  expect_error(icamp(cm7, tree7, index = 'ses'), '`index` must be one of')
  expect_error(icamp(cm7, tree7, n_draws = 1), '`n_draws` must be a whole number from 2')
  expect_error(icamp(cm7, tree7, min_bin_size = 0), '`min_bin_size` must be a whole number')
  expect_error(icamp(cm7, tree7, min_bin_size = 2.5), '`min_bin_size` must be a whole number')
  expect_error(icamp(cm7, tree7, max_distance = -1), '`max_distance` must be a single non-negative number')
  expect_error(icamp(cm7, tree7, nti_threshold = NA), '`nti_threshold` must be')
  expect_error(icamp(cm7, tree7, conf_threshold = 1.5), '`conf_threshold` must be from 0 to 1')
  expect_error(icamp(cm7, tree7, groups = 1:8), 'No group has two or more samples')
  expect_error(icamp(cm7, 'tree'), 'not a valid phylo')
  expect_error(icamp(unname(cm7), tree7), 'must have taxa names')
  t2 <- tree7
  t2$edge.length <- NULL
  expect_error(icamp(cm7, t2), 'branch lengths')
  t2 <- tree7
  t2$edge.length[1] <- -1
  expect_error(icamp(cm7, t2), 'negative branch lengths')
  expect_error(icamp(cbind(cm7, x = 1L), tree7), 'not in `tree`')
  big <- cm7
  big[1, 1] <- 3e9
  expect_error(icamp(big, tree7), 'at most 2\\^31')
  # An unrooted tree: a warning.
  expect_warning(
    icamp(cm7[, 1:3], read_tree('(a1:1,a2:2,b1:4);'), n_draws = 2, cpus = 1),
    'looks unrooted' )



  # cpus. ====

  expect_identical(
    icamp(ec, mieco::ex_tree, min_bin_size = 2, n_draws = 49, cpus = 1),
    icamp(ec, mieco::ex_tree, min_bin_size = 2, n_draws = 49, cpus = 2) )


  # ---- validation ----



  # iCAMP's bins. ====

  ex <- readRDS('expected/icamp.rds')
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
