# Expected results for tests/full/{build,validation}/test-icamp.r, from iCAMP 1.9.1 and ape
# 5.8-1 (GPL: run for their outputs only; none of iCAMP's source was
# read). Run from the package root:
#
#     Rscript data-raw/expected/icamp.r
#
# Writes tests/full/expected/icamp.rds. Takes about half an hour (iCAMP's
# binning and its null model analysis are slow).
#
# * iCAMP::taxa.binphy.big(): the bins of 8 random trees (some with
#   branch lengths by Grafen's method, so with ties of depth) at two
#   distance limits and two bin sizes; and of a tree pruned to a table's
#   taxa (ape::keep.tip()), for icamp()'s pruning. The phylogenetic
#   distances are given to it as a bigmemory matrix of
#   ape::cophenetic.phylo(), as pdist.big() would write it.
# * iCAMP::icamp.big() on a 10-sample, 40-taxon table (a group of samples
#   richer in 15 taxa, one sample lacking half of them), bin.size.limit 5,
#   rand 200, correct.special = FALSE, detail.null = TRUE, with
#   sig.index "Confidence" and "SES.RC": per bin and pair, the observed
#   beta MPD and Bray-Curtis, the mean and sd of their null values, the
#   indices and bin weights, and the pairs' process importances.
#   icamp.bins() of the Confidence run, with two groups: Pt, Ptk, BPtk.
#
# Findings (2026-12-21), the basis of icamp()'s rules:
#
# * Bins: the tree is cut at d = (max patristic distance - ds) / 2 below
#   the root; clades below the cut are strict bins (a strict bin's id is
#   its node). Small bins merge bottom-up: at each node, children's small
#   groups are united (labelled by the node) when no child holds a large
#   bin, else each joins the large bin whose label node is nearest its own.
#   Final bins are numbered in the order of their labels. This gave
#   iCAMP's partitions and labels on every case; when no strict bin is
#   small, iCAMP returns NA for the merged columns (left out here).
# * beta MPD per bin = sum_{s,t in bin} p_sk p_tl d_st, p relative to the
#   sample's whole total (its unit.sum default; 0 when a sample lacks the
#   bin); Bray-Curtis per bin = sum_{t in bin} |p_tk - p_tl| / 2; bin
#   weight (f_k + f_l) / 2.
# * Confidence: n_< / n when n_< >= n_>, else -n_> / n; SES: (obs - mean) /
#   sd, 0 when sd is 0; RC = 2 (n_< + n_= / 2) / n - 1. Classes by strict
#   inequalities (values at 0.975 and 0.95 occurred and were not
#   significant). icamp.bins(): Ptk = sum w W / sum w over a group's pairs,
#   BPtk = sum w W / m, Pt the pairs' mean.
# * correct.special = TRUE (the default) moved some bins of pairs where
#   one sample lacks the bin to selection (-99 / -1.1 or +1.1), with signs
#   that depended on the samples' order; not reproduced.
# * change.sigindex(sig.index = "SES.RC") reported z-scores of Bray-Curtis
#   as its "RCbraya" (a bug); the SES.RC run of icamp.big() itself gives RC.

library(ape)
library(bigmemory)
library(iCAMP)

wd <- file.path(tempdir(), 'icamp_fixture')
dir.create(wd, showWarnings = FALSE)

# The bins of `tree`, by taxa.binphy.big() on its cophenetic distances.
icamp_bins <- function (tree, ds, lim) {
  cp <- cophenetic(tree)
  d  <- file.path(wd, paste0('pd', sample.int(1e9, 1)))
  dir.create(d)
  as.big.matrix(cp, backingfile = 'pd.bin', descriptorfile = 'pd.desc', backingpath = d)
  tb <- suppressMessages(taxa.binphy.big(
    tree, pd.desc = 'pd.desc', pd.spname = rownames(cp), pd.wd = d, ds = ds,
    bin.size.limit = lim, nworker = 1 ))
  unlink(d, recursive = TRUE)
  sb <- tb$sp.bin[tree$tip.label, ]
  list(strict = as.integer(sb[, 1]), label = as.integer(sb[, 2]), bin = as.integer(sb[, 3]))
}


#--------------------------------------------------------
# Bins.
#--------------------------------------------------------
bins <- list()
for (k in 1:8) {
  set.seed(100 + k)
  nt   <- sample(20:70, 1)
  tree <- rtree(nt)
  tree$edge.length <- tree$edge.length * runif(1, 0.1, 0.5)
  if (k %% 4 == 0) tree <- compute.brlen(tree, 'Grafen')
  maxpd <- max(cophenetic(tree))
  for (ds in c(0.1, 0.3) * maxpd) for (lim in c(4, 8)) {
    b <- icamp_bins(tree, ds, lim)
    if (anyNA(b$bin)) next
    bins[[length(bins) + 1]] <- list(newick = write.tree(tree), ds = ds, lim = lim, bins = b)
  }
}

# A tree pruned to the taxa of a table.
set.seed(5)
tree  <- rtree(60)
tree$edge.length <- tree$edge.length / 3
taxa  <- sample(tree$tip.label, 40)
pr    <- keep.tip(tree, taxa)
pruned <- list(newick = write.tree(tree), taxa = pr$tip.label, ds = 0.2, lim = 5,
               bins = icamp_bins(pr, 0.2, 5))


#--------------------------------------------------------
# icamp.big().
#--------------------------------------------------------
set.seed(7)
nt <- 40; ns <- 10
tree <- rtree(nt)
tree$edge.length <- tree$edge.length / 4
grp  <- rep(1:2, each = ns / 2)
lam  <- matrix(rgamma(ns * nt, 0.3, 0.05), ns, nt)
lam[grp == 1, 1:15] <- lam[grp == 1, 1:15] * 5
comm <- matrix(rpois(ns * nt, lam), ns, nt, dimnames = list(paste0('S', 1:ns), tree$tip.label))
comm[3, 20:40] <- 0
comm <- comm[, colSums(comm) > 0]
tree <- keep.tip(tree, colnames(comm))
cp   <- cophenetic(tree)
as.big.matrix(cp, backingfile = 'pd.bin', descriptorfile = 'pd.desc', backingpath = wd)

runs <- list()
for (sig in c('Confidence', 'SES.RC')) {
  set.seed(11)
  r <- icamp.big(
    comm = comm, tree = tree, pd.desc = 'pd.desc', pd.spname = rownames(cp), pd.wd = wd,
    rand = 200, nworker = 1, prefix = 'x', ds = 0.2, bin.size.limit = 5,
    detail.null = TRUE, sig.index = sig, correct.special = FALSE, output.wd = wd,
    qp.save = FALSE, detail.save = TRUE, temp.save = FALSE )

  # Per bin and pair (pairs in dist order: sample i < j), long format.
  ij <- which(lower.tri(matrix(0, ns, ns)), arr.ind = TRUE)  # row j, col i
  nb <- length(r$rand$bMPD.obs)
  slots <- do.call(rbind, lapply(seq_len(nb), function (b) {
    R1 <- as.matrix(r$rand$bMPDi.rand[[b]][, -(1:2)])
    R2 <- as.matrix(r$rand$BCa.rand[[b]][, -(1:2)])
    data.frame(
      pair = seq_len(nrow(ij)), bin = b,
      mpd_obs = r$rand$bMPD.obs[[b]][ij], mpd_mean = rowMeans(R1), mpd_sd = apply(R1, 1, sd),
      bc_obs = r$rand$BC.obs[[b]][ij], bc_mean = rowMeans(R2), bc_sd = apply(R2, 1, sd),
      mpd_index = r$detail$SigbMPDi[[b + 2]], bc_index = r$detail$SigBCa[[b + 2]],
      w = r$detail$bin.weight[[b + 2]] )
  }))
  imp <- as.matrix(r[[1]][, 3:7])
  # iCAMP's columns: HeS, HoS, DL, HD, DR; mieco's order: HoS, HeS, HD, DL, DR.
  imp <- unname(imp[, c(2, 1, 4, 3, 5)])
  runs[[sig]] <- list(slots = slots, importance = imp, n_draws = 200,
                      bins = as.integer(r$detail$taxabin$sp.bin[colnames(comm), 3]))
  if (sig == 'Confidence') {
    treat <- data.frame(g = rep(c('a', 'b'), each = ns / 2), row.names = rownames(comm))
    ib <- icamp.bins(r, treat = treat, silent = TRUE)
    runs[[sig]]$Pt  <- ib$Pt
    runs[[sig]]$Ptk <- ib$Ptk
    runs[[sig]]$BPtk <- ib$BPtk
  }
}

expected <- list(
  bins   = bins,
  pruned = pruned,
  icamp  = list(comm = comm, tree = unclass(tree), runs = runs) )  # the tree itself: Newick rounds lengths
saveRDS(expected, 'tests/full/expected/icamp.rds', version = 2)
