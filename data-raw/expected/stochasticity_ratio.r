# Expected results for tests/full/{build,validation}/test-stochasticity_ratio.r, from NST
# 3.1.10 (GPL-2: run for its outputs only; its code was not read). Run from
# the package root:
#
#     Rscript data-raw/expected/stochasticity_ratio.r
#
# Writes tests/full/expected/stochasticity_ratio.rds.
#
# The table: 12 samples of 40 features, 250 individuals each, in two groups
# built to differ in determinism: 'selected' samples draw most of their
# individuals from the same 8 features, 'random' samples from the whole
# pool.
#
# * null_tables: 40 null tables of NST's taxo.null() (null model "PF",
#   "region" abundances), and cNST()'s ratios given those tables (Ruzicka,
#   Bray-Curtis, Jaccard and Sorensen dissimilarities from
#   vegan::vegdist()), group by group (index.grp) and pair by pair
#   (index.pair.grp), which stochasticity_ratio() must match exactly given
#   the same tables.
# * boot: nst.boot()'s 999 bootstrap values of each ratio of each group
#   (out.detail), from the Ruzicka cNST() result above, and its two-tailed
#   p.count. Every value must be one of those mieco gives over all the
#   resamples of the group's samples (enumerated), and the p-values those
#   mieco computes from NST's values.
# * tnst: tNST() with 9,999 draws, for null models "PF" and "PE" (Ruzicka):
#   each pair's mean null similarity (E.ij) and the sd of its null
#   dissimilarities, and the groups' MST, which mieco must match within
#   their Monte Carlo error.

library(NST)
library(vegan)

set.seed(20261221)
n    <- 12
D    <- 40
pool <- rexp(D)
sel  <- pool * rep(c(25, 1), c(8, D - 8))
counts <- rbind(
  t(rmultinom(6, 250, sel)),
  t(rmultinom(6, 250, pool)) )
dimnames(counts) <- list(sprintf('S%02d', 1:n), sprintf('F%02d', 1:D))
counts <- counts[, colSums(counts) > 0]
groups <- rep(c('selected', 'random'), each = 6)
grp    <- data.frame(group = groups, row.names = rownames(counts))


# Null tables, and cNST() given them.
K <- 40
null_tables <- lapply(seq_len(K), function (k)
  taxo.null(counts, sp.freq = 'prop', samp.rich = 'fix', abundance = 'region'))

cn <- list()
for (m in c('ruzicka', 'bray', 'jaccard', 'sorensen')) {
  dfun <- switch(m,
    ruzicka  = function (x) as.matrix(vegdist(x, 'jaccard')),
    bray     = function (x) as.matrix(vegdist(x, 'bray')),
    jaccard  = function (x) as.matrix(vegdist(x, 'jaccard', binary = TRUE)),
    sorensen = function (x) as.matrix(vegdist(x, 'bray', binary = TRUE)) )
  r <- cNST(beta.obs = dfun(counts), beta.rand.list = lapply(null_tables, dfun),
            group = grp, Dmax = 1, output.detail = TRUE)
  cn[[m]] <- r
}

grp_table  <- function (r) {
  g <- r$index.grp
  data.frame(group = g$group, st = g[[3]], nst = g[[4]], mst = g[[5]], stringsAsFactors = FALSE)
}
pair_table <- function (r) {
  p <- r$index.pair.grp
  data.frame(group = p$group, name1 = p$name1, name2 = p$name2,
             C = p[[grep('^C.ij', names(p))]], E = p[[grep('^E.ij', names(p))]],
             st = p[[grep('^ST.ij', names(p))]], mst = p[[grep('^MST.ij', names(p))]],
             stringsAsFactors = FALSE)
}


# The bootstrap, from the Ruzicka result.
set.seed(1)
bt <- nst.boot(cn$ruzicka, rand = 999, trace = FALSE, two.tail = TRUE, out.detail = TRUE)
boot_values <- lapply(c(ST = 'ST.boot', NST = 'NST.boot', MST = 'MST.boot'),
                      function (nm) lapply(bt$detail[[nm]], as.numeric))
boot_p <- data.frame(
  index  = bt$compare$Index, group1 = bt$compare$group1, group2 = bt$compare$group2,
  p      = as.numeric(bt$compare$p.count), stringsAsFactors = FALSE )


# tNST() with many draws.
tnst <- list()
for (nm in c('PF', 'PE')) {
  set.seed(2)
  r <- tNST(counts, grp, dist.method = 'jaccard', abundance.weighted = TRUE,
            rand = 9999, output.rand = TRUE, nworker = 1, null.model = nm)
  p  <- r$index.pair.grp
  on <- r$details$obs3
  key <- function (a, b) paste(pmin(a, b), pmax(a, b))
  sdd <- apply(r$details$dist.ran, 1, stats::sd)[match(key(p$name1, p$name2), key(on[, 1], on[, 2]))]
  tnst[[tolower(nm)]] <- list(
    pairs = data.frame(name1 = p$name1, name2 = p$name2,
                       E = p[[grep('^E.ij', names(p))]], sd = sdd, stringsAsFactors = FALSE),
    groups = grp_table(r) )
}


saveRDS(
  object = list(
    counts      = counts,
    groups      = groups,
    null_tables = null_tables,
    cnst_groups = lapply(cn, grp_table),
    cnst_pairs  = lapply(cn, pair_table),
    boot_values = boot_values,
    boot_p      = boot_p,
    tnst        = tnst ),
  file    = 'tests/full/expected/stochasticity_ratio.rds',
  version = 2 )
