# Writes tests/full/expected/strat_tests.rds: the stratified Wilcoxon test
# of coin 1.4 (wilcox_test(y ~ g | block, distribution = 'asymptotic'),
# GPL-2, output only) and the generalized fold change and AUROC of
# SIAMCAT 2.18's check.associations() (GPL-3, output only), for the
# samples that test-strat_tests.r compares alpha_wilcoxon() and
# da_wilcoxon() with `strata`, and da_wilcoxon()'s `gfc`, against.
#
# Neither package is read for mieco's code (clean room: van Elteren 1960,
# Hollander, Wolfe & Chicken 2014, Wirbel et al. 2019, and the packages'
# documentation); their outputs are stored, as the tests never call a
# reference package.
#
# Run from the package root, with coin and SIAMCAT installed in a scratch
# library:
#
#     R_LIBS=<scratch lib> Rscript data-raw/expected/strat_tests.r
#
# Contents:
#   coin      a list of list(y, g, block, p, z, versions): coin's p-value and
#             standardized statistic, for group g's first level (`a`)
#             against the second (`b`), y the values.
#   siamcat   list(rel (features x samples relative abundances), label
#             ('case' / 'ctrl' per sample), fc, auc, p (check.associations()'s
#             fc, auc and p.val, per feature)), with probs.fc and log.n0 at
#             their defaults (seq(0.1, 0.9, 0.05), 1e-6).

suppressPackageStartupMessages({
  library(coin)
  library(SIAMCAT)
})


#--------------------------------------------------------
# coin: blocked Wilcoxon-Mann-Whitney tests.
#--------------------------------------------------------
cases <- list()
ct <- function (y, g, block) {
  g  <- factor(g, levels = c('a', 'b'))
  bl <- factor(block)
  wt <- wilcox_test(y ~ g | bl, distribution = 'asymptotic')
  cases[[length(cases) + 1L]] <<- list(
    y = y, g = as.character(g), block = as.character(block),
    p = pvalue(wt), z = as.numeric(statistic(wt, 'standardized')) )
}

# Two blocks, no ties.
set.seed(3)
y <- c(rnorm(12), rnorm(10, 0.5) + 2)
g <- rep(c('a', 'b', 'a', 'b'), c(6, 6, 5, 5))
b <- rep(c('s1', 's2'), c(12, 10))
ct(y, g, b)

# The same values rounded: ties within the blocks.
ct(round(y), g, b)

# Three blocks of unequal sizes and group shares.
set.seed(4)
y3 <- c(rnorm(9), rnorm(14, 1), rnorm(5, -1))
g3 <- c(rep(c('a', 'b'), c(3, 6)), rep(c('a', 'b'), c(8, 6)), rep(c('a', 'b'), c(2, 3)))
b3 <- rep(c('x', 'y', 'z'), c(9, 14, 5))
ct(y3, g3, b3)

# One block: the unstratified normal approximation, without continuity
# correction.
ct(y3[1:9], g3[1:9], rep('x', 9))

# A block with one group only (it adds nothing).
ct(c(y3, 7, 8), c(g3, 'a', 'a'), c(b3, 'w', 'w'))


#--------------------------------------------------------
# SIAMCAT: gFC, AUROC and p-values of relative abundances.
#--------------------------------------------------------
set.seed(7)
n <- 20; D <- 6
cnt <- matrix(rpois(n * D, 20) * rbinom(n * D, 1, 0.7), D, n)
cnt[1, 1:10] <- cnt[1, 1:10] * 5
colnames(cnt) <- sprintf('S%02d', 1:n)
rownames(cnt) <- paste0('f', 1:D)
rel  <- prop.table(cnt, 2)
meta <- data.frame(row.names = colnames(cnt), grp = rep(c('case', 'ctrl'), each = 10))
lab  <- create.label(meta = meta, label = 'grp', case = 'case', verbose = 0)
sc   <- siamcat(feat = rel, label = lab, meta = meta, verbose = 0)
sc   <- check.associations(sc, feature.type = 'original', verbose = 0)
a    <- associations(sc)

siamcat <- list(
  rel = rel, label = meta$grp, fc = a$fc, auc = a$auc, p = a$p.val )


ref <- list(
  r_version = R.version.string,
  versions  = c(coin = as.character(packageVersion('coin')),
                SIAMCAT = as.character(packageVersion('SIAMCAT'))),
  coin      = cases,
  siamcat   = siamcat )
saveRDS(ref, file.path('tests', 'full', 'expected', 'strat_tests.rds'), version = 2)
