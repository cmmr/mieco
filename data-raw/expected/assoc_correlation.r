# Writes tests/full/expected/assoc_correlation.rds: inputs and reference
# results for test-assoc_correlation.r, so that the tests need no reference
# package.
#
# Run from the package root, with mieco installed (for normalize() only),
# and Hmisc, psych and WGCNA installed in a scratch library:
#
#     Rscript data-raw/expected/assoc_correlation.r
#
# Hmisc, psych and WGCNA are GPL: only their outputs are used, never their
# source. Generated with the versions recorded in `versions`.
#
# Inputs (simulated): `counts`, 40 samples x 25 taxa (negative-binomial
# counts with many zeros, so many ties at zero): taxa 1, 2 and 4 follow one
# log-normal signal (strong positive correlations), taxon 3 its inverse
# (strong negative ones), and taxon 25 is all zero (a constant: NA
# correlations).
#
# What is correlated, as assoc_spearman() and assoc_pearson() by default:
#   rel   mieco::normalize(counts, 'percent');
#   clr   mieco::normalize(counts, 'clr', pseudocount = 1).
#
# Fields, each a vector in a `dist`'s order (the packed lower triangle,
# column by column: pairs (2, 1), (3, 1), ..., (25, 24)) of the 300 pairs:
#   hmisc     Hmisc::rcorr(rel, type = 'spearman') and rcorr(clr, type =
#             'pearson'): spearman, spearman_p, pearson, pearson_p (its r
#             and P).
#   psych     psych::corr.test(rel, method = 'spearman', adjust = 'none')
#             and corr.test(clr, method = 'pearson', adjust = 'BH'):
#             spearman, spearman_p, pearson, pearson_p, and pearson_p_bh
#             (the BH-adjusted p-values, above its matrix's diagonal).
#   wgcna     WGCNA::corAndPvalue(clr): pearson, pearson_p (its cor and p).
#   cortest   stats::cor.test(exact = FALSE) of each pair: spearman,
#             spearman_p, pearson, pearson_p (NA for the constant taxon).

suppressPackageStartupMessages(library(mieco))

set.seed(20261208)
n <- 40; p <- 25
mu     <- exp(rnorm(p, 2, 1))
counts <- matrix(
  rnbinom(n * p, mu = rep(mu, each = n), size = 0.6), n, p,
  dimnames = list(sprintf('S%02d', seq_len(n)), sprintf('Taxon%02d', seq_len(p))) )
signal <- exp(rnorm(n, 3, 1))
counts[, 1] <- rpois(n, 2 * signal)
counts[, 2] <- rpois(n, 3 * signal)
counts[, 3] <- rpois(n, 800 / signal)
counts[, 4] <- rpois(n, 2 * signal)
counts[, 25] <- 0L
stopifnot(all(rowSums(counts) > 0))

rel <- unclass(normalize(counts, 'percent'))
clr <- unclass(normalize(counts, 'clr', pseudocount = 1))
attributes(rel) <- list(dim = dim(counts), dimnames = dimnames(counts))
attributes(clr) <- list(dim = dim(counts), dimnames = dimnames(counts))

low <- function (m) m[lower.tri(m)]

versions <- c(R = as.character(getRversion()))


#--------------------------------------------------
# Hmisc::rcorr().
#--------------------------------------------------
versions[['Hmisc']] <- as.character(packageVersion('Hmisc'))
hs <- suppressWarnings(Hmisc::rcorr(rel, type = 'spearman'))
hp <- suppressWarnings(Hmisc::rcorr(clr, type = 'pearson'))
hmisc <- list(
  spearman   = low(hs$r),
  spearman_p = low(hs$P),
  pearson    = low(hp$r),
  pearson_p  = low(hp$P) )


#--------------------------------------------------
# psych::corr.test().
#--------------------------------------------------
versions[['psych']] <- as.character(packageVersion('psych'))
ps  <- suppressWarnings(psych::corr.test(rel, method = 'spearman', adjust = 'none'))
pp  <- suppressWarnings(psych::corr.test(clr, method = 'pearson', adjust = 'BH'))
# corr.test() puts the adjusted p-values above the diagonal.
psych <- list(
  spearman     = low(ps$r),
  spearman_p   = low(ps$p),
  pearson      = low(pp$r),
  pearson_p    = low(pp$p),
  pearson_p_bh = low(t(pp$p)) )


#--------------------------------------------------
# WGCNA::corAndPvalue().
#--------------------------------------------------
versions[['WGCNA']] <- as.character(packageVersion('WGCNA'))
wg <- suppressWarnings(WGCNA::corAndPvalue(clr))
wgcna <- list(pearson = low(wg$cor), pearson_p = low(wg$p))


#--------------------------------------------------
# stats::cor.test(exact = FALSE).
#--------------------------------------------------
pairs   <- which(lower.tri(diag(p)), arr.ind = TRUE)
pairs   <- pairs[order(pairs[, 2], pairs[, 1]), , drop = FALSE]
cortest <- list()
for (m in c('spearman', 'pearson')) {
  x  <- if (m == 'spearman') rel else clr
  r  <- pv <- rep(NA_real_, nrow(pairs))
  for (k in seq_len(nrow(pairs))) {
    a <- x[, pairs[k, 1]]; b <- x[, pairs[k, 2]]
    if (length(unique(a)) < 2 || length(unique(b)) < 2) next
    ct    <- suppressWarnings(cor.test(a, b, method = m, exact = FALSE))
    r[k]  <- ct$estimate
    pv[k] <- ct$p.value
  }
  cortest[[m]] <- r
  cortest[[paste0(m, '_p')]] <- pv
}
stopifnot(all.equal(cortest$spearman, hmisc$spearman, tolerance = 1e-12))


saveRDS(
  list(counts = counts, hmisc = hmisc, psych = psych, wgcna = wgcna,
       cortest = cortest, versions = versions),
  file.path('tests', 'full', 'expected', 'assoc_correlation.rds'),
  version = 2 )
