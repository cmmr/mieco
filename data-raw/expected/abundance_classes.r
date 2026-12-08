# Writes tests/full/expected/abundance_classes.rds: inputs and expected
# results for test-abundance_classes.r.
#
# Run from the package root (no package needed):
#
#     Rscript data-raw/expected/abundance_classes.r
#
# No package implements the classes: the papers apply the rules with their
# own scripts. The expected results come from the rules as Dai et al.
# (2016) and Chen et al. (2019) state them, applied literally below, sample
# by sample, to each feature's relative abundance p (its count over the
# sample's total), with abundant threshold a and rare threshold r:
#
#   AAT  always abundant          p >= a in all samples
#   ART  always rare              p <  r in all samples
#   MT   moderate                 r <= p < a in all samples
#   CRT  conditionally rare       p <  a in all samples, p < r in some
#   CAT  conditionally abundant   p >= r in all samples, p >= a in some
#   CRAT conditionally rare or    p <  r in some samples and p >= a in
#        abundant                 others
#
# pooled: abundant = AAT, CAT, CRAT; moderate = MT; rare = CRT, ART (Chen
# et al.'s "dominant" taxa are AAT, CAT and CRAT). The regional rule
# (rule = "mean") applies the thresholds to the mean of p over the samples.
# Features absent from every sample (of a group) have no class (NA): the
# owner's decision, 2026-12-08.
#
# Inputs:
#
#   crafted  6 samples (S1-S6; group A is S1-S3, B is S4-S6) x 13 features,
#            100000 reads per sample, so that a count of 10 is exactly
#            0.01% (r) and 1000 exactly 1% (a) in floating point (division
#            is correctly rounded). F01-F12 hold every class, values on
#            both thresholds, a feature absent everywhere (F10) and one
#            absent from group B (F04), and features whose class differs by
#            group (F11, F12); F13 fills each sample to 100000.
#   random   40 samples x 300 features of negative binomial counts with
#            means spread over five orders of magnitude, three levels of
#            overdispersion, uneven depths and
#            many zeros, with groups g1 / g2 alternating.

# The rules, literally.
ref_classes <- function (x, a, r, rule = 'all_samples') {
  p    <- x / rowSums(x)
  n    <- nrow(p)
  ab   <- p >= a
  ra   <- p < r
  seen <- colSums(p > 0) > 0
  out  <- data.frame(feature = colnames(x), stringsAsFactors = FALSE)
  mean <- colSums(p) / n
  if (rule == 'all_samples') {
    all_ab <- colSums(ab) == n
    all_ra <- colSums(ra) == n
    any_ab <- colSums(ab) > 0
    any_ra <- colSums(ra) > 0
    cls <- ifelse(all_ab, 'AAT',
           ifelse(all_ra, 'ART',
           ifelse(!any_ab & !any_ra, 'MT',
           ifelse(!any_ab &  any_ra, 'CRT',
           ifelse( any_ab & !any_ra, 'CAT', 'CRAT')))))
    cls[!seen] <- NA
    out$class  <- factor(unname(cls), levels = c('AAT', 'ART', 'MT', 'CRT', 'CAT', 'CRAT'))
    pooled     <- c(AAT = 'abundant', CAT = 'abundant', CRAT = 'abundant', MT = 'moderate',
                    CRT = 'rare', ART = 'rare')[cls]
  }
  else {
    pooled <- ifelse(mean >= a, 'abundant', ifelse(mean < r, 'rare', 'moderate'))
    pooled[!seen] <- NA
  }
  out$pooled     <- factor(unname(pooled), levels = c('abundant', 'moderate', 'rare'))
  out$min        <- unname(apply(p, 2, min))
  out$max        <- unname(apply(p, 2, max))
  out$mean       <- unname(mean)
  out$n_present  <- unname(as.integer(colSums(p > 0)))
  out$n_abundant <- unname(as.integer(colSums(ab)))
  out$n_rare     <- unname(as.integer(colSums(ra)))
  out
}

ref_grouped <- function (x, groups, a, r, rule = 'all_samples') {
  lev <- sort(unique(groups))
  out <- lapply(lev, function (g) {
    d <- ref_classes(x[groups == g, , drop = FALSE], a, r, rule)
    cbind(data.frame(group = factor(rep(g, nrow(d)), levels = lev)), d)
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}


#--------------------------------------------------
# The crafted table.
#--------------------------------------------------
crafted <- rbind(
  F01 = c( 1000,  1000,  1000,  1000,  1000,  1000),   # AAT, on a
  F02 = c(30000, 20000, 25000, 30000, 20000, 25000),   # AAT
  F03 = c(    9,     0,     5,     9,     0,     1),   # ART
  F04 = c(    0,     0,     9,     0,     0,     0),   # ART; absent from B
  F05 = c(   10,    10,    10,    10,    10,    10),   # MT, on r
  F06 = c(  999,   999,   999,   999,   999,   999),   # MT, just below a
  F07 = c(    9,   999,   500,    10,     0,   300),   # CRT
  F08 = c(   10,  1000,   500,   999,  2000,    10),   # CAT
  F09 = c(    0,  1000,    50,     9,  5000,   100),   # CRAT
  F10 = c(    0,     0,     0,     0,     0,     0),   # absent
  F11 = c( 1000,  1000,  1000,     5,     0,     9),   # A: AAT, B: ART
  F12 = c(   10,   500,   999,  1000,  2000,  3000) )  # A: MT, B: AAT
crafted <- rbind(crafted, F13 = 100000 - colSums(crafted))
crafted <- t(crafted)
storage.mode(crafted) <- 'integer'
rownames(crafted) <- paste0('S', 1:6)
stopifnot(all(rowSums(crafted) == 100000), all(crafted >= 0))
crafted_groups <- rep(c('A', 'B'), each = 3)

stopifnot(identical(
  as.character(ref_classes(crafted, 0.01, 1e-4)$class),
  c('AAT', 'AAT', 'ART', 'ART', 'MT', 'MT', 'CRT', 'CAT', 'CRAT', NA, 'CRAT', 'CAT', 'AAT') ))


#--------------------------------------------------
# The random table.
#--------------------------------------------------
set.seed(103)
mu     <- 10 ^ seq(-1.5, 3.5, length.out = 300)
depth  <- round(runif(40, 0.5, 2) * 1000) / 1000
size   <- rep(c(0.4, 5, 50), 100)
random <- vapply(1:300, function (j) stats::rnbinom(40, mu = mu[[j]] * depth, size = size[[j]]), numeric(40))
storage.mode(random) <- 'integer'
dimnames(random) <- list(paste0('S', 1:40), sprintf('F%03d', 1:300))
random_groups <- rep(c('g1', 'g2'), 20)


#--------------------------------------------------
# Expected results.
#--------------------------------------------------
E <- list(
  crafted        = crafted,
  crafted_groups = crafted_groups,
  random         = random,
  random_groups  = random_groups,
  crafted_all    = ref_classes(crafted, 0.01, 1e-4),
  crafted_dai    = ref_classes(crafted, 0.01, 1e-3),
  crafted_mean   = ref_classes(crafted, 0.01, 1e-4, 'mean'),
  crafted_groups_all  = ref_grouped(crafted, crafted_groups, 0.01, 1e-4),
  crafted_groups_mean = ref_grouped(crafted, crafted_groups, 0.01, 1e-4, 'mean'),
  random_all     = ref_classes(random, 0.01, 1e-4),
  random_dai     = ref_classes(random, 0.01, 1e-3),
  random_mean    = ref_classes(random, 0.01, 1e-4, 'mean'),
  random_groups_all = ref_grouped(random, random_groups, 0.01, 1e-4) )

saveRDS(E, file.path('tests', 'full', 'expected', 'abundance_classes.rds'), version = 2)
