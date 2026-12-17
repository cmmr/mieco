# Writes tests/full/expected/filter_features.rds: the features that
# microViz's tax_filter(), phyloseq's filter_taxa() (with genefilter's
# kOverA(), pOverA() and filterfun()), genefilter's genefilter() and
# microbiome's core_members() keep from a few tables, for
# test-filter_features.r, so that the tests need no reference package. Run
# from the package root, with the references in REF_LIB (and mieco, for the
# comparison printed at the end):
#
#     REF_LIB=/opt/rlib-filter:/opt/rlib-animal_elephants \
#       Rscript data-raw/expected/filter_features.r
#
# phyloseq 1.46.0 (AGPL-3), genefilter 1.84.0 (Artistic-2.0), microbiome
# 1.24.0 (BSD-2) and microViz 0.13.2 (GPL >= 3) are run as black boxes,
# from their documentation; their source was not read.
#
# filter_features(counts, detection, prevalence, total): a number above 0
# and below 1 is a fraction (of the sample's total; of the samples; of the
# table's total), 1 or more a count (reads; samples; reads); all inclusive
# (>=), and detection = 0 is > 0. microViz's tax_filter() reads its
# thresholds the same way (min_total_abundance is `total`); genefilter's
# kOverA(k, A) and pOverA(p, A) and microbiome's core_members() (by
# default) are strict, so their counts translate as detection = A + 1 and,
# for a strict fraction p of n samples, prevalence = floor(p * n) + 1.
#
# The table: 30 samples x 80 features of negative binomial abundances,
# every sample drawn to exactly 2,500 reads, so that 25 reads is exactly 1%
# and 250 exactly 10%; then features planted at the thresholds the rules
# use (see `plant()` below), one feature absent from every sample, and
# seven more (F81-F87) planted at totals (the table has 75,000 reads, so
# 30 reads is exactly 0.04% and 15 exactly 0.02%). Each
# sample's total is kept at 2,500 by moving reads to or from its most
# abundant feature (among the first 64). Two more tables: the same with two
# samples emptied (zero-sum samples, for fractional detection) and with
# some values NA.
#
# Each case gives `calls`, the arguments of one or more filter_features()
# calls applied in turn (see ?filter_features, "Compared with other
# packages"), the table (`table`: 'counts', 'zero' or 'na'), the
# reference's kept features (`keep`, a logical vector by feature) and, for
# phyloseq's prune = TRUE, the pruned table (`pruned`, samples x features).

lib <- strsplit(Sys.getenv('REF_LIB', unset = '/opt/rlib-filter:/opt/rlib-animal_elephants'), ':')[[1]]
.libPaths(c(lib, .libPaths()))
suppressMessages({
  library(phyloseq)
  library(genefilter)
  library(microbiome)
  library(microViz)
})
stopifnot(
  packageVersion('phyloseq') == '1.46.0', packageVersion('genefilter') == '1.84.0',
  packageVersion('microbiome') == '1.24.0', packageVersion('microViz') == '0.13.2' )


#--------------------------------------------------------
# The tables.
#--------------------------------------------------------
set.seed(132)
n <- 30L
D <- 80L
mu <- exp(stats::rnorm(D, 0, 2))
x  <- t(vapply(seq_len(n), function (s) {
  lam <- stats::rgamma(D, shape = 0.5, rate = 0.5 / mu)
  as.vector(stats::rmultinom(1, 2500, lam / sum(lam)))
}, numeric(D)))
dimnames(x) <- list(sprintf('S%02d', seq_len(n)), sprintf('F%02d', seq_len(D)))

S <- function (...) sprintf('S%02d', c(...))
plant <- function (j, v) {
  x[, j] <<- 0
  x[names(v), j] <<- v
}
plant(65, stats::setNames(c(25, 25, 25, 24), S(1:4)))          # exactly 1% in exactly 3 (10%) samples
plant(66, stats::setNames(c(250, 250, 250, 250, 1), S(1:5)))   # exactly 10% in exactly 4 samples
plant(67, stats::setNames(c(250, 250, 250, 249), S(6:9)))      # 10% in 3 samples, 9.96% in a 4th
plant(68, stats::setNames(rep(249, 10), S(10:19)))             # just below 10%, in 10 samples
plant(69, c(S20 = 250, S21 = 3))                               # exactly 10% in one sample
plant(70, stats::setNames(rep(1, 3), S(22:24)))                # present in exactly 3 (10%) samples
plant(71, c(S01 = 25, S02 = 3, S03 = 1, S04 = 2))              # largest value exactly 25, in 4 samples
plant(72, c(S05 = 26, S06 = 1, S07 = 1))                       # 26 in one sample, in 3 samples
plant(73, c(S08 = 26, S09 = 1))                                # 26 in one sample, in 2 samples
plant(74, c(S10 = 40, S11 = 30, S12 = 30))                     # in exactly 3 samples
plant(75, stats::setNames(rep(2, 5), S(13:17)))                # 2 reads in exactly 5 samples
plant(76, stats::setNames(rep(1, 3), S(1:3)))                  # present in exactly 3 (10%) samples
plant(77, stats::setNames(rep(5, 9), S(1:9)))                  # 5 reads in 9 (30%) samples
plant(78, stats::setNames(c(6, 6, 6, 5, 5, 7), S(1, 11, 21, 2, 12, 22)))   # 6.5: in 1 sample
plant(79, c(S20 = 125, S21 = 125))                             # exactly 5% in exactly 2 samples
x[, 80] <- 0                                                    # absent everywhere

# Totals (item 136): appended, so that the draws above are unchanged.
x <- cbind(x, matrix(0, n, 7L, dimnames = list(NULL, sprintf('F%02d', 81:87))))
plant(81, c(S01 = 4, S02 = 3, S03 = 3))                         # total exactly 10, in 3 samples
plant(82, c(S04 = 2, S05 = 2, S06 = 2, S07 = 2, S08 = 1))       # total 9, in 5 samples
plant(83, stats::setNames(rep(5, 6), S(1:6)))                  # total 30: exactly 0.04%, in 6 samples
plant(84, stats::setNames(c(5, 5, 5, 5, 5, 4), S(7:12)))       # total 29, in 6 samples
plant(85, c(S13 = 1))                                          # a singleton
plant(86, c(S14 = 1, S15 = 1))                                 # total 2
plant(87, c(S16 = 15))                                         # total 15: exactly 0.02%, in 1 sample
D <- ncol(x)

big <- apply(x[, 1:64], 1, which.max)
x[cbind(seq_len(n), big)] <- x[cbind(seq_len(n), big)] + 2500 - rowSums(x)
stopifnot(all(rowSums(x) == 2500), all(x >= 0))

# Two samples emptied: their relative abundances are 0, and they still
# count in the fraction of samples.
xz <- x
xz[c('S29', 'S30'), ] <- 0

# Some values NA (not detected, in no total).
xna <- x
xna[cbind(c(1, 2, 3, 13, 14, 20), c(77, 77, 77, 75, 75, 79))] <- NA

feat <- colnames(x)
as_keep <- function (kept) stats::setNames(feat %in% kept, feat)
otu  <- function (p) {
  m <- as(otu_table(p), 'matrix')
  if (taxa_are_rows(p)) t(m) else m
}
make_ps <- function (m) phyloseq(
  otu_table(m, taxa_are_rows = FALSE),
  sample_data(data.frame(i = seq_len(nrow(m)), row.names = rownames(m))),
  tax_table(matrix(colnames(m), ncol = 1, dimnames = list(colnames(m), 'Genus'))) )  # for microViz
props_of <- function (m) {
  tot <- rowSums(m)
  p   <- m / tot
  p[tot == 0, ] <- 0      # a sample of zeros has relative abundance 0
  p
}

ps    <- make_ps(x)
props <- props_of(x)
ps_p  <- make_ps(props)
ps_zp <- make_ps(props_of(xz))
ps_z  <- make_ps(xz)

cases <- list()
add <- function (name, calls, keep, ref, table = 'counts', pruned = NULL) {
  if (!length(calls)) calls <- list(list())
  else if (!is.list(calls[[1]])) calls <- list(calls)
  cases[[name]] <<- list(calls = calls, table = table, keep = keep, pruned = pruned, ref = ref)
}


#--------------------------------------------------------
# microViz's tax_filter(): inclusive; a value below 1 is
# a fraction. On counts, and on relative abundances with
# use_counts = FALSE.
#--------------------------------------------------------
tf <- function (p, ...) as_keep(tax_filter(p, ..., names_only = TRUE, verbose = FALSE))

add('mv_default', list(), tf(ps),
    'tax_filter(ps): min_prevalence = 1, prev_detection_threshold = 1')
add('mv_detection_1', list(detection = 1), tf(ps),
    'tax_filter(ps): prev_detection_threshold = 1 is detection = 1 too')
add('mv_owner_prev_0.1', list(prevalence = 0.1), tf(ps, min_prevalence = 0.1, undetected = 0),
    'tax_filter(ps, min_prevalence = 0.1, undetected = 0)')
add('mv_prev_3', list(prevalence = 3), tf(ps, min_prevalence = 3, undetected = 0),
    'tax_filter(ps, min_prevalence = 3, undetected = 0)')
add('mv_d25_p4', list(detection = 25, prevalence = 4),
    tf(ps, min_prevalence = 4, prev_detection_threshold = 25),
    'tax_filter(ps, min_prevalence = 4, prev_detection_threshold = 25)')
add('mv_d26', list(detection = 26), tf(ps, min_sample_abundance = 26),
    'tax_filter(ps, min_sample_abundance = 26)')
add('mv_d5_p0.3', list(detection = 5, prevalence = 0.3),
    tf(ps, min_prevalence = 0.3, prev_detection_threshold = 5),
    'tax_filter(ps, min_prevalence = 0.3, prev_detection_threshold = 5)')
add('mv_d2_p5', list(detection = 2, prevalence = 5),
    tf(ps, min_prevalence = 5, prev_detection_threshold = 2),
    'tax_filter(ps, min_prevalence = 5, prev_detection_threshold = 2)')
add('mv_d6.5_p1', list(detection = 6.5),
    tf(ps, min_prevalence = 1, prev_detection_threshold = 6.5),
    'tax_filter(ps, prev_detection_threshold = 6.5): a non-whole count')
add('mv_owner_d0.1', list(detection = 0.1),
    tf(ps_p, min_prevalence = 1, prev_detection_threshold = 0.1, use_counts = FALSE),
    'tax_filter(proportions, prev_detection_threshold = 0.1, use_counts = FALSE)')
add('mv_owner_d0.1_p4', list(detection = 0.1, prevalence = 4),
    tf(ps_p, min_prevalence = 4, prev_detection_threshold = 0.1, use_counts = FALSE),
    'tax_filter(proportions, min_prevalence = 4, prev_detection_threshold = 0.1, use_counts = FALSE)')
add('mv_d0.01_p0.1', list(detection = 0.01, prevalence = 0.1),
    tf(ps_p, min_prevalence = 0.1, prev_detection_threshold = 0.01, use_counts = FALSE),
    'tax_filter(proportions, min_prevalence = 0.1, prev_detection_threshold = 0.01, use_counts = FALSE)')
add('mv_d0.001_p0.05', list(detection = 0.001, prevalence = 0.05),
    tf(ps_p, min_prevalence = 0.05, prev_detection_threshold = 0.001, use_counts = FALSE),
    'tax_filter(proportions, min_prevalence = 0.05, prev_detection_threshold = 0.001, use_counts = FALSE)')
add('mv_d0.05_p2', list(detection = 0.05, prevalence = 2),
    tf(ps_p, min_prevalence = 2, prev_detection_threshold = 0.05, use_counts = FALSE),
    'tax_filter(proportions, min_prevalence = 2, prev_detection_threshold = 0.05, use_counts = FALSE)')
add('mv_zero_d0.01_p0.1', list(detection = 0.01, prevalence = 0.1),
    tf(ps_zp, min_prevalence = 0.1, prev_detection_threshold = 0.01, use_counts = FALSE),
    'tax_filter(proportions with two samples of zeros, min_prevalence = 0.1, prev_detection_threshold = 0.01, use_counts = FALSE)',
    table = 'zero')
add('mv_zero_d0.1_p2', list(detection = 0.1, prevalence = 2),
    tf(ps_zp, min_prevalence = 2, prev_detection_threshold = 0.1, use_counts = FALSE),
    'tax_filter(proportions with two samples of zeros, min_prevalence = 2, prev_detection_threshold = 0.1, use_counts = FALSE)',
    table = 'zero')
add('mv_zero_p0.1', list(prevalence = 0.1), tf(ps_z, min_prevalence = 0.1, undetected = 0),
    'tax_filter(counts with two samples of zeros, min_prevalence = 0.1, undetected = 0)',
    table = 'zero')

# Totals (item 136): min_total_abundance, a count or a proportion of all the
# reads, inclusive; with prevalence and detection, AND.
add('mv_total_2', list(total = 2), tf(ps, min_total_abundance = 2),
    'tax_filter(ps, min_total_abundance = 2): singletons removed')
add('mv_total_10', list(total = 10), tf(ps, min_total_abundance = 10),
    'tax_filter(ps, min_total_abundance = 10): a feature at exactly 10')
add('mv_total_0.0004', list(total = 0.0004), tf(ps, min_total_abundance = 0.0004),
    'tax_filter(ps, min_total_abundance = 0.0004): a feature at exactly 30 of 75,000 reads')
add('mv_total_0.0002', list(total = 0.0002), tf(ps, min_total_abundance = 0.0002),
    'tax_filter(ps, min_total_abundance = 0.0002): a feature at exactly 15 of 75,000 reads')
add('mv_total_0.0004_p6', list(total = 0.0004, prevalence = 6),
    tf(ps, min_total_abundance = 0.0004, min_prevalence = 6, undetected = 0),
    'tax_filter(ps, min_total_abundance = 0.0004, min_prevalence = 6, undetected = 0)')
add('mv_total_10_d2_p3', list(detection = 2, prevalence = 3, total = 10),
    tf(ps, min_total_abundance = 10, min_prevalence = 3, prev_detection_threshold = 2),
    'tax_filter(ps, min_total_abundance = 10, min_prevalence = 3, prev_detection_threshold = 2)')
add('mv_total_0.00005_p0.1', list(total = 0.00005, prevalence = 0.1),
    tf(ps, min_total_abundance = 0.00005, min_prevalence = 0.1, undetected = 0),
    'tax_filter(ps, min_total_abundance = 0.00005, min_prevalence = 0.1, undetected = 0): Bokulich et al.\'s 0.005%')
add('mv_zero_total_0.0004', list(total = 0.0004), tf(ps_z, min_total_abundance = 0.0004),
    'tax_filter(counts with two samples of zeros, min_total_abundance = 0.0004): of 70,000 reads',
    table = 'zero')
# (Not on relative abundances: tax_filter()'s help asks for counts with a
# min_total_abundance, and on proportions with use_counts = FALSE it keeps
# neither the features whose share of the table's total, nor those whose
# sum, is at least the fraction given.)


#--------------------------------------------------------
# phyloseq's filter_taxa() with genefilter's functions:
# strict abundances (detection = A + 1 for counts).
#--------------------------------------------------------
ft <- function (p, ...) {
  pr <- filter_taxa(p, filterfun(...), prune = TRUE)
  list(keep = as_keep(taxa_names(pr)), pruned = otu(pr))
}

for (ka in list(c(1, 25), c(3, 0), c(5, 10), c(30, 0), c(4, 1))) {
  r <- ft(ps, kOverA(ka[[1]], ka[[2]]))
  add(sprintf('kOverA_%g_%g', ka[[1]], ka[[2]]),
      list(detection = ka[[2]] + 1, prevalence = ka[[1]]), r$keep,
      sprintf('filter_taxa(ps, filterfun(kOverA(%g, %g)), prune = TRUE)', ka[[1]], ka[[2]]),
      pruned = r$pruned)
}
for (pa in list(c(0.1, 0), c(0.25, 4), c(0.5, 0))) {
  r <- ft(ps, pOverA(pa[[1]], pa[[2]]))
  add(sprintf('pOverA_%g_%g', pa[[1]], pa[[2]]),
      list(detection = pa[[2]] + 1, prevalence = pa[[1]]), r$keep,
      sprintf('filter_taxa(ps, filterfun(pOverA(%g, %g)), prune = TRUE)', pa[[1]], pa[[2]]),
      pruned = r$pruned)
}

# Two conditions, two calls: "more than 25 reads in at least one sample and
# present in at least three samples" (the aquatic_saline_lakes filter).
r <- ft(ps, kOverA(1, 25), kOverA(3, 0))
add('two_calls_counts', list(list(detection = 26), list(prevalence = 3)), r$keep,
    'filter_taxa(ps, filterfun(kOverA(1, 25), kOverA(3, 0)), prune = TRUE)', pruned = r$pruned)
# Totals with genefilter's kOverA() (AND), and phyloseq's tutorial's mean
# of relative abundances (strict; no feature is at either threshold).
r <- ft(ps, kOverA(3, 1), function (v) sum(v) > 9)
add('kOverA_3_1_total_9', list(detection = 2, prevalence = 3, total = 10), r$keep,
    'filter_taxa(ps, filterfun(kOverA(3, 1), function (x) sum(x) > 9), prune = TRUE)', pruned = r$pruned)
for (m in c(1e-5, 5e-4)) {
  stopifnot(min(abs(colMeans(props) - m)) > 1e-9)
  r <- list(keep = as_keep(taxa_names(filter_taxa(ps_p, function (v) mean(v) > m, prune = TRUE))))
  add(sprintf('ps_mean_%g', m), list(total = m), r$keep,
      sprintf('filter_taxa(proportions, function (x) mean(x) > %g, TRUE) (phyloseq\'s tutorial: 1e-5)', m),
      table = 'props')
}

# A fraction first (the shares of the whole table), then a count.
r <- ft(ps_p, kOverA(1, 0.0104 - 1e-9), kOverA(3, 0))
add('two_calls_fraction', list(list(detection = 0.0104), list(prevalence = 3)), r$keep,
    'filter_taxa(proportions, filterfun(kOverA(1, 0.0104 - 1e-9), kOverA(3, 0)), prune = TRUE): at least 26 of 2,500 reads')

# NA values: genefilter's kOverA(na.rm = TRUE) leaves them out.
gf <- function (m, ...) as_keep(feat[genefilter::genefilter(t(m), filterfun(...))])
add('na_kOverA_3_4', list(detection = 5, prevalence = 3), gf(xna, kOverA(3, 4, na.rm = TRUE)),
    'genefilter(t(x with NAs), filterfun(kOverA(3, 4, na.rm = TRUE)))', table = 'na')
add('na_kOverA_5_0', list(prevalence = 5), gf(xna, kOverA(5, 0, na.rm = TRUE)),
    'genefilter(t(x with NAs), filterfun(kOverA(5, 0, na.rm = TRUE)))', table = 'na')
add('na_kOverA_9_4', list(detection = 5, prevalence = 9), gf(xna, kOverA(9, 4, na.rm = TRUE)),
    'genefilter(t(x with NAs), filterfun(kOverA(9, 4, na.rm = TRUE)))', table = 'na')


#--------------------------------------------------------
# microbiome's core_members(): strict detection and
# prevalence, both inclusive with include.lowest = TRUE.
#--------------------------------------------------------
cm <- function (p, d, pr, il = FALSE)
  as_keep(core_members(p, detection = d, prevalence = pr, include.lowest = il))
comp <- microbiome::transform(ps, 'compositional')

add('core_0_0.1', list(prevalence = 4), cm(ps, 0, 0.1),
    'core_members(ps, detection = 0, prevalence = 0.1): more than 3 of 30 samples')
add('core_5_0.25', list(detection = 6, prevalence = 8), cm(ps, 5, 0.25),
    'core_members(ps, detection = 5, prevalence = 0.25): more than 5 reads in more than 7.5 of 30 samples')
add('core_lowest_5_0.3', list(detection = 5, prevalence = 0.3), cm(ps, 5, 0.3, TRUE),
    'core_members(ps, detection = 5, prevalence = 0.3, include.lowest = TRUE)')
add('core_lowest_comp_0.01_0.1', list(detection = 0.01, prevalence = 0.1), cm(comp, 0.01, 0.1, TRUE),
    'core_members(transform(ps, "compositional"), detection = 0.01, prevalence = 0.1, include.lowest = TRUE)')
add('core_lowest_comp_0.1_0.1', list(detection = 0.1, prevalence = 0.1), cm(comp, 0.1, 0.1, TRUE),
    'core_members(transform(ps, "compositional"), detection = 0.1, prevalence = 0.1, include.lowest = TRUE)')


expected <- list(
  counts = x, zero = xz, na = xna, props = props, cases = cases,
  versions = c(
    phyloseq = as.character(packageVersion('phyloseq')),
    genefilter = as.character(packageVersion('genefilter')),
    microbiome = as.character(packageVersion('microbiome')),
    microViz = as.character(packageVersion('microViz')) ) )
saveRDS(expected, 'tests/full/expected/filter_features.rds', version = 2)


#--------------------------------------------------------
# The comparison, when mieco is installed.
#--------------------------------------------------------
if (requireNamespace('mieco', quietly = TRUE)) {
  for (nm in names(cases)) {
    cs  <- cases[[nm]]
    tab <- expected[[cs$table]]
    for (a in cs$calls) tab <- suppressWarnings(do.call(mieco::filter_features, c(list(tab), a)))
    got <- stats::setNames(feat %in% colnames(tab), feat)
    cat(sprintf('%-26s %3d kept  %s\n', nm, sum(cs$keep),
                if (identical(got, cs$keep)) 'same' else 'DIFFERENT'))
  }
}
