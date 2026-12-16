# Writes tests/full/expected/filter_features.rds: the features that
# phyloseq's filter_taxa() (with genefilter's kOverA(), pOverA() and
# filterfun()), microbiome's core_members() and microViz's tax_filter() keep
# from one table, for test-filter_features.r, so that the tests need no
# reference package. Run from the package root, with the references in
# REF_LIB (and mieco, for the comparison printed at the end):
#
#     REF_LIB=/opt/rlib-filter:/opt/rlib-animal_elephants \
#       Rscript data-raw/expected/filter_features.r
#
# phyloseq 1.46.0 (AGPL-3), genefilter 1.84.0 (Artistic-2.0), microbiome
# 1.24.0 (BSD-2) and microViz 0.13.2 (GPL >= 3) are run as black boxes,
# from their documentation; their source was not read.
#
# The table: 30 samples x 80 features of negative binomial abundances,
# every sample drawn to exactly 2,500 reads, so that 25 reads is exactly 1%;
# then features planted at the thresholds the rules use (a largest value of
# exactly 25 or 26, presences in exactly 3 or 5 samples, a total of exactly
# 100), and one feature absent from every sample. Each sample's total is
# kept at 2,500 by moving reads to or from its most abundant feature.
#
# Each case gives the arguments of filter_features() that state the
# reference's rule (see ?filter_features, "Compared with other packages"),
# the reference's kept features (`keep`, a logical vector by feature) and,
# for phyloseq's prune = TRUE, the pruned table (samples x features).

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
# The table.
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

plant <- function (j, v) {
  x[, j] <<- 0
  x[names(v), j] <<- v
}
plant(71, c(S01 = 25, S02 = 3, S03 = 1, S04 = 2))              # peak exactly 25, in 4 samples
plant(72, c(S05 = 26, S06 = 1, S07 = 1))                       # peak 26, in 3 samples
plant(73, c(S08 = 26, S09 = 1))                                # peak 26, in 2 samples
plant(74, c(S10 = 40, S11 = 30, S12 = 30))                     # total exactly 100, in 3 samples
plant(75, c(S13 = 2, S14 = 2, S15 = 2, S16 = 2, S17 = 2))      # in exactly 5 samples
plant(76, stats::setNames(rep(1, 3), sprintf('S%02d', 1:3)))   # in exactly 3 (10%) samples
plant(77, stats::setNames(rep(5, 9), sprintf('S%02d', 1:9)))   # 5 reads in 9 samples
plant(78, stats::setNames(c(6, 6, 6, 5, 5), sprintf('S%02d', c(1, 11, 21, 2, 12))))
plant(79, c(S20 = 125, S21 = 125))                             # 5% in two samples
x[, 80] <- 0                                                    # absent everywhere

big <- apply(x[, 1:70], 1, which.max)
x[cbind(seq_len(n), big)] <- x[cbind(seq_len(n), big)] + 2500 - rowSums(x)
stopifnot(all(rowSums(x) == 2500), all(x >= 0))

groups <- rep(c('a', 'b', 'c'), each = 10)
props  <- x / rowSums(x)

ps   <- phyloseq(
  otu_table(x, taxa_are_rows = FALSE),
  sample_data(data.frame(grp = groups, row.names = rownames(x))),
  tax_table(matrix(colnames(x), ncol = 1, dimnames = list(colnames(x), 'Genus'))) )  # for microViz
ps_p <- transform_sample_counts(ps, function (v) v / sum(v))

feat <- colnames(x)
as_keep <- function (kept) stats::setNames(feat %in% kept, feat)
otu  <- function (p) {
  m <- as(otu_table(p), 'matrix')
  if (taxa_are_rows(p)) t(m) else m
}

cases <- list()
add <- function (name, args, keep, table = NULL, ref) {
  cases[[name]] <<- list(args = args, keep = keep, table = table, ref = ref)
}


#--------------------------------------------------------
# phyloseq's filter_taxa() with genefilter's functions.
#--------------------------------------------------------
ft <- function (p, ...) {
  pr <- filter_taxa(p, filterfun(...), prune = TRUE)
  list(keep = as_keep(taxa_names(pr)), table = otu(pr))
}

r <- ft(ps, kOverA(1, 25), kOverA(3, 0))
add('example_counts', list(peak = 25, min_samples = 3), r$keep, r$table,
    'filter_taxa(ps, filterfun(kOverA(1, 25), kOverA(3, 0)), prune = TRUE)')
r <- ft(ps_p, kOverA(1, 0.01), kOverA(3, 0))
add('example_percent', list(peak = 0.01, min_samples = 3, norm = 'percent'), r$keep, NULL,
    'filter_taxa(proportions, filterfun(kOverA(1, 0.01), kOverA(3, 0)), prune = TRUE)')

for (ka in list(c(1, 0), c(3, 0), c(5, 10), c(2, 25), c(30, 0), c(4, 1))) {
  r <- ft(ps, kOverA(ka[[1]], ka[[2]]))
  add(sprintf('kOverA_%g_%g', ka[[1]], ka[[2]]),
      list(detection = ka[[2]], min_samples = ka[[1]]), r$keep, r$table,
      sprintf('filter_taxa(ps, filterfun(kOverA(%g, %g)), prune = TRUE)', ka[[1]], ka[[2]]))
}

for (pa in list(c(0.1, 0), c(0.25, 5), c(0.5, 0), c(0.3, 4))) {
  r <- ft(ps, pOverA(pa[[1]], pa[[2]]))
  add(sprintf('pOverA_%g_%g', pa[[1]], pa[[2]]),
      list(detection = pa[[2]], prevalence = pa[[1]]), r$keep, r$table,
      sprintf('filter_taxa(ps, filterfun(pOverA(%g, %g)), prune = TRUE)', pa[[1]], pa[[2]]))
}
r <- ft(ps_p, pOverA(0.2, 0.001))
add('pOverA_percent', list(detection = 0.001, prevalence = 0.2, norm = 'percent'), r$keep, NULL,
    'filter_taxa(proportions, filterfun(pOverA(0.2, 0.001)), prune = TRUE)')

for (t in c(100, 1000)) {
  pr <- filter_taxa(ps, function (v) sum(v) > t, prune = TRUE)
  add(sprintf('total_%g', t), list(total = t), as_keep(taxa_names(pr)), otu(pr),
      sprintf('filter_taxa(ps, function (x) sum(x) > %g, prune = TRUE)', t))
}

# The elephant case study's filter, on proportions (the authors' code).
pr <- filter_taxa(ps_p, function (v) sum(v) > 0.05, TRUE)
pr <- filter_taxa(pr, function (v) sum(v > 0) >= 5, prune = TRUE)
add('elephants_props', list(total = 0.05, min_samples = 5), as_keep(taxa_names(pr)), otu(pr),
    'filter_taxa(filter_taxa(proportions, function (x) sum(x) > 0.05, TRUE), function (x) sum(x > 0) >= 5, TRUE), on x / rowSums(x)')
add('elephants_percent', list(total = 0.05, min_samples = 5, norm = 'percent'),
    as_keep(taxa_names(pr)), NULL, 'the same, on the counts with norm = "percent"')


#--------------------------------------------------------
# microbiome's core_members(): strict detection and
# prevalence (both inclusive with include.lowest).
#--------------------------------------------------------
cm <- function (p, d, pr, il = FALSE)
  as_keep(core_members(p, detection = d, prevalence = pr, include.lowest = il))

add('core_0_0.1', list(detection = 0, min_samples = 4), cm(ps, 0, 0.1),
    ref = 'core_members(ps, detection = 0, prevalence = 0.1): more than 3 of 30 samples')
add('core_5_0.25', list(detection = 5, min_samples = 8), cm(ps, 5, 0.25),
    ref = 'core_members(ps, detection = 5, prevalence = 0.25): more than 7.5 of 30 samples')
add('core_lowest_1_0.1', list(detection = 0, prevalence = 0.1), cm(ps, 1, 0.1, TRUE),
    ref = 'core_members(ps, detection = 1, prevalence = 0.1, include.lowest = TRUE)')
add('core_percent', list(detection = 0.001, min_samples = 7, norm = 'percent'),
    cm(microbiome::transform(ps, 'compositional'), 0.001, 0.2),
    ref = 'core_members(transform(ps, "compositional"), detection = 0.001, prevalence = 0.2): more than 6')

# Within groups: the union of each group's core members.
grp_core <- function (d, pr) {
  kept <- unlist(lapply(unique(groups), function (g) {
    p <- prune_samples(groups == g, ps)
    core_members(p, detection = d, prevalence = pr)
  }))
  as_keep(kept)
}
add('groups_0_0.45', list(detection = 0, prevalence = 0.45, groups = groups),
    grp_core(0, 0.45), ref = 'core_members() of each group, detection = 0, prevalence = 0.45, united')
add('groups_10_0.25', list(detection = 10, prevalence = 0.25, groups = groups),
    grp_core(10, 0.25), ref = 'core_members() of each group, detection = 10, prevalence = 0.25, united')


#--------------------------------------------------------
# microViz's tax_filter(): inclusive; a value below 1 is
# a fraction.
#--------------------------------------------------------
tf <- function (...) as_keep(tax_filter(ps, ..., names_only = TRUE, verbose = FALSE))

add('microViz_example', list(peak = 25, min_samples = 3),
    tf(min_prevalence = 3, min_sample_abundance = 26),
    ref = 'tax_filter(ps, min_prevalence = 3, min_sample_abundance = 26)')
add('microViz_prev_5_5', list(detection = 4, min_samples = 5),
    tf(min_prevalence = 5, prev_detection_threshold = 5),
    ref = 'tax_filter(ps, min_prevalence = 5, prev_detection_threshold = 5)')
add('microViz_prev_frac', list(prevalence = 0.1),
    tf(min_prevalence = 0.1),
    ref = 'tax_filter(ps, min_prevalence = 0.1)')
add('microViz_total', list(total = 99, min_samples = 0),
    tf(min_prevalence = 0, min_total_abundance = 100),
    ref = 'tax_filter(ps, min_prevalence = 0, min_total_abundance = 100)')
add('microViz_peak', list(peak = 25, min_samples = 0),
    tf(min_prevalence = 0, min_sample_abundance = 26),
    ref = 'tax_filter(ps, min_prevalence = 0, min_sample_abundance = 26)')
add('microViz_all', list(detection = 1, min_samples = 2, total = 49, peak = 9),
    tf(min_prevalence = 2, prev_detection_threshold = 2, min_total_abundance = 50,
       min_sample_abundance = 10),
    ref = 'tax_filter(ps, min_prevalence = 2, prev_detection_threshold = 2, min_total_abundance = 50, min_sample_abundance = 10)')


expected <- list(
  counts = x, groups = groups, cases = cases,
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
    tab <- if (startsWith(nm, 'elephants_props')) props else x
    got <- do.call(mieco::filter_features, c(list(tab, value = 'logical'), cs$args))
    cat(sprintf('%-20s %3d kept  %s\n', nm, sum(cs$keep),
                if (identical(got, cs$keep)) 'same' else 'DIFFERENT'))
  }
}
