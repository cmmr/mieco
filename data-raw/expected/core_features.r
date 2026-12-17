# Writes tests/full/expected/core_features.rds: inputs and reference
# results for test-core_features.r, so that the tests need no reference
# package.
#
# Run from the package root:
#
#     Rscript data-raw/expected/core_features.r     # writes the inputs
#     Q2FT_DIR=/path/to/q2-feature-table \
#       python -I data-raw/expected/core_features.py   # q2's outputs
#     R_LIBS=/path/to/lib/with/microbiome Rscript data-raw/expected/core_features.r
#
# The second R run computes microbiome's results and folds in q2's.
#
# References:
#
#   * microbiome 1.24.0 (Bioconductor 3.18; BSD-2), on phyloseq objects
#     made from the counts and transformed with
#     microbiome::transform(x, "compositional"): prevalence() at each of
#     mieco's default detections (include.lowest = TRUE but at 0: mieco's
#     detection is inclusive, and 0 is non-zero); core_members() and
#     core_abundance() at pairs of detection and prevalence, strict
#     (include.lowest = FALSE) and inclusive (include.lowest = TRUE), on
#     relative abundances and on counts; and plot_core(plot.type =
#     "heatmap", detections = <mieco's grid>)'s data (the prevalence grid
#     and microbiome's order of the taxa). Each for all the samples and for
#     each group's.
#
#     mieco's rule (filter_features()', since 2026-12-16): `detection` and
#     `prevalence` are inclusive, a fraction when above 0 and below 1 and a
#     count when 1 or more; `detection = 0` is non-zero. Each pair stores
#     the mieco arguments that state the reference's rule (`mieco`): the
#     same numbers for include.lowest = TRUE (a prevalence of 1, every
#     sample, is the number of samples); for the strict rule, the next
#     double above `detection` (the next whole number for counts) and, for
#     a prevalence p of n samples, floor(p * n) + 1 samples. Pairs at
#     detections that equal a value in the table check the ties.
#   * q2-feature-table 2026.10.1 (BSD-3): _get_core_features() at
#     np.linspace(0.5, 1, 11), on all the samples and on group A's, of the
#     counts and of their relative frequencies; see the Python script.
#
# Inputs (simulated, written to data-raw/expected/core_features/):
#
#   counts.csv   60 samples (S01-S60; groups A and B alternate, 30 each) x
#                40 features (F01-F40), integer counts. Each feature is
#                present in a set number of samples (from 60 down to 0: F40
#                is absent everywhere), several of them at the boundaries of
#                q2's fractions (51 of 60 is fraction 0.85, which q2's
#                floating point rounds up to 52).
#
# Fields of the .rds:
#
#   counts       The 60 x 40 integer matrix.
#   groups       Each sample's group ("A" or "B").
#   microbiome   A list by subset ("all", "A", "B"), each with:
#                  detections   mieco's default grid for the subset;
#                  prevalence   features x detections, microbiome's
#                               prevalence() at each;
#                  members      a list of list(detection, prevalence,
#                               include_lowest, on ("compositional" or
#                               "counts"), mieco (the arguments of
#                               core_features()), members, abundance),
#                               from core_members() and core_abundance()
#                               (abundance NA when the core is empty: its
#                               warning is muffled; NULL on counts, whose
#                               detection core_abundance() reads as a
#                               relative abundance);
#                  heatmap      list(taxa (microbiome's order: least at the
#                               bottom), prevalence (taxa x detections),
#                               ties (TRUE at a detection that equals a
#                               value in the table, where plot_core()'s
#                               strict rule and mieco's differ)).
#   q2           A list by subset ("all", "A"), each with:
#                  fractions    q2's fractions (exact doubles);
#                  min_count    fraction * n as q2 computes it;
#                  core         a list, per fraction, of the core features in
#                               q2's order (median, descending);
#                  summary      a features x 7 matrix (2, 9, 25, 50, 75, 91,
#                               98%) of every feature core at fraction 0.5.
#                  summary_rel  the same of the table of relative
#                               frequencies (q2's relative_frequency()),
#                               rows in q2's order for that table (by its
#                               median): the units of core_features()'
#                               summaries.
#   versions     The reference packages' versions.

dir <- file.path('data-raw', 'expected', 'core_features')
dir.create(dir, showWarnings = FALSE)

unhex <- function (x) as.numeric(x)

if (!file.exists(file.path(dir, 'counts.csv'))) {

  set.seed(20261128)
  n  <- 60L
  k  <- c(60, 59, 55, 52, 51, 51, 50, 48, 45, 42, 39, 36, 33, 31, 30, 30, 29,
          27, 24, 21, 18, 15, 12, 9, 6, 3, 2, 1, 60, 57, 54, 51, 45, 40, 35,
          30, 25, 20, 10, 0)
  mu <- seq(6, 1, length.out = length(k))
  counts <- vapply(seq_along(k), function (j) {
    x <- numeric(n)
    if (k[[j]] > 0) x[sample.int(n, k[[j]])] <- ceiling(stats::rlnorm(k[[j]], mu[[j]], 1.5))
    x
  }, numeric(n))
  dimnames(counts) <- list(sprintf('S%02d', seq_len(n)), sprintf('F%02d', seq_along(k)))
  stopifnot(all(rowSums(counts) > 0))
  utils::write.csv(
    data.frame(sample = rownames(counts), group = rep(c('A', 'B'), n / 2), counts),
    file.path(dir, 'counts.csv'), row.names = FALSE )
  message('Wrote ', file.path(dir, 'counts.csv'), '; now run core_features.py.')
  quit(save = 'no')
}

tab    <- utils::read.csv(file.path(dir, 'counts.csv'), stringsAsFactors = FALSE)
counts <- as.matrix(tab[, -(1:2)])
storage.mode(counts) <- 'integer'
rownames(counts) <- tab$sample
groups <- tab$group


#--------------------------------------------------
# microbiome.
#--------------------------------------------------
suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
})
stopifnot(packageVersion('microbiome') == '1.24.0')

# mieco's default detections, as core_features() makes them: 0, then 19
# values log-spaced from 0.001 to the largest relative abundance (below 1).
default_grid <- function (P) {
  stopifnot(max(P) < 1)
  c(0, 10 ^ seq(log10(0.001), log10(max(P)), length.out = 19L))
}

# The next double above d > 0: a value is above d exactly when it is at
# least this.
next_above <- function (d) {
  hi <- d + d * .Machine$double.eps
  repeat {
    mid <- d + (hi - d) / 2
    if (mid <= d || mid >= hi) break
    hi <- mid
  }
  hi
}

mb_subset <- function (rows) {

  ps <- phyloseq(otu_table(t(counts[rows, , drop = FALSE]), taxa_are_rows = TRUE))
  x  <- microbiome::transform(ps, 'compositional')
  P  <- abundances(x)
  vals <- P[P > 0]

  det  <- default_grid(P)
  prev <- vapply(det, function (d) prevalence(x, detection = d, include.lowest = d > 0), numeric(nrow(P)))
  rownames(prev) <- rownames(P)

  n <- ncol(P)
  C <- abundances(ps)
  tie_comp  <- sort(vals)[[floor(length(vals) / 2)]]   # a relative abundance in the table
  tie_count <- 5
  stopifnot(any(C == tie_count))

  pairs <- list()
  add <- function (d, p, il, on, mieco)
    pairs[[length(pairs) + 1]] <<- list(
      detection = d, prevalence = p, include_lowest = il, on = on, mieco = mieco )
  strict_p <- function (p) if (p * n == round(p * n)) p * n + 1 else floor(p * n) + 1

  # Strict, on relative abundances.
  for (d in c(0, 0.001, 0.01, 0.05, tie_comp))
    for (p in c(0.49, 0.5, 0.81, 0.94, 0.999))
      add(d, p, FALSE, 'compositional',
          list(detection = if (d == 0) 0 else next_above(d), prevalence = strict_p(p)))
  # Inclusive (include.lowest = TRUE), on relative abundances: the same
  # numbers, but 1 (every sample) is n.
  for (d in c(0.001, 0.01, 0.05, tie_comp))
    for (p in c(0.5, 0.85, 1, 26 / n))
      add(d, p, TRUE, 'compositional',
          list(detection = d, prevalence = if (p == 1) n else p))
  # On counts: strict, and inclusive, with a count of samples too.
  for (p in c(0.5, 0.81)) {
    add(tie_count, p, FALSE, 'counts', list(detection = tie_count + 1, prevalence = strict_p(p)))
    add(tie_count, p, TRUE, 'counts', list(detection = tie_count, prevalence = p))
  }
  add(tie_count, 26 / n, TRUE, 'counts', list(detection = tie_count, prevalence = 26))
  add(1, 0.5, TRUE, 'counts', list(detection = 1, prevalence = 0.5))

  for (i in seq_along(pairs)) {
    pr <- pairs[[i]]
    on <- if (pr$on == 'counts') ps else x
    pr$members   <- core_members(on, detection = pr$detection, prevalence = pr$prevalence,
                                 include.lowest = pr$include_lowest)
    pr$abundance <- if (pr$on == 'compositional') suppressWarnings(core_abundance(
      ps, detection = pr$detection, prevalence = pr$prevalence,
      include.lowest = pr$include_lowest ))
    pairs[[i]] <- pr
  }

  hm   <- plot_core(x, plot.type = 'heatmap', detections = det)$data
  taxa <- levels(hm$Taxa)
  hp   <- matrix(NA_real_, length(taxa), length(det), dimnames = list(taxa, NULL))
  hp[cbind(match(as.character(hm$Taxa), taxa), as.integer(hm$DetectionThreshold))] <- hm$Prevalence

  list(detections = det, prevalence = prev, members = pairs,
       heatmap = list(taxa = taxa, prevalence = hp, ties = vapply(det, function (d) d > 0 && any(vals == d), logical(1))))
}

mb <- list(
  all = mb_subset(seq_len(nrow(counts))),
  A   = mb_subset(which(groups == 'A')),
  B   = mb_subset(which(groups == 'B')) )


#--------------------------------------------------
# q2-feature-table (written by core_features.py).
#--------------------------------------------------
read_q2 <- function (case) {
  lines <- readLines(file.path(dir, paste0('q2-', case, '.txt')))
  kv    <- strsplit(lines, '\t', fixed = TRUE)
  key   <- vapply(kv, `[[`, '', 1L)
  val   <- lapply(kv, function (p) if (length(p) > 1 && nzchar(p[[2]])) strsplit(p[[2]], ' ', fixed = TRUE)[[1]] else character(0))
  names(val) <- key
  fr    <- unhex(val$fractions)
  core  <- lapply(seq_along(fr), function (i) val[[sprintf('core_%d', i)]])
  summ  <- function (prefix) {
    sk <- grep(paste0('^', prefix), key, value = TRUE)
    m  <- t(vapply(sk, function (k) unhex(val[[k]]), numeric(7)))
    dimnames(m) <- list(sub(paste0('^', prefix), '', sk), c('2%', '9%', '25%', '50%', '75%', '91%', '98%'))
    m
  }
  list(fractions = fr, min_count = unhex(val$min_count), core = core,
       summary = summ('summary_'), summary_rel = summ('relsummary_'))
}
q2 <- list(all = read_q2('all'), A = read_q2('A'))

pyv <- readLines(file.path(dir, 'versions.txt'))

saveRDS(
  list(
    counts = counts, groups = groups, microbiome = mb, q2 = q2,
    versions = c(
      microbiome = as.character(packageVersion('microbiome')),
      phyloseq   = as.character(packageVersion('phyloseq')),
      pyv ) ),
  file.path('tests', 'full', 'expected', 'core_features.rds'), version = 2 )
message('Wrote tests/full/expected/core_features.rds')
