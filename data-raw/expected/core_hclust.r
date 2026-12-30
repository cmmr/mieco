# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Writes src/core/tests/hclust_values.h: the trees of the rule done by hand (hc_rule(),
# tests/full/core_hclust.r), which are stats::hclust()'s where no distances tie, to
# which test_core.c holds the core's hclust_tree() on platforms without R; and
# what cutree(), cophenetic() and reorder() make of the first ones, to which it
# holds hclust_cut() and the others.
# From the repository's root, with nothing but R:
#
#   Rscript data-raw/expected/core_hclust.r
#
# The same from R 4.0.5, 4.3.3 and 4.5.2 (2026-12-30, x86-64 Linux).

DIST_CLUST <- character(0)
source('tests/full/core_hclust.r')
tree <- function (d, m) {
  h <- c(hc_rule(d, m), list(labels = NULL, method = m))
  r <- stats::hclust(d, m)
  cat(sprintf('%-8s %s\n', m, if (identical(h$merge, unname(r$merge)) && identical(h$height, r$height)) 'as hclust()' else 'a tie: not as hclust()'))
  structure(h, class = 'hclust')
}

methods <- c('single', 'complete', 'average', 'mcquitty', 'ward.D', 'centroid', 'median', 'ward.D2')
k       <- 1:28
dists   <- list(
  thirds = ((k * 7919) %% 101) / 7,             # No ties to begin with, but one that rounding decides
  tied   = as.double((k * 5 + k^2) %% 4 + 1) )  # Of 1 and 3 alone

num <- function (x) paste(sprintf('%.17g', x), collapse = ', ')
out <- c(
  '// Written by data-raw/expected/core_hclust.r: trees by linkage (hclust.c).',
  '', '#define HCLUST_N 8', '',
  'typedef struct {',
  '  const char *method;',
  '  int         merge[2 * (HCLUST_N - 1)];',
  '  double      height[HCLUST_N - 1];',
  '  int         order[HCLUST_N];',
  '} hclust_case_t;' )
for (nm in names(dists)) {
  d   <- structure(dists[[nm]], Size = 8L, class = 'dist')
  out <- c(
    out, '', sprintf('static const double HCLUST_%s[] = {', toupper(nm)),
    strwrap(num(d), 90, prefix = '  '), '};',
    sprintf('static const hclust_case_t HCLUST_%s_TREES[] = {', toupper(nm)) )
  for (m in methods) {
    h   <- tree(d, m)
    out <- c(
      out, sprintf('  { "%s", { %s },', m, num(h$merge)),
      sprintf('    { %s },', num(h$height)), sprintf('    { %s } },', num(h$order)) )
  }
  out <- c(out, '};')
}

# Each tree's groups, for 1 to 8 of them and at the height of its fifth merge
# (0s where it can't be cut at a height), its cophenetic distances, and its
# leaves by weight. Some weights are equal; others are only so once summed.
weights <- c(2, 1, 0, 3, 1, 1, 3, 2.5)
out <- c(
  out, '', 'typedef struct {',
  '  int    groups[8 * HCLUST_N], at_height[HCLUST_N];',
  '  double cophenetic[HCLUST_N * (HCLUST_N - 1) / 2];',
  '  int    by_sum[HCLUST_N], by_mean[HCLUST_N];',
  '} hclust_use_t;', '',
  sprintf('static const double HCLUST_WEIGHTS[HCLUST_N] = { %s };', num(weights)),
  'static const hclust_use_t HCLUST_THIRDS_USES[] = {' )
for (m in methods) {
  h    <- tree(structure(dists$thirds, Size = 8L, class = 'dist'), m)
  turn <- function (f) stats::order.dendrogram(stats::reorder(stats::as.dendrogram(h), weights, f))
  at   <- if (is.unsorted(h$height)) integer(8) else stats::cutree(h, h = h$height[[5]])
  out  <- c(
    out, sprintf('  { // %s', m),
    strwrap(sprintf('{ %s },', num(sapply(1:8, function (k) stats::cutree(h, k)))), 90, prefix = '    '),
    sprintf('    { %s },', num(at)),
    strwrap(sprintf('{ %s },', num(stats::cophenetic(h))), 90, prefix = '    '),
    sprintf('    { %s }, { %s } },', num(turn(sum)), num(turn(mean))) )
}
out <- c(out, '};')

con <- file('src/core/tests/hclust_values.h', 'wb')
writeLines(out, con)
close(con)
