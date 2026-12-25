# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Writes src/core/tests/hclust_values.h: trees that stats::hclust() makes, to
# which test_core.c holds the core's hclust_tree() on platforms without R.
# From the repository's root, with nothing but R:
#
#   Rscript data-raw/expected/core_hclust.r
#
# The same from R 3.6.3, 4.3.3 and 4.5.2 (2026-12-25, x86-64 Linux).

methods <- c('single', 'complete', 'average', 'mcquitty', 'ward.D', 'centroid', 'median', 'ward.D2')
k       <- 1:28
dists   <- list(
  thirds = ((k * 7919) %% 101) / 7,             # No ties to begin with, but one that rounding decides
  tied   = as.double((k * 5 + k^2) %% 4 + 1) )  # Of 1 and 3 alone

num <- function (x) paste(sprintf('%.17g', x), collapse = ', ')
out <- c(
  '// Written by data-raw/expected/core_hclust.r: what R\'s stats::hclust() gives.',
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
    h   <- stats::hclust(d, m)
    out <- c(
      out, sprintf('  { "%s", { %s },', m, num(h$merge)),
      sprintf('    { %s },', num(h$height)), sprintf('    { %s } },', num(h$order)) )
  }
  out <- c(out, '};')
}
con <- file('src/core/tests/hclust_values.h', 'wb')
writeLines(out, con)
close(con)
