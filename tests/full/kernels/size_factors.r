# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The CSS factors come from src/norm_css.c, a port of metagenomeSeq's
# cumNormStatFast() and calcNormFactors() (Artistic License 2.0; see that
# file and inst/COPYRIGHTS). TMM, RLE and GMPR are written clean room
# (src/core/size_factors.c).
#
# From R/size_factors.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# CSS size factors with metagenomeSeq's cumNormStat(qFlag = TRUE) choosing the
# percentile, as MaAsLin 2's normalization = "CSS" does (item 71,
# maaslin2()), instead of cumNormStatFast(). For non-negative tables the two
# choose the same percentile; cumNormStat() also accepts a sample with a
# single non-zero value. Same result as size_factors(norm = 'css'): the
# factors normFactor / 1000, attributes norm_factors and quantile. In C, call
# css_factors(..., CSS_STAT, ...) (src/norm_css.h) directly.
#------------------------------------------------------------------------------
css_size_factors_stat <- function (counts, margin = 1L, cpus = n_cpus()) {
  validate_counts()
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` contains negative values; cannot perform CSS normalization.', arg = 'counts')
  remove('vals')
  validate_margin()
  validate_cpus()
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  sf  <- c_sample_error(.Call(C_size_factors, counts, margin, NORM_CSS, cpus, 1L), NULL)
  att <- attributes(sf)
  attributes(sf) <- c(list(names = names(sf), norm = 'css'), att[setdiff(names(att), 'names')])
  sf
}
