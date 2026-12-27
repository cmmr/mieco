# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Follows pcoa_biplot() from scikit-bio, copyright (c) 2013--,
# scikit-bio development team, under the BSD 3-Clause License; see
# src/core/pcoa_biplot.c and inst/COPYRIGHTS for its terms.
#
# From R/pcoa_biplot.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# ord_biplot()'s path for a pcoa() result (internal; see ?ord_biplot for
# the method): the scores of scikit-bio's pcoa_biplot(), Legendre and
# Legendre's (1998) equations 9.44 and 9.55, by the C routine
# C_pcoa_biplot (src/core/pcoa_biplot.c), which keeps sparse tables sparse and
# runs in parallel. With Y the table (after `norm`), each feature
# centered, and x_j PCoA axis j (||x_j||^2 = lambda_j, its eigenvalue),
# the score is Y' x_j / lambda_j: the slope of each feature on each axis.
# As in scikit-bio, an axis whose coordinates have zero standard deviation
# is divided by 1.
#
# `ord` must be a pcoa() result; `counts` a table of (at least) its
# samples, matched by name (match_rows()). Returns a plain numeric matrix,
# features x ord's axes, with dimnames and attribute `method`
# "pcoa_biplot"; ord_biplot() makes it a mieco result of kind ord_biplot.
# Its tests: tests/full/{build,validation}/test-pcoa_biplot.r, against scikit-bio 0.7.4
# (data-raw/expected/pcoa_biplot.py).
#------------------------------------------------------------------------------
pcoa_biplot <- function (
    ord, counts, margin = 1L, norm = 'none', pseudocount = 'auto',
    cpus = n_cpus() ) {

  validate_cpus()


  #--------------------------------------------------
  # The ordination.
  #--------------------------------------------------
  eig <- attr(ord, 'eig', exact = TRUE)

  ok <- is.matrix(ord) && is.numeric(ord) &&
    identical(attr(ord, 'method', exact = TRUE), 'pcoa') &&
    is.numeric(eig) && length(eig) == ncol(ord) && nrow(ord) >= 1 &&
    ncol(ord) <= nrow(ord) - 1 && all(is.finite(eig)) && all(eig > 0) &&
    all(is.finite(ord))

  if (!isTRUE(ok))
    stop_input('`ord` must be a result from pcoa().', arg = 'ord')

  n      <- nrow(ord)
  k      <- ncol(ord)
  labels <- rownames(ord)


  #--------------------------------------------------
  # The table, its samples matched to ord's rows.
  #--------------------------------------------------
  validate_counts()
  validate_margin()
  validate_norm()
  validate_pseudocount()

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }

  ns  <- as.integer(dims[[1]])
  idx <- match_rows(labels, n, dn[[1]], ns, ref = '`ord`', what = '`counts`', unit = 'sample')

  if (is.matrix(counts) && !is.double(counts)) {
    if (!is.numeric(counts) && !is.logical(counts))
      stop_input('`counts` must be numeric.', arg = 'counts')
    storage.mode(counts) <- 'double'
  }

  map <- rep(-1L, ns)
  map[idx] <- seq_along(idx) - 1L

  feat_names <- dn[[2]]


  #--------------------------------------------------
  # Scores: Yc' P, with P = Z diag(eig^-1/2) / sqrt(n - 1).
  # A PCoA axis's standard deviation is sqrt(eig / (n - 1)),
  # but as in scikit-bio it is taken from the coordinates.
  #--------------------------------------------------
  if (k == 0) {
    scores <- matrix(0, dims[[2]], 0)
  }
  else {
    x  <- matrix(as.double(ord), n, k)
    xc <- x - rep(core_col_means(x), each = n)
    nm <- sqrt(core_col_sums(xc^2))
    nm[nm == 0] <- sqrt(n - 1)  # sd 0 -> 1
    P  <- xc / rep(nm * sqrt(eig), each = n)

    scores <- .Call(C_pcoa_biplot, counts, margin, norm, pseudocount, P, map, cpus)

    if (!all(is.finite(scores)))
      stop_input(
        '`counts` gives scores beyond the range of double precision numbers; ',
        'rescale it.', arg = 'counts' )
  }

  dimnames(scores) <- list(feat_names, colnames(ord))
  attr(scores, 'method') <- 'pcoa_biplot'
  scores
}
