# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/design.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# The columns of design x that span its model, with qr()'s rank decision and
# column order (as vegan uses).
#
# Without conditions (qz = NULL), `cols` is an orthonormal basis, in the order
# of x's kept columns. Then each column's quadratic form is that column's
# sequential sum of squares.
#
# With conditions, `cols` is x's kept columns themselves: C_permanova()
# permutes them, makes them orthogonal to qz, and orthonormalizes them.
#
# Returns list(cols, keep (indices into x's columns), rank).
#------------------------------------------------------------------------------
design_basis <- function (x, qz = NULL) {
  if (ncol(x) == 0)
    return(list(cols = matrix(0, nrow(x), 0), keep = integer(0), rank = 0L))
  b <- formula_call('basis', x = la_mat(x), z = if (!is.null(qz)) la_mat(attr(qz, 'z')), n = nrow(x))$x
  colnames(b$cols) <- colnames(x)[b$keep]
  b
}

check_whole_plots <- function (vars, plots, arg, labels = NULL, tip = NULL) {

  # One plot, or one sample in each: other errors say what is wrong.
  if (length(unique(plots)) < 2L) return (invisible())

  bad <- lapply(vars, changed_within, plots = plots)
  bad <- bad[!vapply(bad, is.null, logical(1))]
  if (!is.null(labels)) bad <- bad[changing_terms(labels, function (v) v %in% names(bad))]
  if (!length(bad)) return (invisible())

  b    <- bad[[1]]
  vals <- paste0('"', utils::head(b$values, 3L), '"')
  stop_input(
    'With `plots`, whole plots are exchanged, so what is tested must be the same in all the ',
    'samples of a plot. ',
    if (is.null(names(bad))) paste0('`', arg, '`') else paste0('"', names(bad)[[1]], '"'),
    ' changes within plot "', b$plot, '" (',
    paste(vals, collapse = ', '), if (length(b$values) > 3L) ', ...', '). ',
    tip %||% 'To test it, permute the samples within each plot: give `strata` in place of `plots`.',
    if (!is.null(labels)) paste(
      ' If it is not what you test, only something to account for, put it in `Condition()`',
      '(with `dist_test()`, in `given`).' ),
    arg = arg )
}

#------------------------------------------------------------------------------
# Random permutations of whole plots (permute's Plots(type = "free") with
# Within(type = "none")): each plot's samples go, in their order, to the
# places of another plot's. As perm_matrix() returns them.
#
# plot_perms():  `plots`, each sample's plot (any values, none missing).
#                Plots change places with those of as many samples.
# block_perms(): `pos`, a list of matrices of sample indices, a row per plot
#                and a column per place in it: the rows of each matrix are
#                shuffled. `n` samples in all.
#------------------------------------------------------------------------------
plot_perms <- function (plots, n_perm, seed) {

  code <- as.integer(sorted_factor(plots, exclude = NULL))
  size <- tabulate(code)
  if (length(size) < 2L)
    stop_input('`plots` must have at least two plots to permute.', arg = 'plots')
  alone <- sum(tabulate(size)[size] == 1L)
  if (alone == length(size))
    stop_input(
      'No two of the ', length(size), ' `plots` have the same number of samples, so none ',
      'can change places.', arg = 'plots' )
  if (length(unique(size)) > 1L)
    warning(
      'The `plots` differ in their numbers of samples, and only those with the same number ',
      'change places', if (alone) paste0(' (', alone, ' of ', length(size), ' can\'t)'),
      ': the test has less power.', call. = FALSE )

  o   <- order(code)
  pos <- lapply(sort(unique(size)), function (m)
    matrix(o[size[code[o]] == m], ncol = m, byrow = TRUE))
  block_perms(pos, length(code), n_perm, seed)
}

block_perms <- function (pos, n, n_perm, seed) {

  if (n_perm == 0L) return (list(n_perm = 0L, perms = NULL))

  k     <- vapply(pos, nrow, 0L)
  class <- if (length(pos) > 1L) rep(seq_along(pos) - 1L, k)
  pp    <- .Call(C_perm_indices, sum(k), n_perm, class, seed)  # plots x n_perm, 1-based
  perms <- matrix(0L, n, n_perm)
  first <- cumsum(c(0L, k))
  for (i in seq_along(pos)) {
    to <- pp[first[[i]] + seq_len(k[[i]]), ] - first[[i]]
    for (j in seq_len(ncol(pos[[i]]))) perms[pos[[i]][, j], ] <- pos[[i]][to, j] - 1L
  }
  list(n_perm = as.integer(n_perm), perms = perms)
}

#------------------------------------------------------------------------------
# Sums of squares, trace(Q' G Q) column by column, for the identity (row 1)
# and each permutation (rows 2 .. n_perm + 1).
#
#   dm       Packed lower triangle (double), from dist_vector().
#   n        Samples.
#   cols     n x m design columns (see design_basis()), or NULL with `grp`.
#   sets     Each column's set: columns are orthonormalized within a set.
#   qz       Orthonormal basis of the conditions, or NULL.
#   grp      One factor instead of cols: integer group codes 0 .. g - 1.
#   pm       From perm_matrix().
#   strata   Integer codes 0 .. n_strata - 1, or NULL.
#
# Returns list(ss = (n_perm + 1) x m matrix (x 1 for grp: the model's sum
# of squares), total = trace(G)).
#------------------------------------------------------------------------------
perm_ss <- function (
    dm, n, cols = NULL, sets = NULL, qz = NULL, grp = NULL,
    pm, strata = NULL, seed = 0L, cpus = 1L ) {

  if (!is.null(cols)) {
    storage.mode(cols) <- 'double'
    if (is.null(sets)) sets <- rep(1L, ncol(cols))
    sets <- as.integer(sets)
  }
  if (!is.null(qz)) {
    qz <- unname(qz[, , drop = FALSE])
    attributes(qz) <- list(dim = dim(qz))
    storage.mode(qz) <- 'double'
  }
  if (!is.null(grp)) grp <- as.integer(grp)
  if (!is.null(strata)) strata <- as.integer(strata)

  res <- .Call(
    C_permanova, dm, as.integer(n), cols, sets, qz, grp, pm$perms, strata,
    as.integer(c(pm$n_perm, seed, cpus)) )

  list(ss = t(res$ss), total = res$total)
}
