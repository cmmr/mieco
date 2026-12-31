# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/log_ratio_transforms.r, for the tests alone: README.md, here.

# The default ILR basis for D features, (D - 1) x D: scikit-bio's
# _gram_schmidt_basis(D), to the last bit.
helmert_basis <- function (D) {
  .Call(C_helmert_basis, as.integer(D))
}


# An orthonormal basis from a sequential binary partition: scikit-bio's
# sbp_basis(), in its arithmetic. Rows without both signs give NaN or Inf;
# ilr_basis() checks them first.
sbp_basis <- function (sbp) {
  psi <- matrix(0, nrow(sbp), ncol(sbp), dimnames = dimnames(sbp))
  for (i in seq_len(nrow(sbp))) {
    row   <- as.double(sbp[i, ])
    n_pos <- sum(row ==  1)
    n_neg <- sum(row == -1)
    psi[i, ] <- row * sqrt((n_neg / n_pos) ^ row / sum(abs(row)))
  }
  psi
}


# Checks and resolves an ILR `basis` for D features (named `features`, or
# NULL). `basis` is NULL (the Helmert basis), a sequential binary partition,
# or an orthonormal basis in clr coordinates, (D - 1) x D, columns matched to
# the features by name when both have names. Returns
#
#   basis  the (D - 1) x D basis, columns in the features' order, with
#          dimnames; for the default with D > 1000, the string 'helmert'.
#   names  the coordinates' names.
#   csr    for the core's log_ratio_coords(): NULL (Helmert), or list(p, i, x), the
#          basis's non-zero entries by row, 0-based.
#   sbp    TRUE when `basis` was an SBP.
ilr_basis <- function (basis, D, features = NULL) {

  nc <- D - 1L

  if (is.null(basis)) {
    nm <- paste0('ilr', seq_len(nc))
    b  <- if (as.double(D) * nc <= 1e6) {
            structure(helmert_basis(D), dimnames = list(nm, features))
          } else 'helmert'
    return (list(basis = b, names = nm, csr = NULL, sbp = FALSE))
  }

  if (inherits(basis, 'data.frame') || !is.null(attr(basis, 'Dim')) && !is.matrix(basis))
    basis <- as.matrix(basis)

  if (!is.matrix(basis) || !(is.numeric(basis) || is.logical(basis)) || !all(is.finite(basis)))
    stop_input('`basis` must be NULL or a numeric matrix with finite values.', arg = 'basis')
  storage.mode(basis) <- 'double'

  if (!identical(dim(basis), c(nc, D)))
    stop_input(sprintf(
      '`basis` must be a %d x %d matrix (one row per coordinate, one column per feature), not %d x %d.%s',
      nc, D, nrow(basis), ncol(basis),
      if (identical(dim(basis), c(D, nc))) ' Transposed? Try t(basis).' else '' ), arg = 'basis' )


  # Columns to features, by name when both have them.
  if (!is.null(colnames(basis)) && !is.null(features)) {
    if (anyDuplicated(colnames(basis)))
      stop_input('`basis` has duplicated column names.', arg = 'basis')
    if (!setequal(colnames(basis), features)) {
      miss <- setdiff(features, colnames(basis))
      extra <- setdiff(colnames(basis), features)
      stop_input(
        "`basis`'s column names don't match the features of `counts`.",
        if (length(miss))  paste0(' Not in `basis`: ',  paste(utils::head(miss,  5), collapse = ', '), if (length(miss) > 5)  sprintf(', and %d more', length(miss) - 5),  '.'),
        if (length(extra)) paste0(' Not in `counts`: ', paste(utils::head(extra, 5), collapse = ', '), if (length(extra) > 5) sprintf(', and %d more', length(extra) - 5), '.'), arg = 'basis' )
    }
    basis <- basis[, features, drop = FALSE]
  }
  else if (!is.null(features)) {
    colnames(basis) <- features
  }

  nm <- rownames(basis)
  if (is.null(nm)) nm <- paste0('ilr', seq_len(nc))
  rownames(basis) <- nm


  # A sequential binary partition?
  sbp <- all(basis == 1 | basis == -1 | basis == 0)
  if (sbp) {
    no_pos <- which(rowSums(basis ==  1) == 0)
    no_neg <- which(rowSums(basis == -1) == 0)
    bad    <- sort(union(no_pos, no_neg))
    if (length(bad))
      stop_input(sprintf(
        '`basis` is a sequential binary partition (entries 1, -1 and 0), but row %d has no %s. Each row needs both: 1 for the numerator, -1 for the denominator.',
        bad[[1]], if (bad[[1]] %in% no_pos) '1' else '-1' ), arg = 'basis' )
    basis <- sbp_basis(basis)
  }


  # Orthonormal, as scikit-bio's _check_basis(), and in clr coordinates.
  eye <- diag(nc)
  if (!all(abs(tcrossprod(basis) - eye) < 1e-4 * eye + 1e-6))
    stop_input(
      if (sbp) '`basis` is not a valid sequential binary partition: its balances are not orthogonal.'
      else     '`basis` is not orthonormal.' )
  if (!all(abs(rowSums(basis)) < 1e-6 * sqrt(D)))
    stop_input('Each row of `basis` must sum to 0: a basis of clr coordinates.')


  list(basis = basis, names = nm, csr = basis_csr(basis), sbp = sbp)
}


# The non-zero entries of a basis by row, 0-based, for the core's log_ratio_coords():
# list(p, i, x).
basis_csr <- function (basis) {
  bt  <- t(basis)
  nz  <- which(bt != 0)
  row <- (nz - 1L) %/% nrow(bt)
  list(
    p = c(0L, cumsum(tabulate(row + 1L, nbins = ncol(bt)))),
    i = as.integer((nz - 1L) %% nrow(bt)),
    x = bt[nz] )
}
