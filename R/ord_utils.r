# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Helpers shared by the ordination methods (pcoa, pca, dbrda, nmds, tsne,
# umap) and by permanova().
#
#   dist_vector()    a dist object or symmetric matrix -> its packed lower
#                    triangle, checked for NA, negative and huge values.
#   formula_dm()     splits vegan-style `dm ~ terms` calls.
#   ord_arg()        checks a numeric scalar argument.
#   ord_k()          checks `n_axes`, the number of axes.
#   ord_keep()       which eigenvalues are positive, with a warning if not all.
#   ord_result()     the shared result: a mieco matrix of kind 'ord'.



# The packed lower triangle of a dist object or symmetric matrix, as a
# double vector `dm`, with the number of samples `n`, their `labels`, the
# dist object's `maxdist` attribute (from vegan::vegdist()), if any, and its
# `title` (see ?mieco), if any. A matrix that `clust` reordered
# (by its `order` attribute) is put back in its samples' input order first.
#
# Every method rejects NA, NaN, infinite, and negative distances. Negative
# values within rounding error of 0 (down to -1e-12 times the largest
# distance) are set to 0. Distances above 1e150 are rejected, since their
# squares would overflow.
dist_vector <- function (dm) {

  maxdist <- NULL
  title   <- mieco_title(dm)

  # A matrix that `clust` reordered goes back to its samples' input order, so
  # that metadata lines up with them whether matched by name or by position.
  # Labels that clustering gave unnamed samples (their positions) go too.
  o <- attr(dm, 'order', exact = TRUE)
  if (inherits(dm, 'dist') && is.numeric(o)) {
    if (length(o) == attr(dm, 'Size', exact = TRUE) && !anyDuplicated(o) && all(o %in% seq_along(o))) {
      lab <- attr(dm, 'Labels', exact = TRUE)
      dm  <- dist_reorder(dm, order(o))
      if (identical(lab, as.character(o))) attr(dm, 'Labels') <- NULL
    }
  }

  if (inherits(dm, 'formula'))
    stop_input(
      '`dm` must be a dist object or a symmetric matrix, not a formula. ',
      'Give the formula separately, e.g. permanova(dm, ~ group, meta).', arg = 'dm' )

  if (inherits(dm, 'dist')) {

    n       <- as.integer(attr(dm, 'Size', exact = TRUE))
    labels  <- attr(dm, 'Labels', exact = TRUE)
    maxdist <- attr(dm, 'maxdist', exact = TRUE)

    # As double: n * (n - 1) overflows an integer from n = 46342.
    if (length(n) != 1 || is.na(n) || n < 0 || length(dm) != as.double(n) * (n - 1) / 2)
      stop_input('`dm` is not a valid dist object.', arg = 'dm')
  }
  else {

    dm <- tryCatch(as.matrix(dm), error = function (e) NULL)
    n  <- nrow(dm)

    if (!is.numeric(dm) || is.null(n) || n != ncol(dm) || !isSymmetric(unname(dm)))
      stop_input('`dm` must be a dist object or a symmetric numeric matrix.', arg = 'dm')

    labels <- if (is.null(rownames(dm))) colnames(dm) else rownames(dm)
    dm     <- dm[lower.tri(dm)]
  }

  if (!is.numeric(dm))
    stop_input('`dm` must be numeric.', arg = 'dm')
  if (!is.double(dm)) storage.mode(dm) <- 'double'
  attributes(dm) <- NULL

  if (length(dm)) {

    if (!all(is.finite(dm)))
      stop_input('`dm` must not contain NA, NaN, or infinite values.', arg = 'dm')

    top <- max(dm)
    if (top > 1e150)
      stop_input('`dm` has distances too large to square (over 1e150); rescale them.', arg = 'dm')

    low <- min(dm)
    if (low < 0) {
      if (low < -1e-12 * max(top, 0))
        stop_input('`dm` must not contain negative distances.', arg = 'dm')
      dm[dm < 0] <- 0  # rounding error
    }
  }

  list(dm = dm, n = n, labels = labels, maxdist = maxdist, title = title)
}



# vegan-style calls give the distances as a formula's left-hand side:
# permanova(dm ~ group, data). Returns list(dm, formula): the left-hand side
# evaluated in the formula's environment, and a one-sided formula. Anything
# else is returned unchanged.
formula_dm <- function (dm, formula) {

  if (!inherits(dm, 'formula') || length(dm) != 3)
    return (list(dm = dm, formula = formula))

  if (!is.null(formula))
    stop_input(
      'Give either a formula with the distances on its left-hand side (`dm`), ',
      'or `dm` and `formula`, not both.' )

  env <- environment(dm)
  lhs <- eval(dm[[2]], envir = if (is.null(env)) globalenv() else env)
  mieco_adopt(lhs)
  rhs <- dm[-2]
  environment(rhs) <- if (is.null(env)) globalenv() else env

  list(dm = lhs, formula = rhs)
}



# Checks a numeric scalar argument against [lo, hi]; returns it as an
# integer if `whole`, else as a double. `msg` is the error message.
ord_arg <- function (x, msg, whole = FALSE, lo = 0, hi = Inf) {

  ok <- is.numeric(x) && length(x) == 1 && is.finite(x) && x >= lo && x <= hi &&
    (!whole || x == floor(x))  # not x %% 1, which warns for huge x

  if (!isTRUE(ok)) stop_input(msg)

  if (whole) as.integer(min(x, .Machine$integer.max)) else as.double(x)
}


# Checks `n_axes`, the number of axes (called `k` internally).
ord_k <- function (k) {
  ord_arg(k, '`n_axes` must be a whole number of at least 1.', whole = TRUE, lo = 1)
}



# Which of `eig` (the first `k` eigenvalues, largest first) to keep: the
# positive ones, ignoring rounding-error ones below sqrt(eps) times the first.
# Warns if any are dropped, as cmdscale() does.
ord_keep <- function (eig, k = length(eig)) {

  keep <- eig > max(0, sqrt(.Machine$double.eps) * eig[1])
  keep[is.na(keep)] <- FALSE

  if (sum(keep) < k)
    axes_warning(sum(keep), k)

  keep
}

# Warns that an ordination has `m` axes, not the `k` asked for, as the
# others' eigenvalues aren't positive. (Where it doesn't matter, callers
# muffle it, by AXES_LEFT_OUT.)
axes_warning <- function (m, k) {
  warning(if (m == 0L) 'The result has no axes: there is no variation to show' else
    sprintf('`n_axes` reduced from %d to %d: the other axes show no variation', k, m),
    ' ', AXES_LEFT_OUT, '.', call. = FALSE)
}
AXES_LEFT_OUT <- '(no eigenvalue above 0)'



# tsne() and umap()'s `init`: one of `choices`, or a numeric matrix (or data
# frame). Returns list(init = the choice, or 'matrix'; mtx = the matrix, or
# NULL).
ord_init_arg <- function (init, choices) {

  if (is.matrix(init) || is.data.frame(init))
    return (list(init = 'matrix', mtx = init))

  if (!is.character(init) || length(init) != 1 || !init %in% choices)
    stop_input('`init` must be ', paste0('"', choices, '"', collapse = ', '),
         ', or a numeric matrix.', arg = 'init')

  list(init = init, mtx = NULL)
}


# A given matrix of starting coordinates, checked to be finite and n x k.
# Returns a plain double matrix.
ord_init_matrix <- function (mtx, n, k) {

  mtx <- unname(as.matrix(mtx))
  if (!is.numeric(mtx) || !identical(dim(mtx), c(n, k)) || !all(is.finite(mtx)))
    stop_input('`init` must be a numeric matrix with ', n, ' rows and ', k,
         ' columns, without NA or infinite values.', arg = 'init')

  storage.mode(mtx) <- 'double'
  mtx
}


# The first k PCoA axes of `dm` (packed, n samples), as starting coordinates
# for tsne() and umap(), which scale them their own ways. NULL if there are
# fewer than k axes with positive eigenvalues.
pcoa_start <- function (dm, n, k, cpus) {

  if (k > n - 1) return (NULL)

  res <- .Call(C_pcoa, dm, n, k, cpus)
  eig <- res$eig
  if (length(eig) < k || !isTRUE(all(eig > max(0, sqrt(.Machine$double.eps) * eig[[1]]))))   # (NaN: squares too large.)
    return (NULL)

  res$points
}



# Flips each column of `x` so that its first element whose magnitude is
# within a relative 1e-8 of the largest is positive, as lz_sign_index() does
# in C. Allowing for rounding keeps last-bit differences between platforms
# from breaking a tie the other way.
ord_flip <- function (x) {
  for (j in seq_len(ncol(x))) {
    v <- x[, j]
    if (length(v) == 0) next
    a <- abs(v)
    i <- which(a >= max(a) * (1 - 1e-8))[[1]]
    if (v[[i]] < 0) x[, j] <- -v
  }
  x
}



# The shared ordination result: `points`, an n x k numeric matrix, with one
# row per sample (named `labels`) and one column per axis, named `prefix`
# followed by 1, 2, ..., or else `cols`. A mieco result of kind 'ord'.
# Attributes `method`, `eig` and `prop` come first (NA_real_ for each axis
# by default), then those in `...`, and last `.mieco` (see ?mieco), with the
# title: the method's display name, then " of " and `from`, the title of
# the distance matrix it was computed from (dist_vector()'s `title`), if
# any. Its plots are 'scatter', and 'rank' when it has feature loadings.
# `stamp_norm` is the transform that the method itself applied to the
# counts (its `norm` argument's name), for `.mieco$norm`; 'none' or NULL
# records nothing. (Not `norm`: methods keep `norm` among `...` as an
# attribute of their own.)
ord_result <- function (
    points, method, labels, prefix = NULL, cols = NULL,
    eig = NULL, prop = NULL, ..., from = NULL, stamp_norm = NULL ) {

  points <- matrix(as.double(points), nrow = NROW(points), ncol = NCOL(points))
  k      <- ncol(points)

  if (!is.null(prefix)) cols <- paste0(prefix, seq_len(k))
  if (k == 0) cols <- NULL

  dimnames(points) <- list(labels, cols)

  if (is.null(eig))  eig  <- rep(NA_real_, k)
  if (is.null(prop)) prop <- rep(NA_real_, k)

  load  <- list(...)[['loadings', exact = TRUE]]
  plots <- c('scatter', if (is.matrix(load) && nrow(load) > 0 && ncol(load) > 0) 'rank')
  if (identical(stamp_norm, 'none')) stamp_norm <- NULL

  structure(
    .Data  = points,
    method = method,
    eig    = as.double(eig),
    prop   = as.double(prop),
    ...,
    class  = c('mieco', 'matrix', 'array'),
    .mieco = mieco_stamp(
      'ord', title = title_of(ord_method_name(method), from),
      plots = plots, norm = stamp_norm ) )
}



# dca()'s gradient lengths, in SD units, as text.
ord_lengths <- function (x) paste(format(round(x, 2), nsmall = 2, trim = TRUE), collapse = ', ')


# An ordination prints its first rows of coordinates (see ?print_mieco),
# under a header: its size, title and the axes' % of variance (or, for
# dca(), their gradient lengths); and in the
# footer, the names of its other attributes, rather than every attribute in
# full (such as pca()'s loadings).
print_mieco_ord <- function (x, n = NULL, width = NULL, digits = 3L, ...) {

  # A split one is the table of the levels' scores.
  if (is_mieco(x, 'split')) return (print_table_result(x, n = n, width = width, digits = digits, ...))

  att  <- attributes(x)
  sym  <- print_sym()
  k    <- ncol(x)
  prop <- att$prop

  head <- c(
    sprintf('A matrix: %d sample%s %s %d ax%s', nrow(x), if (nrow(x) == 1) '' else 's',
            sym$times, k, if (k == 1) 'is' else 'es'),
    mieco_title(x),
    if (k > 0 && !is.null(att$axis_lengths))
      sprintf('Gradient lengths: %s SD', ord_lengths(att$axis_lengths)),
    if (k > 0 && !anyNA(prop)) sprintf('%% of variance: %s',
      paste(format(round(100 * prop, 1), nsmall = 1, trim = TRUE), collapse = ', ')) )

  m <- unclass(x)
  attributes(m) <- att[c('dim', 'dimnames')]
  df <- as.data.frame(m, stringsAsFactors = FALSE, optional = TRUE)
  if (is.null(colnames(m))) names(df) <- sprintf('[,%d]', seq_len(k))

  cat(
    print_table_lines(
      df, head, n = n, width = width, digits = digits, types = FALSE,
      rows = 'samples', attrs = print_attrs(x, c('dim', 'dimnames', 'class')) ),
    sep = '\n' )
  invisible(x)
}
