# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Clustering the samples of a distance matrix: the `clust` argument of
# beta_div(), its metric functions, vlr(), rho_p(), phi_s() and sparcc(), and the
# default order of plot_mieco_dist().
#
#   dist_result()        labels a distance matrix with its metric, then
#                        applies `clust`: the end of every metric function.
#   validate_clust()     checks `clust` (validate_args() calls it).
#   dist_clust()         reorders a distance matrix by `clust`.
#   dist_clust_order()   the order of the samples that `clust` gives.
#   dist_reorder()       a distance matrix with its samples in a new order.
#   hclust_core()        the tree itself: what mieco has for stats::hclust().


# The distance matrix `d` from metric `metric` (its ID, such as 'bray'),
# with the ID as its `method` attribute, as stats::dist() and
# vegan::vegdist() set it: a mieco result of kind 'dist', titled with the
# metric's display name (see ?mieco), and with `norm` in `.mieco$norm`: by
# default the metric function's own `norm` (when it has that argument, and
# it isn't 'none'); a metric that transforms the counts itself passes its
# id, such as 'philr'. Then clustered by `clust`, from the metric
# function's frame `env`.
dist_result <- function (d, metric, env = parent.frame(), norm = dist_norm_of(env)) {
  attr(d, 'method') <- metric
  dist_values_check(d, metric)
  d <- new_mieco(
    d, 'dist', title = METRICS$name[match(metric, METRICS$id)],
    norm = norm, base = 'dist' )
  dist_clust(d, get('clust', envir = env), get('cpus', envir = env))
}


# The name of the `norm` that the function running in frame `env` applied
# (validate_norm() leaves its code there), when `norm` is one of that
# function's arguments and not 'none'; else NULL. Metrics that normalize as
# part of their definition (aitchison(), with no `norm` argument) record
# nothing.
dist_norm_of <- function (env) {
  fun <- NULL
  for (i in rev(seq_len(sys.nframe())))
    if (identical(sys.frame(i), env)) { fun <- sys.function(i); break }
  if (is.null(fun) || !'norm' %in% names(formals(fun))) return (NULL)
  norm <- get0('norm', envir = env, inherits = FALSE)
  if (is.numeric(norm) && length(norm) == 1 && !is.na(norm)) norm <- NORM_NAMES[norm + 1L]
  if (!is.character(norm) || length(norm) != 1 || is.na(norm) || norm == 'none') return (NULL)
  norm
}



# The values `clust` can take, besides NULL and FALSE: stats::hclust()'s
# linkage methods, 'pcoa', and 'none'.
DIST_CLUST <- c(
  'average', 'complete', 'single', 'ward.D', 'ward.D2', 'mcquitty',
  'median', 'centroid', 'pcoa', 'none' )


# Checks `clust` in `env`: NULL, FALSE (made 'none'), or one of DIST_CLUST.
validate_clust <- function (env = parent.frame()) {
  clust <- get('clust', envir = env, inherits = FALSE)
  if (is.null(clust)) return (invisible())
  if (isFALSE(clust)) {
    assign('clust', 'none', envir = env)
    return (invisible())
  }
  if (!is.character(clust) || length(clust) != 1 || !clust %in% DIST_CLUST)
    stop_input(
      '`clust` must be NULL, FALSE, or one of ',
      paste0('"', DIST_CLUST, '"', collapse = ', '), '.', arg = 'clust' )
  invisible()
}



# `d`, with its samples reordered by the clustering `clust` (checked by
# validate_clust()): attribute `order` gives the input position of each
# sample, now in order, and `clust` in its `.mieco` list names the method,
# for plot(). NULL leaves `d` unchanged; 'none' keeps the order and sets
# `clust`, so that plot() keeps it too. A `d` that isn't yet a mieco result
# (from C code, or from another package) is made one of kind 'dist'.
dist_clust <- function (d, clust, cpus = 1L) {

  d <- mieco_ensure(d, 'dist', base = 'dist')
  if (is.null(clust)) return (d)

  if (!identical(clust, 'none')) {
    if (anyNA(d))
      stop_input(
        '`clust` needs every distance, so it cannot be used with `pairs` ',
        '(or distances that are NA).', arg = 'clust' )
    dist_finite_check(d, arg = 'clust')
    ord <- dist_clust_order(d, clust, cpus)
    d   <- dist_reorder(d, ord)
    attr(d, 'order') <- ord
  }

  set_mieco(d, clust = clust)
}


# The `clust` that `d` was made with (from its `.mieco` list), or NULL.
dist_clust_of <- function (d) {
  cl <- get_mieco(d, 'clust')
  if (is.character(cl) && length(cl) == 1 && !is.na(cl)) cl
}


# The ID of the metric that made `d`: its `method` attribute, as mieco's
# distance functions and stats::dist() set it, or ''.
dist_metric_of <- function (d) {
  m <- attr(d, 'method', exact = TRUE)
  if (is.character(m) && length(m) == 1 && !is.na(m)) m else ''
}



# The order of the samples of `d` (a vector of their positions) that `clust`
# gives: the leaf order of stats::hclust() with that linkage (from the core's
# own clustering, src/core/hclust.c, which every binding uses), or for 'pcoa',
# their order along the first axis of pcoa() (the core's too, src/core/clust.c).
# Samples at the same place on the axis keep their input order; where several
# axes share the first eigenvalue (all distances equal, say), it is the axis
# nearest to the input order: none of it is left to rounding errors.
# Similarities over features (rho_p(), sparcc(): kind 'similarity' in
# FEATURE_ASSOCS) are clustered as the dissimilarities 1 - x.
dist_clust_order <- function (d, clust, cpus = 1L) {

  n <- attr(d, 'Size', exact = TRUE)
  if (n < 3 || identical(clust, 'none')) return (seq_len(n))
  dist_finite_check(d)

  if (is_similarity(d)) {
    a <- attributes(d)
    d <- 1 - d
    attributes(d) <- a
  }

  if (identical(clust, 'pcoa')) {
    if (!is.double(d)) storage.mode(d) <- 'double'
    return (.Call(C_core_clust_pcoa, d, n, cpus))
  }

  hclust_core(d, clust)$order
}


# The tree of the `dist` object `d` (of 2 elements or more), by the linkage
# method `method`: list(merge, height, order), as in the object that
# stats::hclust() returns, from the core (src/core/hclust.c). mieco calls
# this and not stats::hclust(), so that every binding and every platform has
# the same tree.
hclust_core <- function (d, method) {
  if (!is.double(d)) storage.mode(d) <- 'double'
  .Call(C_core_hclust, d, attr(d, 'Size', exact = TRUE), method, NULL)
}



# Attributes that hold one value per element of a distance matrix's packed
# triangle, in the same order (such as sparcc()'s `p_value`): dist_reorder()
# reorders them with the triangle. Listed here rather than found by length,
# which can match by chance (at n = 3, `order` has length 3 too).
DIST_PARALLEL <- c('p_value', 'stability', 'n_pairs', 'beta_mntd', 'null_mean', 'null_sd', 'bray', 'shared')


# `d` with its samples in the order `ord` (a permutation of their positions):
# element (i, j) of the result is element (ord[i], ord[j]) of `d`. Keeps
# every attribute, with `Labels` and the DIST_PARALLEL attributes
# reordered; samples without labels are labelled with their positions in
# `d`, so that each stays identifiable. Filled one column at a time, so that
# it needs little memory besides the result.
dist_reorder <- function (d, ord) {

  n   <- attr(d, 'Size', exact = TRUE)
  att <- attributes(d)
  par <- intersect(DIST_PARALLEL, names(att))
  par <- par[vapply(att[par], function (v) length(v) == length(d), logical(1))]

  out  <- numeric(length(d))
  pout <- lapply(att[par], function (v) v[0][seq_along(d)])
  pos  <- 0L

  for (j in seq_len(n - 1L)) {
    r   <- (j + 1L):n
    a   <- ord[r]
    b   <- ord[[j]]
    lo  <- pmin(a, b)
    hi  <- pmax(a, b)
    k   <- length(r)
    idx <- (lo - 1) * (n - lo / 2) + (hi - lo)
    out[pos + seq_len(k)] <- d[idx]
    for (p in par) pout[[p]][pos + seq_len(k)] <- att[[p]][idx]
    pos <- pos + k
  }

  att$Labels <- if (is.null(att$Labels)) as.character(ord) else att$Labels[ord]
  for (p in par) att[[p]] <- pout[[p]]
  attributes(out) <- att
  out
}



# Arithmetic on a distance matrix gives new values, which the metric's title
# and ID, and geo_dist()'s `radius` and `units`, no longer describe; `clust`
# and `order` still hold (see ?mieco).
after_math_mieco_dist <- function (res) {
  attr(res, 'method') <- NULL
  attr(res, 'radius') <- NULL
  attr(res, 'units')  <- NULL
  set_mieco(res, title = NULL)
}
