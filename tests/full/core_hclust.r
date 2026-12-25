# What the two tiers' test-core_hclust.r share: the core's hierarchical
# clustering (src/core/hclust.c) next to stats::hclust().

HC_METHODS <- setdiff(DIST_CLUST, c('pcoa', 'none'))

hc_dist <- function (x) structure(as.double(x), Size = as.integer(round((1 + sqrt(1 + 8 * length(x))) / 2)), class = 'dist')

# list(merge, height, order) from each.
hc_core <- function (d, method, members = NULL) .Call(C_core_hclust, d, attr(d, 'Size'), method, members)
hc_r    <- function (d, method, members = NULL) {
  h <- stats::hclust(d, method, members = members)
  dimnames(h$merge) <- NULL
  h[c('merge', 'height', 'order')]
}

# R's Fortran compiler joins a * b + c into one operation, rounded once, where
# the processor has it (Arm, not x86-64), and the core never does. There, the
# last bit of a height may differ, and so which of several distances is the
# shortest when they are equal but for rounding.
HC_EXACT <- R.version$arch == 'x86_64'

# '' where the two agree: to the last bit on x86-64. Elsewhere to 1e-12 of the
# largest height, and only where rounding has no say in the order (`plain`:
# no ties; or a method that takes one of the distances as it is).
hc_differs <- function (d, method, members = NULL, plain = FALSE) {
  core <- hc_core(d, method, members)
  r    <- hc_r(d, method, members)
  if (identical(core, r)) return ('')
  if (!HC_EXACT) {
    if (!plain && !method %in% c('single', 'complete')) return ('')
    if (identical(core[-2L], r[-2L]) && max(abs(core$height - r$height)) <= 1e-12 * max(abs(r$height))) return ('')
  }
  sprintf(
    '%s, n = %d%s: %s; heights differ by up to %.3g', method, attr(d, 'Size'), if (is.null(members)) '' else ', members',
    paste(names(r)[!mapply(identical, core, r)], collapse = ', '), max(abs(core$height - r$height)) )
}

# The cases in which they differ, over the methods.
hc_all <- function (d, members = NULL, plain = FALSE) {
  out <- vapply(HC_METHODS, function (m) hc_differs(d, m, members, plain), '')
  unname(out[nzchar(out)])
}

# What is done with a tree (src/core/hclust_cut.c, which nothing in mieco
# calls yet), next to stats::cutree(), cophenetic() and reorder(): the same
# groups, orders and bits. Both take hclust()'s tree, so that this holds on
# every platform. Returns what differs.
hc_uses_differ <- function (d, method, weights) {
  h    <- stats::hclust(d, method)
  n    <- attr(d, 'Size')
  m    <- h$merge
  told <- function (expr) tryCatch(expr, error = function (e) 'error')
  cut  <- function (k, at) told(.Call(C_core_hclust_cut, m, h$height, k, at))
  dend <- stats::as.dendrogram(h)
  turn <- function (f) as.integer(stats::order.dendrogram(stats::reorder(dend, weights, f)))
  mid  <- sort(h$height)
  hs   <- unique(c(mid, (mid[-1L] + mid[-length(mid)]) / 2, mid[[1L]] - 1, mid[[n - 1L]] + 1, -Inf))
  same <- c(
    k          = identical(vapply(seq_len(n), cut, integer(n), at = NA_real_), unname(stats::cutree(h, seq_len(n)))),
    h          = identical(lapply(hs, cut, k = 0L), lapply(hs, function (at) told(unname(stats::cutree(h, h = at))))),
    cophenetic = identical(.Call(C_core_hclust_cophenetic, m, h$height), as.vector(stats::cophenetic(h))),
    sum        = identical(.Call(C_core_hclust_reorder, m, weights, FALSE), turn(sum)),
    mean       = identical(.Call(C_core_hclust_reorder, m, weights, TRUE), turn(mean)) )
  if (all(same)) character(0) else sprintf('%s, n = %d: %s', method, n, paste(names(same)[!same], collapse = ', '))
}
hc_all_uses <- function (d, weights) unlist(lapply(HC_METHODS, function (m) hc_uses_differ(d, m, weights)))
