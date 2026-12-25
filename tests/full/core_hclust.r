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
