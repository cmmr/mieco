# What the two tiers' test-core_hclust.r share: the core's hierarchical
# clustering (src/core/hclust.c) next to stats::hclust(), whose tree it is where no
# distances tie, and next to its rule for ties, done by hand.

HC_METHODS <- setdiff(DIST_CLUST, c('pcoa', 'none'))

hc_dist <- function (x) structure(as.double(x), Size = as.integer(round((1 + sqrt(1 + 8 * length(x))) / 2)), class = 'dist')

# list(merge, height, order) from each.
hc_core <- function (d, method, members = NULL) .Call(C_core_hclust, d, attr(d, 'Size'), method, members)
hc_r    <- function (d, method, members = NULL) {
  h <- stats::hclust(d, method, members = members)
  dimnames(h$merge) <- NULL
  h[c('merge', 'height', 'order')]
}

# The tree by the rule: of the merges within 1e-12 of the largest distance of the
# shortest one, that whose first cluster begins earliest, then whose second does; and
# heights that tie with the first of a run of them are that one's.
hc_rule <- function (d, method, members = NULL) {
  n    <- attr(d, 'Size')
  D    <- matrix(Inf, n, n)
  D[lower.tri(D)] <- as.vector(d)
  D    <- pmin(D, t(D))                 # (Inf stays on the diagonal.)
  if (method == 'ward.D2') D <- D * D
  tied <- 1e-12 * max(abs(D[lower.tri(D)]))
  w    <- if (is.null(members)) rep(1, n) else members
  node <- -seq_len(n)
  live <- rep(TRUE, n)
  leaf <- as.list(seq_len(n))
  merge <- matrix(0L, n - 1L, 2L)
  height <- numeric(n - 1L)
  made  <- list()
  for (s in seq_len(n - 1L)) {
    at <- which(live)
    X  <- D[at, at, drop = FALSE]
    X[lower.tri(X)] <- Inf
    ok <- which(X <= min(X) + tied, arr.ind = TRUE)
    ok <- ok[order(ok[, 1L], ok[, 2L]), , drop = FALSE]
    i  <- at[ok[1L, 1L]]
    j  <- at[ok[1L, 2L]]
    c0 <- D[i, j]
    if (s == 1L || !abs(c0 - run) <= tied) run <- c0
    height[s] <- if (method == 'ward.D2') sqrt(run) else run
    ab <- c(node[i], node[j])
    if (ab[1L] > 0 && ab[1L] > ab[2L]) ab <- rev(ab)
    merge[s, ] <- as.integer(ab)
    made[[s]]  <- unlist(lapply(ab, function (k) if (k < 0) -k else made[[k]]))
    for (k in setdiff(at, c(i, j))) {
      d1 <- D[k, i]; d2 <- D[k, j]; n1 <- w[i]; n2 <- w[j]; nk <- w[k]
      D[k, i] <- D[i, k] <- switch(
        method, single = min(d1, d2), complete = max(d1, d2), average = (n1 * d1 + n2 * d2) / (n1 + n2), mcquitty = (d1 + d2) * 0.5,
        centroid = (n1 * d1 + n2 * d2 - n1 * n2 * c0 / (n1 + n2)) / (n1 + n2), median = ((d1 + d2) - c0 * 0.5) * 0.5,
        ((nk + n1) * d1 + (nk + n2) * d2 - nk * c0) / (n1 + n2 + nk) )
    }
    w[i]    <- w[i] + w[j]
    node[i] <- s
    live[j] <- FALSE
  }
  list(merge = merge, height = height, order = as.integer(made[[n - 1L]]))
}

# R's Fortran compiler joins a * b + c into one operation, rounded once, where
# the processor has it (Arm, not x86-64), and the core never does. There, the
# last bit of a height may differ, and so which of several distances is the
# shortest when they are equal but for rounding.
HC_EXACT <- R.version$arch == 'x86_64'

# '' where the two agree: the core with hclust() where the distances have no ties
# (`plain`), to the last bit on x86-64 and to 1e-12 of the largest height elsewhere; and
# with the rule, to the last bit.
hc_differs <- function (d, method, members = NULL, plain = FALSE) {
  core <- hc_core(d, method, members)
  r    <- if (plain) hc_r(d, method, members) else hc_rule(d, method, members)
  if (identical(core, r)) return ('')
  if (plain && !HC_EXACT) {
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

# Whether the merges and the order stay when each distance is moved by up to `by` in the
# last bits, and the heights to 1e-12; the methods whose don't.
hc_moved <- function (d, by = 4, members = NULL) {
  top <- max(abs(d))
  Filter(function (m) {
    a <- hc_core(d, m, members)
    b <- hc_core(hc_dist(d + stats::runif(length(d), -by, by) * .Machine$double.eps * top), m, members)
    !(identical(a[-2L], b[-2L]) && max(abs(a$height - b$height)) <= (if (m == 'ward.D2') 1e-6 else 1e-12) * top)
  }, HC_METHODS)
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
