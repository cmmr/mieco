# The metrics that read the distances among a table's features, and
# alpha_div() and beta_div(), by name in the core against the R functions, over
# many trees, tables and distances (tests/full/build/test-native_taxa.r has
# each check and each odd argument; native_differ() is in helper.r).

alpha <- c('mpd', 'mntd', 'weighted_mpd', 'weighted_mntd')
beta  <- c('beta_mpd', 'beta_mntd', 'weighted_beta_mpd', 'weighted_beta_mntd')
taxa  <- c(alpha, beta)
fns   <- c(taxa, 'philr_distance')

set.seed(20261226)
draw <- function (n, p, rate, whole = TRUE) {
  m <- matrix(stats::rpois(n * p, rate), n, p, dimnames = list(paste0('S', seq_len(n)), paste0('F', seq_len(p))))
  if (whole) m else m * stats::runif(n * p)
}

# A random tree: nodes of 1 to `most` children, some branches of no length, and
# its inner nodes numbered in any order (which philr_distance()'s columns
# follow), its edges too.
random_tree <- function (tips, most = 2L, lengths = function (n) round(stats::runif(n), 3), mix = FALSE) {
  k     <- length(tips)
  live  <- seq_len(k)
  edge  <- matrix(0L, 0L, 2L)
  node  <- k
  while (length(live) > 1L) {
    node <- node + 1L
    pick <- sample.int(length(live), min(length(live), if (most > 2L) sample.int(most, 1L) else 2L))
    edge <- rbind(edge, cbind(node, live[pick]))
    live <- c(live[-pick], node)
  }
  id <- c(seq_len(k), k + rev(seq_len(node - k)))   # The root first, as ape has it.
  if (mix) id[-seq_len(k)] <- c(k + 1L + sample.int(node - k - 1L), k + 1L)
  edge[] <- as.integer(id[edge])
  edge <- edge[if (mix) sample.int(nrow(edge)) else rev(seq_len(nrow(edge))), , drop = FALSE]
  dimnames(edge) <- NULL
  structure(list(edge = edge, edge.length = lengths(nrow(edge)), Nnode = node - k, tip.label = tips), class = 'phylo')
}
forms <- function (m) {
  out <- list(double = m, turned = t(m))
  if (isTRUE(all(m == round(m) & abs(m) < 1e9))) out$integer <- `storage.mode<-`(m, 'integer')
  if (requireNamespace('Matrix', quietly = TRUE)) {
    out$dgC <- methods::as(Matrix::Matrix(m, sparse = TRUE, doDiag = FALSE), 'CsparseMatrix')
    if (!inherits(out$dgC, 'dgCMatrix')) out$dgC <- methods::as(out$dgC, 'generalMatrix')
    out$dgT <- methods::as(out$dgC, 'TsparseMatrix')
    if (length(out$dgT@x)) {
      k   <- sample.int(length(out$dgT@x), min(20L, length(out$dgT@x)))
      dup <- out$dgT
      dup@i <- c(dup@i, dup@i[k]); dup@j <- c(dup@j, dup@j[k]); dup@x <- c(dup@x, dup@x[k])
      out$repeats <- dup
    }
  }
  if (requireNamespace('slam', quietly = TRUE)) out$slam <- slam::as.simple_triplet_matrix(m)
  out
}
base <- list(
  large  = draw(60, 90, 0.4),
  parts  = draw(25, 40, 0.8, whole = FALSE),
  deep   = draw(12, 20, 1e5),
  full   = draw(16, 9, 4) + 1,
  gaps   = { m <- draw(15, 12, 2); m[c(1, 8), ] <- 0; m[, c(1, 12)] <- 0; m },
  same   = { m <- draw(5, 6, 3) + 1; m[c(1:5, 1:5, 2), ] },
  three  = draw(9, 3, 2),
  two    = draw(9, 2, 2),
  one    = draw(9, 1, 2),
  zeros  = draw(4, 5, 0),
  minus  = { m <- draw(9, 8, 2); m[5] <- -2; m },
  tiny   = draw(5, 6, 3) * 1e-300,
  vast   = draw(5, 6, 3) * 1e160 )

for (b in names(base)) {
  m    <- base[[b]]
  own  <- colnames(m)
  more <- c(own, paste0('x', 1:15))
  phy  <- list(
    same    = if (length(own) > 1L) random_tree(sample(own), mix = TRUE) else random_tree(c(own, 'x1')),
    more    = random_tree(sample(more), mix = TRUE),
    bushes  = random_tree(sample(more), most = 6L, mix = TRUE),
    comb    = random_tree(sample(more), most = 3L, lengths = function (n) stats::runif(n) * (stats::runif(n) < 0.6)),
    unequal = random_tree(sample(more), lengths = function (n) 10^stats::runif(n, -12, 12)),
    numbers = random_tree(sample(more), lengths = function (n) sample.int(9L, n, TRUE)) )
  tabs <- forms(m)
  for (fn in fns) {
    cases <- list()
    for (t in names(tabs)) for (p in names(phy)) {
      # (R's range() warns of a sparse table without values: the build tier's
      # test-native_beta.r has that.)
      if (b == 'zeros' && t %in% c('dgC', 'dgT', 'slam') && fn == 'philr_distance') next
      cases[[paste(t, p)]] <- list(fn, counts = tabs[[t]], tree = phy[[p]], margin = if (t == 'turned') 2L else 1L)
    }
    if (fn == 'philr_distance') for (pc in c(1e-9, 0.5, 1, 1000))
      cases[[paste('pseudocount', pc)]] <- list(fn, counts = m, tree = phy$bushes, pseudocount = pc)
    expect_identical(native_differ(cases), character(0), info = paste(b, fn))
  }
}

# `taxa_dm`: every form of the same distances, of the features in any order, and
# of more of them.
for (b in c('large', 'parts', 'gaps', 'three', 'two', 'one')) {
  m    <- base[[b]]
  more <- sample(c(colnames(m), paste0('x', 1:15)))
  x    <- matrix(stats::runif(length(more) * 3L), ncol = 3L, dimnames = list(more, NULL))
  d    <- stats::dist(x)
  bare <- stats::dist(unname(x[colnames(m), , drop = FALSE]))
  clus <- function (d) dist_clust(d, 'average')
  dms  <- list(
    dist = d, matrix = as.matrix(d), frame = as.data.frame(as.matrix(d)), clustered = clus(d), euclidean = euclidean(x),
    result = euclidean(x, clust = 'complete'), bare = bare, own = stats::dist(x[colnames(m), , drop = FALSE]) )
  if (ncol(m) > 2L) dms$bare_clustered <- clus(bare)
  tabs <- forms(m)
  for (fn in taxa) {
    cases <- list()
    for (t in names(tabs)) for (k in names(dms))
      cases[[paste(t, k)]] <- list(fn, counts = tabs[[t]], taxa_dm = dms[[k]], margin = if (t == 'turned') 2L else 1L)
    expect_identical(native_differ(cases), character(0), info = paste(b, fn))
  }
}

# Pairs of samples at random, in any order and more than once.
phy <- random_tree(sample(c(colnames(base$large), 'x1', 'x2')), most = 4L)
for (fn in c(beta, 'philr_distance')) {
  cases <- lapply(1:6, function (i) list(fn, counts = base$large, tree = phy, pairs = sample.int(1770L, 60L * i, replace = i %% 2 == 0)))
  cases <- c(cases, list(list(fn, counts = base$large, tree = phy, pairs = stats::runif(1770) < 0.1)))
  names(cases) <- seq_along(cases)
  expect_identical(native_differ(cases), character(0), info = fn)
}

# Any number of threads.
for (fn in fns) {
  res <- lapply(c(1L, 2L, 3L, 4L, 7L), function (cpus)
    suppressMessages(suppressWarnings(native_call(fn, counts = base$large, tree = phy, cpus = cpus))) )
  expect_true(all(vapply(res[-1L], identical, NA, res[[1L]])), info = fn)
}

# What isSymmetric() takes for the same, near its limits.
eps  <- .Machine$double.eps
near <- lapply(1:20000, function (i) {
  n <- sample(1:8, 1L)
  x <- matrix(10^stats::runif(n * n, if (i %% 3) -17 else -15, if (i %% 3) 3 else -12), n)
  x[lower.tri(x)] <- t(x)[lower.tri(x)]
  k <- which(stats::runif(n * n) < stats::runif(1))
  x[k] <- x[k] * (1 + stats::runif(length(k), -1, 1) * eps * 10^stats::runif(1, 1.5, 3.7))
  if (i %% 10 == 0) x[sample.int(n, 1L), sample.int(n, 1L)] <- sample(c(NA, NaN, Inf, -Inf), 1L)
  x
})
r <- vapply(near, isSymmetric, NA)
n <- vapply(near, function (x) is.null(tryCatch(
  { native_call('mpd', counts = matrix(1, 1L, nrow(x)), taxa_dm = x); NULL },
  error = function (e) if (grepl('symmetric', conditionMessage(e))) e)), NA)
expect_identical(n, r)
expect_true(min(table(r)) > 5000)

# Every start of every name, id and alias of a metric.
phy_full <- random_tree(colnames(base$full))
for (div in c('alpha', 'beta')) {
  full   <- unlist(lapply(seq_len(nrow(METRICS)), function (i)
    c(METRICS$name[[i]], METRICS$id[[i]], stats::na.omit(unlist(strsplit(METRICS$alt_ids[[i]], ' '))))))
  starts <- unique(unlist(lapply(full, function (s) substring(s, 1L, seq_len(nchar(s))))))
  said   <- function (e) c(class(e), conditionMessage(e), e$arg)
  r <- lapply(starts, function (s) tryCatch(match_metric(s, div)$id, error = said))
  # (A table of no kind, so that every metric that is found refuses `counts`.)
  n <- lapply(starts, function (s) tryCatch(.Call(C_mieco_call, paste0(div, '_div'), list(counts = NULL, metric = s), cpu_limits()), error = said))
  found <- lengths(r) == 1L
  expect_identical(n[!found], r[!found], info = div)
  expect_true(all(vapply(n[found], function (e) identical(e[length(e)], 'counts'), NA)), info = div)
  expect_true(sum(found) > 200 && sum(!found) > 100, info = div)
  # Which metric it is, for each name in full.
  one <- unique(full[full %in% starts[found]])
  got <- vapply(one, function (s) {
    out <- call_outcome(native_call(paste0(div, '_div'), counts = base$full, metric = s, tree = phy_full))
    if (is.null(out$error)) attr(out$value, 'method') else NA_character_
  }, '')
  want <- vapply(one, function (s) match_metric(s, div)$id, '')
  expect_identical(got[!is.na(got)], want[!is.na(got)], info = div)
}

# Every metric, by the functions that run one by name, over tables, norms and
# powers.
for (b in c('full', 'parts', 'gaps', 'same')) {
  m    <- base[[b]]
  phy  <- random_tree(sample(c(colnames(m), 'x1', 'x2', 'x3')), most = 3L)
  tabs <- forms(m)[c('double', 'turned', if (requireNamespace('Matrix', quietly = TRUE)) c('dgC', 'repeats'))]
  for (div in c('alpha', 'beta')) for (id in METRICS$id[METRICS$div == div]) {
    more <- if (div == 'alpha') list(list(), list(q = 0, cutoff = 2L, digits = 5L, theta = 1, bias_corrected = FALSE))
            else list(list(), list(norm = 'percent', power = 3, alpha = 0), list(norm = 'log', pseudocount = 0.1), list(norm = 'clr', clust = FALSE))
    cases <- list()
    for (t in names(tabs)) for (a in seq_along(more))
      cases[[paste(t, a)]] <- c(list(paste0(div, '_div'), counts = tabs[[t]], metric = id, tree = phy, margin = if (t == 'turned') 2L else 1L), more[[a]])
    expect_identical(native_differ(cases), character(0), info = paste(b, id))
  }
}

# What few arguments take, for each of the functions' own.
bad <- list(
  NULL, NA, NaN, NA_integer_, -1, 0, 1.5, 3L, c(1, 2), integer(0), 'a', TRUE, FALSE, list(1), factor(1), as.Date('2020-01-01'),
  sum, matrix(1), c(a = 1), Inf, structure(2, class = 'mine'), strrep('a', 300), 1:9, '', NA_character_, 'none', 'auto',
  '0.5', list(NA), rep(TRUE, 6), 1:7, c(1, 1, 2), counts, tree, stats::dist(counts), data.frame(a = 1:3), y ~ x, quote(x) )
names(bad) <- seq_along(bad)
code <- length(bad) - 1:0   # (Not for `pairs`: test-native_beta.r.)
for (fn in fns)
  for (a in setdiff(names(formals(fn)), 'counts')) for (with_tree in if (a == 'tree') FALSE else c(TRUE, FALSE)) {
    also  <- if (with_tree) list(tree = tree) else if (fn != 'philr_distance' && a != 'taxa_dm' && a != 'tree') list(taxa_dm = stats::dist(t(counts)))
    cases <- lapply(if (a == 'pairs') bad[-code] else bad, function (v) c(list(fn, counts = counts), also, stats::setNames(list(v), a)))
    expect_identical(native_differ(cases), character(0), info = paste(fn, a, with_tree))
  }
for (fn in c('alpha_div', 'beta_div')) for (metric in if (fn == 'alpha_div') c('hill', 'ace', 'mpd') else c('bray', 'minkowski', 'guni', 'philr', 'bmpd'))
  for (a in setdiff(names(formals(fn)), c('counts', 'metric'))) {
    # (R's wrappers evaluate a symbol: the build tier's test has that.)
    vals  <- if (a == 'pairs') bad[-code] else bad[-length(bad)]
    cases <- lapply(vals, function (v) c(list(fn, counts = counts, metric = metric), if (!a %in% c('tree', 'taxa_dm')) list(tree = tree), stats::setNames(list(v), a)))
    expect_identical(native_differ(cases), character(0), info = paste(fn, metric, a))
  }
