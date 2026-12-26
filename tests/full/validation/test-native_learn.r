# (Validation tier. The build tier's tests/full/build/test-native_learn.r has the
# arguments, errors and awkward inputs.)

# The functions that learn groups from a table by name in the C core against the R
# functions, over random tables and arguments: 500 calls each (MIECO_NATIVE_CALLS).
# Each must give the same object to the last bit, or the same error, and the same
# warnings and messages.
set.seed(20261231)
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p
sparse <- function (x) Matrix::sparseMatrix(row(x)[x != 0], col(x)[x != 0], x = x[x != 0] + 0, dims = dim(x), dimnames = dimnames(x))

# A table of n samples and p features, in one of several forms, and its samples' groups.
random_table <- function (n, p, g) {
  mu <- exp(rnorm(p, 2)) * rep(1, p)
  X  <- matrix(rnbinom(n * p, mu = rep(mu, each = n) * exp(pick(c(0, 0.5, 2)) * matrix(rnorm(max(g) * p), max(g))[g, , drop = FALSE]), size = pick(c(0.3, 1, 5))), n, p)
  storage.mode(X) <- pick(c('integer', 'double'))
  if (maybe(0.1)) X <- X + 0.5
  if (p > 2L && maybe(0.1)) X[, 2L] <- X[, 1L]
  if (maybe(0.1)) X[, sample.int(p, 1L)] <- 3
  if (maybe(0.05)) X[sample.int(n, 1L), ] <- 0
  if (maybe(0.8)) rownames(X) <- paste0('s', sample(n))
  if (maybe(0.8)) colnames(X) <- paste0('f', sample(p))
  X
}

# diablo() and diablo_tune(): several tables of the same samples.
random_blocks <- function (fn) {
  Q  <- pick(c(1L, 2L, 2L, 3L)); k <- pick(2:4); n <- pick(c(4:30, 12:30))
  g  <- sample.int(k, n, replace = TRUE)
  ps <- vapply(seq_len(Q), function (q) pick(c(1:3, 4:15)), 1L)
  tabs <- lapply(ps, function (p) random_table(n, p, g))
  if (maybe(0.7)) {
    ids  <- paste0('s', sample(n))
    tabs <- lapply(tabs, function (x) `rownames<-`(x, ids))
    if (Q > 1L && maybe(0.3)) tabs[[2L]] <- tabs[[2L]][sample(n), , drop = FALSE]
  }
  if (maybe(0.7)) names(tabs) <- c('mRNA', 'a b', 'x')[seq_len(Q)]
  args <- list(fn, counts = tabs, groups = if (maybe(0.5)) letters[g] else factor(g), cpus = 1L)
  add  <- function (p, name, values) if (maybe(p)) args[[name]] <<- pick(values)[[1L]]
  if (maybe(0.05)) args$groups[sample.int(n, 1L)] <- NA
  norms <- c('clr', 'log', 'percent', 'chord', 'none', 'hellinger')
  if (maybe(0.5)) args$norm <- if (maybe(0.5)) pick(norms, Q, replace = TRUE) else pick(norms)
  add(0.2, 'scale', FALSE); if (maybe(0.2)) args$scale <- pick(c(TRUE, FALSE), Q, replace = TRUE)
  add(0.4, 'design', list(0, 1, 'full', 'null', matrix(0.3, Q, Q)))
  add(0.1, 'max_iters', c(1L, 5L)); add(0.1, 'tol', c(0.1, 1e-3))
  if (fn == 'diablo') { add(0.5, 'n_axes', c(1L, 3L, 9L)); add(0.6, 'n_features', list(2L, 5, lapply(seq_len(Q), function (q) pick(1:6)))) }
  else {
    add(1, 'n_axes', 1:3); add(1, 'n_features', list(2L, c(1, 4), lapply(seq_len(Q), function (q) pick(1:6, 2L)))); add(1, 'n_repeats', c(1L, 1L, 3L))
    add(0.5, 'prediction', c('centroids', 'mahalanobis')); add(0.4, 'vote', 'majority'); add(0.3, 'measure', 'overall'); add(0.4, 'n_folds', c(2L, 3L, n)); add(0.3, 'seed', c(1L, -4L)); add(0.3, 'alpha', c(0.4, 0.9))
    if (maybe(0.2)) args$folds <- sample.int(3L, n, replace = TRUE)
  }
  args
}

random_call <- function (fn) {
  if (startsWith(fn, 'diablo')) return (random_blocks(fn))
  k  <- pick(if (fn == 'oplsda') c(2L, 2L, 2L, 3L) else 2:4)
  n  <- pick(if (fn == 'lda') c(4:40, 15:40, 15:40) else c(4:40, 12:40))
  p  <- pick(if (fn == 'lda') c(1:4, 1:4, 1:4, 12L) else c(1:4, 5:40))
  g  <- sample.int(k, n, replace = TRUE)
  X  <- random_table(n, p, g)
  gv <- switch(pick(1:4), letters[g], g, factor(letters[g], levels = rev(letters[1:4])), g == 1L)
  if (maybe(0.06)) gv[sample.int(n, 1L)] <- NA
  args <- list(fn, counts = X, groups = gv, cpus = 1L)
  add  <- function (p, name, values) if (name %in% names(formals(fn)) && maybe(p)) args[[name]] <<- pick(values)[[1L]]
  add(0.5, 'norm', c('clr', 'log', 'percent', 'chord', 'hellinger', 'rclr', 'binary', if (fn != 'splsda_tune' || maybe(0.1)) c('chisq', 'tmm', 'css')))
  if (!is.null(args$norm)) add(0.2, 'pseudocount', c(1, 0.1, 1L))
  add(0.3, 'scale', FALSE)
  if (fn != 'splsda_tune') add(0.5, 'n_axes', c(1:5, 50L))
  add(0.6, 'n_orthogonal', c(0L, 2L, 5L, 50L))
  if (fn == 'splsda') { add(0.7, 'n_features', c(1L, 3L, 8L, 100L)); if (maybe(0.2)) { args$n_features <- pick(1:9, 3L); args$n_axes <- if (maybe(0.5)) 3L } }
  add(0.1, 'max_iters', c(1L, 3L, 20L))
  add(0.1, 'tol', c(0.1, 1e-3))
  add(0.2, 'prior', list(rep(1 / k, k), c(0.2, rep(0.8 / (k - 1), k - 1)), c(0.5, 0.4)))
  if (fn == 'splsda_tune') {
    args$n_features <- pick(list(c(1, 3), 2L, c(9, 4, 2), list(1:2, 5L)))[[1L]]
    args$n_repeats  <- pick(c(1L, 1L, 2L, 3L))
    if (!is.list(args$n_features)) args$n_axes <- pick(1:3)
    add(0.6, 'prediction', c('centroids', 'mahalanobis'))
    add(0.4, 'measure', 'overall')
    add(0.4, 'n_folds', c(2L, 3L, 5L, n))
    add(0.4, 'seed', c(1L, 9, -3))
    add(0.3, 'alpha', c(0.3, 0.9))
    if (maybe(0.2)) args$folds <- pick(list(sample.int(3L, n, replace = TRUE), pick(c('u', 'v', 'w'), n, replace = TRUE), matrix(sample.int(3L, 2L * n, replace = TRUE), n)))[[1L]]
  }
  if (maybe(0.2)) {
    args$data   <- data.frame(g = gv, h = pick(c('a', 'b', NA), n, replace = TRUE, prob = c(5, 5, 1)), row.names = rownames(X), stringsAsFactors = FALSE)
    args$groups <- 'g'
    if ('split' %in% names(formals(fn)) && maybe(0.5)) args$split <- 'h'
  }
  if (maybe(0.15)) { args$counts <- t(args$counts); args$margin <- 2L }
  else if (maybe(0.1) && requireNamespace('Matrix', quietly = TRUE)) args$counts <- sparse(args$counts)
  args
}

calls <- as.integer(Sys.getenv('MIECO_NATIVE_CALLS', '500'))
fns   <- strsplit(Sys.getenv('MIECO_NATIVE_FNS', 'lda plsda oplsda splsda splsda_tune diablo diablo_tune'), ' ')[[1L]]
for (fn in fns) {
  ok <- 0L
  for (batch in seq_len(ceiling(calls / 100))) {
    cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    for (case in cases[1:20]) ok <- ok + is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)
  }
  expect_true(ok > 0.4 * 20 * ceiling(calls / 100), info = paste(fn, ok, 'results of', 20 * ceiling(calls / 100)))
}
