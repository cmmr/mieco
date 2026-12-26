# (Validation tier. The build tier's tests/full/build/test-native_rpca.r has every
# argument, error and awkward input.)

# rpca(), rpca_phylo(), rpca_joint() and ctf() by name in the C core against the R
# functions, over random tables, trees and arguments: 1,000 calls each
# (MIECO_NATIVE_CALLS). Each must give the same object to the last bit, or the same
# error, and the same warnings and messages.
set.seed(20261226)
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p

random_table <- function (n, p, zeros = pick(c(0, 0.2, 0.5, 0.8))) {
  x <- switch(pick(1:4), matrix(rnbinom(n * p, mu = rep(exp(rnorm(p, 2)), each = n), size = 1), n), matrix(rpois(n * p, 5), n) + 0, matrix(round(rexp(n * p, 0.1), 1), n), exp(outer(rnorm(n), rnorm(p)) + rnorm(n * p) / 5))
  x[runif(n * p) < zeros] <- 0
  if (maybe(0.05)) x[] <- rep(x[, 1L], p)
  dimnames(x) <- list(if (maybe(0.8)) paste0('s', sample(n)), if (maybe(0.8)) paste0('f', sample(p)))
  x
}
in_form <- function (args) {
  if (maybe(0.15)) { args$counts <- t(args$counts); args$margin <- 2L }
  if (maybe(0.15) && requireNamespace('Matrix', quietly = TRUE)) args$counts <- methods::as(Matrix::Matrix(args$counts + 0, sparse = TRUE), 'CsparseMatrix')
  args
}
random_tree <- function (labels) {
  left <- as.list(seq_along(labels)); N <- length(labels); edge <- NULL; node <- 2L * N - 1L
  while (length(left) > 1L) { k <- sample.int(length(left), 2L); for (i in k) edge <- rbind(c(node, left[[i]]), edge); left <- c(left[-k], node); node <- node - 1L }
  storage.mode(edge) <- 'integer'
  t <- list(edge = edge, edge.length = round(stats::rexp(nrow(edge)), 3) * (runif(nrow(edge)) > 0.05), Nnode = N - 1L, tip.label = labels)
  if (maybe(0.2)) t$root.edge <- 0.5
  structure(t, class = 'phylo')
}
filters <- function (args) {
  add <- function (p, name, values) if (maybe(p)) args[[name]] <<- pick(values)[[1L]]
  add(0.6, 'n_axes', 1:10); add(0.3, 'max_iters', c(1L, 2L, 12L)); if (args[[1L]] != 'rpca_joint') add(0.2, 'tol', c(0, 1e-2))
  add(0.2, 'min_sample_count', c(5, 40)); add(0.2, 'min_feature_count', c(5, 40)); add(0.2, 'min_feature_frequency', c(10, 60)); add(0.4, 'distances', TRUE)
  args$cpus <- 1L
  args
}

random_call <- function (fn) {
  n <- pick(c(2:30, 10:20)); p <- pick(c(2:6, 4:40))
  if (fn == 'rpca_joint') {
    Q    <- pick(c(1L, 2L, 2L, 3L)); n <- pick(c(4:30, 12:30))
    tabs <- lapply(seq_len(Q), function (q) random_table(n, pick(c(2:4, 4:20)), pick(c(0, 0.2, 0.5))))
    if (maybe(0.8)) { ids <- paste0('s', sample(n)); tabs <- lapply(tabs, `rownames<-`, ids); if (maybe(0.3)) tabs[[Q]] <- tabs[[Q]][sample(n, max(2L, n - pick(0:3))), , drop = FALSE] }
    if (maybe(0.9)) tabs <- lapply(seq_len(Q), function (q) `colnames<-`(tabs[[q]], paste0(letters[q], seq_len(ncol(tabs[[q]])))))
    if (maybe(0.5)) names(tabs) <- c('mRNA', 'a b', 'x')[seq_len(Q)]
    args <- filters(list(fn, counts = tabs))
    if (maybe(0.9)) args$n_test_samples <- pick(c(0:4, 1:3, 10L))
    if (maybe(0.3)) { args$norm <- 'none'; if (maybe(0.5)) args$counts[[1L]][sample.int(length(tabs[[1L]]), 2L)] <- NA }
    if (maybe(0.3)) args$shared_names <- 'suffix'
    if (maybe(0.3) && !is.null(rownames(tabs[[1L]]))) args$test_samples <- pick(rownames(tabs[[1L]]), pick(1:3))
    if (maybe(0.1)) { args$counts <- lapply(args$counts, t); args$margin <- 2L }
    return (args)
  }
  X <- random_table(n, p)
  if (fn == 'ctf') {
    I <- pick(2:7); K <- pick(2:5)
    cells <- expand.grid(w = seq_len(I), t = seq_len(K))
    cells <- cells[sample.int(nrow(cells), max(2L, nrow(cells) - pick(0:3))), ]
    if (maybe(0.2)) cells <- rbind(cells, cells[1:2, ])
    X <- random_table(nrow(cells), p, pick(c(0.1, 0.3, 0.6)))
    w <- switch(pick(1:3), letters[cells$w], factor(LETTERS[cells$w], levels = rev(LETTERS[1:8])), cells$w * 1.5)
    t <- switch(pick(1:4), c(0, 0.5, 3, 10, 21)[cells$t], as.Date('2025-01-01') + cells$t, factor(cells$t, labels = letters[sort(unique(cells$t))]), cells$t > 2)
    args <- filters(list(fn, counts = X, subjects = w, states = t))
    if (is.null(args$n_axes) || maybe(0.7)) args$n_axes <- pick(1:3)
    if (maybe(0.5)) args$n_starts <- pick(1:5); if (maybe(0.3)) args$max_power_iters <- pick(1:9); if (maybe(0.05)) args$states[2L] <- NA
    args$distances <- NULL
    if (maybe(0.3)) { args$data <- data.frame(w = w, t = t, row.names = rownames(X)); args$subjects <- 'w'; args$states <- 't' }
    return (in_form(args))
  }
  args <- filters(list(fn, counts = X))
  if (fn == 'rpca_phylo') {
    colnames(X) <- colnames(args$counts) <- paste0('f', sample(p))
    args$tree   <- random_tree(c(sample(colnames(X)), if (maybe(0.2)) 'gone'))
    if (maybe(0.3)) args$min_depth <- pick(1:4)
    if (maybe(0.4)) args$node_counts <- TRUE
  }
  if (maybe(0.15)) { args$data <- data.frame(h = pick(c('a', 'b', NA), n, replace = TRUE, prob = c(5, 5, 1)), row.names = rownames(X), stringsAsFactors = FALSE); args$split <- 'h' }
  in_form(args)
}

calls <- as.integer(Sys.getenv('MIECO_NATIVE_CALLS', '1000'))
fns   <- strsplit(Sys.getenv('MIECO_NATIVE_FNS', 'rpca rpca_phylo rpca_joint ctf'), ' ')[[1L]]
for (fn in fns) {
  ok <- 0L
  for (batch in seq_len(ceiling(calls / 100))) {
    cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    for (case in cases[1:20]) ok <- ok + is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)
  }
  expect_true(ok > 0.4 * 20 * ceiling(calls / 100), info = paste(fn, ok, 'results of', 20 * ceiling(calls / 100)))
}
