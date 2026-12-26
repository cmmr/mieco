# (Validation tier. The build tier's tests/full/build/test-native_types.r has the
# arguments, errors and awkward inputs.)

# Community types and source tracking by name in the C core against the R functions, over
# random tables and arguments: 500 calls each (MIECO_NATIVE_CALLS). Each must give the
# same object to the last bit, or the same error, and the same warnings and messages.
set.seed(20270101)
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p
sparse <- function (x) Matrix::sparseMatrix(row(x)[x != 0], col(x)[x != 0], x = x[x != 0] + 0, dims = dim(x), dimnames = dimnames(x))
centroids <- mieco::valencia_centroids

random_call <- function (fn) {
  n <- if (fn %in% c('sourcetracker', 'feast')) pick(4:24) else pick(c(2:30, 10:30))
  p <- pick(c(2:4, 5:25))
  k <- pick(1:4)
  g <- sample.int(k, n, replace = TRUE)
  X <- matrix(rnbinom(n * p, mu = pick(c(2, 10, 60)) * exp(pick(c(0.3, 1.5)) * matrix(rnorm(k * p), k)[g, , drop = FALSE]), size = pick(c(0.4, 2))), n, p)
  storage.mode(X) <- pick(c('integer', 'double'))
  if (maybe(0.7) || fn == 'valencia') colnames(X) <- if (fn == 'valencia') sample(c(colnames(centroids)[sample.int(199L, ceiling(p * 0.8))], paste0('x', 1:9)))[seq_len(p)] else paste0('f', sample(p))
  if (maybe(0.7)) rownames(X) <- paste0('s', sample(n))
  if (maybe(0.08)) X[sample.int(n, 1L), ] <- 0
  if (maybe(0.05)) X <- X / 3
  args <- list(fn, counts = X, cpus = 1L)
  add  <- function (q, name, values) if (maybe(q)) args[[name]] <<- pick(values)[[1L]]
  add(if (fn %in% c('dmm', 'sourcetracker', 'feast')) 0.4 else 0, 'seed', c(1L, 5, -2L))
  switch(
    fn,
    dmm = {
      args$n_types <- pick(list(1L, 1:3, 2, c(2, 4), 'auto'), prob = c(1, 3, 2, 1, 0.3))[[1L]]; args$max_iters <- pick(c(5L, 60, 300))
      add(0.4, 'criterion', c('bic', 'aic')); add(0.3, 'n_starts', c(2L, 4)); add(0.3, 'tol', c(0, 1e-4)); add(0.2, 'eta', c(1, 0.01)); add(0.2, 'nu', c(1, 0.01)) },
    enterotype = {
      add(0.6, 'n_types', list(2, 2:3, c(5, 3), 8L)); add(0.4, 'ch', c('centroids', 'medoids'))
      names(args)[2L] <- 'x'
      if (maybe(0.4)) { args$x <- suppressWarnings(switch(pick(1:3), bray(X), stats::dist(X), jaccard(X))); if (maybe(0.7)) args$counts <- if (maybe(0.3)) X[n:1, , drop = FALSE] else X } },
    valencia = {
      if (maybe(0.4)) args$centroids <- centroids[pick(1:13, pick(c(1L, 3L, 9L))), if (maybe(0.5)) 1:199 else sample.int(199L, 60L), drop = FALSE]
      if (maybe(0.3)) { t <- rowSums(X) * pick(c(1, 1.3, 1 - 1e-7, 0.9)); args$totals <- if (!is.null(names(t)) && maybe(0.5)) rev(t) else unname(t) } },
    {
      src <- replace(letters[g], sample.int(n, max(1L, n %/% 4L)), NA)
      if (maybe(0.3)) src <- factor(src, levels = rev(letters[1:4])) else if (maybe(0.2)) src <- match(src, letters) * 5
      args$sources <- src
      if (maybe(0.25)) { args$data <- data.frame(src = src, half = pick(c('u', 'v', NA), n, replace = TRUE, prob = c(5, 5, 1)), row.names = rownames(X), stringsAsFactors = FALSE); args$sources <- 'src'; if (maybe(0.6)) args$split <- 'half' }
      if (fn == 'feast') { add(0.5, 'environments', TRUE); add(0.4, 'depth', c(5, 20, 200)); add(0.2, 'max_iters', c(1, 30)); add(0.2, 'tol', c(0.01, 1e-9)) }
      else {
        args$depth <- pick(list(NULL, 10L, 30, 100), prob = c(3, 3, 2, 0.6))[[1L]]; if (is.null(args$depth)) args['depth'] <- list(NULL)
        args$n_restarts <- pick(1:3); args$n_burnin <- pick(c(0L, 2L, 5L))
        if (maybe(0.4)) args['sink_depth'] <- list(pick(list(NULL, 5L, 20))[[1L]])
        add(0.3, 'n_draws', 2:3); add(0.3, 'thin', 2:3); add(0.3, 'loo', TRUE); add(0.3, 'features', TRUE); add(0.2, 'alpha1', c(0, 1)); add(0.2, 'alpha2', c(1, 0.01)); add(0.2, 'beta', c(1, 100)) } } )
  tab <- if (fn == 'enterotype') 'x' else 'counts'
  if (is.matrix(args[[tab]]) && is.null(args$counts) == (fn == 'enterotype')) {
    if (maybe(0.15)) { args[[tab]] <- t(args[[tab]]); args$margin <- 2L }
    else if (maybe(0.1) && requireNamespace('Matrix', quietly = TRUE)) args[[tab]] <- sparse(args[[tab]])
  }
  args
}


calls <- as.integer(Sys.getenv('MIECO_NATIVE_CALLS', '500'))
fns   <- strsplit(Sys.getenv('MIECO_NATIVE_FNS', 'dmm enterotype valencia sourcetracker feast'), ' ')[[1L]]
for (fn in fns) {
  ok <- 0L
  for (batch in seq_len(ceiling(calls / 100))) {
    cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    for (case in cases[1:20]) ok <- ok + is.null(call_outcome(do.call(getExportedValue('mieco', case[[1L]]), case[-1L], quote = TRUE))$error)
  }
  expect_true(ok > 0.4 * 20 * ceiling(calls / 100), info = paste(fn, ok, 'results of', 20 * ceiling(calls / 100)))
}
