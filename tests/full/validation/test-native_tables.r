# (Validation tier. The build tier's tests/full/build/test-native_tables.r has every
# argument, error and awkward input.)

# The functions that take a count table and return one, by name in the C core against
# the R functions, over random tables and arguments: 8,000 calls. Each must give the
# same object to the last bit, or the same error, and the same warnings and messages.
set.seed(20261227)
accent <- if (l10n_info()[['UTF-8']]) '\u00e9' else 'e'
pick   <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe  <- function (p) runif(1) < p
sparse <- function (x) {
  at <- which(is.na(x) | x != 0, arr.ind = TRUE)
  Matrix::sparseMatrix(at[, 1L], at[, 2L], x = as.double(x[at]), dims = dim(x), dimnames = if (is.null(dimnames(x))) list(NULL, NULL) else dimnames(x))
}
forms <- c(if (requireNamespace('Matrix', quietly = TRUE)) c('dgC', 'dgT', 'dge', 'twice'), if (requireNamespace('slam', quietly = TRUE)) 'slam', rep('base', 4L), 'frame', 'rbiom')
norms <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'chisq', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')
fns   <- c('normalize', 'rarefy', 'rarefy', 'qmp_scale', 'qmp_rarefy', 'count_rollup', 'count_rollup', 'filter_features', 'filter_features', 'percentile_norm', 'percentile_norm', 'alr', 'ilr', 'philr', 'philr',
           'replace_zeros', 'replace_zeros_mult', 'replace_zeros_czm', 'replace_zeros_gbm', 'replace_zeros_sq', 'replace_zeros_bl')

# (Before 1.6 Matrix left a table without samples with names, none of them.)
old <- requireNamespace('Matrix', quietly = TRUE) && utils::packageVersion('Matrix') < '1.6'

# A random tree of the tips `x`: joined two (or three) at a time.
random_tree <- function (x) {
  len <- function () if (maybe(0.05)) '0' else format(signif(stats::rexp(1), 3), scientific = FALSE)
  k   <- 0L
  lab <- pick(c(TRUE, FALSE))
  while (length(x) > 1L) {
    at <- sample.int(length(x), min(length(x), pick(c(2L, 2L, 2L, 3L))))
    k  <- k + 1L
    x  <- c(x[-at], paste0('(', paste0(x[at], ':', vapply(at, function (i) len(), ''), collapse = ','), ')', if (lab) paste0('N', k)))
  }
  read_tree(paste0(x, ';'))
}

random_call <- function () {

  fn <- pick(fns)
  n  <- pick(c(1:3, 4:12, 15, 20, 40, 60))
  D  <- pick(c(1, 2:8, 12, 25))
  x  <- switch(pick(1:6),
    matrix(rpois(n * D, 3), n), matrix(rpois(n * D, 0.7), n), matrix(rpois(n * D, 60), n), matrix(as.double(rnbinom(n * D, 1, mu = 8)), n), matrix(rnbinom(n * D, 0.4, mu = 30), n),
    if (fn %in% c('rarefy', 'qmp_rarefy')) matrix(rpois(n * D, 9), n) else matrix(round(rexp(n * D), 2), n))
  if (grepl('gbm|sq|bl|^replace_zeros$', fn) && maybe(0.7)) for (j in seq_len(D)) if (sum(x[, j] > 0) < 2L) x[sample.int(n, min(n, 2L)), j] <- 3
  if (maybe(0.6)) for (i in seq_len(n)) if (!any(x[i, ] > 0)) x[i, sample.int(D, 1L)] <- 2
  if (maybe(0.03)) x[sample.int(length(x), 1L)] <- pick(c(NA, -1, Inf))
  tips <- paste0('f', sample(D))
  if (maybe(0.8)) rownames(x) <- pick(list(paste0('s', seq_len(n)), sample(n), paste0(accent, n:1)))[[1L]]
  if (fn == 'philr' || maybe(0.8)) colnames(x) <- if (fn != 'philr' && maybe(0.05)) pick(c('a', 'b'), D, replace = TRUE) else tips

  data <- data.frame(g = sample(rep_len(pick(list(c('a', 'b'), c('b', 'c', 'a'), 1:2, c(1.5, 10), c(TRUE, FALSE)))[[1L]], n)), b = pick(list(rep_len(1:2, n), rep_len(c('p', 'q'), n), factor(rep_len(c('z', 'k', 'm'), n), levels = c('z', 'x', 'm', 'k'))))[[1L]],
                     load = round(rexp(n) * 100 + 5), stringsAsFactors = FALSE)
  if (maybe(0.05)) data[[pick(c('g', 'b', 'load'))]][sample.int(n, 1L)] <- NA
  if (!is.null(rownames(x)) && maybe(0.7)) {
    rownames(data) <- rownames(x)
    if (maybe(0.5)) data <- data[sample.int(n), , drop = FALSE]
  }

  # A table that mieco has transformed, sometimes.
  if (maybe(0.06)) x <- tryCatch(suppressWarnings(suppressMessages(normalize(x, pick(norms)))), error = function (e) x)

  # (Of a sparse table that stores nothing, base R's range() warns.)
  form <- pick(forms)
  if (form %in% c('dgC', 'dgT', 'twice', 'slam') && !any(x > 0, na.rm = TRUE)) form <- 'base'
  args <- list(fn, counts = x)
  if (form == 'rbiom') args$counts <- structure(list(counts = t(unclass(mieco_plain(x)))), class = 'rbiom')
  else {
    if (maybe(0.35)) { args$counts <- table_t(x); if (is_mieco(x)) attr(args$counts, '.mieco') <- attr(x, '.mieco'); args$margin <- 2L }
    args$counts <- switch(form, dgC = sparse(args$counts), dgT = , twice = methods::as(sparse(args$counts), 'TsparseMatrix'), 
      dge = methods::new('dgeMatrix', x = as.vector(args$counts) + 0, Dim = dim(args$counts), Dimnames = if (is.null(dimnames(args$counts))) list(NULL, NULL) else dimnames(args$counts)),
      slam = slam::as.simple_triplet_matrix(unclass(mieco_plain(args$counts))), frame = as.data.frame(mieco_plain(args$counts)), args$counts)
    if (form == 'twice') {   # Some of its cells in two parts.
      k <- sample.int(length(args$counts@x), min(3L, length(args$counts@x)))
      y <- args$counts
      y@i <- c(y@i, y@i[k]); y@j <- c(y@j, y@j[k]); y@x <- c(y@x, rep(1, length(k)))
      args$counts <- y
    }
    if (form != 'frame' && maybe(0.1)) attr(args$counts, 'note') <- 'kept'
  }
  if ('cpus' %in% names(formals(fn)) && maybe(0.2)) args$cpus <- pick(1:4)
  if ('seed' %in% names(formals(fn)) && maybe(0.5)) args$seed <- pick(c(-5:20, 2^31 - 1))
  if ('pseudocount' %in% names(formals(fn)) && maybe(0.3)) args$pseudocount <- pick(c(0.5, 1, 1e-6))
  if (old && fn == 'rarefy' && isS4(args$counts)) args$drop <- FALSE
  sums   <- rowSums(x)
  sample_arg <- function (v) if (maybe(0.5)) v else stats::setNames(v, rownames(x))
  more <- switch(fn,
    normalize = list(norm = pick(norms)),
    rarefy    = c(
      switch(pick(1:4), list(), list(depth = pick(c(1, 5, 20, 60, max(1, stats::median(sums), na.rm = TRUE)))), list(depth = sample_arg(as.integer(pmax(1, round(replace(sums, is.na(sums) | is.infinite(sums), 1) * runif(n, 0.2, 1.3)))))), list(coverage = pick(c(0.5, 0.8, 0.95, 1)))),
      if (maybe(0.3)) list(times = pick(1:4)), if (is.null(args$drop) && maybe(0.3)) list(drop = FALSE), if (maybe(0.4)) list(warn = TRUE)),
    qmp_scale = , qmp_rarefy = if (maybe(0.6)) list(load = 'load', data = data) else list(load = sample_arg(runif(n) + 0.1)),
    count_rollup = {
      g <- pick(list(letters[1:3], c('B', 'a', 'b', 'A', 'Unassigned'), 1:4, c(0.1, 10, 2), c(TRUE, FALSE), c('x', NA), paste0(accent, 1:2)))[[1L]]
      g <- pick(g, D, replace = TRUE)
      if (is.character(g) && maybe(0.3)) g <- factor(g, levels = sample(unique(c(g[!is.na(g)], 'none'))))
      list(feature_groups = if (maybe(0.5) && !is.null(colnames(x))) stats::setNames(g, colnames(x))[sample.int(D)] else g)
    },
    filter_features = c(
      if (maybe(0.5)) list(detection = pick(c(0, 1, 5, 0.01, 0.1, 1 / 3))), if (maybe(0.7)) list(prevalence = pick(c(0, 1, 3, 10, 0.1, 0.5, 2 / 3, Inf))), if (maybe(0.3)) list(total = pick(c(0, 1, 40, 0.01, 0.2))),
      if (maybe(0.5)) list(other = TRUE), if (maybe(0.15)) list(value = pick(c('logical', 'names', 'table')))),
    percentile_norm = c(
      list(groups = if (maybe(0.7)) 'g' else data$g[order(match(rownames(data), rownames(x)))], control = pick(data$g), min_controls = pick(1:3), data = data),
      if (maybe(0.5)) list(batch = 'b'), if (maybe(0.4)) list(min_prevalence = pick(c(0, 0.1, 0.8)))),
    alr = list(denominator = if (maybe(0.4) && !is.null(colnames(x))) pick(colnames(x)) else pick(seq_len(D))),
    ilr = if (maybe(0.6) && D > 1) {
      # A partition: the features split in two, and each part again.
      cut  <- function (at) {
        if (length(at) < 2L) return (NULL)
        k   <- sample.int(length(at) - 1L, 1L)
        row <- numeric(D)
        row[at[seq_len(k)]] <- 1; row[at[-seq_len(k)]] <- -1
        rbind(row, cut(at[seq_len(k)]), cut(at[-seq_len(k)]))
      }
      b <- cut(sample.int(D))
      dimnames(b) <- list(if (maybe(0.5)) paste0('b', seq_len(D - 1L)), if (maybe(0.7) && !anyDuplicated(colnames(x))) colnames(x))
      if (maybe(0.4)) b <- sbp_basis(b)
      if (!is.null(colnames(b))) b <- b[, sample.int(D), drop = FALSE]
      list(basis = if (maybe(0.2) && !is.null(colnames(b))) as.data.frame(b) else b)
    },
    philr = if (D > 1) c(
      list(tree = random_tree(if (maybe(0.4)) c(tips, 'z1', 'z2') else tips)),
      if (maybe(0.6)) list(part_weights = if (maybe(0.7)) pick(PHILR_PART_WEIGHTS) else if (maybe(0.5)) runif(D) else stats::setNames(runif(D), sample(tips))),
      if (maybe(0.6)) list(ilr_weights = if (maybe(0.8)) pick(PHILR_ILR_WEIGHTS) else runif(D - 1L))),
    replace_zeros      = list(method = pick(c('mult', 'czm', 'gbm', 'sq', 'bl', 'laplace', 'count'))),
    replace_zeros_mult = if (maybe(0.6)) list(delta = if (maybe(0.5)) pick(c(0.001, 0.01, 0.2)) else sample_arg(runif(n) / (3 * D))),
    c(if (maybe(0.5)) list(frac = pick(c(0.1, 0.5, 0.95))), if (maybe(0.4)) list(adjust = FALSE), if (fn == 'replace_zeros_czm' && maybe(0.5)) list(threshold = pick(c(0.1, 0.9, 1)))) )
  c(args, more)
}

kinds <- matrix(0L, length(unique(fns)), 2L, dimnames = list(unique(fns), c('result', 'error')))
for (batch in 1:80) {
  cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call())
  expect_identical(native_differ(cases), character(0), info = batch)
  for (case in cases) {
    kind <- if (is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)) 'result' else 'error'
    kinds[case[[1L]], kind] <- kinds[case[[1L]], kind] + 1L
  }
}
# Of each function, many give a result, and some an error.
info <- paste(utils::capture.output(print(kinds)), collapse = '\n')
if (nzchar(Sys.getenv('MIECO_SHOW'))) cat(info, '\n')
expect_true(all(kinds[, 'result'] > kinds[, 'error']) && all(kinds[, 'error'] > 5L), info = info)
