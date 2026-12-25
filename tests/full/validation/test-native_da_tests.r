# (Validation tier. The build tier's tests/full/build/test-native_da_tests.r has every
# argument, error and awkward input.)

# da_wilcoxon() and da_ttest() by name in the C core against the R functions,
# over random tables and arguments: 4,000 calls. Each must give the same object to
# the last bit, or the same error, and the same warnings and messages.
set.seed(20261226)
# (Where the session's encoding has no \u00e9, base R's sprintf() writes "<U+00E9>".)
accent <- if (l10n_info()[['UTF-8']]) '\u00e9' else 'e'
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
sparse <- function (x) {
  at <- which(is.na(x) | x != 0, arr.ind = TRUE)
  Matrix::sparseMatrix(at[, 1L], at[, 2L], x = as.double(x[at]), dims = dim(x), dimnames = if (is.null(dimnames(x))) list(NULL, NULL) else dimnames(x))
}
forms <- c(if (requireNamespace('Matrix', quietly = TRUE)) c('dgC', 'dgT'), if (requireNamespace('slam', quietly = TRUE)) 'slam', rep('base', 3L))
norms <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')

random_call <- function () {

  n <- pick(c(2:12, 15, 20, 30, 49, 60, 101, 120))
  D <- pick(c(1:8, 20))
  x <- switch(pick(1:5),
    matrix(rpois(n * D, 3), n), matrix(rpois(n * D, 0.7), n), matrix(rpois(n * D, 200), n), matrix(as.double(rnbinom(n * D, 1, mu = 8)), n), matrix(round(rexp(n * D), 2), n))
  if (runif(1) < 0.03) x[sample.int(length(x), 1L)] <- pick(c(NA, -1, Inf))
  if (runif(1) < 0.8) rownames(x) <- pick(list(paste0('s', seq_len(n)), sample(n), paste0(accent, n:1)))[[1L]]
  if (runif(1) < 0.7) colnames(x) <- if (runif(1) < 0.1) pick(c('a', 'b'), D, replace = TRUE) else paste0('f', sample(D))

  # A grouping of k levels, of any type.
  group <- function (k = pick(c(1:4, 2:3, 2L, 2L, 2L))) {
    g <- if (runif(1) < 0.8) rep_len(seq_len(k), n) else sample.int(k, n, replace = TRUE)
    g <- switch(pick(1:7),
      g, g / 3, letters[g], factor(letters[g], levels = letters[6:1]), g > 1, factor(letters[g], levels = sample(letters[1:k]), ordered = TRUE), as.Date('2024-02-28') + g)
    if (runif(1) < 0.15) g[sample.int(n, 1L)] <- NA
    g
  }
  data <- data.frame(g = group(), h = group(), id = rep(seq_len(n), length.out = n, each = pick(2:3)), s = sort(group(pick(1:4)), na.last = TRUE), z = group(3L), stringsAsFactors = FALSE)
  if (!is.null(rownames(x)) && runif(1) < 0.7) {
    rownames(data) <- rownames(x)
    if (runif(1) < 0.5) data <- data[sample.int(n), , drop = FALSE]
  }
  # Features that only some of the samples have.
  if (runif(1) < 0.4) x[seq_len(n %/% 2), seq_len(D %/% 2)] <- 0

  # (Of a sparse table that stores nothing, base R's range() warns.)
  form <- pick(forms)
  if (form != 'base') x[, D] <- pmax(x[, D], 1)

  fn   <- pick(c('da_wilcoxon', 'da_ttest'))
  args <- list(fn, counts = x)
  if (runif(1) < 0.3) { args$counts <- t(x); args$margin <- 2L }
  args$counts <- switch(form, dgC = sparse(args$counts), dgT = methods::as(sparse(args$counts), 'TsparseMatrix'), slam = slam::as.simple_triplet_matrix(args$counts), args$counts)
  g <- pick(c('g', 'h'))
  if (runif(1) < 0.8) args <- c(args, list(groups = g, data = data))
  else                args <- c(args, list(groups = data[[g]]))
  named <- function (nm) if (!is.null(args$data) && runif(1) < 0.8) nm else data[[nm]]
  if (runif(1) < 0.7) args$norm        <- pick(norms)
  if (runif(1) < 0.15) args$zeros       <- pick(c('mult', 'czm', 'gbm', 'sq', 'bl', 'multiplicative', 'geom'))
  if (is.null(args$zeros) || runif(1) < 0.1) if (runif(1) < 0.2) args$pseudocount <- pick(c(0.5, 1, 1e-6))
  if (runif(1) < 0.3) args$p_adjust    <- pick(stats::p.adjust.methods)
  if (runif(1) < 0.2) args$alpha       <- pick(c(0.01, 0.5, 0.9))
  if (runif(1) < 0.4) {
    args$split <- named('s')
    if (runif(1) < 0.3) args$split_adjust <- pick(c('all', 'level'))
  }
  if (runif(1) < 0.4) args$contrast <- as.character(pick(list(rev(unique(data[[g]]))[1:2], c(as.character(data[[g]][[1L]]), NA), c('b', 'a')), prob = c(4, 4, 1))[[1L]])
  u <- runif(1)
  if (u < 0.3) args$subjects <- named('id')
  if (fn == 'da_ttest') {
    if (u > 0.7) args$var_equal <- TRUE
    if (runif(1) < 0.2) args$conf_level <- pick(c(0.5, 0.8, 0.99))
    return (args)
  }
  if (u > 0.6) {
    args$strata <- named('z')
    if (runif(1) < 0.7) args$strata_method <- pick(c('coin', 'within', 'van_elteren'))
  }
  if (runif(1) < 0.2) args$gfc_probs <- pick(list(0.5, c(0.25, 0.75), seq(0, 1, 0.1), c(0, 1)))[[1L]]
  args
}

kinds <- c(result = 0L, error = 0L)
for (batch in 1:40) {
  cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call())
  expect_identical(native_differ(cases), character(0), info = batch)
  for (case in cases[1:20]) {
    o <- call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))
    kinds[[if (is.null(o$error)) 'result' else 'error']] <- kinds[[if (is.null(o$error)) 'result' else 'error']] + 1L
  }
}
# (Of 800 of them.) Most give a result.
expect_true(kinds[['result']] > kinds[['error']] && kinds[['error']] > 20L, info = paste(kinds, collapse = ' '))
