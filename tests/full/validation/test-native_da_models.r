# (Validation tier. The build tier's tests/full/build/test-native_da_models.r has every
# argument, error and awkward input.)

# Differential abundance by models of counts by name in the C core against the R
# functions, over random tables, metadata and arguments. Each call must give the
# same object to the last bit, or the same error, and the same warnings and messages.
set.seed(20261227)
# (Where the session's encoding has no \u00e9, base R's sprintf() writes "<U+00E9>".)
accent <- if (l10n_info()[['UTF-8']]) '\u00e9' else 'e'
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
yes  <- function (p) runif(1) < p
sparse <- function (x) {
  at <- which(is.na(x) | x != 0, arr.ind = TRUE)
  Matrix::sparseMatrix(at[, 1L], at[, 2L], x = as.double(x[at]), dims = dim(x), dimnames = if (is.null(dimnames(x))) list(NULL, NULL) else dimnames(x))
}
forms <- c(if (requireNamespace('Matrix', quietly = TRUE)) c('dgC', 'dgT'), if (requireNamespace('slam', quietly = TRUE)) 'slam', rep('base', 3L))

# What else each function takes: each value with the chance that it is given.
MORE <- list(
  deseq2 = list(
    norm = list(0.4, 'rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', 'iterate', 'given'), fit_type = list(0.3, 'mean', 'parametric'), cooks = list(0.15, FALSE), refit_outliers = list(0.2, FALSE),
    min_replicates = list(0.4, 3, 5L, Inf), independent_filter = list(0.3, FALSE), shrink = list(0.3, 'apeglm'), lfc_threshold = list(0.3, 0.5, 1),
    alternative = list(0.3, 'equivalence', 'greater', 'less') ),
  deseq2_lrt = list(
    norm = list(0.3, 'rle', 'css', 'tmm', 'gmpr', 'given'), fit_type = list(0.3, 'mean', 'parametric'), cooks = list(0.15, FALSE), refit_outliers = list(0.2, FALSE),
    min_replicates = list(0.4, 3, 5L, Inf), independent_filter = list(0.3, FALSE), shrink = list(0.3, 'apeglm'), reduced = list(0.2, ~ u, '~ g', ~ v + u, ~ h) ),
  edger = list(norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE), abundance_trend = list(0.3, FALSE), robust = list(0.3, TRUE)),
  edger_lrt = list(norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE)),
  edger_exact = list(norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE)),
  limma = list(
    norm = list(0.7, 'none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr'), trend = list(0.4, TRUE), zeros = list(0.15, 'mult', 'czm', 'sq'),
    pseudocount = list(0.1, 0.5, 1), conf_level = list(0.2, 0.5, 0.99) ),
  limma_voom = list(
    norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE), span = list(0.3, 0.5, 1), conf_level = list(0.2, 0.5, 0.99) ) )

random_call <- function (fn) {

  n  <- pick(c(4:12, 12, 15, 18, 24, 30, 48))
  D  <- pick(c(1:4, 8, 20, 20, 40, 60))
  mu <- exp(runif(D, 0, 7))
  x  <- matrix(rnbinom(n * D, mu = rep(mu, each = n), size = rep(1 / (0.05 + 2 / mu), each = n)), n)
  if (yes(0.3))  x <- matrix(rpois(n * D, pick(c(0.5, 3, 50))), n)
  if (yes(0.02)) x[sample.int(length(x), 1L)] <- pick(c(NA, -1, Inf, 0.5))
  if (yes(0.3))  x[sample.int(length(x), 1L + length(x) %/% 30L)] <- 5000
  if (yes(0.3))  x[seq_len(n %/% 2), seq_len(D %/% 4)] <- 0
  if (yes(0.8))  rownames(x) <- pick(list(paste0('s', seq_len(n)), sample(n), paste0(accent, n:1)))[[1L]]
  if (yes(0.7))  colnames(x) <- if (yes(0.1)) pick(c('a', 'b'), D, replace = TRUE) else paste0('f', sample(D))

  # A grouping of k levels, of any type.
  group <- function (k = pick(c(2L, 2L, 2L, 3L, 3L, 4L))) {
    g <- if (yes(0.8)) rep_len(seq_len(k), n) else sample.int(k, n, replace = TRUE)
    g <- switch(pick(1:7), letters[g], factor(letters[g], levels = letters[6:1]), g > 1, factor(letters[g], levels = sample(letters[1:k]), ordered = TRUE), LETTERS[g], paste('a', g), as.double(g))
    if (yes(0.07)) g[sample.int(n, 1L)] <- NA
    g
  }
  data <- data.frame(g = group(), h = group(), u = round(rnorm(n), 3), v = sample(n) / 7, s = sort(rep_len(pick(1:3), n) * 0L + rep_len(seq_len(pick(1:3)), n)), z = group(3L), stringsAsFactors = FALSE)
  if (!is.null(rownames(x)) && yes(0.7)) {
    rownames(data) <- rownames(x)
    if (yes(0.5)) data <- data[sample.int(n), , drop = FALSE]
  }

  form <- pick(forms)
  if (form != 'base') x[, D] <- pmax(x[, D], 1)
  args <- list(fn, counts = x)
  if (yes(0.3)) { args$counts <- t(x); args$margin <- 2L }
  args$counts <- switch(form, dgC = sparse(args$counts), dgT = methods::as(sparse(args$counts), 'TsparseMatrix'), slam = slam::as.simple_triplet_matrix(args$counts), args$counts)

  # The groups, or a model.
  if (!'formula' %in% names(formals(fn)) || yes(0.35)) {
    g    <- pick(c('g', 'h'))
    args <- c(args, if (yes(0.8)) list(groups = g, data = data) else list(groups = data[[g]]))
  }
  else {
    f <- pick(list(~ g, ~ g + u, ~ u + g, ~ g + h, ~ g * u, ~ g + z, ~ 0 + g, ~ g + log(v), '~ g + u + v', ~ u, ~ h + splines::ns(v, 2), ~ factor(z) + u))[[1L]]
    if (inherits(f, 'formula')) environment(f) <- globalenv()
    args <- c(args, list(formula = f, data = data))
    if (yes(0.4)) args$term <- intersect(if (inherits(f, 'formula')) all.vars(f) else c('g', 'u'), names(data))[[1L]]
  }
  if ('contrast' %in% names(formals(fn)) && yes(0.3)) args$contrast <- as.character(pick(list(rev(unique(data$g))[1:2], unique(data$h)[1:2], c('b', 'a')), prob = c(4, 2, 1))[[1L]])
  if (yes(0.3)) args$p_adjust <- pick(stats::p.adjust.methods)
  if (yes(0.2)) args$alpha    <- pick(c(0.01, 0.5, 0.9))
  if (yes(0.3) && n >= 8L) {
    args$split <- if (is.null(args$data) || yes(0.2)) data$s else 's'
    if (yes(0.3)) args$split_adjust <- pick(c('all', 'level'))
  }
  for (a in names(MORE[[fn]])) {
    v <- MORE[[fn]][[a]]
    if (!yes(v[[1L]])) next
    v <- v[-1L][[sample.int(length(v) - 1L, 1L)]]
    if (inherits(v, 'formula')) environment(v) <- globalenv()
    args[[a]] <- if (identical(v, 'given')) round(exp(rnorm(n)), 3) else v
  }
  args
}

# Of 60 of each function's calls, how many give a result.
CALLS  <- as.integer(Sys.getenv('MIECO_NATIVE_CALLS', '400'))
result <- c()
for (fn in names(MORE)) {
  for (batch in seq_len(CALLS %/% 50L)) {
    cases <- lapply(stats::setNames(nm = 1:50), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    if (batch == 1L) {
      got <- vapply(cases, function (case) is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error), NA)
      result[[fn]] <- mean(got)
    }
  }
}
print(round(unlist(result), 2))
# Most give a result, and some an error.
expect_true(mean(unlist(result)) > 0.5 && mean(unlist(result)) < 1, info = paste(names(result), round(unlist(result), 2), collapse = ' '))
