# (Validation tier. The build tier's tests/full/build/test-native_alpha_tests.r and
# test-native_data.r have every argument, error and awkward input.)

# alpha_wilcoxon(), alpha_ttest(), alpha_kruskal() and alpha_cor() by name in the C
# core against the R functions, over random data and arguments: 4,000 calls. Each
# must give the same object to the last bit, or the same error, and the same
# warnings and messages.
set.seed(20261225)
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]

random_call <- function () {

  n <- pick(c(2:12, 15, 20, 30, 49, 60, 101, 120))
  m <- pick(1:4)
  x <- switch(pick(1:4),
    matrix(rnorm(n * m), n), matrix(rpois(n * m, 3), n), matrix(round(rexp(n * m), 1), n), matrix(rnorm(n * m, 1e6, 1e-3), n))
  if (runif(1) < 0.3) x[sample.int(length(x), ceiling(length(x) / 8))] <- pick(c(NA, NaN, Inf, -Inf))
  if (runif(1) < 0.8) rownames(x) <- pick(list(paste0('s', seq_len(n)), sample(n), paste0('\u00e9', n:1)))[[1L]]
  if (runif(1) < 0.8) colnames(x) <- pick(c('shannon', 'observed', 'a', 'b', 'c'), m)

  # A grouping of k levels, of any type.
  group <- function (k = pick(c(1:5, 2:4))) {
    g <- sample.int(k, n, replace = TRUE)
    g <- switch(pick(1:7),
      g, g / 3, letters[g], factor(letters[g], levels = letters[6:1]), g > 1, factor(letters[g], levels = sample(letters[1:k]), ordered = TRUE), as.Date('2024-02-28') + g)
    if (runif(1) < 0.2) g[sample.int(n, 1L)] <- NA
    g
  }
  data <- data.frame(g = group(), h = group(), id = sample.int(max(2L, n %/% pick(2:3)), n, replace = TRUE), s = group(pick(1:4)), z = group(3L), stringsAsFactors = FALSE)
  if (runif(1) < 0.5) data$id <- rep(seq_len(n), length.out = n, each = pick(2:3))
  if (!is.null(rownames(x)) && runif(1) < 0.7) {
    rownames(data) <- rownames(x)
    if (runif(1) < 0.5) data <- data[sample.int(n), , drop = FALSE]
  }

  fn   <- pick(c('alpha_wilcoxon', 'alpha_ttest', 'alpha_kruskal', 'alpha_cor'))
  # (Of a correlation: numbers, but for a few.)
  if (fn == 'alpha_cor') for (v in c('g', 'h')) if (runif(1) < 0.9)
    data[[v]] <- replace(switch(pick(1:3), rnorm(n), sample.int(5L, n, replace = TRUE), round(rexp(n), 1)), if (runif(1) < 0.2) sample.int(n, 1L) else 0L, NA)
  args <- list(fn, x = if (runif(1) < 0.2) as.data.frame(x) else if (runif(1) < 0.2) x[, 1L] else x)
  if (runif(1) < 0.8) args <- c(args, list(groups = pick(c('g', 'h')), data = data))
  else                args <- c(args, list(groups = data$g))
  named <- function (nm) if (!is.null(args$data) && runif(1) < 0.8) nm else data[[nm]]
  if (runif(1) < 0.75 && fn != 'alpha_cor') args$pairwise <- TRUE
  if (isTRUE(args$pairwise) && runif(1) < 0.5) args$p_adjust <- pick(stats::p.adjust.methods)
  if (runif(1) < 0.3) {
    args$split <- named('s')
    if (runif(1) < 0.3) args$split_adjust <- pick(c('all', 'level'))
  }
  if (fn == 'alpha_kruskal') {
    if (isTRUE(args$pairwise) && runif(1) < 0.5) args$posthoc <- 'kruskal'
    return (args)
  }
  if (runif(1) < 0.3) args$conf_level <- pick(c(0.5, 0.8, 0.9, 0.99))
  if (fn == 'alpha_cor') {
    if (!is.null(args$split) && runif(1) < 0.3) args$p_adjust <- pick(stats::p.adjust.methods)
    if (runif(1) < 0.6) args$method <- pick(c('pearson', 'spearman'))
    return (args)
  }
  if (is.null(args$pairwise) && runif(1) < 0.5) args$contrast <- pick(list(unique(as.character(data$g))[1:2], c('a', NA), c('b', 'a')))[[1L]]
  u <- runif(1)
  if (u < 0.3) args$subjects <- named('id')
  else if (fn == 'alpha_ttest' && u < 0.5) args$var_equal <- TRUE
  else if (fn == 'alpha_wilcoxon' && u < 0.6) {
    args$strata <- named('z')
    if (runif(1) < 0.7) args$strata_method <- pick(c('coin', 'within', 'van_elteren'))
  }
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


# Many metrics and samples, and any number of threads.
x    <- matrix(rnorm(400 * 60), 400, dimnames = list(NULL, paste0('m', 1:60)))
x[sample.int(length(x), 500)] <- NA
meta <- data.frame(g = rep(letters[1:4], 100), id = rep(1:100, each = 4), b = rep(1:8, each = 50))
for (args in list(
  list('alpha_wilcoxon', pairwise = TRUE), list('alpha_ttest', pairwise = TRUE), list('alpha_kruskal', pairwise = TRUE), list('alpha_wilcoxon', pairwise = TRUE, subjects = 'id'),
  list('alpha_ttest', pairwise = TRUE, subjects = 'id'), list('alpha_wilcoxon', pairwise = TRUE, strata = 'b', strata_method = 'van'), list('alpha_kruskal', split = 'b') ))
  for (cpus in 1:2) expect_true(native_agrees(args[[1L]], c(args[-1L], list(x = x, groups = 'g', data = meta, cpus = cpus))), info = paste(args[[1L]], cpus))
