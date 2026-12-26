# (Validation tier. The build tier's tests/full/build/test-native_dist_tests.r has
# every argument, error and awkward input.)

# The tests of distances by name in the C core against the R functions, over
# random distances, metadata and arguments: 6,000 calls. Each must give the same
# object to the last bit, seeded permutations and all, or the same error, and the
# same warnings and messages.
set.seed(20261225)
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
coin <- function (p = 0.5) stats::runif(1) < p
utf8 <- isTRUE(l10n_info()[['UTF-8']])

fns <- c('permanova', 'anosim', 'mrpp', 'permdisp', 'mantel', 'mantel_partial', 'mantel_correlogram', 'mantel_regression', 'bioenv',
         'distance_decay', 'mirkat', 'dist_test')

random_call <- function (fn = pick(fns)) {

  n   <- pick(c(3:9, 10:24, 12, 16, 20, 30))
  ids <- pick(list(NULL, sprintf('s%02d', seq_len(n)), as.character(n:1), if (utf8) paste0('\u00e9', seq_len(n)) else paste0('x', seq_len(n))))[[1L]]

  # Distances: of any kind, with ties, some of 0.
  some <- function () {
    k <- pick(1:3)
    x <- switch(pick(1:4), matrix(stats::rnorm(n * k), n), matrix(stats::rpois(n * k, 2), n), matrix(stats::runif(n * k), n), matrix(sample(0:1, n * k, TRUE), n))
    rownames(x) <- ids
    d <- stats::dist(x, method = pick(c('euclidean', 'manhattan', 'maximum')))
    if (coin(0.6) && max(d) > 0) d <- d / max(d) * pick(c(1, 0.9))
    if (coin(0.05)) d[] <- 0.5
    d
  }
  form <- function (d) switch(pick(1:6), d, d, as.matrix(d), { m <- as.matrix(d); o <- sample.int(n); m[o, o] }, as.data.frame(as.matrix(d)), unclass(as.matrix(d)))

  # Metadata of every type, with a missing value now and then.
  group <- function (k = pick(c(1:4, 2:3))) {
    g <- if (coin(0.7)) rep_len(sample.int(k), n) else sample.int(k, n, replace = TRUE)
    g <- switch(pick(1:7), g, g / 3, letters[g], factor(letters[g], levels = letters[5:1]), g > 1, factor(letters[g], levels = sample(letters[1:k]), ordered = TRUE),
                addNA(factor(replace(letters[g], g == 1L, NA))))
    if (coin(0.08)) g[sample.int(n, 1L)] <- if (is.factor(g) && anyNA(levels(g))) 'b' else NA
    g
  }
  number <- function () {
    v <- switch(pick(1:4), stats::rnorm(n), sample.int(5L, n, replace = TRUE), round(stats::rexp(n), 1), stats::runif(n, 1, 1000))
    if (coin(0.06)) v[sample.int(n, 1L)] <- NA
    v
  }
  data <- data.frame(g = group(), h = group(2L), v = number(), w = number(), lat = stats::runif(n), lon = stats::runif(n), b = group(pick(1:3)), z = group(2L),
                     stringsAsFactors = FALSE)
  data[['Body Site']] <- group(2L)
  data$plot <- rep_len(rep(seq_len(ceiling(n / 2)), each = pick(2:3)), n)
  data$p2   <- data$plot %% 2 == 0
  if (coin(0.03)) data$same <- 'all'
  if (!is.null(ids) && coin(0.8)) {
    rownames(data) <- ids
    if (coin()) data <- data[sample.int(n), , drop = FALSE]
  }
  named <- function (nm) if (coin(0.8)) nm else data[[nm]]
  terms <- function (few = FALSE) stats::as.formula(paste('~', paste(sample(c('g', 'h', 'v', 'w', 'log(lat)', '`Body Site`', if (!few) c('g:v', 'I(v^2)', 'Condition(w)', 'Condition(b)')),
                                                                            pick(1:3)), collapse = ' + ')))

  tests <- fn == 'dist_test'
  id    <- if (tests) pick(c('permanova', 'anosim', 'mrpp', 'permdisp', 'mantel', 'mantel_partial', 'mirkat')) else fn
  args  <- list(fn, dm = form(some()))
  if (tests) args$test <- id
  if (coin(0.92)) args$data <- if (coin(0.05)) as.matrix(data) else data
  y <- function () switch(pick(1:6), named('v'), 'w', some(), as.matrix(some()), 'lat', data$lat)

  if (id %in% c('anosim', 'mrpp', 'permdisp')) args$groups <- named(pick(c('g', 'h', 'g', 'v')))
  else if (id == 'permanova') {
    if (coin(0.4)) args$groups <- named(pick(c('g', 'h', 'v', 'Body Site')))
    else if (coin(0.9)) args$formula <- if (coin(0.8)) terms() else paste(deparse(terms()), collapse = '')
    if (coin(0.5) && !(tests && coin(0.9))) args$by <- pick(c('terms', 'margin', 'onedf', 'overall', 'term'))
  }
  else if (id == 'mirkat') {
    args$groups <- named(pick(c('h', 'v', 'w', 'g', 'z')))
    if (coin(0.4)) args$formula <- terms()
    if (coin(0.4)) args$dm <- list(some(), form(some()), some())[seq_len(pick(1:3))]
    if (is.list(args$dm) && !is.data.frame(args$dm) && coin()) names(args$dm) <- pick(c('a', 'b', 'a', ''), length(args$dm))
    if (coin(0.7)) args$p_method <- pick(c('davies', 'liu', 'moment', 'permutation'))
    if (coin(0.3)) args$omnibus <- 'cauchy'
  }
  else if (id %in% c('mantel', 'mantel_partial', 'mantel_correlogram')) {
    args[[if (tests) 'groups' else 'y']] <- if (id == 'mantel_correlogram' && coin(0.4)) pick(list(c('lat', 'lon'), data[c('lat', 'v')], as.matrix(data[c('lat', 'lon')])))[[1L]] else y()
    if (id == 'mantel_partial') args$given <- y()
    if (coin(0.6)) args$method <- pick(c('pearson', 'spearman', 'kendall', 'spear'))
    if (coin(0.3)) args$alternative <- pick(c('greater', 'less', 'two.sided'))
    if (id == 'mantel_correlogram') {
      if (coin(0.4)) args$n_classes <- pick(1:6) else if (coin(0.2)) args$breaks <- c(0, 0.3, 0.6, 1)
      if (coin(0.3)) args$cutoff <- FALSE
      if (coin(0.4)) args$progressive <- FALSE
      if (coin(0.5)) args$p_adjust <- pick(c(stats::p.adjust.methods, 'sidak'))
    }
  }
  else if (id == 'mantel_regression') {
    if (coin(0.7)) args$formula <- terms(TRUE)
    for (k in seq_len(pick(0:2))) args[[paste0('t', k)]] <- switch(pick(1:5), y(), named('g'), data[c('lat', 'lon')], some(), 'h')
    if (coin(0.4)) args$method <- 'spearman'
    if (coin(0.4)) { args$backward <- TRUE; args$alpha <- pick(c(0.05, 0.3, 0.8)) }
  }
  else if (id == 'bioenv') {
    if (coin(0.5)) args$formula <- if (coin(0.8)) stats::as.formula(paste('~', paste(sample(c('v', 'w', 'lat', 'sqrt(lon)', 'g'), pick(1:4), prob = c(5, 5, 5, 5, 1)), collapse = ' + '))) else terms(TRUE)
    if (coin(0.6)) args$method <- pick(c('pearson', 'spearman', 'kendall'))
    if (coin(0.6)) args$metric <- pick(c('euclidean', 'mahalanobis', 'manhattan', 'gower'))
    if (coin(0.3)) args$given <- y()
    if (coin(0.3)) args$max_vars <- pick(1:3)
  }
  else if (id == 'distance_decay') {
    args$space <- if (coin(0.6)) c('lat', 'lon') else y()
    if (coin(0.6)) args$groups <- named(pick(c('g', 'h')))
    if (coin(0.6)) args$model <- pick(c('linear', 'exponential', 'power'))
    if (!is.null(args$model) && args$model != 'linear' && coin(0.8)) args$fit <- 'glm'
    if ((is.null(args$model) || args$model == 'linear') && coin(0.3)) args$log_space <- TRUE
    if (coin(0.2)) args$similarity <- FALSE
    if (coin(0.2)) args$compare <- FALSE
    if (coin(0.3)) args$p_adjust <- pick(stats::p.adjust.methods)
    args$n_draws <- pick(c(10, 25))
  }

  if (id %in% c('permanova', 'anosim', 'mrpp', 'permdisp')) {
    if (coin(0.4)) args$pairwise <- TRUE
    if (isTRUE(args$pairwise) && coin(0.5)) args$p_adjust <- pick(stats::p.adjust.methods)
    if (id == 'mrpp' && coin(0.4)) args$weights <- pick(list(1, 2, 3, 'n-1', 'n(n-1)/2', 'n (n-1)'))[[1L]]
    if (id == 'permdisp' && coin(0.5)) args$type <- pick(c('centroid', 'median'))
    if (id == 'permdisp' && coin(0.3)) args$bias_adjust <- TRUE
  }
  if (tests && id %in% c('permanova', 'mirkat', 'mantel') && coin(0.3)) args$given <- pick(c('w', 'b', 'h'), pick(1:2))
  if (id != 'bioenv') {
    args$permutations <- pick(c(0, 1, 9, 19, 19, 29))
    if (coin(0.05)) args$permutations <- t(vapply(1:7, function (i) sample.int(n), integer(n)))
    if (coin(0.25)) args$strata <- named(pick(c('b', 'z')))
    else if (id == 'permanova' && coin(0.12)) {
      args$plots <- named('plot')
      if (coin(0.7)) { args$formula <- NULL; args$groups <- 'p2' }
    }
    if (coin(0.7)) args$seed <- sample.int(1e6, 1L)
  }
  if (coin(0.2) && !id %in% c('mantel_regression', 'bioenv')) {
    args$split <- named(pick(c('z', 'b', 'h')))
    if (!tests && coin(0.3)) args$split_adjust <- pick(c('all', 'level'))
  }
  if (coin(0.1)) args$cpus <- 2L
  args
}

kinds <- matrix(0L, 2L, length(fns), dimnames = list(c('result', 'error'), fns))
for (batch in seq_len(as.integer(Sys.getenv('MIECO_BATCHES', '60')))) {
  cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call())
  expect_identical(native_differ(cases), character(0), info = batch)
  for (case in cases[1:25]) {
    o <- call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))
    k <- if (is.null(o$error)) 'result' else 'error'
    kinds[k, case[[1L]]] <- kinds[k, case[[1L]]] + 1L
  }
}
# (Of a quarter of them.) At least half give a result.
if (Sys.getenv('MIECO_BATCHES') != '') print(kinds)
expect_true(sum(kinds['result', ]) > sum(kinds['error', ]) && all(kinds['result', ] > 0L), info = paste(kinds, collapse = ' '))


# Many samples and permutations, and any number of threads.
n    <- 60L
x    <- matrix(stats::rpois(n * 20L, 4), n, dimnames = list(sprintf('s%02d', 1:n), NULL))
d    <- bray(x)
meta <- data.frame(row.names = rownames(x), g = rep(letters[1:4], n / 4), h = rep(c('u', 'v'), n / 2), b = rep(1:3, each = n / 3), v = stats::rnorm(n), lat = stats::runif(n), lon = stats::runif(n))
for (args in list(
  list('permanova', groups = 'g', pairwise = TRUE), list('permanova', formula = ~ g * v, by = 'margin'), list('anosim', groups = 'g', pairwise = TRUE),
  list('mrpp', groups = 'g', pairwise = TRUE, strata = 'b'), list('permdisp', groups = 'g', pairwise = TRUE, type = 'median'), list('mantel', y = 'v', method = 'kendall'),
  list('mantel_correlogram', y = c('lat', 'lon')), list('mantel_regression', formula = ~ v + g + lat, backward = TRUE), list('mirkat', groups = 'h', p_method = 'permutation'),
  list('bioenv'), list('distance_decay', space = c('lat', 'lon'), groups = 'h') ))
  for (cpus in 1:2) expect_true(native_agrees(args[[1L]], c(args[-1L], list(dm = d, data = meta, cpus = cpus))), info = paste(args[[1L]], cpus))
