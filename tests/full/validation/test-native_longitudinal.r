# (Validation tier. The build tier's tests/full/build/test-native_longitudinal.r has
# every argument, error and awkward input.)

# Samples of subjects over time, and dysbiosis scores, by name in the C core against
# the R functions, over random designs and arguments: 4,000 calls. Each must give the
# same object to the last bit, or the same error, and the same warnings and messages.
source('../native_forms.r', local = TRUE)
set.seed(20261229)
may <- function (p = 0.3) runif(1) < p
one <- function (...) pick(list(...))[[1L]]

random_call <- function () {
  subjects <- pick(2:8); states <- pick(2:5)
  n <- subjects * states
  X <- native_random(n = n, D = pick(1:6), faults = 0.02)
  if (is.null(rownames(X)) || anyDuplicated(rownames(X))) rownames(X) <- NULL
  gaps <- function (v, p = 0.1) { if (may(p)) v[sample.int(n, pick(1:2))] <- NA; v }
  day  <- rep(sort(sample(0:30, states)), subjects)
  id   <- rep(sample(letters, subjects), each = states)
  if (may(0.15)) id  <- rep(sample(c(10, 9, 1.5, 100, 2, 3, 4, 5), subjects), each = states)
  if (may(0.15)) id  <- factor(id, levels = sample(unique(id)))
  if (may(0.15)) day <- sample(day)            # Replicates, and states that are not there.
  if (may(0.1))  day <- day / 3
  data <- data.frame(id = gaps(id, 0.05), day = gaps(day, 0.05), v = gaps(round(rnorm(n), 2)), arm = gaps(rep_len(rep(c('x', 'y'), each = states), n)), w = rep_len(c('b', 'a', 'c'), n), stringsAsFactors = FALSE)
  if (!is.null(rownames(X)) && may(0.7)) { rownames(data) <- rownames(X); if (may()) data <- data[sample.int(n), , drop = FALSE] }
  o   <- sample.int(n)
  own <- function (nm) { v <- data[[nm]]; if (!is.null(rownames(X)) && !identical(rownames(data), as.character(seq_len(n))) && may(0.5)) stats::setNames(v, rownames(data)) else v }
  fn  <- pick(c('first_differences', 'first_differences', 'first_distances', 'volatility', 'volatility', 'nmit', 'dysbiosis_score'))
  by  <- may(0.7)
  col <- function (nm) if (by) nm else own(nm)
  a   <- list(fn)
  if (fn %in% c('first_differences', 'volatility')) a$x <- if (by && may(0.4)) 'v' else if (fn == 'volatility' || may(0.4)) { if (is.null(rownames(X))) X[, 1L] else X[sample.int(n), 1L] } else native_formed(X)
  if (fn == 'nmit') a$counts <- native_formed(X)
  if (fn %in% c('first_distances', 'dysbiosis_score')) {
    a$dm <- if (may(0.2)) stats::dist(X) else suppressWarnings(bray(X + 1))
    if (may(0.15)) a$dm <- as.matrix(a$dm)
  }
  if (by) a$data <- data
  if (fn == 'dysbiosis_score') {
    a$groups  <- col(pick(c('w', 'arm')))
    a$control <- pick(c('x', 'a', 'b'), prob = c(3, 3, 1))
    if (may(0.4)) a$subjects <- col('id')
    if (may()) a$quantile <- pick(c(0, 0.5, 1))
    if (may()) a$average  <- 'mean'
  }
  else {
    a$subjects <- col('id')
    if (fn != 'nmit') a$states <- col('day')
  }
  if (fn %in% c('first_differences', 'first_distances')) {
    if (may()) a$baseline   <- if (may(0.9)) pick(day) else 99
    if (may(0.6)) a$replicates <- pick(c('drop', 'random'))
    if (may()) a$seed       <- pick(1:9)
  }
  if (fn == 'first_differences' && !is.null(dim(a$x)) && may(0.6)) a$norm <- pick(c('percent', 'clr', 'log', 'tmm'))
  if (fn == 'volatility') {
    a$n_bootstraps <- pick(c(1, 5, 30))
    if (may(0.5)) a$groups     <- col(pick(c('arm', 'w')))
    if (may())    a$conf_level <- pick(c(0.5, 0.99))
    if (may(0.2)) a['subjects'] <- list(NULL)
  }
  if (fn == 'nmit') {
    if (may(0.5)) a$method      <- pick(c('pearson', 'spearman', 'kendall'))
    if (may())    a$matrix_norm <- 'nuclear'
    if (may())    a$norm        <- pick(c('none', 'clr', 'hellinger'))
    if (may(0.2)) a$clust       <- 'average'
  }
  else if (may(0.25)) a$split <- col('arm')
  a
}
native_sweep(random_call, 4000)
