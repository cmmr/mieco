# The core's functions by name against the R functions, over many tables and
# arguments: the alpha diversity metrics (tests/full/build/test-native_call.r
# has the plain cases, test-native_beta.r the distances; native_differ() is
# in helper.r).

fns   <- intersect(native_functions(), METRICS$id[METRICS$div == 'alpha'])
treed <- fns[vapply(fns, function (fn) 'tree' %in% names(formals(fn)), NA)]
plain <- setdiff(fns, treed)

# Tables: large and small, of whole numbers and not, with empty samples and
# features, one sample, one feature, missing and negative values.
set.seed(20261224)
draw <- function (n, p, rate, whole = TRUE, names = TRUE) {
  m <- matrix(stats::rpois(n * p, rate), n, p)
  if (!whole) m <- m * stats::runif(n * p)
  if (names) dimnames(m) <- list(paste0('S', seq_len(n)), paste0('F', seq_len(p)))
  m
}
base <- list(
  large      = draw(300, 200, 0.3),
  parts      = draw(150, 80, 0.5, whole = FALSE),
  deep       = draw(20, 30, 1e5),
  bare       = draw(120, 10, 2, names = FALSE),
  one_sample = draw(1, 40, 2),
  one_feat   = draw(40, 1, 1),
  one_cell   = matrix(7, 1, 1),
  zeros      = matrix(0, 3, 4),
  gaps       = { m <- draw(110, 12, 3); m[c(1, 50, 110), ] <- 0; m[, c(1, 12)] <- 0; m },
  singletons = diag(6),
  shares     = { m <- draw(110, 12, 3) + 1; m / rowSums(m) },
  nearly     = { m <- draw(5, 6, 3) + 1; m / rowSums(m) * (1 + 1e-9) },
  missing    = { m <- draw(9, 8, 2); m[c(3, 20, 40)] <- NA; m },
  nan_inf    = { m <- draw(9, 8, 2); m[3] <- NaN; m[30] <- Inf; m },
  negative   = { m <- draw(9, 8, 2); m[c(5, 6)] <- -2; m },
  tiny       = draw(5, 6, 3) * 1e-300,
  big        = draw(5, 6, 3) * 1e14 )

forms <- function (m) {
  out <- list(double = m, turned = t(m))
  if (isTRUE(all(m == round(m) & abs(m) < 1e9))) out$integer <- `storage.mode<-`(m, 'integer')
  if (requireNamespace('Matrix', quietly = TRUE)) {
    at  <- which(m != 0 | is.na(m), arr.ind = TRUE)
    at  <- at[sample.int(nrow(at)), , drop = FALSE]
    dn  <- if (is.null(dimnames(m))) list(NULL, NULL) else dimnames(m)
    # (as() keeps no order, so the triplets are made by hand, shuffled.)
    dgT <- methods::as(Matrix::Matrix(matrix(c(1, 0), 1, 2), sparse = TRUE), 'TsparseMatrix')
    dgT@i <- as.integer(at[, 1L] - 1L); dgT@j <- as.integer(at[, 2L] - 1L); dgT@x <- as.double(m[at])
    dgT@Dim <- dim(m); dgT@Dimnames <- dn
    out$dgT <- dgT
    out$dgC <- methods::as(dgT, 'CsparseMatrix')
    if (nrow(at)) {
      k   <- sample.int(nrow(at), min(30L, nrow(at)))
      dup <- dgT
      dup@i <- c(dup@i, dup@i[k]); dup@j <- c(dup@j, dup@j[k]); dup@x <- c(dup@x, -dup@x[k])
      out$repeats <- dup
      zero <- out$dgC; zero@x[1L] <- 0
      out$stored_zero <- zero
    }
  }
  if (requireNamespace('slam', quietly = TRUE)) out$slam <- slam::as.simple_triplet_matrix(m)
  out
}

args_of <- function (fn) {
  has <- function (a) a %in% names(formals(fn))
  c(list(list()),
    if (has('q'))              lapply(c(0, 0.5, 1, 1 + 1e-9, 2, 3.7, 40, Inf), function (q) list(q = q)),
    if (has('cutoff'))         lapply(c(1, 2, 25), function (x) list(cutoff = x)),
    if (has('digits'))         lapply(c(0, 1, 6), function (x) list(digits = x)),
    if (has('bias_corrected')) list(list(bias_corrected = FALSE)) )
}

for (b in names(base)) {
  tabs <- forms(base[[b]])
  # (ace()'s kernel has no room for a count of 2^31 or more.)
  for (fn in setdiff(plain, if (b == 'big') 'ace')) {
    cases <- list()
    for (t in names(tabs)) {
      margin <- if (t == 'turned') 2L else 1L
      for (a in args_of(fn))
        cases[[paste(c(t, unlist(a)), collapse = ' ')]] <- c(list(fn, counts = tabs[[t]], margin = margin), a)
      # The other way around, one sample per feature.
      cases[[paste(t, 'swapped')]] <- list(fn, counts = tabs[[t]], margin = 3L - margin)
    }
    expect_identical(native_differ(cases), character(0), info = paste(b, fn))
  }
}

# Counts beyond 2^63: the same values. The R function warns too, once for
# each, of "loss of accuracy in modulus": its check for whole numbers is
# R's `%%`, whose warning (and from what size) is R's own, by version.
huge <- draw(5, 6, 3) * 1e300
for (fn in setdiff(plain, 'ace')) {
  r <- call_outcome(do.call(fn, list(huge)))
  n <- call_outcome(native_call(fn, counts = huge))
  expect_identical(n[setdiff(names(n), 'warnings')], r[setdiff(names(r), 'warnings')], info = fn)
  expect_identical(n$warnings, list(), info = fn)
  expect_true(all(vapply(r$warnings, function (w) grepl('modulus', w[[2L]]), NA)), info = fn)
}

# With a tree: random ones, of all the features, of more than the table's,
# and unrooted, with the table's features in another order.
random_tree <- function (tips, root = 2L) {
  nodes <- paste0("'", tips, "'")
  while (length(nodes) > root) {
    k     <- sample.int(length(nodes), 2L)
    pair  <- paste0('(', paste0(nodes[k], ':', round(stats::runif(2), 3), collapse = ','), ')')
    nodes <- c(nodes[-k], pair)
  }
  read_tree(paste0('(', paste0(nodes, ':', round(stats::runif(length(nodes)), 3), collapse = ','), ');'))
}
for (b in c('large', 'parts', 'gaps', 'missing', 'negative', 'nan_inf', 'zeros', 'one_sample')) {
  m <- base[[b]]
  if (is.null(colnames(m))) dimnames(m) <- list(NULL, paste0('F', seq_len(ncol(m))))
  phy <- list(
    same     = random_tree(sample(colnames(m))),
    more     = random_tree(sample(c(colnames(m), paste0('x', 1:15)))),
    unrooted = random_tree(colnames(m), root = 4L) )
  tabs <- forms(m)
  for (fn in treed) {
    cases <- list()
    for (t in names(tabs)) for (p in names(phy)) for (a in if (fn == 'hill_phylo') c(0, 1, 2, Inf) else if (fn == 'bwpd') c(0, 0.3, 0.5, 1) else NA) {
      own <- if (fn == 'hill_phylo') list(q = a) else if (fn == 'bwpd') list(theta = a)
      cases[[paste(t, p, a)]] <- c(list(fn, counts = tabs[[t]], tree = phy[[p]], margin = if (t == 'turned') 2L else 1L), own)
    }
    expect_identical(native_differ(cases), character(0), info = paste(b, fn))
  }
}

# Any number of threads.
all_tips <- random_tree(colnames(base$large))
for (fn in fns) {
  res <- lapply(c(1L, 2L, 3L, 4L, 7L), function (cpus)
    do.call(native_call, c(list(fn, counts = base$large, cpus = cpus), if (fn %in% treed) list(tree = all_tips))) )
  expect_true(all(vapply(res[-1L], identical, NA, res[[1L]])), info = fn)
}

# Every argument of every function, given what no function takes.
bad <- list(
  NULL, NA, NaN, NA_integer_, -1, 0, 1.5, 3L, 3, c(1, 2), integer(0), 'a', TRUE, FALSE, list(1), factor(1),
  as.Date('2020-01-01'), as.POSIXct('2020-01-01'), as.difftime(1, units = 'mins'), 1i, raw(1), sum, globalenv(),
  matrix(1), c(a = 1), c(a = TRUE), Inf, -Inf, 1e10, y ~ x, quote(x), quote(f(x)), structure(2, class = 'mine'),
  strrep('a', 300), 1:9 )
names(bad) <- seq_along(bad)
for (fn in fns)
  for (a in setdiff(names(formals(fn)), 'counts')) {
    vals  <- if (a == 'cutoff') bad[!vapply(bad, identical, NA, 1e10)] else bad
    also  <- if (fn %in% treed && a != 'tree') list(tree = tree)
    cases <- lapply(vals, function (v) c(list(fn, counts = counts), also, stats::setNames(list(v), a)))
    expect_identical(native_differ(cases), character(0), info = paste(fn, a))
  }

# Titles write the order as format() does.
q <- c(10^stats::runif(300, -20, 20), round(10^stats::runif(300, -3, 9), 2), 10^(-9:15), 99999.95, 999999.5, 9999999.5)
expect_identical(
  vapply(q, function (v) attr(native_call('hill', counts = counts, q = v), '.mieco')$title, ''),
  paste0('Hill Number (q = ', vapply(q, format, ''), ')') )
