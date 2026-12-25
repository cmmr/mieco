# The core's beta diversity metrics by name against the R functions, over
# many tables and arguments (tests/full/build/test-native_beta.r has the
# plain cases; native_agrees() and native_differ() are in helper.r).

fns   <- intersect(native_functions(), METRICS$id[METRICS$div == 'beta'])
takes <- function (arg) fns[vapply(fns, function (fn) arg %in% names(formals(fn)), NA)]
treed <- takes('tree')

set.seed(20261225)
draw <- function (n, p, rate, whole = TRUE) {
  m <- matrix(stats::rpois(n * p, rate), n, p, dimnames = list(paste0('S', seq_len(n)), paste0('F', seq_len(p))))
  if (whole) m else m * stats::runif(n * p)
}
base <- list(
  large      = draw(60, 40, 0.6),
  parts      = draw(30, 25, 0.8, whole = FALSE),
  deep       = draw(20, 12, 1e5),
  one_feat   = draw(12, 1, 1),
  two        = draw(2, 9, 2),
  one        = draw(1, 9, 2),
  zeros      = draw(4, 5, 0),
  gaps       = { m <- draw(15, 12, 2); m[c(1, 8), ] <- 0; m[, c(1, 12)] <- 0; m },
  full       = draw(16, 9, 4) + 1,
  same       = { m <- draw(5, 6, 3) + 1; m[c(1:5, 1:5, 2), ] },
  nearly     = { m <- draw(9, 6, 3, whole = FALSE) + 0.1; rbind(m, m * (1 + 1e-15), m * 3) },
  shares     = { m <- draw(11, 8, 3) + 1; m / rowSums(m) },
  missing    = { m <- draw(9, 8, 2); m[c(3, 20, 40)] <- NA; m },
  nan_inf    = { m <- draw(9, 8, 2); m[3] <- NaN; m[30] <- Inf; m },
  negative   = { m <- draw(9, 8, 2); m[c(5, 6)] <- -2; m },
  turned     = -draw(9, 8, 2, whole = FALSE),
  tiny       = draw(5, 6, 3) * 1e-300,
  small      = draw(5, 6, 3, whole = FALSE) * 1e-7,
  big        = draw(5, 6, 3) * 1e14 )

forms <- function (m) {
  out <- list(double = m, bare = unname(m))
  if (isTRUE(all(m == round(m) & abs(m) < 1e9))) out$integer <- `storage.mode<-`(m, 'integer')
  if (requireNamespace('Matrix', quietly = TRUE)) {
    out$dgC <- methods::as(Matrix::Matrix(m, sparse = TRUE, doDiag = FALSE), 'CsparseMatrix')
    out$dgT <- methods::as(out$dgC, 'TsparseMatrix')
    if (length(out$dgT@x)) {
      k <- sample.int(length(out$dgT@x), min(20L, length(out$dgT@x)))
      dup <- out$dgT
      dup@i <- c(dup@i, dup@i[k]); dup@j <- c(dup@j, dup@j[k]); dup@x <- c(dup@x, -dup@x[k])
      out$repeats <- dup
    }
  }
  if (requireNamespace('slam', quietly = TRUE)) out$slam <- slam::as.simple_triplet_matrix(m)
  out
}
random_tree <- function (tips) {
  nodes <- paste0("'", tips, "'")
  while (length(nodes) > 2L) {
    k     <- sample.int(length(nodes), 2L)
    nodes <- c(nodes[-k], paste0('(', paste0(nodes[k], ':', round(stats::runif(2), 3), collapse = ','), ')'))
  }
  read_tree(paste0('(', paste0(nodes, ':0.3', collapse = ','), ');'))
}

# Every function, table and `norm`, with a pseudocount and without.
for (b in names(base)) {
  tabs <- forms(base[[b]])
  tips <- colnames(base[[b]])
  phy  <- random_tree(c(tips, paste0('x', 1:4))[sample.int(length(tips) + 4L)])
  for (fn in fns) {
    has  <- names(formals(fn))
    args <- if ('norm' %in% has) c(
      lapply(NORMS$id, function (n) list(norm = n)),
      if ('pseudocount' %in% has) lapply(c('clr', 'log'), function (n) list(norm = n, pseudocount = 0.3)) )
    else if ('alpha' %in% has) lapply(c(0, 0.5, 1), function (a) list(tree = phy, alpha = a))
    else list(if ('tree' %in% has) list(tree = phy))
    cases <- list()
    for (t in names(tabs)) for (a in seq_along(args)) {
      # (R's range() warns of a sparse table without values: the build tier's
      # test has that.)
      if (b == 'zeros' && t %in% c('dgC', 'dgT', 'slam') && (fn %in% c('aitchison', 'philr_distance') || any(c('clr', 'log') %in% args[[a]]$norm))) next
      if (t == 'bare' && fn %in% treed) next
      cases[[paste(t, a)]] <- c(list(fn, counts = tabs[[t]]), args[[a]])
    }
    if (!fn %in% treed) cases$margin <- list(fn, counts = base[[b]], margin = 2L)
    expect_identical(native_differ(cases), character(0), info = paste(b, fn))
  }
}

# Counts beyond 2^53, where whole numbers are asked for: the same values. The
# R function warns too, once for each, of its `%%` (test-native_call.r).
huge <- draw(5, 6, 3) * 1e300
for (fn in c('morisita', 'chao_jaccard')) {
  r <- call_outcome(do.call(fn, list(huge)))
  n <- call_outcome(native_call(fn, counts = huge))
  r$warnings <- Filter(function (w) !grepl('modulus', w[[2L]]), r$warnings)
  expect_identical(n, r, info = fn)
}

# Every clustering of every table. (R's error for infinite distances names
# every sample in `samples`, the core's the first.)
clust_agrees <- function (case) {
  r <- call_outcome(do.call(case[[1L]], case[-1L]))
  n <- call_outcome(do.call('native_call', case))
  if (!is.null(r$error) && grepl('^The samples can.t be clustered', r$message)) r['samples'] <- list(r$samples[[1L]])
  identical(r, n, attrib.as.set = FALSE)
}
for (b in names(base)) {
  phy <- random_tree(colnames(base[[b]]))
  for (fn in fns) {
    tr    <- if (fn %in% treed) list(tree = phy)
    cases <- lapply(stats::setNames(nm = setdiff(DIST_CLUST, 'none')), function (cl) c(list(fn, counts = base[[b]], clust = cl), tr))
    if (!fn %in% treed) cases$bare <- list(fn, counts = unname(base[[b]]), clust = 'average')
    ok <- vapply(cases, clust_agrees, NA)
    expect_identical(names(cases)[!ok], character(0), info = paste('clust', b, fn))
  }
}

# Pairs of samples at random, and the powers.
for (fn in fns) {
  tr    <- if (fn %in% treed) list(tree = random_tree(colnames(base$large)))
  cases <- lapply(1:5, function (i) c(list(fn, counts = base$large, pairs = sample.int(1770L, 40L * i)), tr))
  cases <- c(cases, list(c(list(fn, counts = base$large, pairs = stats::runif(1770) < 0.1), tr)))
  names(cases) <- 1:6
  expect_identical(native_differ(cases), character(0), info = fn)
}
powers <- c(1e-3, 0.5, 1, 1.5, 2, 3, 7.7, 100, Inf)
expect_identical(
  native_differ(lapply(stats::setNames(powers, powers), function (p) list('minkowski', counts = base$parts, power = p))),
  character(0) )

# Any number of threads.
all_tips <- random_tree(colnames(base$large))
for (fn in fns) {
  res <- lapply(c(1L, 2L, 3L, 4L, 7L), function (cpus)
    suppressMessages(suppressWarnings(do.call(native_call, c(list(fn, counts = base$large + (fn == 'bhattacharyya'), cpus = cpus), if (fn %in% treed) list(tree = all_tips))))) )
  expect_true(all(vapply(res[-1L], identical, NA, res[[1L]])), info = fn)
}

# The pseudocount that "auto" chooses, from numbers of any size.
least <- c(10^stats::runif(300, -300, 300), round(10^stats::runif(300, -3, 5), 2), (1:200) / 10)
least <- least[least > 0]
# The same as R's function chooses, which rounds with the core's signif()
# too (auto_pseudocount()); and that is R's own signif() for the sizes that
# abundances have, where the two agree to the bit.
chosen <- function (call) vapply(least, function (v)
  call_outcome(call('aitchison', counts = rbind(c(0, v), c(2 * v, 3 * v))))$messages[[1L]][[2L]]$value, 0)
native <- chosen(native_call)
expect_identical(native, chosen(function (fn, ...) do.call(fn, list(...))))
usual <- least / 2 >= 1e-15 & least / 2 <= 1e15
expect_identical(native[usual], signif(least[usual] / 2, 2))

# Every argument of every function, given what few take.
bad <- list(
  NULL, NA, NaN, NA_integer_, -1, 0, 1.5, 3L, 3, c(1, 2), integer(0), 'a', TRUE, FALSE, list(1), factor(1),
  as.Date('2020-01-01'), as.POSIXct('2020-01-01'), as.difftime(1, units = 'mins'), sum, matrix(1), c(a = 1), c(a = TRUE),
  Inf, -Inf, structure(2, class = 'mine'), strrep('a', 300), 1:9, 'percent', 'PER', 'r', '', 'rle_', 'c', NA_character_,
  factor('clr'), list('perc'), c(a = 'bin'), c('none', 'percent'), NORMS$id, 'auto', c(a = 'auto'), '0.5', ' 1e-1 ', list('0.25'),
  list(0.5, 1), 'none', 'ward', list(NA), list(1, NA), rep(TRUE, 6), c(TRUE, FALSE, TRUE, FALSE, NA, TRUE), 1:7, c(1, 1, 2), 0.9999,
  -1e-20, function (i, j) i == 1, function (i, j) j, function (i, j) stop('no way'), function (i, j) NULL, function (i) 1,
  matrix(1:4, 2), as.Date(1:3, origin = '1970-01-01'), c(Inf, 1.5) )
names(bad) <- seq_along(bad)
for (fn in fns)
  for (a in setdiff(names(formals(fn)), 'counts'))
    for (norm in if (a == 'pseudocount' && 'norm' %in% names(formals(fn))) c('none', 'log') else NA) {
      also  <- c(if (fn %in% treed && a != 'tree') list(tree = tree), if (!is.na(norm)) list(norm = norm))
      cases <- lapply(bad, function (v) c(list(fn, counts = counts), also, stats::setNames(list(v), a)))
      expect_identical(native_differ(cases), character(0), info = paste(fn, a, norm))
    }

# What is no table, or a poor one, with other arguments wrong too.
odd <- list(
  NULL, sum, 'a', list(), numeric(0), matrix('a', 2, 2), counts[0L, ], counts[, 0L], globalenv(), y ~ x, data.frame(a = factor(1:3)),
  matrix(list(1, 2, 0, 4), 2), diag(5), counts[1:2, ] )
names(odd) <- seq_along(odd)
for (fn in fns)
  for (more in list(list(), list(margin = 2L), list(margin = 3), list(cpus = 0, clust = 1, pairs = 'a'), if (fn %in% takes('norm')) list(norm = 'clr', pairs = 9))) {
    cases <- lapply(odd, function (x) c(list(fn), list(counts = x), if (fn %in% treed) list(tree = tree), more))
    expect_identical(native_differ(cases), character(0), info = paste(c(fn, names(more)), collapse = ' '))
  }
