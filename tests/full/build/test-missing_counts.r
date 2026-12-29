# A table with both NA and NaN: the NA wins. What is computed from a sample with
# an NA is NA, from one with a NaN and no NA it is NaN, and no metric gives a number
# for either. Which of the two an addition of them gives is the processor's and the
# compiler's choice (plans/perturbation.md, "NA against NaN"), so each comes first
# in one sample here.

x <- matrix(c(
  5, 1, NA,  2,   # NA
  3, 3, 1,   1,
  4, NaN, 1, 2,   # NaN
  NA, 1, NaN, 6,  # NA, then NaN
  NaN, 2, 3, NA,  # NaN, then NA
  1, 2, 3,   4 ), ncol = 4L, byrow = TRUE, dimnames = list(LETTERS[1:6], letters[1:4]))
want <- c(A = NA, B = 0, C = NaN, D = NA, E = NA, F = 0)
tree <- read_tree('((a:1,b:2):1,(c:1,d:3):2);')
told <- function (v) { v <- as.vector(v); ifelse(is.nan(v), 'NaN', ifelse(is.na(v), 'NA', 'number')) }
call <- function (fn, ...) {
  args <- list(...)
  if ('tree' %in% names(formals(fn))) args$tree <- tree
  tryCatch(suppressWarnings(do.call(fn, args, quote = TRUE)), error = function (e) if (grepl('whole numbers|must not contain|non-finite', conditionMessage(e))) NULL else stop(e))
}


# Alpha diversity. (Those that count reads one by one take whole numbers only.)
n <- 0L
for (id in list_metrics('alpha', val = 'id')) {
  a <- call(get(id), x)
  if (is.null(a)) next
  n <- n + 1L
  expect_identical(told(a), unname(told(want)), info = id)
}
expect_true(n >= 15L)
for (q in c(0, 0.5, 1, 2, Inf)) for (fn in c('hill', 'renyi', 'tsallis', 'hill_phylo'))
  expect_identical(told(call(get(fn), x, q = q)), unname(told(want)), info = paste(fn, q))


# Beta diversity: the pair has what the worse of its samples has.
pair <- utils::combn(6L, 2L)
rank <- c('number' = 0, 'NaN' = 1, 'NA' = 2)
each <- unname(rank[told(want)])
both <- names(rank)[1L + pmax(each[pair[1L, ]], each[pair[2L, ]])]
n    <- 0L
for (id in setdiff(list_metrics('beta', val = 'id'), c('chisq_distance', 'mahalanobis_distance'))) {
  d <- call(get(id), x)
  if (is.null(d)) next
  n <- n + 1L
  expect_identical(told(d), both, info = id)
}
expect_true(n >= 40L)
# (In the opposite order of the samples, and of the features.)
for (id in c('bray', 'cao', 'gower', 'jensen', 'lorentzian', 'weighted_unifrac')) {
  there <- as.matrix(call(get(id), x))
  back  <- as.matrix(call(get(id), x[6:1, 4:1]))[LETTERS[1:6], LETTERS[1:6]]
  expect_identical(told(back), told(there), info = id)
}

# Every norm that takes missing values; of those that take something from all the samples at once, every
# distance depends on the NA.
for (norm in c('percent', 'chord', 'hellinger', 'binary', 'rclr'))
  expect_identical(told(call(euclidean, x, norm = norm)), both, info = norm)
expect_identical(unique(told(chisq_distance(x))), 'NA')

# Only the pairs asked for: the others are NA, whatever they would be.
some <- which(both == 'NaN')
expect_identical(told(call(bray, x, pairs = some)), ifelse(seq_along(both) %in% some, 'NaN', 'NA'))

# A sample with a missing value does not change the distances of the others.
full <- x[c(2, 6), ]
expect_equal(as.vector(euclidean(full)), as.matrix(call(euclidean, x))['B', 'F'])
for (o in list(1:6, 6:1)) expect_true(is.finite(as.matrix(call(gower, x[o, ]))['B', 'F']))


# The partition of beta diversity.
p <- suppressWarnings(beta_partition(x))
for (part in p[vapply(p, inherits, NA, 'dist')]) expect_identical(told(part), both)


# Sums of features, and of numbers.
g <- count_rollup(x, c('u', 'u', 'v', 'v'))
expect_identical(told(g['D', ]), c('NA', 'NaN'))
expect_identical(told(count_rollup(x, rep('u', 4L))), unname(told(want)))
