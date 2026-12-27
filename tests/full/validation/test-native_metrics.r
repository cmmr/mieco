# What the core reads by rules of R's: distances among features that are the same but for
# rounding (isSymmetric()), and a metric by the start of its name, against R's own
# isSymmetric() and match_metric() (src/core/frame_taxa.c, metrics.c). What the functions
# give is held by the build tier's test-native_stored.r.

set.seed(20261226)
X    <- matrix(stats::rpois(8 * 6, 6), 8, 6, dimnames = list(paste0('S', 1:8), paste0('F', 1:6)))
tree <- read_tree('(((F1:1,F2:.5):1,F3:1):.5,((F4:1,F5:1):.7,F6:2):1);')

# What isSymmetric() takes for the same, near its limits.
eps  <- .Machine$double.eps
near <- lapply(1:20000, function (i) {
  n <- sample(1:8, 1L)
  x <- matrix(10^stats::runif(n * n, if (i %% 3) -17 else -15, if (i %% 3) 3 else -12), n)
  x[lower.tri(x)] <- t(x)[lower.tri(x)]
  k <- which(stats::runif(n * n) < stats::runif(1))
  x[k] <- x[k] * (1 + stats::runif(length(k), -1, 1) * eps * 10^stats::runif(1, 1.5, 3.7))
  if (i %% 10 == 0) x[sample.int(n, 1L), sample.int(n, 1L)] <- sample(c(NA, NaN, Inf, -Inf), 1L)
  x
})
r <- vapply(near, isSymmetric, NA)
n <- vapply(near, function (x) is.null(tryCatch(
  { native_call('mpd', counts = matrix(1, 1L, nrow(x)), taxa_dm = x); NULL },
  error = function (e) if (grepl('symmetric', conditionMessage(e))) e)), NA)
expect_identical(n, r)
expect_true(min(table(r)) > 5000)

# Every start of every name, id and alias of a metric.
for (div in c('alpha', 'beta')) {
  full   <- unlist(lapply(seq_len(nrow(METRICS)), function (i)
    c(METRICS$name[[i]], METRICS$id[[i]], stats::na.omit(unlist(strsplit(METRICS$alt_ids[[i]], ' '))))))
  starts <- unique(unlist(lapply(full, function (s) substring(s, 1L, seq_len(nchar(s))))))
  said   <- function (e) c(class(e), conditionMessage(e), e$arg)
  r <- lapply(starts, function (s) tryCatch(match_metric(s, div)$id, error = said))
  # (A table of no kind, so that every metric that is found refuses `counts`.)
  n <- lapply(starts, function (s) tryCatch(.Call(C_mieco_call, paste0(div, '_div'), list(counts = NULL, metric = s), cpu_limits()), error = said))
  found <- lengths(r) == 1L
  expect_identical(n[!found], r[!found], info = div)
  expect_true(all(vapply(n[found], function (e) identical(e[length(e)], 'counts'), NA)), info = div)
  expect_true(sum(found) > 200 && sum(!found) > 100, info = div)
  # Which metric it is, for each name in full. (Of the tables of a few samples below, some
  # metrics have another error.)
  one <- unique(full[full %in% starts[found]])
  got <- vapply(one, function (s) {
    out <- call_outcome(native_call(paste0(div, '_div'), counts = X, metric = s, tree = tree))
    if (is.null(out$error)) attr(out$value, 'method') else NA_character_
  }, '')
  want <- vapply(one, function (s) match_metric(s, div)$id, '')
  expect_identical(got[!is.na(got)], want[!is.na(got)], info = div)
}
