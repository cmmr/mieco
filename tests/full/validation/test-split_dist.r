# `split` on every test of distances, over levels of many sizes. The build
# tier's test-split_dist.r has the contract.

source('../figure_parts.r', local = TRUE)

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)

set.seed(12)
sizes <- c(big = 36, mid = 16, few = 7, three = 3, pair = 2, lone = 1, plain = 12)
n     <- sum(sizes)
meta  <- data.frame(
  row.names = paste0('S', seq_len(n)), site = factor(rep(names(sizes), sizes), names(sizes)),
  diet = sample(c('a', 'b', 'c'), n, TRUE), subj = sample(paste0('p', 1:4), n, TRUE),
  age = round(runif(n, 20, 70)), ph = rnorm(n, 7), stringsAsFactors = FALSE )
meta$diet[meta$site == 'plain'] <- 'a'
meta$arm <- ifelse(meta$diet == 'c', 'a', meta$diet)
cts <- matrix(rpois(n * 15, 9), n, 15, dimnames = list(rownames(meta), NULL))
dm  <- bray(cts)

quiet <- function (e) suppressWarnings(suppressMessages(e))
bare  <- function (x) { attr(x, '.mieco')$history <- NULL; x }

tests <- list(
  permanova   = function (d, m, ...) permanova(d, 'diet', m, pairwise = TRUE, permutations = 99, ...),
  terms       = function (d, m, ...) permanova(d, ~ diet + age, m, by = 'terms', permutations = 99, ...),
  margin      = function (d, m, ...) permanova(d, ~ diet + age, m, by = 'margin', permutations = 99, ...),
  onedf       = function (d, m, ...) permanova(d, ~ age + ph, m, by = 'onedf', permutations = 99, ...),
  conditions  = function (d, m, ...) permanova(d, ~ age + Condition(ph), m, permutations = 99, ...),
  strata      = function (d, m, ...) permanova(d, 'arm', m, strata = 'subj', permutations = 99, ...),
  anosim      = function (d, m, ...) anosim(d, 'diet', m, pairwise = TRUE, permutations = 99, seed = 4, ...),
  anosim_s    = function (d, m, ...) anosim(d, 'arm', m, strata = 'subj', permutations = 99, ...),
  mrpp        = function (d, m, ...) mrpp(d, 'diet', m, pairwise = TRUE, permutations = 99, ...),
  permdisp    = function (d, m, ...) permdisp(d, 'diet', m, pairwise = TRUE, permutations = 99, ...),
  permdisp_m  = function (d, m, ...) permdisp(d, 'arm', m, type = 'median', bias_adjust = TRUE, permutations = 99, ...),
  mantel      = function (d, m, ...) mantel(d, 'age', m, permutations = 99, ...),
  mantel_k    = function (d, m, ...) mantel(d, 'age', m, method = 'kendall', alternative = 'less', permutations = 99, ...),
  partial     = function (d, m, ...) mantel_partial(d, 'age', 'ph', m, alternative = 'two.sided', permutations = 99, ...),
  mirkat      = function (d, m, ...) mirkat(d, 'age', m, formula = ~ ph, ...),
  mirkat_two  = function (d, m, ...) mirkat(d, 'arm', m, p_method = 'permutation', permutations = 99, ...) )

grDevices::pdf(NULL, 9, 7)
for (id in names(tests)) {
  f   <- tests[[id]]
  s   <- quiet(f(dm, meta, split = 'site', cpus = 2))
  expect_identical(s, quiet(f(dm, meta, split = 'site', cpus = 4)), info = id)
  lt  <- as.data.frame(s, part = 'levels')
  expect_identical(lt$n_samples, as.integer(sizes), info = id)
  expect_true(lt$tested[1], info = id)
  expect_identical(is.na(lt$reason), lt$tested, info = id)
  expect_identical(nrow(s), length(sizes), info = id)

  # Each level is the call on its own samples; or it is why that has no
  # result: its error, or its warning, with no statistic.
  for (i in seq_along(sizes)) {
    k   <- meta$site == names(sizes)[[i]]
    d   <- stats::as.dist(as.matrix(dm)[k, k, drop = FALSE])
    own <- tryCatch(quiet(f(d, droplevels(meta[k, ]), cpus = 1)), error = identity)
    if (inherits(own, 'error')) {
      # (dist objects of one sample are not matrices of one.)
      if (sizes[[i]] > 1L) expect_true(reads_well(lt$reason[[i]]), info = paste(id, i))
      expect_false(lt$tested[[i]], info = paste(id, i))
    }
    else if (!lt$tested[[i]]) expect_true(is.na(own$statistic) || length(own$class_n) == 1L, info = paste(id, i))
    else {
      lv <- split_level(s, i)
      expect_equal(as.data.frame(lv), as.data.frame(own), info = paste(id, i))
      expect_equal(lv$pairwise, own$pairwise, info = paste(id, i))
      expect_equal(lv$table, own$table, info = paste(id, i))
    }
  }

  # The families of each table, for both scopes.
  s2  <- quiet(f(dm, meta, split = 'site', split_adjust = 'level', cpus = 1))
  tbs <- ns$SPLIT_FNS[[attr(s, 'method')]]$tables
  for (p in intersect(names(tbs), result_parts(s))) {
    tb  <- as.data.frame(s, part = p)
    key <- if (length(tbs[[p]])) paste(tb[[tbs[[p]]]]) else rep('', nrow(tb))
    for (cl in Filter(function (cl) cl[1] %in% names(tb), ns$split_columns(ns$SPLIT_FNS[[attr(s, 'method')]], p)))
      for (u in unique(key)) {
        j <- key == u
        expect_equal(tb[[cl[2]]][j], p.adjust(tb[[cl[1]]][j], 'holm'), info = paste(id, p, u))
      }
    expect_identical(tb$p_value, as.data.frame(s2, part = p)$p_value, info = paste(id, p))
  }
  expect_identical(s2$p_adjusted, s2$p_value, info = id)

  # Every plot, on pages of several shapes.
  for (p in attr(s, '.mieco')$plots) for (sz in list(c(9, 7), c(4, 3), c(3.5, 8))) {
    grDevices::pdf(NULL, sz[1], sz[2])
    expect_identical(quiet(get(paste0('plot_', p))(s)), s, info = paste(id, p))
    grDevices::dev.off()
  }
  expect_true(any(grepl('Split by site', utils::capture.output(print(s)), fixed = TRUE)), info = id)
  expect_true(nzchar(methods_text(s)[['text']]), info = id)
}
grDevices::dev.off()


# A clustered distance matrix, and one in another order than the metadata. ====

ref <- permanova(dm, 'arm', meta, permutations = 99, split = 'site')
cl  <- bray(cts, clust = 'average')
expect_equal(as.data.frame(permanova(cl, 'arm', meta, permutations = 99, split = 'site')), as.data.frame(ref))
o   <- rev(seq_len(n))
expect_equal(as.data.frame(permanova(dm, 'arm', meta[o, ], permutations = 99, split = 'site')), as.data.frame(ref))


# Null data: Holm over the levels keeps the family-wise error of a
# permutation test. ====

set.seed(6)
hits <- vapply(1:200, function (i) {
  d <- stats::dist(matrix(rnorm(48 * 4), 48))
  r <- permanova(d, rep(c('a', 'b'), 24), permutations = 199, seed = i, split = rep(1:4, each = 12), cpus = 1)
  c(all = any(r$p_adjusted <= 0.05), level = any(r$p_value <= 0.05))
}, logical(2))
expect_true(mean(hits['all', ]) < 0.1)
expect_true(mean(hits['level', ]) > 0.11)


# The range drawn behind a level's dot is that of a test at 5%: the dot is in
# it when the unadjusted p-value is above 0.05. ====

set.seed(7)
for (i in 1:30) {
  d <- stats::dist(matrix(rnorm(40), 20) + rep(c(0, i / 12), 10))
  for (id in c('permanova', 'anosim', 'mrpp')) {
    r <- get(id)(d, rep(c('a', 'b'), 10), permutations = 399, seed = i, cpus = 1)
    r$p_adjusted <- r$p_value
    q <- split_point(r, id, get(id)(d, rep(c('a', 'b'), 10), permutations = 19, split = rep(1:2, each = 10), cpus = 1))
    if (abs(r$p_value - 0.05) > 0.005) expect_identical(q$value > q$hi, r$p_value < 0.05, info = paste(id, i))
  }
}
options(op)
