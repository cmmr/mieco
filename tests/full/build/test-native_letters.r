# pairwise_letters() as the C core runs it by name (native_call(), R/native_call.r)
# against the R function: the same object, its attributes in the same order, the
# same errors and warnings (plans/core_call.md, "Parity is the test"). Its results
# are of functions that the core may not have yet: what counts is what they hold.

expect_true('pairwise_letters' %in% native_functions())
agree <- function (args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(args, function (a) c(list('pairwise_letters'), a, more[setdiff(names(more), names(a))]))
  expect_identical(native_differ(cases), character(0), info = info)
}

n    <- 32L
X    <- cbind(shannon = ((1:n * 7919L) %% 101L) / 17, observed = (1:n * 31L) %% 9L + rep(c(0, 3, 6, 20), 8), mine = sqrt(1:n) - (1:n %% 5))
meta <- data.frame(g = rep(c('low', 'ctrl', 'mid', 'high'), 8), h = rep(c('a-b', 'c'), 16), day = rep(c(1, 2.5), each = 16), id = rep(1:8, each = 4), num = rep(1:4, 8), stringsAsFactors = FALSE)
meta$f    <- factor(meta$g, levels = c('mid', 'high', 'low', 'ctrl'))
meta$site <- rep(c('gut', 'skin'), each = 16)
meta$g2   <- replace(meta$g, 1:2, NA)
tab  <- matrix((1:(6L * n) * 7919L) %% 31L + rep(c(0, 9, 9, 30), 8), n, dimnames = list(NULL, paste0('f', 1:6)))
dm   <- bray(tab)

# Every result with pairs, and some without ==================================

results <- suppressWarnings(suppressMessages(list(
  dunn     = alpha_kruskal(X, 'g', meta, pairwise = TRUE),
  one      = alpha_kruskal(X[, 1L], 'f', meta, pairwise = TRUE, posthoc = 'kruskal'),
  wilcoxon = alpha_wilcoxon(X, 'f', meta, pairwise = TRUE),
  paired   = alpha_wilcoxon(X, 'g', meta, subjects = 'id', pairwise = TRUE, p_adjust = 'none'),
  ttest    = alpha_ttest(X, 'num', meta, pairwise = TRUE),
  two      = alpha_ttest(X, 'h', meta),
  rest     = alpha_ttest(X, 'g', meta, contrast = c('low', NA)),
  overall  = alpha_kruskal(X, 'g', meta),
  cor      = alpha_cor(X, 'day', meta),
  lm       = alpha_lm(X, ~ g + day, meta, term = 'g', pairwise = TRUE),
  lm_at    = alpha_lm(X, ~ g * day, meta, term = 'g', pairwise = TRUE, at = list(day = c(1, 2))),
  lm_none  = alpha_lm(X, ~ g, meta),
  permanova = permanova(dm, 'g', meta, pairwise = TRUE, permutations = 19),
  anosim    = anosim(dm, 'f', meta, pairwise = TRUE, permutations = 19),
  permdisp  = permdisp(dm, 'g', meta, pairwise = TRUE, permutations = 19),
  dashes    = anosim(dm, 'h', meta, pairwise = TRUE, permutations = 19),
  no_pairs  = anosim(dm, 'g', meta, permutations = 19),
  da_lm     = da_lm(tab, ~ g + day, meta, term = 'g', pairwise = TRUE),
  da_lm_at  = da_lm(tab, ~ g * day, meta, term = 'g', pairwise = TRUE, at = list(day = c(1, 2))),
  da_none   = da_lm(tab, ~ g, meta),
  da_ttest  = da_ttest(tab, 'h', meta),
  ancombc   = ancombc_pairwise(ancombc(tab, ~ f, meta), 'f'),
  split     = alpha_kruskal(X, 'g', meta, pairwise = TRUE, split = 'site'),
  split_one = alpha_ttest(X[, 1L], 'g', meta, pairwise = TRUE, split = 'site', split_adjust = 'level'),
  split_lm  = alpha_lm(X, ~ g, meta, term = 'g', pairwise = TRUE, split = 'day'),
  split_da  = da_lm(tab, ~ g, meta, term = 'g', pairwise = TRUE, split = 'site'),
  split_perm = permanova(dm, 'g', meta, pairwise = TRUE, permutations = 19, split = 'site'),
  split_disp = permdisp(dm, 'g', meta, pairwise = TRUE, permutations = 19, split = 'site'),
  split_part = alpha_kruskal(X, 'g', replace(meta, 'g', list(replace(meta$g, 17:32, 'low'))), pairwise = TRUE, split = 'site'),
  split_none = alpha_kruskal(X, 'g', meta, split = 'site'),
  split_group = alpha_kruskal(X, 'g', cbind(meta, group = meta$site), pairwise = TRUE, split = 'group'),
  split_letters = da_lm(tab, ~ g, cbind(meta, letters = meta$site), term = 'g', pairwise = TRUE, split = 'letters'),
  lost       = alpha_kruskal(X, 'g', meta, pairwise = TRUE, split = 'site')[1:4, ],
  shannon    = shannon(tab), dist = dm, ord = pcoa(dm) )))
results$titled <- results$dunn
attr(results$titled, '.mieco')$title <- 'My Test'
x <- lapply(results, function (r) list(x = r))
agree(x)
agree(x, alpha = 0.5, sweep = FALSE)
agree(x, column = 'p_value', alpha = 0.3)
agree(x, column = 'p_adjusted_perm')
agree(x, column = 'nothing')
agree(x, column = 'z', alpha = 0.99)
agree(x, order_by = 'mean')
agree(x, order_by = 'median', decreasing = FALSE, alpha = 0.9)
agree(x, order_by = c('mid', 'low'), alpha = 0.9)
agree(x, order_by = c(high = 3, mid = NA, low = 1, ctrl = 1), alpha = 0.9)
agree(x, order_by = factor('mid'))
# A split column called as one of the table's own.
for (nm in c('group', 'letters')) {
  r <- pairwise_letters(results[[paste0('split_', nm)]])
  expect_identical(names(r), c(paste0('split_', nm), if (nm == 'group') 'metric' else 'feature', 'group', 'letters'), info = nm)
  expect_identical(sort(unique(r[[1L]])), sort(unique(as.character(meta$site))), info = nm)
  expect_true(all(r$group %in% c('low', 'mid', 'high', 'ctrl')), info = nm)
}
expect_error(native_call('shannon', counts = results$split), 'is a split result', fixed = TRUE)

# Lists of results.
agree(list(
  named = list(x = results[c('dunn', 'permanova')]), bare = list(x = unname(results[c('one', 'da_lm')])), part = list(x = c(list(results$dunn), b = list(results$one))),
  keys = list(x = results[c('lm_at', 'da_lm_at', 'dunn')]), split = list(x = results[c('split', 'one', 'split_disp')]), nested = list(x = list(a = results[1:2])),
  empty = list(x = list()), wrong = list(x = results[c('dunn', 'cor')]), numbers = list(x = list(a = c('a-b' = 0.01), b = c('a-b' = 0.2, 'b-c' = 0.01))),
  types = list(x = list(a = data.frame(metric = 1:2, group1 = 'a', group2 = 'b', p_value = 0.1), b = data.frame(metric = 0.5, group1 = 'a', group2 = 'b', p_value = 0.1))),
  text = list(x = list(a = data.frame(metric = 1:2, group1 = 'a', group2 = 'b', p_value = 0.1), b = data.frame(metric = 'z', group1 = 'a', group2 = 'b', p_value = 0.1))),
  flags = list(x = list(a = data.frame(metric = TRUE, group1 = 'a', group2 = 'b', p_value = 0.1), b = c('a-c' = TRUE))) ))


# Tables, matrices and vectors ===============================================

pairs <- data.frame(group1 = c('a', 'a', 'b'), group2 = c('b', 'c', 'c'), p_value = c(0.01, 0.2, 0.03), stringsAsFactors = FALSE)
p5    <- { m <- matrix(((1:25 * 37L) %% 50L) / 200, 5L, dimnames = list(letters[1:5], letters[1:5])); m[upper.tri(m, TRUE)] <- NA; m }
set   <- function (df, ...) { v <- list(...); for (nm in names(v)) df[[nm]] <- v[[nm]]; df }
inputs <- list(
  table    = pairs, factors = set(pairs, group1 = factor(pairs$group1)), numbers = set(pairs, group1 = c(1, 1, 2), group2 = c(2, 3, 3)),
  adjusted = set(pairs, p_adjusted = c(0.03, 0.4, 0.06)), logical = set(pairs, p_value = c(TRUE, FALSE, NA)), missing = set(pairs, p_value = c(NA, 0.2, NaN)),
  metrics  = set(rbind(pairs, pairs), metric = rep(c('x', 'y'), each = 3)), mixed = set(rbind(pairs, pairs), metric = c('x', 'y', 'x', 'y', NA, NA)), number = set(pairs, metric = c(1.5, 1.5, 2)),
  no_p     = pairs[1:2], text = set(pairs, p_value = 'a'), above = set(pairs, p_value = 2), na_group = set(pairs, group1 = c('a', NA, 'b')), itself = set(pairs, group2 = pairs$group1),
  twice    = rbind(pairs, pairs), differ = rbind(pairs, set(pairs, p_value = rev(pairs$p_value))), turned = rbind(pairs, stats::setNames(pairs[c(2, 1, 3)], names(pairs))),
  no_rows  = pairs[0L, ], no_cols = pairs[3L], int = set(pairs, p_value = c(0L, 1L, 1L)),
  matrix   = p5, full = { m <- p5; m[is.na(m)] <- t(p5)[is.na(m)]; diag(m) <- 1; m }, part = p5[-1L, -5L], uneven = p5[-1L, -5L][1:3, ], flags = p5 < 0.1, square = unname(p5), rows = `colnames<-`(p5, NULL), cols = `rownames<-`(p5, NULL),
  bad      = p5 * 50, chars = matrix('a', 2, 2, dimnames = list(1:2, 1:2)), na_name = `rownames<-`(p5, c('a', NA, 'c', 'd', 'e')), same = matrix(0.1, 2, 2, dimnames = list(c('a', 'a'), c('a', 'a'))),
  against  = { m <- p5; m[1, 2] <- 0.9; m }, dist = stats::as.dist(p5), named_dist = structure((1:3) / 10, Size = 3L, Labels = c('x', 'y', 'z'), class = 'dist'), bare_dist = structure(c(0.01, 0.2, 0.04), Size = 3L, class = 'dist'),
  htest    = structure(list(p.value = p5), class = 'pairwise.htest'), no_htest = structure(list(p.value = NULL), class = 'pairwise.htest'),
  vector   = c('a-b' = 0.01, 'a-c' = 0.2, 'b-c' = 0.03), some = c('a-b' = 0.01, 'c-d' = 0.2), vector_na = c('a-b' = NA, 'a-c' = 0.2), vector_flags = c('a-b' = TRUE, 'a-c' = FALSE, 'b-c' = NA), ints = c('a-b' = 0L),
  no_names = c(0.1, 0.2), na_names = stats::setNames(c(0.1, 0.2), c('a-b', NA)), dash = c('a-b-c' = 0.1, 'a-b' = 0.2), end = c('a-' = 0.1), start = c('-a' = 0.1), both = c('a-b-' = 0.1), lone = c('a' = 0.1), blank = stats::setNames(0.1, ''),
  dashes   = c('a--b' = 0.1, 'x' = 1, 'y' = 1, 'z' = 1, 'w' = 1), above_1 = c('a-b' = 1.1), chars_1 = c('a-b' = 'x'), self = c('a-a' = 0.1),
  null = NULL, factor = factor('a'), formula = a ~ b, array = array(0.1, c(2, 2, 2)), object = structure(list(1), class = 'x'), many = stats::setNames((1:66 %% 7) / 70, combn(letters[1:12], 2L, paste, collapse = '-')) )
if (requireNamespace('Matrix', quietly = TRUE)) inputs$sparse <- Matrix::Matrix(p5, sparse = TRUE)
i <- lapply(inputs, function (v) list(x = v))
for (more in list(list(), list(alpha = 0.01), list(alpha = 0.21, sweep = FALSE), list(column = 'p_value'), list(column = 'group1'), list(order_by = 'mean'), list(order_by = c('c', 'b')), list(order_by = c(a = 1, b = 3, c = 2)),
                  list(order_by = c(b = 3L, z = 1L)), list(order_by = c('a', 'a')), list(order_by = NA_character_), list(order_by = 1:3), list(order_by = TRUE), list(order_by = list('a')), list(order_by = character(0))))
  expect_identical(native_differ(lapply(i, function (a) c(list('pairwise_letters'), a, more))), character(0), info = paste(names(more), more))
agree(list(mean_group = list(x = c('mean-b' = 0.01, 'mean-c' = 0.2, 'b-c' = 0.03), order_by = 'mean')))

bad <- list(null = NULL, na = NA, na_text = NA_character_, two = c(0.1, 0.2), text = 'a', flag = TRUE, not = FALSE, named = c(a = TRUE), level = c(a = 0.2), zero = 0, one = 1, whole = 1L, inf = Inf, list = list(1), factor = factor('p_value'), formula = ~ a, matrix = matrix(0.1))
# (`alpha` as a matrix: base R's own error, of a comparison.)
agree(lapply(bad[names(bad) != 'matrix'], function (v) list(alpha = v)), x = inputs$adjusted)
for (a in c('column', 'decreasing', 'sweep', 'order_by')) agree(lapply(bad, function (v) stats::setNames(list(v), a)), x = inputs$adjusted, info = a)
agree(list(alpha = list(alpha = 2), column = list(x = 1, column = 1:2)))
# (Without `x`, base R's own error, whose class changed in R 4.5.)
expect_identical(call_outcome(native_call('pairwise_letters'))$message, call_outcome(pairwise_letters())$message)


# The algorithm: patterns of up to 9 groups, every one of 4 ==================

pattern <- function (k, bits) stats::setNames(bits, combn(paste0('g', seq_len(k)), 2L, paste, collapse = '-'))
all4    <- lapply(0:63, function (b) list(x = pattern(4L, as.logical(bitwAnd(b, 2L^(0:5))))))
names(all4) <- 0:63
agree(all4)
agree(all4, sweep = FALSE)
agree(all4, order_by = c('g3', 'g1'))
for (k in 5:9) agree(lapply(stats::setNames(nm = 1:20), function (s) list(x = pattern(k, ((seq_len(k * (k - 1) / 2) * 7919L * s) %% 101L) < 5L * s))), info = k)
# More than 52 letters: 60 groups that all differ.
expect_true(native_agrees('pairwise_letters', list(x = pattern(60L, rep(TRUE, 1770L)))))
