# The functions that run a method by its name, as the C core runs them
# (native_call(), R/native_call.r) against the R functions: the same object, the same
# errors, warnings and messages (plans/core_call.md, "Parity is the test").
# dist_test() is in test-native_dist_tests.r; the methods' own tests are theirs.

expect_true(all(c('alpha_test', 'da_test') %in% native_functions()))

n <- 18L
X <- matrix((1:(12L * n) * 104729L) %% 97L, n, 12L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:12))) * rep(c(1L, 4L, 40L), each = n)
X[X %% 5L == 0L] <- 0L
meta <- data.frame(
  row.names = rownames(X),
  two  = rep(c('skin', 'gut'), n / 2), three = rep(c('b', 'a', 'c'), n / 3), site = rep(c('gut', 'skin'), each = n / 2), day = c(1:9, 9:1) / 3,
  used = rep(c(TRUE, FALSE), n / 2), when = as.Date('2024-02-28') + rep(c(2, 0), n / 2), gap = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA), subject = rep(1:9, each = 2), stringsAsFactors = FALSE )
meta$`Body Site` <- meta$site
meta$fac  <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
meta$`a\`b` <- meta$two
values <- cbind(shannon = X[, 1] / 7, faith = X[, 2] + 0, other = sqrt(X[, 3]))

agree <- function (fn, args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(stats::setNames(nm = names(args)), function (nm) { a <- args[[nm]]; c(list(fn), a, more[setdiff(names(more), names(a))]) })
  expect_identical(native_differ(cases), character(0), info = info)
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))

# The names, exact, partial, of other wrappers, and wrong.
alphas <- setdiff(ALPHA_TESTS$id, 'alpha_gam')
named  <- function (reg, own) unique(c(own, reg$name, unlist(strsplit(reg$alt_ids, ' ')), DIST_TESTS$id, DIST_TESTS$name, COUNT_ORDS$id, ORDINATIONS$id, 'shannon', 'Bray-Curtis', 'wil', 'W', 'l', 'a', 'e', 'z', '', '9', 'x y', 'ALDEx3', 'aldex-2', 'ALDEx',
  'ANCOM-BC2', 'ANCOM-BC', 'ancom bc 2', 'MaAsLin', 'maaslin 1', 'maaslin4', 'MaAsLin2', 'maaslin 3', 'maas', 'm', 'ma', 'deseq2', 'DESeq', 'edge', 'edgeR', 'lm', 'limma', 'voom', 'da', 'da_', 'alpha'))
bad <- list(null = NULL, na = NA, na_text = NA_character_, two = c('lm', 'ttest'), none = character(0), number = 1, factor = factor('lm'), list = list('lm'))
a_names <- setdiff(named(ALPHA_TESTS, ALPHA_TESTS$id), c('alpha_gam', 'gam', 'Generalized Additive Model', 'mgcv', 'generalizedadditivemodel', 'additivemodel'))
agree('alpha_test', each('test', stats::setNames(as.list(a_names), paste('test', a_names))), x = values, groups = 'two', data = meta)
d_names <- setdiff(named(DA_TESTS, DA_TESTS$id), NA)
agree('da_test', each('test', stats::setNames(as.list(d_names), paste('test', d_names))), counts = X, groups = 'two', data = meta)
agree('alpha_test', each('test', bad), x = values, groups = 'two', data = meta)
agree('da_test',    each('test', bad), counts = X, groups = 'two', data = meta)
agree('alpha_test', list(none = list(x = values), nothing = list(test = 'lm')))
agree('da_test',    list(none = list(counts = X)))   # (Without `counts` R warns too, of "restarting interrupted promise evaluation".)
gam <- tryCatch(native_call('alpha_test', x = values, test = 'gam', groups = 'two', data = meta), error = identity)
expect_inherits(gam, 'mieco_not_native')
expect_identical(gam$arg, 'test')

# The design: groups, what is adjusted for, and formulas.
designs <- list(
  two = list(groups = 'two'), three = list(groups = 'three'), day = list(groups = 'day'), when = list(groups = 'when'), gap = list(groups = 'gap'), site = list(groups = 'Body Site'), tick = list(groups = 'a`b'), fac = list(groups = 'fac'), used = list(groups = 'used'), lost = list(groups = 'nothing'),
  values = list(groups = meta$two), numbers = list(groups = meta$day), short = list(groups = meta$two[-1]), bare = list(groups = meta$two, data = NULL), named = list(groups = 'two', data = NULL), list = list(groups = list(1)), matrix = list(groups = 'two', data = as.matrix(meta[c('two', 'three')])),
  vector = list(groups = meta$two, data = meta$two), none = list(), no_cols = list(groups = 'two', data = matrix(meta$two)),
  given = list(groups = 'two', given = 'day'), givens = list(groups = 'two', given = c('day', 'Body Site')), both = list(groups = c('two', 'day')), all = list(groups = c('two', 'day'), given = 'three'), overlap = list(groups = c('two', 'day'), given = 'day'), alone = list(given = 'day'), given_lost = list(groups = 'two', given = c('day', 'x')),
  given_na = list(groups = 'two', given = NA), given_values = list(groups = 'two', given = meta$day), given_tick = list(groups = 'two', given = 'a`b'), given_formula = list(groups = 'two', given = ~ day), given_text = list(groups = 'two', given = '~ day'), given_none = list(groups = 'two', given = character(0)), values_given = list(groups = meta$two, given = 'day'),
  given_bare = list(groups = 'two', given = 'day', data = NULL), given_factor = list(groups = 'two', given = factor('day')), given_and = list(groups = 'two', given = 'day', formula = ~ two),
  formula = list(formula = ~ two), formula_term = list(formula = ~ two + day, groups = 'day'), formula_two = list(formula = ~ two + day), formula_text = list(formula = '~ two'), formula_name = list(formula = 'Body Site'), formula_site = list(formula = ~ `Body Site`), formula_bare = list(formula = 'two + day'),
  formula_lhs = list(formula = y ~ two), formula_only = list(formula = y ~ 1), formula_one = list(formula = ~ 1), formula_call = list(formula = ~ log(day)), formula_no = list(formula = ~ 0 + two), formula_cross = list(formula = ~ two:three), formula_star = list(formula = ~ two * three), formula_dot = list(formula = ~ .), formula_wrong = list(formula = 'two +'),
  formula_hint = list(formula = 'Body Site + two'), formula_number = list(formula = 1), formula_na = list(formula = NA_character_), formula_words = list(formula = c('two', 'day')), formula_groups = list(formula = ~ two, groups = 'two'), formula_data = list(formula = ~ two, data = NULL), formula_random = list(formula = ~ (1 | two)), formula_many = list(formula = ~ two + (1 | subject)), formula_sum = list(formula = ~ two + two) )
for (test in alphas)     agree('alpha_test', designs, x = values, test = test, data = meta, info = test)
fast <- list(dirmult_ttest = list(n_draws = 4L), dirmult_lm = list(n_draws = 4L), maaslin3 = list(n_draws = 40L), indicator_species = list(permutations = 9L), rademu = list(max_iters = 50L))
for (test in DA_TESTS$id) do.call(agree, c(list('da_test', designs, counts = X, test = test, data = meta, info = test), fast[[test]]))

# What goes on to the method: its own arguments, `split`, and `seed` where it has one.
agree('alpha_test', list(
  clme = list(test = 'clme', groups = 'three', seed = 1, n_bootstraps = 9), pairs = list(test = 'kruskal', groups = 'three', pairwise = TRUE), split = list(test = 'wilcox', groups = 'two', split = 'site'),
  split_lm = list(test = 'lm', groups = 'two', given = 'day', split = 'site', split_adjust = 'level'), level = list(test = 'ttest', groups = 'two', conf_level = 2), subjects = list(test = 'ttest', groups = 'site', subjects = 'subject'),
  vector = list(x = values[, 1L], test = 'ttest', groups = 'two'), frame = list(x = as.data.frame(values), test = 'ttest', groups = 'two'), metric = list(x = alpha_div(X, 'shannon'), test = 'cor', groups = 'day'), term = list(test = 'lm', formula = ~ two + day, term = 'day') ),
  x = values, data = meta)
agree('da_test', list(
  seed = list(test = 'ttest', groups = 'two', seed = 1), draws = list(test = 'aldex2', groups = 'two', seed = 1, n_draws = 5), norm = list(test = 'ttest', groups = 'two', norm = 'percent'), split = list(test = 'wilcox', groups = 'two', split = 'site'),
  split_lm = list(test = 'lm', groups = 'two', given = 'day', split = 'site', split_adjust = 'level'), contrast = list(test = 'edger_exact', groups = 'three', contrast = c('b', 'a')), sparse = list(test = 'limma', groups = 'two', counts = rarefy(X, 100)),
  turned = list(test = 'deseq2', groups = 'two', counts = t(X), margin = 2L), bias = list(test = 'ancombc2', groups = 'two', bias_counts = X[, 1:8]), taxa = list(test = 'lefse', groups = 'two', taxonomy = `rownames<-`(cbind(Phylum = rep(c('p', 'q'), 6), Genus = LETTERS[1:12]), colnames(X))) ),
  counts = X, data = meta)
taxa <- as.data.frame(`rownames<-`(cbind(Phylum = rep(c('p', 'q'), 6), Genus = LETTERS[1:12]), colnames(X)), stringsAsFactors = FALSE)
moxi <- moxi_object(X, data = meta, taxonomy = taxa)
agree('da_test', list(
  groups = list(test = 'ttest', groups = 'two'), model = list(test = 'limma', groups = 'two', given = 'day'), formula = list(test = 'lm', formula = '~ two + day'), subjects = list(test = 'ttest', groups = meta$site, subjects = 'subject'), lefse = list(test = 'lefse', groups = 'two', taxonomy = TRUE),
  split = list(test = 'ttest', groups = 'two', split = 'site'), own = list(test = 'ttest', groups = 'two', data = moxi), bias = list(test = 'ancombc2', groups = 'two', bias_counts = moxi) ), counts = moxi)


# count_ord(), dist_ord() ====================================================

LACKS <- setdiff(COUNT_ORDS$id, native_functions())   # Robust PCA: the core says so.
o_names <- unique(c(COUNT_ORDS$id, ORDINATIONS$id, COUNT_ORDS$name, ORDINATIONS$name, unlist(strsplit(c(COUNT_ORDS$alt_ids, ORDINATIONS$alt_ids), ' ')), DIST_TESTS$id, DIST_TESTS$name, DA_TESTS$id, 'edgeR', 'p', 'pc', 'c', 'cap', 'umap2', 'zz', '', '9', 'd', 'principal', 'shannon'))
dm <- bray(X)
lacks <- vapply(o_names, function (m) tryCatch(match_count_ord(m)$id %in% LACKS, error = function (e) FALSE), NA)
quick <- list(tsne = list(max_iters = 9L), umap = list(n_epochs = 9L), largevis = list(n_epochs = 9L), pacmap = list(n_iters = 9L))
for (m in o_names[!lacks]) agree('count_ord', list(groups = list(groups = 'two'), plain = list()), counts = X, method = m, data = meta, info = m)
for (m in o_names) {
  id <- tryCatch(match_dist_ord(m)$id, error = function (e) '')
  do.call(agree, c(list('dist_ord', list(groups = list(groups = 'two'), plain = list()), dm = dm, method = m, data = meta, info = m), quick[[id]]))
}
agree('count_ord', each('method', bad), counts = X, data = meta)
agree('dist_ord',  each('method', bad), dm = dm, data = meta)
for (m in c('pca', 'rda', 'cca', intersect('lda', native_functions()))) agree('count_ord', designs, counts = X, method = m, data = meta, info = m)
for (m in c('pcoa', 'dbrda', 'capscale', 'capda')) agree('dist_ord', designs, dm = dm, method = m, data = meta, info = m)
agree('count_ord', list(split = list(method = 'pca', split = 'site'), split_values = list(method = 'pca', split = meta$site, data = NULL), split_model = list(method = 'rda', split = 'site', formula = ~ two), norm = list(method = 'pca', norm = 'clr', n_axes = 3), seed = list(method = 'pca', seed = 1), turned = list(method = 'ca', counts = t(X), margin = 2L)), counts = X, data = meta)
agree('dist_ord', list(split = list(method = 'pcoa', split = 'site'), split_model = list(method = 'dbrda', split = 'site', formula = ~ two), seed = list(method = 'nmds', seed = 4, n_starts = 2), no_seed = list(method = 'pcoa', seed = 4), square = list(method = 'mds', dm = as.matrix(dm))), dm = dm, data = meta)
agree('count_ord', list(object = list(method = 'rda', formula = ~ two), split = list(method = 'pca', split = 'site')), counts = moxi)
for (m in LACKS) expect_identical(call_outcome(native_call('count_ord', counts = X, method = m))$arg, 'method', info = m)
