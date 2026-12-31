# The functions whose body is a call of the core's (native_fn(), R/native_call.r),
# against what their R code gave before it went: results, errors, warnings and
# messages, in every case of the parity tests that they had
# (data-raw/expected/native_stored.r; plans/core_call.md, "R functions as calls
# of the native ones").

# Every function that the core has is such a call. (One that is not yet needs parity
# tests of its own: native_differ(), helper.r.)
not_yet <- character(0)
for (fn in setdiff(native_functions(), not_yet)) expect_true(any(grepl('native_fn', deparse(body(get(fn))), fixed = TRUE)), info = fn)

files  <- sub('^native_(.*)[.]rds$', '\\1', list.files(file.path('..', 'expected'), '^native_.*[.]rds$'))
stored <- character(0)
for (f in setdiff(files, 'predict')) {
  expect_identical(native_stored_differ(f), character(0), info = f)
  stored <- c(stored, readRDS(file.path('..', 'expected', paste0('native_', f, '.rds')))$fns)
}
# (The listers are held to the registries by test-registries.r and test-references.r, and
# methods_text(), which names versions, to what it said by test-methods_text.r.)
else_ <- c(grep('^list_', native_functions(), value = TRUE), 'methods_text')
expect_identical(setdiff(native_functions(), c(stored, else_)), character(0))


# What a stored case can't hold: how the call was written, and from where.
n    <- 24L
wave <- function (k, m = 97) ((seq_len(n) * k) %% m) / m
meta <- data.frame(g = rep(c('b', 'a', 'c'), n / 3), id = rep(1:8, 3), age = 20 + 40 * wave(31), s = rep(c('p', 'q'), each = n / 2), stringsAsFactors = FALSE)
shan <- 2 + wave(13) + (meta$g == 'a') / 2
f    <- ~ g + age

# A vector is called by its variable, wherever the call is made; anything else, "x".
via  <- function (values, ...) alpha_lm(values, ...)
expect_identical(alpha_lm(shan, f, meta)$metric, c('shan', 'shan'))
expect_identical(alpha_lm(shan + 0, f, meta)$metric, c('x', 'x'))
expect_identical(via(shan, f, data = meta)$metric, c('values', 'values'))
expect_identical(do.call(alpha_lm, list(shan, f, meta))$metric, c('x', 'x'))
expect_identical(lapply(list(shan), alpha_lm, f, meta)[[1L]]$metric, c('x', 'x'))
expect_identical(alpha_lm(shan, f, meta, split = 's')$metric, rep('shan', 4L))
expect_identical(unique(backward_select(shan, f, meta)$metric), 'shan')
expect_identical(alpha_test(shan, 'lm', 'g', meta)$metric, 'shan')

# Its history has the arguments that were given, and not the others.
step <- function (x) attr(x, '.mieco')$history[[1L]]
expect_identical(step(alpha_lm(shan, f, meta)), list(fn = 'alpha_lm', args = list(formula = '~g + age'), omitted = c('x', 'data')))
expect_identical(step(alpha_lm(shan, f, meta, by = 'terms', term = NULL, conf_level = 0.95))$args, list(formula = '~g + age', by = 'terms'))

# A formula's environment is the caller's, in every part of the result.
expect_identical(environment(attr(alpha_lm(shan, f, meta), 'formula')), environment(f))
r <- backward_select(shan, f, meta)
expect_identical(environment(attr(r, 'formula')), environment(f))
expect_identical(environment(attr(r, 'final_formula')[[1L]]), environment(f))

# Errors and warnings name no internal function.
caught <- function (expr) tryCatch(expr, error = identity, warning = identity)
expect_null(conditionCall(caught(alpha_lm(shan, ~ nothing, meta))))
expect_null(conditionCall(caught(alpha_lm(replace(shan, 2L, NA), f, meta))))
expect_inherits(caught(alpha_lm(shan, f, meta, nothing = 1)), 'simpleError')
expect_identical(conditionCall(caught(native_run('.fail', list(how = 'error'), NULL, from = quote(mine(1))))), quote(mine(1)))
expect_identical(conditionMessage(caught(alpha_lm(shan, f, stop('mine')))), 'mine')

# Any number of threads.
for (fn in c('alpha_lm', 'backward_select'))
  expect_identical(no_mieco(do.call(fn, list(shan, ~ g + age + (1 | id), meta, cpus = 1L))), no_mieco(do.call(fn, list(shan, ~ g + age + (1 | id), meta, cpus = 2L))), info = fn)

# Values that only R can put in order: times, whose text goes by their zone (an
# hour of autumn comes twice there), and a class of someone's own.
meta$t <- as.POSIXct('2025-11-02 04:30:00', tz = 'UTC') + rep(c(3600, 0, 7200, 5400), each = 6)
attr(meta$t, 'tzone') <- 'America/New_York'
r <- alpha_lm(shan, ~ g, meta, split = 't')
expect_identical(levels(r$t), levels(alpha_factor(meta$t)))
expect_identical(r$p_value, alpha_lm(shan, ~ g, transform(meta, t = alpha_factor(t)), split = 't')$p_value)
expect_identical(attr(alpha_lm(shan, groups = 't', data = meta), 'values')$groups, meta$t)


# Every family ===============================================================

X  <- matrix((seq_len(8L * n) * 7919L) %% 31L, n, 8L, dimnames = list(paste0('S', seq_len(n)), paste0('f', 1:8)))
rownames(meta) <- rownames(X)
d  <- bray(X)
tr <- read_tree('(((f1:1,f2:.5):1,(f3:1,f4:2):.5):1,((f5:1,f6:1):.7,(f7:.2,f8:1):1):2);')

# What `x` is called, by each function that calls it something.
for (fn in c('alpha_wilcoxon', 'alpha_ttest', 'alpha_kruskal', 'alpha_cor', 'alpha_clme')) {
  by <- if (fn %in% c('alpha_cor', 'alpha_clme')) 'age' else 'two'
  dd <- transform(meta, two = rep(c('u', 'v'), n / 2), age = if (fn == 'alpha_clme') rep(1:3, each = 8) else age)
  expect_identical(unique(do.call(fn, list(quote(shan), by, dd))$metric), 'shan', info = fn)
  expect_identical(unique(do.call(fn, list(quote(shan + 0), by, dd))$metric), 'x', info = fn)
}
expect_identical(rownames(alpha_power(shan, 'g', meta, sizes = 5)), rownames(alpha_power(shan + 0, 'g', meta, sizes = 5)))
expect_identical(mantel_regression(d, meta$age * 2, permutations = 9)$coefficients$term, c('(Intercept)', 'meta$age * 2'))
expect_identical(unname(attr(varpart(X, ~ age+g, b = meta['s'], data = meta), 'set_labels')), c('~age + g', 'meta["s"]'))

# A split result's parts, which R's functions read.
r <- alpha_kruskal(cbind(shan, X[, 1:2]), 'g', meta, split = 's', pairwise = TRUE)
expect_identical(no_mieco(split_level(r, 'p')), no_mieco(alpha_kruskal(cbind(shan, X[, 1:2])[1:12, ], 'g', meta[1:12, ], pairwise = TRUE)))
expect_identical(nrow(as.data.frame(r, part = 'pairwise')), 18L)
expect_identical(nrow(da_table(da_wilcoxon(X, 's', meta, split = 'g', pseudocount = 1))), 24L)
expect_identical(nrow(da_lm(X, '~ 1', meta, by = 'terms', split = 's')), 0L)
# ... of which some rows were taken, whatever R calls them then.
for (rows in list(1:2, 1:3, 3:2, 2L, integer(0))) {
  expect_identical(alpha_table(r[rows, ])$p_value, r$p_value[rows], info = paste(rows, collapse = ' '))
  expect_identical(rownames(alpha_table(r[rows, ])), as.character(rows), info = paste(rows, collapse = ' '))
}
expect_error(alpha_table(`attr<-`(r, 'split', NULL)), 'has lost its `split` attribute', fixed = TRUE, class = 'mieco_input_error')
expect_error(shannon(r), 'is a split result', fixed = TRUE)

# `dm ~ terms`, and `x ~ terms`, with `split`: only R can look the left side up.
r <- permanova(d ~ g, data = meta, split = 's', permutations = 9)
expect_identical(r$statistic, permanova(d, ~ g, meta, split = 's', permutations = 9)$statistic)
expect_identical(r$statistic, dist_test(d ~ g, 'permanova', data = meta, split = 's', permutations = 9)$statistic)
expect_error(anosim(d ~ g, data = meta, split = 's', permutations = 9), '`groups` is required', fixed = TRUE)
r <- alpha_lm(shan ~ g, data = meta, split = 's')
expect_identical(r$p_value, alpha_lm(shan, ~ g, meta, split = 's')$p_value)
expect_identical(r$p_value, alpha_test(shan ~ g, 'lm', data = meta, split = 's')$p_value)

# Times, in every argument of the samples and columns of `data`.
late <- transform(meta, when = as.POSIXct('2024-02-28', tz = 'UTC') + rep(c(86400, 0), n / 2))
expect_identical(attr(da_ttest(X, 'when', late, pseudocount = 1), 'contrast')[[1L]], '2024-02-28')
expect_inherits(permanova(d, ~ when, late, permutations = 9), 'mieco')
expect_inherits(anosim(d, late$when, permutations = 9), 'mieco')
expect_inherits(da_wilcoxon(X, 's', late, split = 'when', pseudocount = 1), 'mieco')

# Arguments that a wrapper passes on: the start of a name, and none.
two <- rep(c('u', 'v'), n / 2)
expect_identical(no_mieco(da_test(X, 'ttest', two, pseudo = 1)), no_mieco(da_ttest(X, two, pseudocount = 1)))
expect_identical(no_mieco(dist_test(d, 'permanova', 'g', meta, perm = 9)), no_mieco(permanova(d, groups = 'g', data = meta, permutations = 9)))
expect_identical(no_mieco(da_test(X, 'ttest', two, NULL, NULL, c('u', 'v'), pseudocount = 1)), no_mieco(da_ttest(X, two, contrast = c('u', 'v'), pseudocount = 1)))
expect_identical(no_mieco(batch_correct(X, 'combat_seq', two, shrink = TRUE)), no_mieco(combat_seq(X, two, shrink = TRUE)))
expect_error(da_test(X, 'ttest', two, nothing = 1), '`da_ttest()` has no argument `nothing`.', fixed = TRUE, class = 'mieco_input_error')
expect_error(alpha_test(shan, 'wilcoxon', two, given = 'g', data = meta), class = 'mieco_input_error')

# alpha_gam(), whose fits are mgcv's, by alpha_test().
if (requireNamespace('mgcv', quietly = TRUE)) {
  expect_identical(alpha_test(shan, 'gam', 'age', meta), alpha_gam(shan, groups = 'age', data = meta))
  expect_identical(alpha_test(shan, 'gam', formula = ~ s(age) + g, data = meta, groups = 'g', conf_level = 0.9), alpha_gam(shan, ~ s(age) + g, meta, term = 'g', conf_level = 0.9))
  expect_error(alpha_test(shan, 'gam', 'nothing', meta), 'nothing')
}

# What "auto" chose is said by the function called: by a plot that computes, once; and
# where one of R's own functions records it.
said <- function (expr) { out <- character(0); withCallingHandlers(expr, message = function (m) { out <<- c(out, paste(m$fn, m$arg)); invokeRestart('muffleMessage') }); out }
expect_identical(said(aitchison(X)), 'aitchison pseudocount')
expect_identical(said(beta_div(X, 'aitchison')), 'beta_div pseudocount')
expect_identical(said(da_sensitivity(X, 'da_ttest', groups = 's', data = meta, norm = c('clr', 'log'))), 'da_ttest pseudocount')

# Forms of an argument that only R has: tapply()'s array; folds as text beside numbers;
# a table of slam's class that lacks the element `dimnames`; pairs as a function.
ord <- tapply(shan, meta$g, mean)
kr  <- alpha_kruskal(shan, 'g', meta, pairwise = TRUE)
expect_identical(pairwise_letters(kr, order_by = ord), pairwise_letters(kr, order_by = c(a = ord[['a']], b = ord[['b']], c = ord[['c']])))
fold <- data.frame(a = rep(c(1.5, 2, 3), 8), b = rep(c('x', 'y', 'z', 'w'), 6))
expect_identical(dim(splsda_tune(X, two, n_features = 2, folds = fold, n_axes = 1L)$folds), c(24L, 2L))
Z    <- replace(X, 13:24, 0L)
at   <- which(Z > 0, arr.ind = TRUE)
bare <- structure(list(i = unname(at[, 1L]), j = unname(at[, 2L]), v = Z[at], nrow = 24L, ncol = 8L), class = 'simple_triplet_matrix')
expect_identical(da_ttest(bare, two, split = meta$s, pseudocount = 1)$feature, da_ttest(unname(Z), two, split = meta$s, pseudocount = 1)$feature)
expect_identical(as.vector(bray(bare, pairs = function (i, j) j == i + 1L)), as.vector(bray(unname(Z), pairs = function (i, j) j == i + 1L)))
expect_identical(envfit(pcoa(d), stats::setNames(meta['age'], ''), permutations = 9)$variable, 'V1')

# Text beyond ASCII that has no mark of its encoding, in the C locale, comes back as it was.
local({
  old <- Sys.getlocale('LC_CTYPE')
  on.exit(suppressWarnings(Sys.setlocale('LC_CTYPE', old)))
  suppressWarnings(Sys.setlocale('LC_CTYPE', 'C'))
  odd <- rawToChar(as.raw(c(0x6e, 0xc3, 0xaf)))
  expect_identical(charToRaw(colnames(normalize(`colnames<-`(X, c(odd, 2:8)), 'percent'))[1L]), charToRaw(odd))
})

# A missing argument, in base R's words, with the user's call.
e <- tryCatch(filter_features(), error = identity)
expect_identical(conditionMessage(e), 'argument "counts" is missing, with no default')
expect_identical(e$call, quote(filter_features()))
# An error within an argument is that argument's; what R itself can't find, the user's call's.
e <- tryCatch(shannon(no_such_table), error = identity)
expect_identical(e$call, quote(shannon(no_such_table)))
e <- tryCatch(da_test(X, 'ttest', two, pseudocount = stop('mine')), error = identity)
expect_identical(conditionMessage(e), 'mine')
expect_identical(e$call, quote(da_test(X, 'ttest', two, pseudocount = stop('mine'))))
expect_error(shannon(rarefy(-X)), '`counts` must not contain negative values.', fixed = TRUE, class = 'mieco_input_error')

# Choices that are none, in mieco's words.
expect_error(permanova(d, 'g', meta, by = 'x'), "`by` must be one of 'overall', 'terms', 'margin', 'onedf'.", fixed = TRUE, class = 'mieco_input_error')
expect_error(alpha_wilcoxon(shan, two, strata = meta$s, strata_method = 'x'), "`strata_method` must be 'coin', 'within' or 'van_elteren'.", fixed = TRUE)
expect_error(phylo_signal(X, tr, meta, method = 'x'), "`method` must be one of 'pearson', 'spearman', 'kendall'.", fixed = TRUE)
expect_error(do.call(mantel_regression, c(list(d), stats::setNames(rep(list(d), 40), paste0('t', 1:40)))), '^Collinear terms', class = 'mieco_input_error')

# Names that a result has rows of its own by, and pairs of groups that would have the
# same name.
expect_identical(rownames(anosim(d, rep(c('Between', 'b'), 12L), permutations = 9)$ranks), c('Between groups', 'Between', 'b'))
for (fn in c('permanova', 'anosim', 'mrpp', 'permdisp'))
  expect_error(do.call(fn, list(d, groups = rep(c('a', 'a-b', 'b-c', 'c'), 6L), pairwise = TRUE, permutations = 9)), 'Two pairs of groups have the same name', fixed = TRUE, class = 'mieco_input_error', info = fn)
e <- tryCatch(permanova(d, ~ g + Residual, cbind(meta, Residual = 1:24), by = 'terms', permutations = 9), error = identity)
expect_identical(e[c('arg', 'columns')], list(arg = 'data', columns = 'Residual'))
expect_error(rarefy(X * 1e8, 30), "A sample of more than 2147483647 observations can't be rarefied: ", class = 'mieco_input_error')
expect_error(diablo_tune(`names<-`(rep(list(X), 8), letters[1:8]), two, n_features = 1:7, n_axes = 1L), 'more than 1,000,000 combinations')

# A table, or distances, of any size are read where they are: history has their names.
expect_identical(attr(permanova(d ~ g, data = meta, permutations = 9), '.mieco')$history[[1L]]$fn, 'bray')
expect_identical(attr(philr_distance(rarefy(X + 1L, 100), tr), '.mieco')$norm, c('rarefy', 'philr'))

# Columns without names, or with a missing one, crashed R (a NULL that was compared).
named <- meta[c('age', 'g')]
lost  <- list(unnamed = unname(named), missing = `names<-`(named, c('age', NA)), blank = `names<-`(named, c('age', '')))
for (nm in names(lost)) {
  expect_inherits(tryCatch(alpha_lm(shan, ~ age, lost[[nm]]), mieco_input_error = function (e) structure(1, class = 'mieco')), 'mieco', info = nm)
  expect_inherits(envfit(pcoa(d), lost[[nm]], permutations = 9), 'mieco', info = nm)
  expect_inherits(suppressWarnings(forward_select(d, data = lost[[nm]], permutations = 9)), 'mieco', info = nm)
  expect_error(cross_assoc(X, lost[[nm]]), 'is not numeric', class = 'mieco_input_error', info = nm)
  expect_identical(names(filter_features(as.data.frame(X)[1:2], prevalence = 0.01)), c('f1', 'f2'))
  expect_identical(names(filter_features(lost[[nm]][1L], prevalence = 0.01)), names(lost[[nm]][1L]), info = nm)
}
