# The linear and mixed models as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: alpha_lm(), da_lm(), backward_select()
# and alpha_clme(). The same object, its attributes in the same order, the same
# errors, warnings and messages (plans/core_call.md, "Parity is the test").
# native_differ() is in helper.r. The validation tier has thousands of random calls.

fns <- c('alpha_lm', 'da_lm', 'backward_select', 'alpha_clme')
expect_true(all(fns %in% native_functions()))

# Each of the lists of arguments `args`, with the others.
agree <- function (fn, args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(args, function (a) c(list(fn), a, more[setdiff(names(more), names(a))]))
  names(cases) <- paste(seq_along(cases), names(cases))
  expect_identical(native_differ(cases), character(0), info = paste(fn, info))
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))
code <- function (txt) stats::as.formula(txt, env = globalenv())


# Fixed numbers, not R's generator: 36 samples of 12 subjects.
n    <- 36L
wave <- function (k, m = 97) ((seq_len(n) * k) %% m) / m
meta <- data.frame(
  row.names = sprintf('S%02d', seq_len(n)),
  g     = rep(c('b', 'a', 'c'), n / 3), h = factor(rep(c('u', 'v'), each = n / 2), levels = c('v', 'w', 'u')), day = rep(c(0, 3, 7, 14), n / 4), age = round(20 + 40 * wave(31)),
  id    = rep(1:12, each = 3), used = rep(c(TRUE, FALSE, FALSE, TRUE), n / 4), when = as.Date('2024-02-28') + rep(0:5, 6), s = rep(c('gut', 'skin'), c(20, 16)),
  same  = 'all', gap = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA), hole = replace(wave(7), 3L, NA), dose = factor(rep(c('none', 'low', 'high'), each = 12), levels = c('none', 'low', 'high')),
  `Body Site` = rep(c('p', 'q', 'r', 'q'), n / 4), check.names = FALSE, stringsAsFactors = FALSE )
Y <- cbind(shannon = 2 + wave(13) + (meta$g == 'a') / 2 + wave(5)[meta$id], observed = round(50 * wave(29)) + meta$day, odd = wave(41) * wave(3))
rownames(Y) <- rownames(meta)
Y[4L, 3L]   <- NA
X <- matrix((seq_len(6L * n) * 7919L) %% 41L, n, 6L, dimnames = list(rownames(meta), paste0('f', 1:6)))
X[X < 6L]    <- 0L
X[1:12, 2L]  <- 0L


# Formulas, what is tested, and by what ======================================

formulas <- c(
  '~ g', '~ g * day', '~ g + age + (1 | id)', '~ g * day + (day | id)', '~ g + day + (day || id)', '~ g + splines::ns(day, 2) + (1 | id)', '~ 0 + g + age', '~ age * day', '~ 1', 'g',
  'g + age', '~ `Body Site` * age', 'Body Site', 'y ~ g + age', '~ log(age) + h', '~ .', '~ g + when', '~ factor(day) + g', '~ g + I(2 * age) + age', '~ (g + h)^2 - g', '~ g:h',
  '~ g + s(day)', '~ te(day, age)', '~ mgcv::s(day, k = 3) + g', '~ g + rank(age)', '~ g + nothing', '~ g + same', '~ g + gap', '~ hole', '~ g + (1 | nothing)', '~ g + (1 | g)', '~ id + (1 | g)',
  '~ g + (g | id)', '~ g + (0 + day | id)', '~ (1 | id)', '~ g + (1 | id) + (1 | s)', '~ g + (1 | same)', '~ g + (when | id)', '~ g + (', '', '~ g + offset(age)', '~ g + Condition(age)', '~ a ~ b' )
for (by in MI_BY <- c('terms', 'margin', 'joint', 'overall', 'onedf', 'random')) for (st in c('f', 'lrt', 'wald')) {
  cases <- each('formula', formulas)
  agree('alpha_lm', cases, x = Y, data = meta, by = by, statistic = st, info = paste(by, st))
  agree('da_lm', cases[c(1:6, 13, 18, 29)], counts = X, data = meta, by = by, statistic = st, info = paste(by, st))
}
objects <- lapply(Filter(function (f) grepl('~', f) && !is.null(tryCatch(str2lang(f), error = function (e) NULL)), formulas), code)
agree('alpha_lm', each('formula', objects), x = Y, data = meta, term = 'g')
agree('alpha_lm', each('formula', formulas), x = Y[, 1L], data = meta, reml = FALSE, pairwise = TRUE, term = 'g')
odd <- list(null = NULL, na = NA_character_, two = c('~ g', '~ h'), number = 1, list = list(~ g), call = quote(g + h), named = c(a = '~ g'), long = code(paste('~', paste0('I(age * ', 1:90 / 7, ')', collapse = ' + '))))
for (fn in c('alpha_lm', 'da_lm', 'backward_select', 'alpha_clme')) agree(fn, lapply(each('formula', odd), function (a) c(stats::setNames(list(if (fn == 'da_lm') X else Y), if (fn == 'da_lm') 'counts' else 'x'), a)), data = meta)

# A formula's environment is the caller's, in every part of the result.
f <- ~ g + (1 | id)
expect_true(native_agrees('alpha_lm', list(x = Y, formula = f, data = meta)))
expect_true(native_agrees('backward_select', list(x = Y, formula = f, data = meta)))


# Means, slopes and pairs ====================================================

ats <- list(
  number = 7, several = c(14, 0, 14), int = 3L, days = list(day = c(7, 28)), age = list(age = 40), two = list(day = 7, age = c(30, 50)), level = list(h = 'u'), levels = list(h = c('u', 'v', 'u')),
  unused = list(h = 'w'), other = list(h = 'z'), own = list(g = 'a'), none = list(nobody = 1), text = list(day = 'a'), inf = list(day = Inf), flag = list(used = TRUE), empty = list(), bare = list(1),
  twice = list(day = 1, day = 2), na = list(day = NA), frame = data.frame(day = 1), string = 'a', missing = NA_real_, infinite = Inf, matrix = matrix(1), nothing = numeric(0), null = NULL )
models <- c('~ g * day', '~ g * day + age', '~ g * h + day', '~ g * h * day + (1 | id)', '~ g * day + (day | id)', '~ g * ns(day, 2) + h', '~ g + age + used', '~ h * day * age', '~ g + when')
for (m in models) {
  for (more in list(list(), list(pairwise = TRUE), list(trend = 'day'), list(pairwise = TRUE, trend = 'day', statistic = 'wald')))
    agree('alpha_lm', lapply(each('at', ats), c, more), x = Y, formula = m, data = meta, term = if (grepl('g', m)) 'g' else 'h', info = paste(m, names(more)))
  agree('da_lm', lapply(each('at', ats[1:8]), c, list(pairwise = TRUE)), counts = X, formula = m, data = meta, term = if (grepl('g', m)) 'g' else 'h', info = m)
}
agree('alpha_lm', lapply(each('trend', list('day', 'age', 'g', 'nobody', '', NA_character_, c('day', 'age'), 1, NULL, c(x = 'day'))), c, list(at = 7)), x = Y, formula = '~ g * day + age', data = meta, term = 'g')
agree('alpha_lm', each('groups', c('day', 'g', 'when', 'used')), x = Y, data = meta, pairwise = TRUE, at = 7)
own <- stats::setNames(meta[c('g', 'day', 'day')], c('g', 'estimate', 'z'))
for (v in c('estimate', 'z')) agree('alpha_lm', list(list(at = stats::setNames(list(1), v))), x = Y, formula = paste('~ g *', v), data = own, term = 'g')
for (st in c('f', 'wald')) for (side in c('two.sided', 'less', 'greater')) for (model in c('~ g * day', '~ g * day + (1 | id)', '~ g * day + (day | id)')) {
  agree('alpha_lm', list(coef = list(by = 'onedf'), means = list(pairwise = TRUE), slopes = list(trend = 'day', p_adjust = 'BH', pairwise = TRUE)),
        x = Y, formula = model, data = meta, term = 'g', statistic = st, alternative = side, mu = 0.3, conf_level = 0.9, info = paste(st, side, model))
  agree('da_lm', list(coef = list(), means = list(pairwise = TRUE, by = 'margin')), counts = X, formula = model, data = meta, term = 'g', statistic = st, alternative = side, mu = -1, info = paste(st, side, model))
}


# Forms of the input =========================================================

xs <- list(
  matrix = Y, bare = unname(Y), frame = as.data.frame(Y), vector = Y[, 1L], ints = round(10 * Y), none = Y[0L, ], one = Y[1L, , drop = FALSE], text = matrix('a', n, 1L), flags = Y > 1, missing = replace(Y, TRUE, NA),
  gone = replace(Y, cbind(1:34, 1L), NA), constant = Y * 0 + 1, inf = replace(Y, 1L, Inf), twice = `colnames<-`(Y, c('a', 'b', 'a')), blank = `colnames<-`(Y, c('', NA, 'a')), same = `rownames<-`(Y, rep('a', n)),
  turned = Y[n:1, ], others = `rownames<-`(Y, paste0('T', 1:n)), fewer = Y[5:30, ], alpha = suppressMessages(alpha_div(X, 'shannon')), list = list(1, 2), null = NULL )
for (fn in c('alpha_lm', 'backward_select', 'alpha_clme')) for (m in c('~ dose + age', '~ dose + age + (1 | id)')) {
  agree(fn, each('x', xs), formula = m, data = meta, info = m)
  agree(fn, each('x', xs), formula = m, data = `rownames<-`(meta, NULL), info = m)
}
agree('alpha_lm', each('x', xs), formula = '~ g * day + (day | id)', data = meta, pairwise = TRUE, term = 'g', at = 7)
datas <- list(
  turned = meta[n:1, ], less = meta[-(3:4), ], short = `rownames<-`(meta, NULL)[-1L, ], sample = `rownames<-`(cbind(.sample = rev(rownames(meta)), meta[n:1, ]), NULL), matrix = as.matrix(meta[c('g', 'gap')]),
  numbers = as.matrix(meta[c('day', 'age')]), vector = stats::setNames(meta$g, rownames(meta)), factor = meta$h, list = as.list(meta), null = NULL, empty = meta[0L, ], none = meta[0L], text = 'a' )
for (g in c('g', 'gap', 'day', 'group', 'nobody')) {
  agree('alpha_lm', each('data', datas), x = Y, groups = g, info = g)
  agree('da_lm', each('data', datas), counts = X, groups = g, info = g)
  agree('alpha_clme', each('data', datas), x = Y, groups = g, n_bootstraps = 5, info = g)
}
groups <- list(
  text = meta$g, factor = meta$h, number = meta$day, date = meta$when, flag = meta$used, named = stats::setNames(meta$g, rev(rownames(meta))), named_numbers = stats::setNames(meta$day, rownames(meta)),
  dose = meta$dose, twice = stats::setNames(meta$g, rep('a', n)), short = meta$g[-1L], na = replace(meta$g, 2L, NA), all_na = rep(NA, n), one = 'a', same = meta$same, list = as.list(meta$g), matrix = matrix(meta$g), null = NULL, formula = ~ g )
for (y in list(Y, unname(Y))) {
  agree('alpha_lm', each('groups', groups), x = y)
  agree('alpha_lm', each('groups', groups), x = y, data = meta, pairwise = TRUE)
  agree('alpha_clme', each('groups', groups), x = y, n_bootstraps = 5)
}
for (y in list(X, unname(X))) for (d in list(NULL, meta, `rownames<-`(meta, NULL))) agree('da_lm', each('groups', groups), counts = y, data = d)
agree('alpha_lm', each('groups', groups), x = Y, data = cbind(meta, group = 1))
agree('alpha_lm', list(both = list(term = 'g', groups = 'g'), all = list(term = 'g', groups = 'g', formula = ~ g), groups = list(formula = ~ g, groups = 'g'), term = list(term = 'g'), number = list(formula = ~ g, term = 1),
                       log = list(formula = '~ log(age)', term = 'log(age)'), pair = list(formula = '~ g:h', term = 'g:h'), site = list(formula = '~ `Body Site`', term = 'Body Site')), x = Y, data = meta)

# Tables, norms, and zeros replaced.
tables <- list(
  doubles = X + 0, bare = unname(X), twice = `colnames<-`(X, c('a', 'a', 'b', 'c', 'b', 'd')), na_cols = `colnames<-`(X, c('a', NA, 'b', 'c', NA, 'd')), one = X[, 1L, drop = FALSE], zeros = X * 0, constant = X * 0 + 3,
  empty = replace(X, row(X) == 5L, 0L), frame = as.data.frame(X), missing = replace(X, 3L, NA), negative = replace(X, 3L, -1L), percent = normalize(X, 'percent'), vector = X[, 1L], text = matrix('a', n, 2L), null = NULL,
  moxi = moxi_object(X, data = meta), absent = cbind(X, f7 = 0L) )
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE))   tables$slam <- slam::as.simple_triplet_matrix(X)
for (m in c('~ g + age', '~ g + age + (1 | id)', '~ g + day + (day | id)')) agree('da_lm', each('counts', tables), formula = m, data = meta, by = 'margin', info = m)
agree('da_lm', each('counts', tables), groups = 'g', data = meta, split = 's', norm = 'percent')
for (norm in c('none', 'percent', 'rclr', 'log', 'css', 'rle_poscounts', 'chisq')) agree('da_lm', list(
  plain = list(), mixed = list(formula = '~ g + (1 | id)', groups = NULL), zeros = list(zeros = 'sq'), both = list(zeros = 'czm', pseudocount = 1), given = list(pseudocount = 0.25), turned = list(counts = t(X), margin = 2L)),
  counts = X, groups = 'g', data = meta, norm = norm, info = norm)


# Splits =====================================================================

small <- meta
small$g[small$s == 'gut' & small$g == 'a'] <- 'b'   # Another reference in one of the levels.
for (more in list(list(), list(by = 'margin'), list(pairwise = TRUE, term = 'g', at = 7), list(by = 'onedf', statistic = 'wald'), list(split_adjust = 'level', by = 'onedf'))) for (d in list(meta, small)) {
  forms <- each('formula', c('~ g * day', '~ g + (1 | id)', '~ g + s', '~ nothing', '~ g + day + (day | id)', '~ h'))
  agree('alpha_lm', lapply(forms, c, more), x = Y, data = d, split = 's')
  agree('da_lm', lapply(forms, c, more), counts = X, data = d, split = 's', norm = 'percent')
}
agree('alpha_clme', list(plain = list(), few = list(n_bootstraps = 100L), level = list(split_adjust = 'level'), none = list(p_adjust = 'none'), lrt = list(statistic = 'lrt'), all = list(patterns = c('increasing', 'umbrella', 'valley'))),
      x = Y, formula = '~ dose + age', data = transform(meta, dose = factor(rep(c('none', 'low', 'high'), 12), levels = c('none', 'low', 'high'))), n_bootstraps = 20, split = 's')
agree('alpha_clme', list(some = list(split = 'dose'), other = list(split = rep(c('p', 'q', 'r'), c(16, 16, 4)))), x = Y, formula = '~ day + age', term = 'day', data = meta, n_bootstraps = 20)


# The other arguments, and what is refused ===================================

bad <- list(
  null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE, flags = c(TRUE, FALSE), half = 0.5, zero = 0, one = 1, whole = 2L, inf = Inf,
  minus = -1, list = list(1), factor = factor('holm'), start = 'bonf', empty = '', upper = 'BH', named = c(a = TRUE), named_one = c(a = 1), side = c(a = 'less'), formula = y ~ x, matrix = matrix(TRUE), numbers = matrix(0.5),
  g = 'g', day = 'day', f = 'f', lrt = c(a = 'lrt'), wald = 'wald', choices = c('f', 'lrt', 'wald'), williams = 'williams', criteria = c('p_value', 'aic', 'bic'), aic = 'aic', bic = c(a = 'bic'), terms = c(a = 'terms'),
  joint = 'joint', tree = 'tree', keep = c('g', 'age'), pair = 'day:g', low = 'low', all = 'all', level = 'level', date = as.Date('2024-01-01'), big = 3e9 )
base <- list(
  alpha_lm        = list(x = Y, formula = '~ g * day', data = meta), da_lm = list(counts = X, formula = '~ g * day', data = meta),
  backward_select = list(x = Y[, 1:2], formula = '~ g * day + age + (1 | id)', data = meta), alpha_clme = list(x = Y[, 1:2], formula = '~ dose + age', data = meta, n_bootstraps = 5) )
for (fn in fns) for (a in setdiff(names(formals(fn)), c('x', 'counts', 'formula', 'data', 'at', 'zeros', 'split')))
  for (more in c(list(list()), if (fn %in% c('alpha_lm', 'da_lm')) list(list(pairwise = TRUE, term = 'g'), list(split = 's', by = 'onedf'))))
    # (Of a node beyond 2^31 - 1, R warns of the conversion too.)
    if (!a %in% names(more)) agree(fn, lapply(each(a, bad[setdiff(names(bad), if (a == 'nodes') c('inf', 'big'))]), c, more[setdiff(names(more), a)], base[[fn]][setdiff(names(base[[fn]]), a)]), info = paste(a, names(more)))
for (fn in fns) agree(fn, list(none = list(), cpus = list(cpus = 1L)))


# Selection, and patterns ====================================================

full <- c('~ g * day + age', '~ g * day + age + (1 | id)', '~ g + age + (day | id)', '~ g + (day || id)', '~ 0 + g + age', '~ 1 + (1 | id)', '~ 1', 'g', 'Body Site', '~ `Body Site` * age', '~ g + gap + hole', '~ .', '~ g + ns(day, 2)', 'y ~ g')
for (more in list(list(), list(statistic = 'lrt'), list(statistic = 'wald', reml = FALSE), list(criterion = 'aic'), list(criterion = 'bic', reml = FALSE), list(alpha = 1), list(alpha = 1e-9, alpha_random = 1), list(alpha_random = NULL, keep = 'g'),
                  list(alpha_random = 1, reml = FALSE), list(keep = c('day:g', 'age'), alpha = 1e-9)))
  agree('backward_select', each('formula', full), x = Y, data = meta, alpha = more$alpha %||% 0.05, statistic = more$statistic %||% c('f', 'lrt', 'wald'), info = names(more))
for (more in list(list(criterion = 'aic'), list(criterion = 'bic', keep = 'age'), list(alpha_random = 1, reml = FALSE), list(alpha_random = NULL, keep = 'g'), list(keep = c('day:g', 'age'), alpha = 1e-9)))
  agree('backward_select', lapply(each('formula', full), c, more), x = Y, data = meta, info = names(more))

lev      <- levels(meta$dose)
patterns <- list(
  'increasing', 'umbrella', 'valley', 'tree', c('tree_decreasing', 'decreasing'), c(up = 'increasing', up = 'umbrella', 'tree'), list(a = diff(diag(3)), 'decreasing'), `colnames<-`(diff(diag(3)), rev(lev)), diag(3), matrix(1, 1, 2),
  rbind(c(-1, 1, 0), c(1, 1, 0)), matrix('tree'), list(), character(0), NULL, 1, list(1), list(NULL), 'no', NA_character_, list(c('tree', 'umbrella')), data.frame(a = 1) )
nodes <- list(NULL, 1, 2:3, 'low', c('high', 'none', 'high'), 4, 0, 1.5, 'x', NA, NA_real_, character(0), TRUE, factor('low'))
for (nd in nodes) agree('alpha_clme', each('patterns', patterns), x = Y[, 1:2], groups = 'dose', data = meta, n_bootstraps = 5, nodes = nd, info = format(nd))
agree('alpha_clme', each('formula', c('~ dose + age + (1 | id)', '~ dose * age', '~ dose:age', '~ g', '~ log(age) + dose', '~ dose + (age | id)', '~ dose + (1 | nothing)', '~ day + g', '~ used', '~ when', '~ .', '~ h', '~ same')), x = Y, data = meta, n_bootstraps = 5)
agree('alpha_clme', each('formula', c('~ dose + age + (1 | id)', '~ day + g', '~ age')), x = Y, data = meta, n_bootstraps = 7L, var_equal = FALSE, statistic = 'lrt', seed = 5)


# A split whose levels have no term to test: a table without rows, as without `split`.
agree('da_lm', each('formula', c('~ 1', 'y ~ 1')), counts = X, data = meta, by = 'terms', split = 's')
expect_identical(nrow(da_lm(X, '~ 1', meta, by = 'terms', split = 's')), 0L)

# Too few samples for random slopes: a variance below zero, of which sqrt() warns.
few <- data.frame(day = c(7, 3, 1, 7, 3, 1, 7, 3), id = rep(1:3, length.out = 8), g = rep(c('a', 'b'), 4))
agree('alpha_lm', list(means = list(at = 2), pairs = list(pairwise = TRUE), wald = list(statistic = 'wald', at = 2)), x = matrix(c(-0.79, -1.94, 0.09, 1.99, -0.54, 0.38, 0.03, 1.67)), formula = '~ g + day + (day || id)', data = few, by = 'onedf', term = 'g')


# Any number of threads.
for (fn in fns) expect_identical(do.call(native_call, c(list(fn), base[[fn]], cpus = 1L)), do.call(native_call, c(list(fn), base[[fn]], cpus = 2L)), info = fn)
