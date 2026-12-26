# principal_response_curves(), as the C core runs it by name (native_call(),
# R/native_call.r) against the R function: the same object, its attributes in the
# same order, the same errors, warnings and messages (plans/core_call.md, "Family
# B7, as built").
source('../native_forms.r', local = TRUE)
expect_true('principal_response_curves' %in% native_functions())
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)
prc   <- function (...) c(list('principal_response_curves'), list(...))

# Fixed numbers, not R's generator: 12 plots of 3 treatments at 4 times, 6 features.
n <- 48L; D <- 6L
X    <- matrix((1:(D * n) * 7919L) %% 31L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
meta <- data.frame(row.names = rownames(X), dose = rep(c('low', 'none', 'high'), each = 16), week = rep(c(1, 2, 10, 4), 12), plot = rep(sprintf('p%02d', 12:1), each = 4), one = 'a', two = rep(c(FALSE, TRUE), each = 24),
                   hole = replace(rep(c('b', 'a'), 24), 7L, NA), num = rep(c(10, 0, 2.5), each = 16), mixed = rep(c('u', 'v', 'v'), 16), stringsAsFactors = FALSE)
meta$fac  <- factor(meta$dose, levels = c('none', 'x', 'low', 'high'))
meta$rank <- factor(meta$dose, levels = c('none', 'low', 'high'), ordered = TRUE)
meta$month <- factor(rep(c('d', 'c', 'b', 'a'), 12), levels = c('d', 'b', 'z', 'a', 'c'))
X[meta$dose == 'high' & meta$week > 1, 2L] <- X[meta$dose == 'high' & meta$week > 1, 2L] + 40L
vars   <- c(as.list(stats::setNames(nm = names(meta))), list(values = meta$dose, named = stats::setNames(meta$dose, rev(rownames(X))), few = c('a', 'b'), lost = 'z', null = NULL, na = NA, list = list(1), all_na = rep(NA, n)))
tables <- c(native_tables(X), native_objects(X, meta))

agree(lapply(tables, function (x) prc(counts = x, treatment = meta$dose, time = meta$week, permutations = 9)))
agree(lapply(native_turned(native_tables(X)), function (x) prc(counts = x, treatment = 'dose', time = 'week', data = meta, margin = 2L, permutations = 9, norm = 'hellinger', n_axes = 2)))
for (a in c('treatment', 'time', 'strata', 'plots')) agree(native_cases('principal_response_curves', list(counts = X, treatment = 'dose', time = 'week', data = meta, permutations = 9), a, vars), info = a)
for (a in setdiff(names(formals(principal_response_curves)), c('counts', 'treatment', 'time', 'data', 'strata', 'plots', 'permutations')))
  agree(native_cases('principal_response_curves', list(counts = X, treatment = 'dose', time = 'week', data = meta, permutations = 9, norm = 'log'), a, NATIVE_BAD[setdiff(names(NATIVE_BAD), 'numbers')]), info = a)
agree(native_cases('principal_response_curves', list(counts = X, treatment = 'dose', time = 'week', data = meta), 'permutations', list(none = 0, one = 1, two = 2L, text = 'a', null = NULL, half = 1.5, minus = -1, matrix = rbind(n:1, 1:n), bad = matrix(1, 2, n), small = matrix(1:4, 2))))
agree(native_cases('principal_response_curves', list(counts = X, treatment = 'fac', time = 'month', data = meta, permutations = 5), 'control', list(low = 'low', factor = factor('high', levels = c('q', 'high')), unused = 'x', lost = 'z', two = c('low', 'high'), na = NA, number = 1)))
agree(lapply(stats::setNames(nm = c('sites', 'spec', 'form', 'cov', 'SYM', 's', 'cont', 'x')), function (s) prc(counts = X, treatment = 'dose', time = 'week', data = meta, scaling = s, n_axes = 3, permutations = 0)))
agree(lapply(list(one = 1, two = 2L, three = 3, four = 4), function (s) prc(counts = X, treatment = 'dose', time = 'week', data = meta, scaling = s, permutations = 0)))
for (m in c('none', 'percent', 'clr', 'log', 'chisq', 'binary', 'x')) agree(list(plain = prc(counts = X, treatment = 'dose', time = 'week', data = meta, norm = m, permutations = 19, seed = 4), given = prc(counts = X, treatment = 'num', time = 'week', data = meta, norm = m, pseudocount = 1, permutations = 0), ones = prc(counts = X + 1L, treatment = 'two', time = 'week', data = meta, norm = m, permutations = 0)), info = m)
agree(list(
  plots = prc(counts = X, treatment = 'dose', time = 'week', data = meta, plots = 'plot', permutations = 29, seed = 2), none = prc(counts = X, treatment = 'dose', time = 'week', data = meta, plots = 'plot', permutations = 0), strata = prc(counts = X, treatment = 'dose', time = 'week', data = meta, strata = 'mixed', permutations = 29),
  both = prc(counts = X, treatment = 'dose', time = 'week', data = meta, strata = 'mixed', plots = 'plot'), matrix = prc(counts = X, treatment = 'dose', time = 'week', data = meta, strata = 'mixed', permutations = rbind(n:1)), given = prc(counts = X, treatment = 'dose', time = 'week', data = meta, permutations = rbind(n:1, 1:n)),
  uneven = prc(counts = X[-1L, ], treatment = 'dose', time = 'week', data = meta, plots = 'plot'), changes = prc(counts = X, treatment = 'mixed', time = 'week', data = meta, plots = 'plot', permutations = 9), once = prc(counts = X, treatment = 'dose', time = 'one', data = meta, permutations = 9),
  gaps = prc(counts = X[!(meta$dose == 'low' & meta$week == 2), ], treatment = 'dose', time = 'week', data = meta, permutations = 9, n_axes = 9), lost = prc(counts = X[!(meta$dose == 'high' & meta$week == 2), ], treatment = 'dose', time = 'week', data = meta, permutations = 9, n_axes = 2, control = 'low'),
  tight = prc(counts = X[c(1:4, 17:20), ], treatment = 'dose', time = 'week', data = meta, permutations = 9), small = prc(counts = X[1:2, ], treatment = 'dose', time = 'week', data = meta), flat = prc(counts = X * 0 + 1, treatment = 'dose', time = 'week', data = meta, permutations = 9),
  one = prc(counts = X[, 1L, drop = FALSE], treatment = 'dose', time = 'week', data = meta, n_axes = 2, permutations = 9), bare = prc(counts = unname(X), treatment = meta$dose, time = meta$week, permutations = 9), twice = prc(counts = `rownames<-`(X, rep('a', n)), treatment = meta$dose, time = meta$week, permutations = 9),
  missing = list('principal_response_curves'), counts = prc(treatment = meta$dose, time = meta$week), time = prc(counts = X, treatment = meta$dose), again = prc(counts = normalize(X, 'clr'), treatment = 'dose', time = 'week', data = meta, norm = 'clr')))
