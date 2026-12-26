# The batch corrections, as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: the same object, its attributes in the
# same order, the same errors, warnings and messages (plans/core_call.md, "Family
# B7, as built").
source('../native_forms.r', local = TRUE)
fns <- c('combat', 'combat_seq', 'mmuphin', 'conqur')
expect_true(all(c(fns, 'batch_correct', 'conqur_tune', 'percentile_norm') %in% native_functions()))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)

# Fixed numbers, not R's generator: 24 samples of 3 batches, 8 features.
n <- 24L; D <- 8L
X    <- matrix((1:(D * n) * 7919L) %% 31L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
X[X > 24L] <- 0L; X[1:8, 2L] <- X[1:8, 2L] + 9L; X[1:8, 3L] <- 0L; X[9:16, 4L] <- 3L
meta <- data.frame(
  row.names = rownames(X), run = rep(c('b', 'a', 'c'), each = 8), two = rep(c('y', 'x'), 12), age = ((1:n * 37) %% 53) / 4, sex = rep(c('m', 'f', 'f'), 8), one = 'a', single = rep(c('x', 'y', 'z'), c(1, 11, 12)),
  hole = replace(rep(c('b', 'a'), each = 12), 7L, NA), gap = replace(1:n / 2, 3:4, NA), num = rep(c(10, 9, 2.5), each = 8), same = rep(c(1, 5, 5), each = 8), stringsAsFactors = FALSE )
meta$fac  <- factor(meta$run, levels = c('c', 'none', 'a', 'b'))
meta$flag <- meta$two == 'x'
vars <- c(as.list(stats::setNames(nm = names(meta))), list(
  values = meta$run, named = stats::setNames(meta$run, rev(rownames(X))), factor = meta$fac, few = c('a', 'b'), lost = 'z', null = NULL, na = NA, all_na = rep(NA, n), list = list(1), numbers = meta$num, each = 1:n ))
forms <- list(age = ~ age, sex = ~ sex, both = ~ sex * age, text = '~ sex + age', bare = 'sex', none = ~ 1, null = NULL, two = age ~ sex, confounded = ~ same, twice = ~ sex + I(sex == 'm'), gap = ~ gap, lost = ~ zz, one = ~ one, fac = ~ two + fac, bad = '~ (', na = NA_character_, number = 1, words = c('a', 'b'), poly = ~ poly(age, 2), log = ~ log(age + 1))
tables <- c(native_tables(X), native_objects(X, meta))
levels3 <- list(a = 'a', first = 'b', factor = factor('c', levels = c('q', 'c')), lost = 'z', na = NA, two = c('a', 'b'), number = 1, null = NULL, list = list('a'), none = character(0))

for (fn in fns) {
  agree(lapply(tables, function (x) list(fn, counts = x, batch = meta$run)), info = fn)
  agree(lapply(native_turned(native_tables(X)), function (x) list(fn, counts = x, batch = 'run', data = meta, formula = ~ sex, margin = 2L)), info = fn)
  agree(native_cases(fn, list(counts = X, data = meta), 'batch', vars), info = fn)
  agree(native_cases(fn, list(counts = unname(X)), 'batch', vars), info = fn)
  agree(lapply(forms, function (f) list(fn, counts = X, batch = 'run', formula = f, data = meta)), info = fn)
  agree(lapply(forms[c('age', 'gap', 'none', 'null', 'number')], function (f) list(fn, counts = X, batch = meta$run, formula = f)), info = fn)
  agree(lapply(list(turned = meta[n:1, ], bare = `rownames<-`(meta, NULL), few = meta[-1L, ], matrix = as.matrix(meta[c('run', 'two')]), list = as.list(meta), text = 'a'), function (d) list(fn, counts = X, batch = 'run', formula = ~ two, data = d)), info = fn)
  for (a in setdiff(names(formals(get(fn))), c('counts', 'batch', 'formula', 'data', 'ref_batch', 'taus', 'delta')))
    agree(native_cases(fn, list(counts = X, batch = meta$run), a, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (a %in% c('tol', 'max_iters')) c('half', 'whole'))]), info = paste(fn, a))
  agree(list(none = list(fn), counts = list(fn, counts = X), minus = list(fn, counts = X - 1, batch = meta$run), na = list(fn, counts = replace(X, 1L, NA), batch = meta$run), real = list(fn, counts = X / 2, batch = meta$run),
             zeros = list(fn, counts = X * 0, batch = meta$run), pct = list(fn, counts = normalize(X, 'percent'), batch = meta$run), again = list(fn, counts = suppressMessages(combat(X, meta$run)), batch = meta$run), one = list(fn, counts = X[, 1L, drop = FALSE], batch = meta$run)), info = fn)
}

# combat() ----------------------------------------------------------------------
for (norm in c('none', 'clr', 'log')) agree(list(
  plain = list('combat', counts = X, batch = 'run', data = meta, formula = ~ age, norm = norm), pc = list('combat', counts = X, batch = 'run', data = meta, norm = toupper(norm), pseudocount = 1), ones = list('combat', counts = X + 1L, batch = 'two', data = meta, norm = norm),
  again = list('combat', counts = normalize(X, 'clr'), batch = 'two', data = meta, norm = norm), mean = list('combat', counts = X, batch = 'run', data = meta, norm = norm, mean_only = TRUE, ref_batch = 'a'), free = list('combat', counts = X, batch = 'run', data = meta, norm = norm, parametric = FALSE),
  zeros = list('combat', counts = X * 0, batch = 'run', data = meta, norm = norm), minus = list('combat', counts = X - 1, batch = 'run', data = meta, norm = norm), few = list('combat', counts = X, batch = 'run', data = meta, norm = norm, max_iters = 1, tol = 1e-12)), info = norm)
for (fn in c('combat', 'conqur')) agree(native_cases(fn, list(counts = X, batch = meta$run), 'ref_batch', levels3), info = fn)
agree(list(single = list('combat', counts = X, batch = 'single', data = meta), quiet = list('combat', counts = X, batch = 'single', data = meta, mean_only = TRUE), bare = list('combat', counts = unname(X), batch = meta$run, parametric = FALSE)))

# combat_seq(), mmuphin() ---------------------------------------------------------
agree(unlist(lapply(list(NULL, 3, 5L, 100), function (k) list(
  both = list('combat_seq', counts = X, batch = 'run', data = meta, shrink = TRUE, shrink_disp = TRUE, n_shrink_features = k, seed = 5L), gamma = list('combat_seq', counts = X, batch = 'two', data = meta, formula = ~ age, shrink = TRUE, n_shrink_features = k))), recursive = FALSE))
agree(list(absent = list('combat_seq', counts = cbind(replace(X[, 1L], 1:8, 0), replace(X[, 1L], 9:16, 0)), batch = 'run', data = meta), low = list('combat_seq', counts = replace(X, 1:8 + rep(0:7 * n, each = 8), 1), batch = 'run', data = meta), small = list('combat_seq', counts = X, batch = 'each', data = cbind(meta, each = 1:n)),
           full = list('combat_seq', counts = X, batch = 'two', data = meta, formula = ~ age + sex)))
agree(list(share = list('mmuphin', counts = X / 100, batch = 'run', data = meta), half = list('mmuphin', counts = X / 2, batch = 'two', data = meta), zero = list('mmuphin', counts = X, batch = 'run', data = meta, pseudocount = 0), fit = list('mmuphin', counts = X, batch = 'run', data = meta, pseudocount = 0, zero_inflation = FALSE),
           full = list('mmuphin', counts = X + 1, batch = 'run', data = meta, pseudocount = 0, zero_inflation = FALSE), sparse = list('mmuphin', counts = tables[['slam']], batch = meta$run, pseudocount = 0, zero_inflation = FALSE), alone = list('mmuphin', counts = X * outer(meta$run == 'a', 1:D > 0), batch = 'run', data = meta),
           bad = list('mmuphin', counts = X * outer(meta$run != 'a', rep(TRUE, D)) + outer(meta$run == 'a', 1:D == 1), batch = 'run', data = meta), few = list('mmuphin', counts = X, batch = 'run', data = meta, max_iters = 1, tol = 1e-12)))

# conqur(), conqur_tune() -------------------------------------------------------------
Y  <- X; Y[Y > 0 & (1:length(Y)) %% 3 == 0] <- 0L
kt <- list(counts = Y, batch = 'two', data = meta, taus = c(0.2, 0.5, 0.8), seed = 3)
for (x in list(list(), list(quantile_type = 'lasso'), list(quantile_type = 'lasso', lambda_quantile = '2p/logn'), list(quantile_type = 'composite'), list(simple_match = TRUE), list(logistic_lasso = TRUE), list(logistic_lasso = TRUE, libsize = TRUE), list(interpolate = TRUE, delta = 0.3), list(libsize = TRUE), list(logistic_lasso = TRUE, n_folds = 3)))
  agree(list(plain = c(list('conqur'), kt, x), covariate = c(list('conqur'), kt, x, list(formula = ~ sex + age)), three = c(list('conqur'), utils::modifyList(kt, list(batch = 'run', ref_batch = 'c')), x)), info = names(x))
agree(native_cases('conqur', kt, 'taus', c(NATIVE_BAD, list(turned = c(0.9, 0.1, 0.1), one = 1, zero = 0))))
agree(native_cases('conqur', kt, 'delta', c(NATIVE_BAD, list(small = 0.1))))
kt$cpus <- 1L
agree(list(plain = c(list('conqur_tune'), kt), ref = c(list('conqur_tune'), kt, list(ref_batch = 'x', quantile_type = 'standard')), three = c(list('conqur_tune'), utils::modifyList(kt, list(batch = 'run')), list(simple_match = TRUE)),
           lasso = c(list('conqur_tune'), kt, list(quantile_type = c('lasso', 'composite', 'lasso'), lambda_quantile = c('2p/n', '2p/logn'), logistic_lasso = c(TRUE, FALSE), interpolate = c(FALSE, TRUE), prevalence = c(0, 0.6, 1))),
           narrow = c(list('conqur_tune'), kt, list(prevalence = c(0.5, 0.6))), outside = c(list('conqur_tune'), kt, list(prevalence = c(0.01, 0.02))), bare = c(list('conqur_tune'), utils::modifyList(kt, list(counts = unname(Y), data = NULL, batch = meta$two)))))
kt$prevalence <- c(0, 0.5, 1); kt$quantile_type <- 'standard'; kt$simple_match <- FALSE
for (a in setdiff(names(formals(conqur_tune)), c('counts', 'batch', 'formula', 'data', 'ref_batch', 'cpus'))) agree(native_cases('conqur_tune', kt, a, NATIVE_BAD[setdiff(names(NATIVE_BAD), 'numbers')]), info = a)
agree(native_cases('conqur_tune', utils::modifyList(kt, list(batch = 'run')), 'ref_batch', levels3[names(levels3) != 'first']))
agree(native_cases('conqur_tune', kt, 'prevalence', list(down = c(0.5, 0.1), same = c(0.1, 0.1, 0.4), over = c(0, 2), one = 0.4, na = c(NA, 1))))

# batch_correct() ---------------------------------------------------------------------
ids <- c(fns, 'percentile_norm', 'ComBat', 'com', 'combatseq', 'Mmuphin', 'zicombat', 'perc', 'con', 'quantile', 'x', '', NA)
agree(lapply(stats::setNames(nm = ids), function (m) list('batch_correct', counts = X, method = m, batch = 'run', data = meta)))
agree(lapply(stats::setNames(nm = c(fns, 'percentile_norm')), function (m) list('batch_correct', counts = X, method = m, batch = meta$run, formula = ~ sex, data = meta)))
agree(c(native_cases('batch_correct', list(counts = X, batch = meta$run), 'method', NATIVE_BAD), list(
  none = list('batch_correct'), alone = list('batch_correct', counts = X, method = 'combat'), dots = list('batch_correct', counts = X, method = 'combat', batch = 'run', data = meta, mean_only = TRUE, norm = 'clr'),
  pn = list('batch_correct', counts = X, method = 'percentile_norm', batch = 'two', data = meta, groups = 'sex', control = 'f', min_controls = 2), nobatch = list('batch_correct', counts = X, method = 'percentile_norm', data = meta, groups = 'sex', control = 'f'))))
