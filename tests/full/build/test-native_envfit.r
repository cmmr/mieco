# envfit(), as the C core runs it by name (native_call(), R/native_call.r) against
# the R function: the same object, its attributes in the same order, the same
# errors, warnings and messages (plans/core_call.md, "Family B7, as built").
source('../native_forms.r', local = TRUE)
expect_true('envfit' %in% native_functions())
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)
fit   <- function (...) c(list('envfit'), list(...))

# Fixed numbers, not R's generator: 24 samples, 6 features.
n <- 24L; D <- 6L
X    <- matrix((1:(D * n) * 7919L) %% 31L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
meta <- data.frame(
  row.names = rownames(X), site = rep(c('gut', 'skin', 'oral'), 8), age = ((1:n * 37) %% 53) / 4, `Body Site` = rep(c('x', 'y'), each = 12), flag = rep(c(TRUE, FALSE, FALSE, TRUE), 6), one = 1, id = rownames(X), gap = replace(1:n / 2, 5L, NA),
  hole = replace(rep(c('b', 'a'), 12), 7L, NA), block = rep(1:4, 6), run = rep(c('r1', 'r2'), each = 12), whole = 1:n, stringsAsFactors = FALSE, check.names = FALSE )
meta$fac  <- factor(meta$site, levels = c('skin', 'none', 'oral', 'gut'))
meta$rank <- factor(meta$run, levels = c('r2', 'r1'), ordered = TRUE)
use  <- meta[c('site', 'age', 'Body Site', 'flag', 'fac')]
ord  <- pcoa(bray(X))
xy   <- matrix(c((1:48 * 29) %% 17), n, 2, dimnames = list(rownames(X), c('a', 'b')))
vars <- c(as.list(stats::setNames(nm = names(meta))), list(values = meta$site, named = stats::setNames(meta$site, rev(rownames(X))), few = c('a', 'b'), lost = 'z', null = NULL, na = NA, list = list(1), all_na = rep(NA, n), numbers = meta$block))

ords <- list(pcoa = ord, pca = pca(X), rda = rda(X, ~ site, meta), mds = mds(bray(X)), plain = xy, bare = unname(xy), frame = as.data.frame(xy), some = `colnames<-`(xy, c('', 'b')), ints = matrix((1:48 * 29L) %% 17L, n, 2), text = matrix('a', n, 2), words = data.frame(a = letters[1:n]),
             gap = replace(xy, 3L, NA), inf = replace(xy, 3L, Inf), nan = replace(unname(xy), 3:4, NaN), one = xy[, 1L, drop = FALSE], same = cbind(xy[, 1L], 2 * xy[, 1L]), flat = xy * 0, all_na = xy * NA, single = xy[1L, , drop = FALSE], none = xy[0L, ], few = xy[1:5, ], vector = 1:5, null = NULL, list = list(1), array = array(1:8, c(2, 2, 2)), three = cbind(xy, c = xy[, 1L] + xy[, 2L], d = 1:n))
agree(lapply(ords, function (o) fit(ord = o, data = use, permutations = 19)))
agree(lapply(ords[c('pcoa', 'plain', 'bare', 'gap', 'nan', 'few', 'same')], function (o) fit(ord = o, counts = X, permutations = 9)))
agree(lapply(ords[c('pcoa', 'gap', 'nan', 'bare')], function (o) fit(ord = o, data = use, na.rm = FALSE, permutations = 9)))
datas <- list(all = meta, use = use, turned = use[n:1, ], bare = `rownames<-`(use, NULL), few = use[-1L, ], more = rbind(use, extra = use[1L, ]), matrix = as.matrix(meta[c('age', 'block')]), words = as.matrix(meta[c('site', 'run')]), unnamed = unname(as.matrix(meta[c('age', 'block')])), vector = meta$age, factor = meta$fac,
              named = stats::setNames(meta$site, rev(rownames(X))), twice = stats::setNames(meta$age, rep('a', n)), flag = meta$flag, gap = meta[c('gap', 'site')], gaps = meta[c('gap', 'hole')], hole = meta$hole, list = as.list(use), text = 'a', one = meta['one'], ids = meta[c('one', 'id')], six = stats::setNames(meta[rep('one', 6)], paste0('v', 1:6)),
              none = meta[0L], empty = meta[0L, ], dates = data.frame(d = as.Date('2024-01-01') + 1:n), inf = data.frame(a = c(Inf, 2:n), b = c(1, -Inf, 3:n)), wide = data.frame(a = I(xy)), sample = cbind(.sample = rownames(X), `rownames<-`(use, NULL)), array = array(1:8, c(2, 2, 2)))
agree(lapply(datas, function (d) fit(ord = ord, data = d, permutations = 9)))
agree(lapply(datas, function (d) fit(ord = xy, data = d, counts = X, permutations = 9)))
agree(native_cases('envfit', list(ord = ord, data = meta[c('site', 'age', 'block', 'run')], permutations = 9), 'strata', vars), info = 'strata')
agree(native_cases('envfit', list(ord = xy, counts = X, permutations = 9), 'strata', vars), info = 'strata')
agree(native_cases('envfit', list(ord = xy, counts = X, data = meta['site'], permutations = 9), 'strata', vars), info = 'strata')
forms <- list(one = ~ site, two = ~ age + `Body Site`, text = '~ age', name = 'age', names = c('Body Site', 'site'), lost = 'zz', missing = ~ zz, joint = ~ site * age, log = ~ log(age + 1), square = ~ I(age^2) + site, poly = ~ poly(age, 2), constant = ~ one, id = ~ id, gap = ~ gap + hole, lhs = age ~ site, cond = ~ site + Condition(run), none = ~ 1, bad = '~ (', na = NA_character_, number = 1, null = NULL, fac = ~ factor(block), rank = ~ rank + flag)
agree(lapply(forms, function (f) fit(ord = ord, data = meta, formula = f, permutations = 9)))
agree(lapply(forms[c('one', 'null', 'number')], function (f) fit(ord = ord, counts = X, formula = f, permutations = 9)))
for (a in c('margin', 'norm', 'pseudocount', 'na.rm', 'seed', 'p_adjust', 'split_adjust', 'cpus')) {
  agree(native_cases('envfit', list(ord = ord, data = use, counts = X, permutations = 5), a, NATIVE_BAD[setdiff(names(NATIVE_BAD), 'numbers')]), info = a)
  agree(native_cases('envfit', list(ord = ord, data = use, permutations = 5), a, NATIVE_BAD[setdiff(names(NATIVE_BAD), c('numbers', if (a == 'margin') c('no_text', 'text', 'none', 'auto', 'named', 'pair', 'text_named', 'formula', 'matrix', 'list', 'na_text', 'empty', 'factor', 'none_text', 'pcoa', 'upper', 'bonf', 'frame')))]), info = a)
}
agree(native_cases('envfit', list(ord = ords$three, data = use, permutations = 5), 'axes', c(NATIVE_BAD, list(names = c('d', 'a'), turned = 3:2, twice = c(1, 1), over = 5, lost = c('a', 'q')))))
agree(native_cases('envfit', list(ord = ord, data = use), 'permutations', list(none = 0, one = 1, two = 2L, text = 'a', null = NULL, half = 1.5, minus = -1, matrix = rbind(n:1, 1:n), bad = matrix(1, 2, n), small = matrix(1:4, 2))))
agree(list(strata = fit(ord = ord, data = meta, formula = ~ age, strata = 'block', permutations = rbind(n:1, 1:n)), none = fit(), ord = fit(ord = ord), missing = fit(data = use), twice = fit(ord = xy, data = data.frame(f1 = meta$site, b = 1:n, row.names = rownames(X)), counts = X, permutations = 3)))
agree(lapply(c(native_tables(X), native_objects(X, meta)), function (x) fit(ord = unname(xy), counts = x, permutations = 5, norm = 'hellinger')))
agree(lapply(native_turned(native_tables(X)), function (x) fit(ord = ord, counts = x, margin = 2L, permutations = 5, norm = 'clr')))
agree(lapply(stats::setNames(nm = c(NORMS$id, 'x', 'cl')), function (m) fit(ord = xy, counts = X, data = use, norm = m, permutations = 5)))

# Of a split ordination: each level's own ---------------------------------------------
own  <- pcoa(bray(X), split = 'run', data = meta); by <- pca(X, split = meta$run); three <- pcoa(bray(X), split = 'block', data = meta)
lost <- suppressWarnings(pcoa(bray(rbind(X, z1 = 1, z2 = 1, z3 = 1)), split = c(meta$run, rep('r3', 3))))
for (o in list(own, by, three)) agree(list(
  data = fit(ord = o, data = meta, permutations = 19), use = fit(ord = o, data = use, permutations = 99, p_adjust = 'BH'), level = fit(ord = o, data = use, permutations = 19, split_adjust = 'level'), formula = fit(ord = o, data = meta, formula = ~ site + age, permutations = 9), counts = fit(ord = o, counts = X, permutations = 9, norm = 'percent'),
  both = fit(ord = o, counts = X, data = use, permutations = 9), strata = fit(ord = o, data = meta, formula = ~ age, strata = 'Body Site', permutations = 9), values = fit(ord = o, data = use, strata = meta$hole, permutations = 9), vector = fit(ord = o, data = meta$age, permutations = 9), matrix = fit(ord = o, data = as.matrix(meta[c('age', 'block')]), permutations = 9),
  perms = fit(ord = o, data = use, permutations = rbind(n:1)), none = fit(ord = o, data = use, permutations = 0), adjust = fit(ord = o, data = use, p_adjust = 'x'), scope = fit(ord = o, data = use, split_adjust = 'x'), nothing = fit(ord = o), few = fit(ord = o, data = use[-1L, ]), one = fit(ord = o, data = meta['one']), turned = fit(ord = o, data = use[n:1, ], counts = X[n:1, ], permutations = 9),
  gap = fit(ord = o, data = meta['gap'], permutations = 9), text = fit(ord = o, data = meta, formula = ~ zz, permutations = 9), bare = fit(ord = o, data = `rownames<-`(use, NULL), permutations = 9), axes = fit(ord = o, data = use, axes = 2:1, permutations = 9), seed = fit(ord = o, data = use, seed = 'a')))
agree(list(lost = fit(ord = lost, data = rbind(use, z1 = use[1L, ], z2 = use[1L, ], z3 = use[1L, ]), permutations = 9)))
