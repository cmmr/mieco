# Log ratios of sets of features, and a table's zeros, as the C core runs them by
# name (native_call(), R/native_call.r) against the R functions: the same object,
# its attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Ratios and zeros, as built"). native_differ() is in
# helper.r, and the forms of a table and the odd values in native_forms.r.
source('../native_forms.r', local = TRUE)

expect_true(all(c('log_ratio', 'balance', 'log_ratio_features', 'variation_array', 'zero_pattern') %in% native_functions()))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)

# Fixed numbers, not R's generator: 12 samples, 7 features.
n <- 12L
X <- matrix((1:(7L * n) * 7919L) %% 31L, n, 7L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:7)))
X[X < 9L] <- 0L
tables <- native_tables(X)
turned <- native_turned(tables)
sides  <- list(log_ratio = list(numerator = 'f1', denominator = c('f5', 'f3')), balance = list(numerator = 1, denominator = c(5, 3)), variation_array = list(), zero_pattern = list())

for (fn in names(sides)) {
  with <- function (x, ...) c(list(fn, counts = x), sides[[fn]], list(...))
  if (fn == 'log_ratio') bare <- list(numerator = 1, denominator = 2:3) else bare <- sides[[fn]]
  agree(lapply(tables, with), info = fn)
  agree(lapply(tables, function (x) c(list(fn, counts = x), bare)), info = fn)
  agree(lapply(turned, with, margin = 2L), info = fn)
  agree(lapply(native_objects(X), with), info = fn)
  agree(lapply(list(rarefied = rarefy(X, depth = 20), clr = normalize(X, 'clr', pseudocount = 1), percent = normalize(X, 'percent'), alr = alr(X, 'f7', pseudocount = 1), flags = X > 0, minus = -X,
                    na = replace(X, 3L, NA), inf = replace(X, 3L, Inf), zeros = X * 0L, ones = X * 0L + 1L, text = matrix('a', 3L, 3L), one = X[, 1L, drop = FALSE], row = X[1L, , drop = FALSE],
                    two = X[, 1:2], null = NULL, vector = X[1L, ], whole = X + 1L), with), info = fn)
  for (arg in setdiff(names(formals(fn)), 'counts')) agree(native_cases(fn, c(list(counts = X), sides[[fn]]), arg, NATIVE_BAD), info = paste(fn, arg))
  agree(list(none = list(fn)), info = fn)
}

# The sides -------------------------------------------------------------------
sets <- list(name = 'f1', names = c('f3', 'f1'), factor = factor(c('f2', 'f4')), index = 2, indices = c(7, 1), whole = 3:5, flags = 1:7 > 4, flag = 1:7 == 2, short = c(TRUE, FALSE), no = rep(FALSE, 7),
             lost = 'g', losts = paste0('g', 1:7), twice = c('f1', 'f1', 'f2', 'f2'), again = c(1, 1), outside = 8, below = c(0, 9:15), part = 1.5, inf = Inf, all = 1:7, na = c(1, NA), many = 2:7)
for (x in list(X, unname(X), X + 1L)) for (fn in c('log_ratio', 'balance')) for (pc in list('auto', 0, 0.5)) {
  agree(native_cases(fn, list(counts = x, denominator = 6, pseudocount = pc), 'numerator', sets), info = fn)
  agree(native_cases(fn, list(counts = x, numerator = 2, pseudocount = pc), 'denominator', sets), info = fn)
}
agree(list(no_num = list('log_ratio', counts = X, denominator = 1), no_den = list('log_ratio', counts = X, numerator = 1), no_both = list('balance', counts = X), first = list('balance', numerator = 1),
           shared = list('balance', counts = X, numerator = 1:4, denominator = 3:7), bare = list('log_ratio', counts = unname(X), numerator = 1:4, denominator = 3:7)))

# variation_array()'s order ---------------------------------------------------
for (x in list(X, unname(X), X[, 1:2], X[, 1:3], X + 1L)) agree(lapply(stats::setNames(nm = c(DIST_CLUST, 'x')), function (cl) list('variation_array', counts = x, clust = cl)))
agree(list(named = list('variation_array', counts = X, clust = c(a = 'none')), zero = list('variation_array', counts = X, pseudocount = 0), whole = list('variation_array', counts = X + 1L, pseudocount = 0),
           same = list('variation_array', counts = cbind(X, g = X[, 1L], h = X[, 1L] * 2L), clust = 'average')))

# Zeros -----------------------------------------------------------------------
agree(list(ties = list('zero_pattern', counts = rbind(a = c(1, 0), b = c(0, 1), c = c(0, 1), d = c(1, 0), e = c(1, 1))), all = list('zero_pattern', counts = matrix(0, 3L, 2L)),
           none = list('zero_pattern', counts = matrix(1, 3L, 2L)), one = list('zero_pattern', counts = matrix(1)), rare = list('zero_pattern', counts = diag(5))))

# log_ratio_features() --------------------------------------------------------
v    <- stats::setNames(c(0.5, -1, 2, NA, 0.5, -3, Inf, 0, 1, 0.5, -1, 4), letters[1:12])
ords <- list(
  pca = pca(X + 1), pcoa = pcoa(bray(X)), rpca = suppressWarnings(rpca(X, n_axes = 2L)), bare = pca(unname(X) + 1), rda = rda(X, groups = rep(1:2, 6)), flags = structure(pca(X + 1), loadings = NULL),
  splsda = suppressWarnings(splsda(X + 1L, rep(1:2, 6), n_axes = 1L)) )
da   <- list(
  linda = linda(X, ~ g + z, data.frame(g = rep(c('a', 'b'), 6), z = 1:12, row.names = rownames(X))), ttest = da_ttest(X, rep(c('a', 'b'), 6)), ancombc = suppressWarnings(ancombc(X, ~ g, data.frame(g = rep(c('a', 'b', 'c'), 4), row.names = rownames(X)))),
  lm = da_lm(X, ~ z * g, data.frame(g = rep(c('a', 'b', 'c'), 4), z = 1:12, row.names = rownames(X)), term = 'g'), tests = da_lm(X, ~ g, data.frame(g = rep(c('a', 'b', 'c'), 4), row.names = rownames(X)), by = 'margin'),
  wald = da_lm(X, ~ g, data.frame(g = rep(c('a', 'b', 'c'), 4), row.names = rownames(X)), by = 'margin', statistic = 'wald'), odd = da_lm(X, ~ `a b`, data.frame(`a b` = rep(c('a', 'b', 'c'), 4), row.names = rownames(X), check.names = FALSE)),
  lefse = suppressWarnings(lefse(X, rep(c('a', 'b'), 6))), maaslin3 = suppressWarnings(maaslin3(X, ~ g + (1 | s), data.frame(g = rep(c('a', 'b'), 6), s = rep(1:4, 3), row.names = rownames(X)), n_draws = 20L)) )
da$text  <- local({ x <- da$linda; attr(x, 'design') <- structure(attr(x, 'design'), term.labels = NULL); x })
da$plain <- local({ x <- da$linda; attr(x, 'design') <- NULL; x })
da$split <- da_ttest(X, rep(c('a', 'b'), 6), split = rep(1:2, each = 6))
from <- c(list(v = v, bare = unname(v), ints = 7:1, few = v[1:3], one = v[1], none = v[0], na = v[4], flags = v > 0, matrix = matrix(v, 3L), text = 'a', null = NULL, list = list(1), frame = data.frame(a = 1), counts = X,
               date = Sys.Date() + 1:4, factor = factor(1:4), dist = stats::dist(X)), ords, da)
agree(native_cases('log_ratio_features', list(), 'x', from))
for (k in list(1, 2L, 5, 6, 0, 1.5, NA, 'a', NULL, c(1, 2), TRUE)) agree(lapply(from[c('v', 'pca', 'linda', 'few')], function (x) list('log_ratio_features', x = x, n = k)), info = format(k))
for (a in list(1, 2, 3, 0, 1.5, NA, 'a', 1:2, NULL, 99)) agree(lapply(from[c('v', 'pca', 'linda', 'rda')], function (x) list('log_ratio_features', x = x, axes = a)), info = format(a))
for (cv in list('gb', 'z', 'q', NA, 1, c('z', 'gb'), factor('z'), '(Intercept)', 'gc')) agree(lapply(from[c('v', 'pca', 'linda', 'ttest', 'ancombc', 'lm')], function (x) list('log_ratio_features', x = x, covariate = cv)), info = format(cv))
agree(list(none = list('log_ratio_features')))

# Every method of the registry: its column of effects, or none.
tab <- function (id) structure(
  as.data.frame(c(list(feature = letters[1:6], covariate = 'g', p_value = 1), stats::setNames(rep(list(c(3, 1, 2, 6, 5, 4)), 11L), c('log_fc', 'log2_fc', 'estimate', 'median_diff', 'diff', 'coef', 'coef_abundance', 'lda_score', 'stat', 'w', 'chisq')))),
  method = id )
agree(lapply(stats::setNames(nm = c(DA_TESTS$id, 'alpha_lm', 'zzz')), function (id) list('log_ratio_features', x = tab(id))))
if (requireNamespace('ape', quietly = TRUE)) {
  tree <- ape::read.tree(text = '(((f1:1,f2:1)n1:1,(f3:1,f4:1)n2:1)n3:1,(f5:1,(f6:1,f7:1)n4:1)n5:1)r;')
  agree(list(phylo = list('log_ratio_features', x = suppressWarnings(rpca_phylo(X, tree))), two = list('log_ratio_features', x = suppressWarnings(rpca_phylo(X, tree)), n = 2)))
}
