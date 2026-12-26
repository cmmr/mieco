# Differential abundance by models of counts, as the C core runs it by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). native_differ() is in helper.r.

fns <- c('deseq2', 'deseq2_lrt', 'edger', 'edger_lrt', 'edger_exact', 'limma', 'limma_voom')
expect_true(all(fns %in% native_functions()))

takes  <- function (fn, a) a[names(a) %in% names(formals(fn))]
differ <- function (args, of = fns, ...) {
  more  <- list(...)
  cases <- list()
  for (fn in of) for (nm in names(args)) {
    a <- args[[nm]]
    a <- c(a, more[setdiff(names(more), names(a))])
    cases[[paste(fn, nm)]] <- c(list(fn), takes(fn, a))
  }
  native_differ(cases)
}
agree <- function (args, ..., info = NA) expect_identical(differ(args, ...), character(0), info = info)


# Fixed numbers, not R's generator: 18 samples, 8 features, one absent from some
# samples, one from every one, one with an outlier.
n <- 18L
X <- matrix((1:(8L * n) * 7919L) %% 31L, n, 8L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:8)))
X <- X * rep(c(1L, 3L, 1L, 20L, 2L, 1L, 5L, 1L), each = n)
X[X < 6L]    <- 0L
X[1:9, 2L]   <- 0L
X[, 3L]      <- 0L
X[4L, 5L]    <- 900L
meta <- data.frame(
  row.names = rownames(X),
  two     = rep(c('skin', 'gut'), n / 2),
  three   = rep(c('b', 'a', 'c'), n / 3),
  site    = rep(c('gut', 'skin'), each = n / 2),
  dose    = rep(c(10, 2.5, 3), n / 3),
  day     = c(1:9, 9:1) / 3,
  used    = rep(c(TRUE, FALSE), n / 2),
  when    = as.Date('2024-02-28') + rep(c(2, 0), n / 2),
  gap     = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA),
  hole    = replace(as.numeric(1:18), 7, NA),
  same    = 'all',
  stringsAsFactors = FALSE )
meta$fac         <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
meta$ord         <- factor(meta$two, levels = c('skin', 'gut'), ordered = TRUE)
meta$level       <- addNA(factor(meta$gap))
meta$`Body Site` <- meta$site
meta$twice       <- 2 * meta$day


# Tables =====================================================================

tables <- list(
  plain    = X,
  double   = X + 0,
  logical  = X > 6L,
  bare     = unname(X),
  samples  = `colnames<-`(X, NULL),
  features = `rownames<-`(X, NULL),
  empties  = `dimnames<-`(X, list(NULL, NULL)),
  axes     = `names<-`(dimnames(X), c('sample', 'feature')),
  twice    = `colnames<-`(X, c('a', 'b', 'a', 'd', 'e', 'b', 'g', 'h')),
  na_cols  = `colnames<-`(X, replace(colnames(X), 3L, NA)),
  na_rows  = `rownames<-`(X, replace(rownames(X), 3L, NA)),
  same     = `rownames<-`(X, replace(rownames(X), 3L, 'S01')),
  quoted   = `rownames<-`(replace(X, col(X) > 0 & row(X) == 5L, 0L), paste0("it's ", seq_len(n))),
  one      = X[, 1L, drop = FALSE],
  no_zeros = X + 1L,
  constant = X * 0L + 3L,
  zeros    = X * 0L,
  empty    = replace(X, col(X) > 0 & row(X) == 5L, 0L),
  frame    = as.data.frame(X),
  missing  = replace(X, 3L, NA),
  infinite = replace(X + 0, 3L, Inf),
  negative = replace(X, 3L, -1L),
  parts    = X / 7,
  relative = X / rowSums(X),
  percent  = normalize(X, 'percent'),
  binary   = normalize(X, 'binary'),
  rarefied = rarefy(X, depth = 60),
  vector   = X[, 1L],
  none     = X[, 0L],
  no_row   = X[0L, ],
  text     = matrix('a', n, 2L),
  array    = array(1, c(2, 2, 2)),
  list     = as.list(X[, 1L]),
  null     = NULL )
tables$axes <- `dimnames<-`(X, tables$axes)
if (requireNamespace('Matrix', quietly = TRUE)) {
  dgT <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
  tables$dgC <- dgT
  tables$dge <- Matrix::Matrix(X + 0, sparse = FALSE)
  dgT        <- methods::as(dgT, 'TsparseMatrix')
  tables$dgT <- dgT
  k <- 1:3   # Repeated cells: summed, and one of the sums is 0.
  dgT@i <- c(dgT@i, dgT@i[k]); dgT@j <- c(dgT@j, dgT@j[k]); dgT@x <- c(dgT@x, dgT@x[1:2], 1)
  tables$repeats  <- dgT
  tables$bare_dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X))
}
if (requireNamespace('slam', quietly = TRUE)) {
  tables$slam      <- slam::as.simple_triplet_matrix(X)
  tables$bare_slam <- slam::as.simple_triplet_matrix(unname(X))
}
cases <- lapply(tables, function (x) list(counts = x))
agree(cases, groups = 'two', data = meta)
agree(cases, formula = ~ gap + day, data = `rownames<-`(meta, NULL), term = 'gap', norm = 'tmm')
agree(cases[!names(cases) %in% 'vector'], groups = 'two', data = meta, split = 'site')

# Samples in columns.
turned <- lapply(tables[lengths(lapply(tables, dim)) == 2L & !names(tables) %in% c('percent', 'binary', 'rarefied')], function (x)
  list(counts = if (inherits(x, 'simple_triplet_matrix')) slam::as.simple_triplet_matrix(t(as.matrix(x))) else if (isS4(x)) Matrix::t(x) else t(x)))
turned$rarefied <- list(counts = rarefy(t(X), depth = 60, margin = 2L))
agree(turned, groups = 'two', data = meta, margin = 2L)
agree(turned[c('plain', 'bare', 'rarefied')], groups = 'gap', data = meta, margin = 2, split = 'site')

# An object's table, and its metadata.
objs <- list(
  rbiom    = structure(list(counts = t(X + 0), metadata = cbind(.sample = rownames(meta), meta)), class = 'rbiom'),
  bare     = structure(list(counts = t(X)), class = 'rbiom'),
  moxi     = moxi_object(X, data = meta), flipped = moxi_object(t(X), data = meta, flip = TRUE),
  rarefied = moxi_object(rarefy(X, depth = 60), data = meta) )
agree(lapply(objs, function (o) list(counts = o)), groups = 'two')
agree(lapply(objs, function (o) list(counts = o)), formula = '~ two + day', split = 'site')
agree(lapply(objs, function (o) list(counts = o, data = o)), groups = 'gap')


# The model ==================================================================

named  <- stats::setNames(meta$three, rownames(meta))
groups <- c(as.list(stats::setNames(nm = names(meta))), stats::setNames(lapply(meta, function (v) v), paste(names(meta), 'values')), list(
  turned = rev(named), others = c(named, extra = 'a'), few = named[-1L], short = meta$two[-1L], one = 'a', na = NA, all_na = rep(NA, n),
  as_is = I(meta$two), empty = character(0), null = NULL, list = as.list(meta$two), matrix = matrix(meta$two), frame = meta['two'], formula = ~ two ))
g <- lapply(groups, function (g) list(groups = g))
agree(g, counts = X, data = meta)
agree(g, counts = X)
agree(g, counts = unname(X), data = `rownames<-`(meta, NULL), split = 'site')

formulas <- list(
  plain = ~ two, both = ~ two + day, cross = ~ two * day, only = ~ two:three, no_int = ~ 0 + two, none = ~ 0 + day, spline = ~ splines::ns(day, 2) + two,
  log = ~ log(dose) + two, factor = ~ factor(dose), square = ~ day + I(day^2), site = ~ `Body Site` + two, scale = ~ scale(day), lhs = y ~ two, dot = ~ .,
  alias = ~ day + twice, deficient = ~ two + ord, random = ~ two + (1 | three), slopes = ~ two + (day | three), condition = ~ two + Condition(site), one = ~ 1,
  zero = ~ 0, gap = ~ gap, hole = ~ hole + two, level = ~ level, fac = ~ fac, same = ~ same + two, many = ~ three * site * day + factor(dose) * day, lost = ~ nothing, call = ~ tolower(two),
  text = '~ two + day', bare = 'two', bare_two = 'two + day', bare_name = 'Body Site', wrong = 'two +', words = c('two', 'day'), na = NA, na_text = NA_character_,
  number = 1, true = TRUE, list = list('two'), empty = '', null = NULL )
f <- lapply(formulas, function (f) list(formula = f))
agree(f, counts = X, data = meta)
agree(f, counts = X, data = meta, term = 'two')
agree(f, counts = X, data = meta, split = 'site')
agree(f[c('plain', 'text', 'gap', 'lost', 'bare')], counts = X)
long <- ~ two + day + splines::ns(day, knots = c(1.0000000001, 2.0000000001), Boundary.knots = c(0.000000000001, 3.0000000000001)) + I(day^2) + I(day^3 / 1000000000)
agree(list(long = list(formula = long)), counts = X, data = meta)

agree(list(
  term = list(formula = ~ two + day, term = 'day'), other = list(formula = ~ two + day, term = 'three'), lost = list(formula = ~ two + day, term = 'nothing'), alone = list(term = 'two'),
  both = list(groups = 'two', term = 'two'), three = list(groups = 'two', term = 'two', formula = ~ two), groups = list(groups = 'two', formula = ~ two),
  values = list(formula = ~ two + day, term = meta$two), site = list(formula = ~ `Body Site`, term = 'Body Site'), code = list(formula = ~ `Body Site`, term = '`Body Site`'),
  inter = list(formula = ~ two * day, term = 'two:day'), number = list(formula = ~ two, term = 1), neither = list() ), counts = X, data = meta)

datas <- list(
  turned = meta[n:1, ], less = meta[-(3:4), ], no_names = `rownames<-`(meta, NULL), short = `rownames<-`(meta, NULL)[-1L, ],
  sample = `rownames<-`(cbind(.sample = rev(rownames(meta)), meta[n:1, ]), NULL), matrix = as.matrix(meta[c('two', 'gap')]), no_cols = matrix(meta$two, n),
  vector = stats::setNames(meta$two, rownames(meta)), factor = factor(meta$two), list = as.list(meta), null = NULL, empty = meta[0L, ], group = cbind(meta, group = meta$two) )
for (g in c('two', 'gap', 'group')) agree(lapply(datas, function (d) list(data = d)), counts = X, groups = g, info = g)
agree(lapply(datas, function (d) list(data = d)), counts = X, groups = meta$two)
agree(lapply(datas, function (d) list(data = d)), counts = X, formula = ~ two, split = meta$site)

contrasts <- list(
  none = NULL, first = c('b', 'a'), last = c('a', 'c'), mid = c('c', 'b'), rest = c('c', NA), factor = factor(c('b', 'a')), same = c('a', 'a'), other = c('a', 'z'), na = c(NA, 'a'),
  one = 'a', number = 1:2, list = list('a', 'b'), named = c(x = 'a', y = 'b'), empty = character(0), sides = c('skin', 'gut'), formula = ~ a )
ct <- lapply(contrasts, function (v) list(contrast = v))
agree(ct, counts = X, groups = 'three', data = meta)
agree(ct, counts = X, formula = ~ day + three + two, data = meta)
agree(ct, counts = X, formula = ~ three * two, term = 'three', data = meta)
agree(ct, counts = X, formula = ~ 0 + three, data = meta)
agree(ct, counts = X, groups = 'fac', data = meta, split = 'site')
agree(list(site = list(formula = ~ `Body Site`, contrast = c('skin', 'gut')), dose = list(formula = ~ factor(dose), contrast = c('10', '3')), used = list(groups = 'used', contrast = c('TRUE', 'FALSE')),
           day = list(groups = 'day', contrast = c('a', 'b')), level = list(groups = 'level', contrast = c('y', 'x')), date = list(groups = 'when', contrast = c('2024-02-28', '2024-03-01'))),
      counts = X, data = meta)


# The other arguments, and what is refused ===================================

bad <- list(
  null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE,
  flags = c(TRUE, FALSE), half = 0.5, zero = 0, one = 1, whole = 2L, inf = Inf, minus = -1, list = list(1), factor = factor('holm'), holm = 'holm',
  start = 'bonf', several = 'ho', empty = '', upper = 'BH', mean = 'Mean', named = c(a = TRUE), named_half = c(a = 0.3), formula = y ~ day, matrix = matrix(TRUE), numbers = matrix(0.5),
  factors = seq_len(n) / 9, date = as.Date('2024-01-01'), auto = 'auto', all = 'all', level = 'level', tmm = 'TMM', rle = 'rle', none_word = 'none', clr = 'clr', less = 'LESS' )
SHARED <- c('counts', 'formula', 'data', 'groups', 'term', 'contrast', 'split')
for (fn in fns) for (a in setdiff(names(formals(fn)), SHARED)) for (more in list(list(), list(split = 'site'))) {
  if (a == 'split_adjust' && length(more)) next
  cases <- lapply(bad, function (v) c(list(fn, counts = X, groups = 'two', data = meta), stats::setNames(list(v), a), more))
  expect_identical(native_differ(cases), character(0), info = paste(fn, a, names(more)))
}
for (p in stats::p.adjust.methods) agree(list(
  plain = list(), split = list(split = 'site'), level = list(split = 'site', split_adjust = 'level')), counts = X, groups = 'two', data = meta, p_adjust = p, alpha = 0.5, info = p)

# Which error comes first, and arguments that are not there.
agree(list(none = list(), counts = list(counts = X), groups = list(groups = 'two'), data = list(counts = X, data = meta), split = list(split = 'site', data = meta),
           cpus = list(counts = 'a', groups = 'nothing', cpus = 0), level = list(counts = X, groups = 'nothing', conf_level = 2, alpha = NA), norm = list(counts = X, norm = 'x', cpus = 0),
           rank = list(counts = X, formula = ~ two + ord, data = meta, contrast = 'a', norm = 1), margin = list(counts = X, margin = 3, alpha = 2)))


# A split: features that a level lacks, and groups that it hasn't ============

wide <- meta
wide$part <- rep(c('gut', 'skin', 'ear'), c(8, 7, 3))
wide$two[wide$part == 'ear'] <- 'gut'                    # A level without two groups,
wide$tiny <- replace(rep('a', n), n, 'b')                # one of one sample,
wide$lost <- replace(wide$gap, wide$part == 'ear', NA)   # and one without any.
wide$p_value <- wide$part
wide$three[9:10] <- 'z'                                  # A group of one level only.
wide$three[c(1, 4, 7)] <- 'c'                            # A reference that isn't every level's.
for (adjust in c('all', 'level')) agree(list(
  part = list(split = 'part'), vector = list(split = wide$part), factor = list(split = factor(wide$part, levels = c('skin', 'x', 'gut', 'ear'))),
  named = list(split = stats::setNames(wide$part, rownames(wide)), data = NULL, groups = wide$two), bare = list(split = wide$part, data = NULL, groups = wide$two, counts = unname(X)),
  tiny = list(split = 'tiny'), lost = list(split = 'part', groups = 'lost'), missing = list(split = 'gap'), both = list(split = 'gap', groups = 'hole'),
  flag = list(split = 'used', groups = 'day'), date = list(split = 'when', groups = 'site'), taken = list(split = 'p_value'),
  groups = list(split = 'part', groups = 'three'), contrast = list(split = 'part', groups = 'three', contrast = c('c', 'a')), once = list(split = 'part', groups = 'three', contrast = c('b', 'z')),
  fac = list(split = 'part', groups = 'fac'), ord = list(split = 'ord', groups = 'fac'), level = list(split = 'level', groups = 'day'), same = list(split = 'same'),
  twice = list(split = 'part', counts = tables$twice), na_cols = list(split = 'part', counts = tables$na_cols), rarefied = list(split = 'part', counts = tables$rarefied),
  model = list(split = 'site', groups = NULL, formula = ~ two + day, term = 'day'), cross = list(split = 'site', groups = NULL, formula = ~ two * day), only = list(split = 'part', counts = X[, 2L, drop = FALSE]) ),
  counts = X, groups = 'two', data = wide, split_adjust = adjust, info = adjust)
agree(list(
  itself = list(split = 'two'), in_formula = list(split = 'two', groups = NULL, formula = ~ two + day), many = list(split = c('two', 'site')), nothing = list(split = 'nothing'), na = list(split = NA),
  short = list(split = 1:3), no_groups = list(split = 'site', groups = NULL), bad_groups = list(split = 'site', groups = 'nothing'), bad_data = list(split = 'site', data = as.list(meta)),
  adjust = list(split = 'site', split_adjust = 'none'), alone = list(split_adjust = 'level'), fails = list(split = 'site', groups = 'same'), margin = list(split = 'site', margin = 3),
  permute = list(split = 'site', p_adjust = 'x') ), counts = X, groups = 'two', data = meta)


# deseq2(), deseq2_lrt() =====================================================

more <- matrix((1:(40L * n) * 104729L) %% 97L, n, 40L, dimnames = list(rownames(X), NULL)) * rep(rep(c(1L, 4L, 40L, 9L), 10L), each = n)
more[more %% 5L == 0L] <- 0L
more[7L, seq(3L, 40L, 9L)] <- 20000L                     # Outliers, and
more[1:9, 5L] <- 0L                                      # features of one group,
more[meta$three != 'c', 6L] <- 0L                        # or none of the two that are compared.
agree(list(
  plain = list(), mean = list(fit_type = 'mean'), no_cooks = list(cooks = FALSE), no_refit = list(refit_outliers = FALSE), three = list(min_replicates = 3), inf = list(min_replicates = Inf),
  no_filter = list(independent_filter = FALSE), alpha = list(alpha = 0.5), shrunk = list(shrink = 'apeglm'), iterate = list(norm = 'iterate'), iterate_mean = list(norm = 'iterate', fit_type = 'MEAN'),
  css = list(norm = 'css'), gmpr = list(norm = 'gmpr'), rle = list(norm = 'rle'), given = list(norm = seq(0.5, 2, length.out = n)), whole = list(norm = 1:18), few = list(counts = more[7:12, ], data = meta[7:12, ]),
  few_shrunk = list(counts = more[7:11, ], data = meta[7:11, ], shrink = 'apeglm'), dense = list(counts = more + 1L), threads = list(cpus = 1L) ),
  counts = more, groups = 'two', data = meta)
agree(list(
  shrunk = list(shrink = 'apeglm'), first = list(contrast = c('b', 'a'), shrink = 'apeglm'), other = list(contrast = c('a', 'b'), shrink = 'apeglm', min_replicates = 3), last = list(contrast = c('c', 'b')),
  split = list(split = 'site', shrink = 'apeglm') ), counts = more, formula = ~ day + three, data = meta, term = 'three')
for (t in c(0, 0.5, 2)) agree(lapply(stats::setNames(nm = c('two.sided', 'equivalence', 'greater', 'less', 'Less')), function (a) list(alternative = a)),
                              counts = more, groups = 'two', data = meta, lfc_threshold = t, of = 'deseq2', info = t)
reduced <- list(
  one = ~ 1, day = ~ day, three = ~ three, cross = ~ three + day, text = '~ day', bare = 'day', site = 'Body Site', lhs = y ~ day, two = ~ two, same = ~ three * day, alias = ~ day + twice, more = ~ day + three + site,
  recoded = ~ 0 + three, hole = ~ hole, na = NA, na_text = NA_character_, null = NULL, number = 1, wrong = 'day +', words = c('day', 'three'), lost = ~ nothing, none = ~ 0, random = ~ (1 | site), call = ~ tolower(two),
  spaced = '~ Body Site', log = ~ log(-day) )
agree(lapply(reduced, function (r) list(reduced = r)), counts = more, formula = ~ three * day, data = meta, of = 'deseq2_lrt')
agree(lapply(reduced[1:12], function (r) list(reduced = r)), counts = more, formula = ~ three + day, data = meta, contrast = c('c', 'b'), shrink = 'apeglm', of = 'deseq2_lrt')
agree(lapply(reduced[1:9], function (r) list(reduced = r)), counts = more, formula = ~ three + day, data = meta, split = 'site', of = 'deseq2_lrt')


# edger() and its kin, limma() ================================================

edgers <- c('edger', 'edger_lrt', 'edger_exact', 'limma', 'limma_voom')
agree(list(
  plain = list(), all = list(filter = FALSE), flat = list(abundance_trend = FALSE), robust = list(robust = TRUE), robust_flat = list(robust = TRUE, abundance_trend = FALSE), alpha = list(alpha = 0.5),
  three = list(groups = 'three'), several = list(groups = 'three', contrast = c('b', 'c')), values = list(groups = meta$three, contrast = factor(c('b', 'a'))), dose = list(groups = 'dose', contrast = c(10, 2.5)),
  few = list(counts = more[7:12, ], data = meta[7:12, ]), one_each = list(counts = more[1:2, ], data = meta[1:2, ]), three_groups = list(counts = more[1:3, ], groups = 'three', data = meta[1:3, ], contrast = c('a', 'b')),
  dense = list(counts = more + 1L), threads = list(cpus = 1L), rare = list(counts = more %% 2L), named = list(groups = stats::setNames(meta$two, rownames(meta)), data = NULL),
  taken = list(groups = meta$two, data = cbind(meta, group = 1)), poisson = list(counts = X[, 1L] %*% t(1:9)) ),
  counts = more, groups = 'two', data = meta, of = edgers)
for (norm in c('tmm', 'none', 'rle', 'rle_poscounts', 'css', 'gmpr', 'log', 'clr', 'rclr', 'percent', 'hellinger')) agree(list(
  plain = list(groups = 'three'), split = list(groups = 'two', split = 'site'), empty = list(groups = 'two', counts = tables$empty), quoted = list(groups = 'two', counts = tables$quoted),
  bare = list(groups = 'two', counts = tables$bare * (row(X) != 5L)), negative = list(groups = 'two', counts = tables$negative) ), counts = more, data = meta, norm = norm, of = edgers, info = norm)
agree(lapply(formulas[c('both', 'cross', 'only', 'no_int', 'spline', 'alias', 'many', 'fac', 'gap')], function (f) list(formula = f)), counts = more, data = meta, of = edgers)
agree(lapply(formulas[c('both', 'cross', 'no_int', 'alias', 'fac')], function (f) list(formula = f)), counts = more, data = meta, split = 'site', p_adjust = 'holm', of = edgers)
agree(list(
  trend = list(trend = TRUE), trend_split = list(trend = TRUE, split = 'site'), zeros = list(zeros = 'mult'), both = list(zeros = 'czm', pseudocount = 1), given = list(pseudocount = 1), log = list(zeros = 'sq', norm = 'clr'),
  level = list(conf_level = 0.5), span = list(span = 0.7), whole = list(span = 1), half = list(span = 0.5, filter = FALSE), one = list(counts = more[, 2L, drop = FALSE], trend = TRUE),
  constant = list(counts = cbind(more[, 1:9], 7L, 9L)), constants = list(counts = cbind(more[, 1:3], matrix(5L, n, 9L)), norm = 'percent') ),
  counts = more, groups = 'three', data = meta, of = c('limma', 'limma_voom'))


# Any number of threads.
for (fn in fns) expect_identical(native_call(fn, counts = more, groups = 'two', data = meta, cpus = 1L), native_call(fn, counts = more, groups = 'two', data = meta, cpus = 2L), info = fn)
