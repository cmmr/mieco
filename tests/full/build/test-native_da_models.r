# Differential abundance by models of counts, as the C core runs it by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). native_differ() is in helper.r.

fns <- c('deseq2', 'deseq2_lrt', 'edger', 'edger_lrt', 'edger_exact', 'limma', 'limma_voom', 'metagenomeseq', 'metagenomeseq_zig', 'corncob',
         'linda', 'maaslin2', 'maaslin3', 'fastancom', 'ancom', 'ancombc', 'ancombc2', 'lefse', 'dirmult_ttest', 'dirmult_lm', 'rademu')
expect_true(all(fns %in% native_functions()))

takes  <- function (fn, a) {
  if (startsWith(fn, 'dirmult') && !'n_draws' %in% names(a)) a$n_draws <- 5L   # (Hundreds by default.)
  a <- a[names(a) %in% names(formals(fn))]
  # (A result's formulas have the environment of `formula`, or none: native_formula().)
  if (inherits(a$phi_formula, 'formula')) {
    environment(a$phi_formula) <- globalenv()
    if (inherits(a$formula, 'formula')) environment(a$formula) <- globalenv()
  }
  a
}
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
  cases <- lapply(bad, function (v) c(list(fn), takes(fn, c(list(counts = X, groups = 'two', data = meta), stats::setNames(list(v), a), more))))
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


# metagenomeseq(), metagenomeseq_zig(), corncob() ============================

agree(list(
  plain = list(), flat = list(shrink_positive = FALSE), both = list(shrink_zero = TRUE), alpha = list(alpha = 0.5), pair = list(groups = 'three', contrast = c('c', 'a')), three = list(groups = 'three'),
  values = list(groups = meta$three, contrast = factor(c('b', 'a'))), few = list(counts = more[7:12, ], data = meta[7:12, ]), three_each = list(counts = more[1:3, ], data = meta[1:3, ]), dense = list(counts = more + 1L),
  threads = list(cpus = 1L), rare = list(counts = more %% 2L), bare = list(counts = unname(more)), empty = list(counts = tables$empty), quoted = list(counts = tables$quoted), split = list(split = 'site', p_adjust = 'holm'),
  no_css = list(css_offset = FALSE), default = list(df_method = 'default'), one_iter = list(max_iters = 1), loose = list(tol = 1), exact = list(tol = 0, max_iters = 50L) ),
  counts = more, groups = 'two', data = meta, of = c('metagenomeseq', 'metagenomeseq_zig'))
for (norm in c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'PERCENT', 'none')) agree(list(
  plain = list(), split = list(split = 'site'), empty = list(counts = tables$empty), bare = list(counts = tables$bare * (row(X) != 5L)), binary = list(counts = tables$binary) ),
  counts = more, groups = 'two', data = meta, norm = norm, of = 'metagenomeseq', info = norm)
agree(lapply(formulas[c('both', 'cross', 'only', 'no_int', 'spline', 'alias', 'many', 'fac', 'gap')], function (f) list(formula = f)), counts = more, data = meta, of = c('metagenomeseq_zig', 'corncob'))
agree(lapply(formulas[c('both', 'cross', 'no_int', 'alias', 'fac')], function (f) list(formula = f)), counts = more, data = meta, split = 'site', p_adjust = 'holm', of = c('metagenomeseq_zig', 'corncob'))

agree(list(
  plain = list(), lrt = list(lrt = TRUE), phi = list(variability = TRUE), phi_lrt = list(variability = TRUE, lrt = TRUE), draws = list(n_draws = 9), draws_seed = list(n_draws = 9, seed = 5, lrt = TRUE, variability = TRUE),
  flat = list(phi_formula = ~ 1), day = list(phi_formula = ~ day, variability = TRUE), day_only = list(phi_formula = ~ day), text = list(phi_formula = '~ day + two', variability = TRUE), bare = list(phi_formula = 'day'),
  nothing = list(phi_formula = ~ 1, variability = TRUE), only_phi = list(groups = NULL, formula = ~ 1, phi_formula = ~ two, variability = TRUE), random = list(phi_formula = ~ (1 | site)), lost = list(phi_formula = ~ nothing),
  gap = list(phi_formula = ~ gap), alias = list(phi_formula = ~ day + twice), lhs = list(phi_formula = y ~ day), wide = list(phi_formula = ~ three * site * day), few_iters = list(max_iters = 2), tol = list(tol = 0.01),
  no_int = list(groups = NULL, formula = ~ 0 + two, phi_formula = ~ 0 + two, variability = TRUE), split = list(split = 'site'), split_phi = list(split = 'site', variability = TRUE), level = list(split = 'site', split_adjust = 'level', variability = TRUE, n_draws = 9),
  split_formula = list(split = 'site', phi_formula = ~ day, variability = TRUE), itself = list(split = 'site', phi_formula = ~ site), empty = list(counts = tables$empty), bare_empty = list(counts = tables$bare * (row(X) != 5L)), full = list(counts = cbind(a = 0L, b = X[, 5L])),
  sep = list(groups = 'three'), threads = list(cpus = 1L) ),
  counts = more[, 1:12], groups = 'two', data = meta, of = 'corncob')


# linda(), maaslin2(), maaslin3(), fastancom(), ancom() ======================

rest <- c('linda', 'maaslin2', 'maaslin3', 'fastancom', 'ancom')
agree(list(
  plain = list(), three = list(groups = 'three'), given = list(pseudocount = 1), none = list(pseudocount = 0), full = list(pseudocount = 0, counts = more + 1L), parts = list(counts = more / 7), zeros = list(zeros = 'mult'),
  both = list(zeros = 'sq', pseudocount = 1), few = list(counts = more[7:12, ], data = meta[7:12, ]), rare = list(counts = more %% 2L), empty = list(counts = tables$empty), quoted = list(counts = tables$quoted),
  bare = list(counts = tables$bare * (row(X) != 5L)), eight = list(counts = more[, 1:8]), twice = list(counts = tables$twice), as_is = list(standardize = FALSE), alpha = list(alpha = 0.5), threads = list(cpus = 1L),
  impute = list(zero_handling = 'imp'), pc = list(zero_handling = 'Pseudocount', outlier_pct = 0), cut = list(corr_cut = 0.9), wide = list(outlier_pct = 0.2),
  clr = list(norm = 'clr', transform = 'none'), css = list(norm = 'css'), tmm = list(norm = 'TMM'), css_empty = list(norm = 'css', counts = tables$empty), tmm_bare = list(norm = 'tmm', counts = tables$bare * (row(X) != 5L)),
  logit = list(transform = 'logit'), ast = list(transform = 'ast'), logit_none = list(norm = 'none', transform = 'logit'), ast_none = list(norm = 'none', transform = 'ast'), prop = list(norm = 'none', transform = 'logit', counts = tables$relative),
  prop_ast = list(norm = 'none', transform = 'ast', counts = tables$relative), clr_log = list(norm = 'clr'), css_ast = list(norm = 'css', transform = 'ast'), negative = list(norm = 'none', transform = 'none', counts = more - 5L),
  cplm = list(analysis_method = 'CPLM'), strict = list(min_prevalence = 1), varied = list(min_variance = 5), abundant = list(min_abundance = 0.05),
  rclr = list(norm = 'rclr', transform = 'none', warn_prevalence = FALSE), rclr_log = list(norm = 'rclr'), rclr_warn = list(norm = 'rclr', transform = 'none'), raw = list(norm = 'none', transform = 'none', warn_prevalence = FALSE), raw_log = list(norm = 'none'),
  plain_fit = list(augment = FALSE), medians = list(median_comparison_prevalence = TRUE, subtract_median = TRUE, n_draws = 100), no_medians = list(median_comparison_abundance = FALSE), cuts = list(median_comparison_abundance_threshold = 1, n_draws = 50L, seed = 4),
  no_warn = list(warn_prevalence = FALSE), small = list(small_random_effects = TRUE), rate = list(detect_rate = 0.3, ref_rate = 0.5), kruskal = list(sig_test = 'kr'), oneway = list(sig_test = 'F_oneway'), tau = list(tau = 0.2, theta = 0.5), high = list(theta = 0.99),
  single = list(groups = rownames(meta)) ), counts = more, groups = 'two', data = meta, of = rest)
random <- list(
  id = ~ two + (1 | three), alone = ~ (1 | three), values = ~ day + (1 | dose), each = ~ two + (1 | day), one = ~ two + (1 | same), lost = ~ two + (1 | nothing), itself = ~ dose + (1 | dose), gap = ~ two + (1 | gap),
  site = ~ two + (1 | `Body Site`), text = '~ two + (1 | three)', deficient = ~ day + twice + (1 | three), no_int = ~ 0 + two + (1 | three) )
agree(lapply(random, function (f) list(formula = f)), counts = more, data = meta, of = rest[1:4])
agree(lapply(random[1:3], function (f) list(formula = f)), counts = more, data = meta, split = 'site', of = rest[1:4])
agree(list(small = list(small_random_effects = TRUE), small_split = list(small_random_effects = TRUE, split = 'site')), counts = more, formula = ~ day + (1 | three), data = meta, of = 'maaslin3')
agree(lapply(formulas[c('both', 'cross', 'only', 'no_int', 'spline', 'alias', 'many', 'fac', 'gap', 'factor')], function (f) list(formula = f)), counts = more, data = meta, of = rest)
agree(lapply(formulas[c('both', 'cross', 'no_int', 'alias', 'fac')], function (f) list(formula = f)), counts = more, data = meta, split = 'site', p_adjust = 'holm', of = rest)
for (term in c('two', 'three', 'fac', 'day', 'three:site', 'poly')) agree(list(
  plain = list(), split = list(split = 'site')), counts = more, formula = ~ two + three * site + fac + day, data = meta, term = term, of = 'fastancom', info = term)
for (p in c('holm', 'bonferroni', 'BH', 'BY', 'fdr', 'none', 'hommel', 'b', 'BO', 'n')) agree(list(plain = list(), split = list(split = 'site'), all = list(split = 'site', split_adjust = 'all')),
  counts = more, groups = 'three', data = meta, p_adjust = p, of = 'ancom', info = p)


# ancombc(), ancombc2(), and their post-hoc tests ===========================

bcs    <- c('ancombc', 'ancombc2')
bias   <- cbind(more[, 1:20], other = rowSums(more[, 21:40]))
colnames(bias) <- NULL
agree(list(
  plain = list(), none = list(sensitivity = FALSE), some = list(sensitivity = c(1, 2L)), one = list(sensitivity = 0.3), bad = list(sensitivity = -1), text = list(sensitivity = 'a'), na = list(sensitivity = NA), empty = list(sensitivity = numeric(0)),
  zeros = list(zeros = 'mult'), zeros_no = list(zeros = 'mult', sensitivity = FALSE), zeros_yes = list(zeros = 'mult', sensitivity = TRUE), parts = list(counts = more / 7, sensitivity = TRUE), given = list(pseudocount = 1), full = list(counts = more + 1L, pseudocount = 0),
  stopped = list(max_iters = 2), stopped_all = list(max_iters = 2, sensitivity = TRUE), loose = list(tol = 1), quantile = list(var_quantile = 0), most = list(var_quantile = 1), alpha = list(alpha = 0.5, p_adjust = 'holm'),
  few = list(counts = more[7:12, ], data = meta[7:12, ]), same = list(counts = matrix(rep(1:8, each = n), n), data = `rownames<-`(meta, NULL)), rare = list(counts = more %% 2L), hole = list(groups = 'gap'), no_int = list(groups = NULL, formula = ~ 0 + three),
  threads = list(cpus = 1L), factors = list(groups = NULL, formula = ~ fac + two, term = 'fac'), cross = list(groups = NULL, formula = ~ two * day), alias = list(groups = NULL, formula = ~ day + twice) ),
  counts = more, groups = 'two', data = meta, of = bcs)
agree(list(
  plain = list(), turned = list(bias_counts = t(bias)), columns = list(counts = t(more), bias_counts = t(bias), margin = 2L), parts = list(bias_counts = bias / 3), bare = list(bias_counts = unname(bias)), other = list(bias_counts = bias[n:1, ]),
  less = list(bias_counts = bias[-1L, ]), extra = list(counts = more[-1L, ], data = meta[-1L, ]), hole = list(groups = 'gap'), hole_bare = list(groups = 'gap', bias_counts = unname(bias)), hole_split = list(groups = 'gap', split = 'site'),
  split = list(split = 'site'), split_bare = list(split = 'site', bias_counts = unname(bias)), zeros = list(zeros = 'sq'), one = list(bias_counts = bias[, 1L, drop = FALSE]), bad = list(bias_counts = 'a'), negative = list(bias_counts = -bias),
  missing = list(bias_counts = replace(bias, 3L, NA)), text = list(bias_counts = matrix('a', n, 3L)), numbered = list(bias_counts = `rownames<-`(bias, 1:n)), constant = list(bias_counts = bias * 0L + 3L), stopped = list(max_iters = 2),
  moxi = list(bias_counts = moxi_object(bias, data = meta)), rbiom = list(counts = objs$rbiom, bias_counts = objs$rbiom), frame = list(bias_counts = as.data.frame(bias)) ),
  counts = more, groups = 'two', data = meta, bias_counts = bias, of = 'ancombc2')
agree(lapply(formulas[c('both', 'cross', 'only', 'no_int', 'spline', 'alias', 'many', 'fac', 'gap', 'factor')], function (f) list(formula = f)), counts = more, data = meta, sensitivity = 1, of = bcs)
agree(lapply(formulas[c('both', 'cross', 'no_int', 'alias', 'fac')], function (f) list(formula = f)), counts = more, data = meta, split = 'site', p_adjust = 'holm', of = bcs)

# (Fits of three groups, where some features have none.)
some <- more; some[meta$three == 'a', 9:12] <- 0L
quiet <- function (expr) suppressWarnings(suppressMessages(expr))
fits <- list(
  bc = quiet(ancombc(some, ~ three + day, meta, term = 'three')), bc2 = quiet(ancombc2(some, ~ three + day, meta, term = 'three')), plain = quiet(ancombc2(some, groups = 'three', data = meta, sensitivity = FALSE)),
  sens = quiet(ancombc(some, ~ 0 + three, meta, sensitivity = c(1, 2))), two = quiet(ancombc(some, ~ two + three, meta, p_adjust = 'holm', alpha = 0.5)), number = quiet(ancombc(some, ~ day, meta)),
  site = quiet(ancombc(some, ~ `Body Site` * three, meta)), split = quiet(ancombc(some, groups = 'three', data = meta, split = 'site')), none = NULL, other = quiet(deseq2(some, groups = 'three', data = meta)), table = meta )
posthoc <- paste0('ancombc_', c('global', 'pairwise', 'dunnett', 'trend'))
expect_true(all(posthoc %in% native_functions()))
agree(lapply(fits, function (f) list(fit = f)), of = posthoc)
agree(lapply(fits, function (f) list(fit = f)), groups = 'three', of = posthoc)
for (fn in posthoc) for (a in setdiff(names(formals(fn)), 'fit')) {
  vals  <- c(bad, list(three = 'three', day = 'day', text_day = 'two', hundred = 100, big = 3e9))
  cases <- lapply(vals, function (v) c(list(fn, fit = fits$plain), stats::setNames(list(v), a)))
  expect_identical(native_differ(cases), character(0), info = paste(fn, a))
}
up <- matrix(c(1, 0, -1, 1), 2L, byrow = TRUE)
agree(list(
  one = list(patterns = up), list = list(patterns = list(up, -up)), named = list(patterns = list(up = up, down = -up)), some = list(patterns = list(up = up, -up)), rows = list(patterns = list(a = up[1L, , drop = FALSE])), whole = list(patterns = matrix(1:2, 1L)),
  wide = list(patterns = diag(3)), empty = list(patterns = list()), text = list(patterns = list('a')), na = list(patterns = list(up * NA)), nodes = list(nodes = c(1, 2)), nodes_named = list(nodes = c(decreasing = 1, increasing = 2)),
  nodes_other = list(nodes = c(a = 1, b = 2)), nodes_short = list(nodes = 1), nodes_far = list(nodes = c(1, 3)), nodes_half = list(nodes = c(1, 1.5)), nodes_part = list(patterns = list(up = up, down = -up), nodes = c(up = 1)), seed = list(seed = 7, n_bootstraps = 20) ),
  fit = fits$bc2, of = 'ancombc_trend')
agree(list(default = list(alpha = 0.05), holm = list(p_adjust = 'holm'), same = list(p_adjust = 'BH', groups = 'three'), other = list(alpha = 0.4, seed = 5L, n_bootstraps = 10)), fit = fits$bc2, of = posthoc)

agree(cases <- lapply(tables, function (x) list(counts = x)), groups = 'three', data = meta, of = 'structural_zeros')
agree(g <- lapply(groups, function (g) list(groups = g)), counts = X, data = meta, neg_lb = TRUE, of = 'structural_zeros')
agree(lapply(objs, function (o) list(counts = o)), groups = 'three', of = 'structural_zeros')
agree(lapply(bad, function (v) list(neg_lb = v)), counts = X, groups = 'two', data = meta, of = 'structural_zeros')


# lefse() ====================================================================

wide <- cbind(more, more[, 1:6] * 3L); wide[1:9, 41:43] <- wide[1:9, 41:43] * 40L; colnames(wide) <- paste0('f', 1:46)
taxa <- cbind(Phylum = rep(c('P1', 'p2', 'P3', 'P1'), length.out = 46L), Class = rep(paste0('C', 1:6), length.out = 46L), Genus = paste0('G', 1:46))
taxa[c(7, 9), 'Phylum'] <- NA; taxa[c(3, 12), 'Class'] <- ''; taxa[20:22, 'Genus'] <- NA
rownames(taxa) <- colnames(wide)
trees <- list(
  matrix = taxa, bare = unname(taxa), order = taxa[46:1, ], frame = as.data.frame(taxa), lineage = stats::setNames(apply(taxa, 1L, paste, collapse = '; '), rownames(taxa)), factor = factor(taxa[, 1L]), one = taxa[, 1L, drop = FALSE],
  otu = data.frame(.otu = rownames(taxa), taxa), same = replace(taxa, col(taxa) == 1L, 'P'), none = replace(taxa, col(taxa) == 1L, NA), bar = rbind(c('a|b', NA, NA), c('a', 'b', NA), taxa[-(1:2), ]), short = taxa[1:3, ], twice = `rownames<-`(taxa, c('f1', rownames(taxa)[-46L])),
  number = 1:46, yes = TRUE, no = FALSE, text = 'a', list = list(1), empty = taxa[, 0L], wrong = `rownames<-`(taxa, letters[c(1:26, 1:20)]) )
agree(lapply(trees, function (v) list(taxonomy = v)), counts = wide, groups = 'three', data = meta, lda_threshold = 0, of = 'lefse')
agree(lapply(trees, function (v) list(taxonomy = v)), counts = wide, groups = 'two', data = meta, split = 'site', of = 'lefse')
agree(list(turned = list(counts = t(wide), margin = 2L), named = list(counts = unname(wide)), total = list(total = NULL), sparse = list(counts = if (requireNamespace('Matrix', quietly = TRUE)) Matrix::Matrix(wide, sparse = TRUE) else wide), gap = list(groups = 'gap')),
      counts = wide, groups = 'two', data = meta, taxonomy = taxa, of = 'lefse')
moxi <- moxi_object(wide, data = meta, taxonomy = as.data.frame(taxa))
agree(list(moxi = list(counts = moxi), split = list(counts = moxi, split = 'site')), groups = 'two', taxonomy = TRUE, of = 'lefse')
agree(list(
  plain = list(), subgroups = list(subgroups = 'site'), sub_same = list(subgroups = 'site', same_subgroups = TRUE), sub_gap = list(subgroups = 'gap'), sub_one = list(subgroups = 'same'), sub_factor = list(subgroups = 'fac', groups = 'two', min_subgroup = 0),
  sub_number = list(subgroups = 'dose'), sub_values = list(subgroups = rep(1:3, 6)), sub_short = list(subgroups = 1:3), sub_none = list(subgroups = 'nothing'), sub_split = list(subgroups = 'two', split = 'site', min_subgroup = 1),
  all_pairs = list(one_against_one = TRUE), few = list(min_subgroup = 3), loose = list(min_subgroup = 3, wilcoxon_alpha = 0.5, alpha = 0.9), only = list(wilcoxon = FALSE), all = list(boot_fraction = 1), half = list(boot_fraction = 0.5, n_bootstraps = 3),
  least = list(boot_fraction = 0.1), zeros = list(zeros = 'mult'), raw = list(total = NULL), one = list(total = 1), low = list(lda_threshold = -1), high = list(lda_threshold = 1e9), seed = list(seed = 9), holm = list(p_adjust = 'holm', alpha = 0.5),
  groups = list(groups = 'same'), missing = list(groups = NULL), number = list(groups = 'dose'), split = list(split = 'site', split_adjust = 'level'), taken = list(groups = 'ord') ),
  counts = wide, groups = 'three', data = meta, of = 'lefse')


# dirmult_ttest(), dirmult_lm(), rademu() =====================================

agree(list(
  plain = list(), scaled = list(scale_sd = 0.5), turned = list(contrast = c('b', 'a'), scale_sd = 0.5), pair = list(contrast = c('a', 'b'), scale_sd = 0.5), rest = list(contrast = c('c', NA), scale_sd = 1), many = list(n_draws = 60, seed = 9),
  prior = list(pseudocount = 0.1), level = list(conf_level = 0.5, alpha = 0.6), one = list(n_draws = 1), parts = list(counts = more / 7), empty = list(counts = tables$empty), bare = list(counts = unname(more)),
  single = list(groups = replace(meta$three, 1:17, 'a')), split = list(split = 'site', groups = 'two', alpha = 0.6), level_split = list(split = 'site', groups = 'two', split_adjust = 'level', alpha = 0.6), default = list(n_draws = 128L), real = list(seed = 5),
  no_groups = list(groups = NULL), two = list(counts = more[, 1:2]) ), counts = more, groups = 'three', data = meta, of = 'dirmult_ttest')
load <- exp(seq_len(n) / 5)
agree(list(
  plain = list(), tss = list(scale_model = 'TSS'), clr = list(scale_model = 'c', scale_sd = 0), both = list(scale_model = c('tss', 'clr')), hc0 = list(se_type = 'HC0'), classical = list(se_type = 'cl'), ambiguous = list(se_type = 'hc'), words = list(se_type = c('hc0', 'x')),
  load = list(load = load, load_sd = 0.2), loads = list(load = 'day', load_sd = 'dose'), load_values = list(load = stats::setNames(rev(load), rev(rownames(X))), load_sd = seq_len(n) / 9), load_alone = list(load = 'day'), sd_alone = list(load_sd = 1), load_scale = list(load = 'day', load_sd = 1, scale_sd = 1),
  load_model = list(load = 'day', load_sd = 1, scale_model = 'clr'), load_zero = list(load = replace(load, 2, 0), load_sd = 1), load_text = list(load = 'two', load_sd = 1), load_lost = list(load = 'nothing', load_sd = 1), load_na = list(load = 'hole', load_sd = 0.1), load_short = list(load = load[-1L], load_sd = 1),
  sd_minus = list(load = load, load_sd = -1), sd_na = list(load = load, load_sd = 'hole'), sd_text = list(load = load, load_sd = 'two'), sd_factor = list(load = load, load_sd = factor(1)), sd_short = list(load = load, load_sd = 1:2), sd_list = list(load = load, load_sd = list(1)), sd_none = list(load = load, load_sd = numeric(0)),
  load_vector = list(data = NULL, groups = meta$two, load = load, load_sd = 1), load_data = list(data = meta$two, groups = meta$two, load = load, load_sd = 1), load_bare = list(counts = unname(more), data = `rownames<-`(meta, NULL), load = 'day', load_sd = 'dose'),
  random = list(groups = NULL, formula = ~ two + (1 | three)), random_se = list(groups = NULL, formula = ~ two + (1 | three), se_type = 'hc3'), random_classical = list(groups = NULL, formula = '~ day + (1 | three)', se_type = 'classical'), each = list(groups = NULL, formula = ~ two + (1 | day)),
  one_value = list(groups = NULL, formula = ~ two + (1 | same)), lost = list(groups = NULL, formula = ~ two + (1 | nothing)), day = list(groups = NULL, formula = ~ day * two, term = 'day'), leverage = list(groups = replace(meta$two, 3, 'alone')), alias = list(groups = NULL, formula = ~ day + twice),
  only = list(groups = NULL, formula = ~ 1), no_int = list(groups = NULL, formula = ~ 0 + three, p_adjust = 'holm', alpha = 0.5), split = list(split = 'site', scale_model = 'tss'), split_load = list(split = 'site', load = 'day', load_sd = 'dose'), split_random = list(split = 'site', groups = NULL, formula = ~ day + (1 | three)),
  default = list(n_draws = 1000L, counts = X), real = list(seed = 5) ), counts = more, groups = 'two', data = meta, of = 'dirmult_lm')

few  <- more[, 1:8]
mark <- data.frame(covariate = c('twoskin', 'two', 'day'), feature = c('f1', 'f2', 'f5'))
few  <- `colnames<-`(few, colnames(X))
agree(list(
  plain = list(), flat = list(penalize = FALSE), wald = list(score_tests = FALSE), none = list(score_tests = character(0)), one = list(score_tests = 'day'), term = list(score_tests = c('two', 'day')), own = list(score_tests = 'twoskin'), lost = list(score_tests = c('two', 'nothing', 'x')),
  some = list(score_tests = mark), some_lost = list(score_tests = replace(mark, 'feature', 'f99')), some_wrong = list(score_tests = replace(mark, 'covariate', 'x')), some_empty = list(score_tests = mark[0L, ]), some_bare = list(score_tests = mark['feature']), some_factor = list(score_tests = data.frame(covariate = factor('day'), feature = factor('f2'))),
  na = list(score_tests = NA_character_), subjects = list(subjects = 'three'), paired = list(subjects = rep(1:9, 2)), dates = list(subjects = 'when'), one_subject = list(subjects = 'same'), hole = list(subjects = 'gap'), levels = list(subjects = 'level'), few_iters = list(max_iters = 3), low = list(max_abs_coef = 10),
  loose = list(tol = 0.1), wide = list(constraint_param = 5), alpha = list(alpha = 0.5, p_adjust = 'holm', conf_level = 0.5), zeros = list(counts = X), empty = list(counts = tables$empty), bare = list(counts = unname(X)), split = list(split = 'site'), split_some = list(split = 'site', score_tests = 'day'),
  split_level = list(split = 'site', split_adjust = 'level', subjects = 'three') ), counts = few, formula = ~ two + day, data = meta, of = 'rademu')
agree(lapply(list(year = ~ I(day + 2000), years = ~ two + I(day * 100 + 2000), random = ~ two + (1 | three), three = ~ three, no_int = ~ 0 + two, only = ~ 1, many = ~ three * site, alias = ~ day + twice, spline = ~ splines::ns(day, 2), site = ~ `Body Site`), function (f) list(formula = f)),
      counts = few, data = meta, of = 'rademu')
agree(list(site = list(score_tests = 'Body Site'), code = list(score_tests = '`Body Site`'), both = list(score_tests = 'Body Siteskin'), full = list(score_tests = '`Body Site`skin')), counts = few, formula = ~ `Body Site` + three, data = meta, of = 'rademu')


# corncob()'s estimates without a standard error: NaN, where other tests have NA.
tiny <- cbind(a = c(3, 0, 1, 0, 12, 0, 0, 0, 0, 0), b = c(7193, 6800, 7424, 8251, 7273, 7315, 6640, 7755, 7410, 6519))
expect_identical(native_differ(list(few = list(
  'corncob', counts = tiny, formula = ~ h + splines::ns(v, 2),
  data = data.frame(h = c('p', 'q')[c(1, 2, 2, 1, 2, 1, 1, 1, 1, 2)], v = c(5, 3, 6, 7, 8, 2, 9, 1, 4, 10) / 7) ))), character(0))


# Any number of threads.
for (fn in fns) expect_identical(native_call(fn, counts = more, groups = 'two', data = meta, cpus = 1L), native_call(fn, counts = more, groups = 'two', data = meta, cpus = 2L), info = fn)
# (So many draws are refused before anything is allocated.)
expect_identical(native_differ(list(ttest = list('dirmult_ttest', counts = X, groups = 'site', data = meta, n_draws = 2e6), lm = list('dirmult_lm', counts = X, groups = 'site', data = meta, n_draws = 1e6 + 1))), character(0))
