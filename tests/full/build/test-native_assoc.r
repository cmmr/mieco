# The associations among features as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: the same object, its attributes in the
# same order, the same errors, warnings and messages (plans/core_call.md, "Family
# B7, as built"). native_differ() is in helper.r, and the forms of a table and the
# odd values in native_forms.r.
source('../native_forms.r', local = TRUE)

FAST <- list(
  vlr = list(), rho_p = list(), phi_s = list(), sparcc = list(n_draws = 3), spiec_easi_mb = list(n_subsamples = 4, n_lambdas = 6), spiec_easi_glasso = list(n_subsamples = 4, n_lambdas = 6),
  secom_pearson = list(n_splits = 3, n_thresholds = 10), secom_spearman = list(n_splits = 3, n_thresholds = 10), secom_dcor = list(permutations = 9),
  assoc_spearman = list(), assoc_pearson = list() )
expect_true(all(c(names(FAST), 'feature_assoc', 'assoc_pairs') %in% native_functions()))
expect_identical(sort(names(FAST)), sort(FEATURE_ASSOCS$id))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)

# Fixed numbers, not R's generator: 24 samples, 7 features.
n <- 24L
X <- matrix((1:(7L * n) * 7919L) %% 31L, n, 7L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:7)))
X[X < 6L] <- 0L
X[, 2L]   <- X[, 1L] + 1:3
tables <- native_tables(X)
turned <- native_turned(tables)

for (fn in names(FAST)) {
  with <- function (...) c(list(fn), list(...), FAST[[fn]])
  agree(lapply(tables, function (x) with(counts = x)), info = fn)
  agree(lapply(turned, function (x) with(counts = x, margin = 2L, clust = 'average')), info = fn)
  agree(lapply(native_objects(X), function (x) with(counts = x)), info = fn)
  agree(lapply(stats::setNames(nm = c(DIST_CLUST, 'x')), function (cl) with(counts = X, clust = cl)), info = fn)
  agree(lapply(stats::setNames(nm = c('average', 'pcoa')), function (cl) with(counts = unname(X), clust = cl)), info = fn)
  for (arg in setdiff(names(formals(fn)), c('counts', 'bias_counts')))
    # (`rule`: match.arg()'s own words depend on R's version. A 1 x 1 matrix: base
    # R's arithmetic refuses it, and the core takes it as the number.)
    agree(native_cases(fn, c(list(counts = X), FAST[[fn]]), arg, if (arg == 'rule') list(or = 'or', and = 'and', a = 'a', both = c('or', 'and')) else
      NATIVE_BAD[setdiff(names(NATIVE_BAD), if (arg == 'max_bias_corr') 'numbers')]), info = paste(fn, arg))
}

agree(list(bad = list('assoc_spearman', counts = cbind(as.data.frame(X), a = 'b')), by = list('feature_assoc', counts = cbind(as.data.frame(X), a = 'b'), method = 'pearson'), vlr = list('feature_assoc', counts = cbind(as.data.frame(X), a = 'b'), method = 'vlr'),
           none = list('assoc_spearman')))
strata <- list(two = rep(1:2, 12), named = stats::setNames(rep(c('a', 'b'), each = 12), rev(rownames(X))), gaps = replace(rep(1:2, 12), 3:5, NA), na = rep(NA, n), few = 1:3, left = replace(rep(NA, n), 1:2, 1), text = 'a', list = list(1), null = NULL)
for (p in list(0, 9, rbind(n:1, 1:n))) agree(native_cases('assoc_spearman', list(counts = X, permutations = p, seed = 3), 'strata', strata), info = length(p))
agree(lapply(stats::setNames(nm = c(NORMS$id, 'x')), function (v) list('assoc_pearson', counts = X, norm = v)))

# Numerators and denominators -------------------------------------------------
sets <- list(name = 'f1', names = c('f3', 'f1'), factor = factor(c('f2', 'f4')), index = 2, indices = c(7, 1), whole = 3:5, flags = 1:7 > 4, flag = 1:7 == 2, short = c(TRUE, FALSE), no = rep(FALSE, 7),
             lost = 'g', losts = paste0('g', 1:7), twice = c('f1', 'f1', 'f2', 'f2'), again = c(1, 1), outside = 8, below = c(0, 9:15), part = 1.5, inf = Inf, all = 1:7, na = c(1, NA))
for (x in list(X, unname(X), X[, 1:2])) agree(unlist(lapply(c('rho_p', 'phi_s'), function (fn) native_cases(fn, list(counts = x), 'denominator', sets)), recursive = FALSE))
agree(lapply(list(zero = 0, half = 0.5), function (pc) list('vlr', counts = X + 1L, pseudocount = pc)))

# sparcc() --------------------------------------------------------------------
agree(list(
  draws   = list('sparcc', counts = X), basic = list('sparcc', counts = X, max_exclusions = 0, n_draws = 4), all = list('sparcc', counts = X, max_exclusions = 1e6, exclusion_threshold = 0, n_draws = 6),
  p       = list('sparcc', counts = X, permutations = 9, n_draws = 3, seed = 4), p_order = list('sparcc', counts = X, permutations = 9, n_draws = 3, clust = 'complete'),
  bare    = list('sparcc', counts = unname(X), permutations = 9, n_draws = 3, clust = 'single'), dense = list('sparcc', counts = X[, 1:4], n_draws = 5, max_exclusions = 6) ))

# spiec_easi_*() --------------------------------------------------------------
for (fn in c('spiec_easi_mb', 'spiec_easi_glasso')) agree(list(
  path    = list(fn, counts = X), given = list(fn, counts = X, lambda = c(0.6, 0.3, 0.1), n_subsamples = 5), one = list(fn, counts = X, lambda = 0.4, n_subsamples = 3),
  high    = list(fn, counts = X, lambda = c(0.02, 0.01), n_subsamples = 5), low = list(fn, counts = X, lambda = c(3, 2), n_subsamples = 5), zero = list(fn, counts = X, lambda = 0, n_subsamples = 3),
  end     = list(fn, counts = X, max_instability = 1, n_subsamples = 3), few = list(fn, counts = X, max_iters = 1, tol = 1e-12, max_instability = 1, n_subsamples = 3), size = list(fn, counts = X, subsample_size = 23),
  large   = list(fn, counts = X, subsample_size = 24), auto = list(fn, counts = X, pseudocount = NULL), again = list(fn, counts = X, pseudocount = 'auto'), seed = list(fn, counts = X, seed = 12L) ), info = fn)

# secom_*() -------------------------------------------------------------------
wide  <- matrix((1:(60L * n) * 104729L) %% 17L, n, 60L, dimnames = list(rownames(X), NULL))
other <- list(same = wide, turned = wide[n:1, ], bare = unname(wide), short = wide[-1L, ], lost = `rownames<-`(wide, paste0('x', 1:n)), twice = `rownames<-`(wide, replace(rownames(X), 2L, 'S01')),
              negative = -wide, missing = replace(wide, 5L, NA), text = matrix('a', n, 2L), list = list(1), number = 5, zeros = wide * 0, few = X, rarefied = suppressWarnings(rarefy(wide, depth = 20)),
              rbiom = structure(list(counts = t(wide + 0)), class = 'rbiom'), clr = suppressMessages(normalize(wide, 'clr')))
if (requireNamespace('Matrix', quietly = TRUE)) other$dgC <- native_sparse(wide[n:1, ])
for (fn in c('secom_pearson', 'secom_dcor')) {
  agree(native_cases(fn, c(list(counts = X), FAST[[fn]]), 'bias_counts', other), info = fn)
  agree(native_cases(fn, c(list(counts = t(X), margin = 2L), FAST[[fn]]), 'bias_counts', lapply(other[1:6], t)), info = fn)
  agree(list(no = c(list(fn, counts = X, winsorize = c(0, 1), max_bias_corr = 0, pseudocount = 1), FAST[[fn]]), gaps = c(list(fn, counts = replace(X, X < 20, 0)), FAST[[fn]]),
             all = c(list(fn, counts = X, max_bias_corr = Inf, seed = 3), FAST[[fn]])), info = fn)
}
agree(list(none = list('secom_dcor', counts = X, permutations = 0), p = list('secom_dcor', counts = X, permutations = 9, clust = 'average')))

# feature_assoc() -------------------------------------------------------------
agree(c(
  lapply(stats::setNames(nm = names(FAST)), function (m) c(list('feature_assoc', counts = X, method = m), FAST[[m]])),
  lapply(NATIVE_BAD, function (v) list('feature_assoc', counts = X, method = v)),
  lapply(stats::setNames(nm = c('propr', 'SparCC', 'spearman', 'Pearson', 'glasso', 'secom', 's', 'fast', 'zzz', '12')), function (m) list('feature_assoc', counts = X, method = m)),
  list(seed = list('feature_assoc', counts = X, method = 'vlr', seed = 4), args = list('feature_assoc', counts = X, method = 'rho_p', denominator = 'f1', clust = 'average'),
       given = list('feature_assoc', counts = X, method = 'sparcc', n_draws = 2, seed = 4), wrong = list('feature_assoc', counts = X, method = 'rho_p', denominator = 'q')) ))

# assoc_pairs() ---------------------------------------------------------------
R    <- cor(X)
from <- list(
  sparcc = sparcc(X, n_draws = 4), p = sparcc(X, n_draws = 3, permutations = 19), turned = sparcc(X, n_draws = 3, permutations = 19, clust = 'average'), bare = sparcc(unname(X), n_draws = 3, clust = 'average'),
  rho = rho_p(X), vlr = vlr(X), net = suppressWarnings(spiec_easi_mb(X, n_subsamples = 5)), secom = suppressWarnings(secom_spearman(X)), dcor = suppressWarnings(secom_dcor(X, permutations = 9)),
  pearson = assoc_pearson(X, norm = 'percent'), matrix = R, plain = unname(R), rows = `colnames<-`(R, NULL), cols = `rownames<-`(R, NULL), whole = diag(3L), ints = matrix(c(1L, -1L, -1L, 1L), 2L),
  near = R + 1e-12, off = replace(R, 2L, 0.2), ones = R * 2, na = replace(R, c(2L, 8L), NA), one = matrix(1), wide = R[1:3, ], flags = R > 0, dist = stats::dist(X), bray = bray(X), number = 5, text = 'a', null = NULL, list = list(1) )
agree(native_cases('assoc_pairs', list(), 'x', from))
agree(native_cases('assoc_pairs', list(threshold = 0), 'x', from))
agree(native_cases('assoc_pairs', list(alpha = 0.5, threshold = 0.1, p_adjust = 'holm'), 'x', from))
agree(native_cases('assoc_pairs', list(threshold = 1), 'x', from))
for (arg in c('threshold', 'alpha', 'p_adjust')) for (x in from[c('p', 'matrix', 'net')]) 
  agree(native_cases('assoc_pairs', list(x = x), arg, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (arg == 'alpha') 'numbers')]), info = arg)
agree(list(none = list('assoc_pairs'), wrong = list('assoc_pairs', threshold = -1)))
