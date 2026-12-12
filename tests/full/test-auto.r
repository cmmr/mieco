# Arguments whose default is "auto" (?mieco_conditions, "Messages"): each
# defaults to "auto" in formals() and in mieco_schema() (with its `auto`
# text); a call that has to choose signals exactly one mieco_auto condition
# for it, naming the function and the argument; giving the value chosen
# gives the same result; and a value given is said nothing about.

source('schema_probes.r', local = TRUE)
fx <- schema_fixtures()
local(envir = fx, {
  cz5  <- cz[, 1:5]
  ord_c <- pcoa(bray(counts))
})


# The cases: one call per (function, argument) that makes the function
# choose. `exact`: the value said is rounded for display, so the value
# given back is the one the result's history keeps. `ignore`: attributes
# that say a value was chosen (combat()'s and mmuphin()'s `pseudocount`).
# `give`: how to give the value back, when not as it is (diablo()'s
# pseudocounts of the blocks that chose one; the others stay "auto").
DIABLO_PC <- function (v) list(a = v[['a']], b = 'auto')
AUTO_CASES <- list(

  # The pseudocount: a table with zeros, and a norm that takes logs.
  list('aitchison',            'pseudocount', quote(aitchison(cz, cpus = cpus))),
  list('alr',                  'pseudocount', quote(alr(cz, denominator = 'F1', cpus = cpus))),
  list('alt_gower',            'pseudocount', quote(alt_gower(cz, norm = 'clr', cpus = cpus))),
  list('ancom',                'pseudocount', quote(ancom(cz, 'grp', meta, cpus = cpus))),
  list('ancombc',              'pseudocount', quote(ancombc(cz, ~ grp + x, meta, cpus = cpus))),
  list('assoc_pearson',        'pseudocount', quote(assoc_pearson(cz, permutations = 9L, cpus = cpus))),
  list('assoc_spearman',       'pseudocount', quote(assoc_spearman(cz, norm = 'clr', permutations = 9L, cpus = cpus))),
  list('balance',              'pseudocount', quote(balance(cz, 'F1', c('F2', 'F3')))),
  # log_ratio(): only when a sample's numerator or denominator sums to 0.
  list('log_ratio',            'pseudocount', quote(log_ratio(cz, 'F1', 'F2'))),
  list('beta_div',             'pseudocount', quote(beta_div(cz, 'aitchison', cpus = cpus))),
  list('beta_div_rarefied',    'pseudocount', quote(beta_div_rarefied(ec, 'aitchison', depth = 40, times = 2, cpus = cpus))),
  list('binomial_deviance',    'pseudocount', quote(binomial_deviance(cz, norm = 'clr', cpus = cpus))),
  list('bray',                 'pseudocount', quote(bray(cz, norm = 'clr', cpus = cpus))),
  list('canberra',             'pseudocount', quote(canberra(cz, norm = 'clr', cpus = cpus))),
  list('chebyshev',            'pseudocount', quote(chebyshev(cz, norm = 'clr', cpus = cpus))),
  list('clark',                'pseudocount', quote(clark(cz, norm = 'clr', cpus = cpus))),
  list('coda_dendrogram',      'pseudocount', quote(coda_dendrogram(cz, cpus = cpus))),
  list('coda_lasso',           'pseudocount', quote(coda_lasso(cz, 'x', meta, n_folds = 3, cpus = cpus))),
  list('coda_lasso_pairwise',  'pseudocount', quote(coda_lasso_pairwise(cz, 'x', meta, n_folds = 3, cpus = cpus))),
  list('combat',               'pseudocount', quote(combat(cz, 'grp', ~ x, meta, norm = 'clr', cpus = cpus)), ignore = 'pseudocount'),
  list('cross_assoc',          'pseudocount', quote(cross_assoc(cz, meta['x'], norm = 'clr', cpus = cpus))),
  list('da_lm',                'pseudocount', quote(da_lm(cz, ~ grp, meta, cpus = cpus))),
  list('da_ttest',             'pseudocount', quote(da_ttest(cz, 'grp', meta, cpus = cpus))),
  list('da_wilcoxon',          'pseudocount', quote(da_wilcoxon(cz, 'grp', meta, cpus = cpus))),
  list('diablo',               'pseudocount', quote(diablo(list(a = cz, b = counts), 'grp', meta, norm = 'clr', cpus = cpus)), give = DIABLO_PC),
  list('diablo_tune',          'pseudocount', quote(diablo_tune(list(a = cz, b = counts), 'grp', meta, norm = 'clr', n_features = 2:3, n_folds = 2, n_repeats = 1, cpus = cpus)), give = DIABLO_PC),
  list('elastic_net',          'pseudocount', quote(elastic_net(cz, 'x', meta, n_folds = 3, cpus = cpus))),
  list('envfit',               'pseudocount', quote(envfit(ord_c, counts = cz, norm = 'clr', permutations = 9, cpus = cpus))),
  list('euclidean',            'pseudocount', quote(euclidean(cz, norm = 'clr', cpus = cpus))),
  list('fastancom',            'pseudocount', quote(fastancom(cz, 'grp', meta, cpus = cpus))),
  list('feature_volatility',   'pseudocount', quote(feature_volatility(cz, 'subj', 'day', data = meta, norm = 'clr', n_trees = 5, cpus = cpus))),
  list('first_differences',    'pseudocount', quote(first_differences(cz, 'subj', 'day', meta, norm = 'clr'))),
  list('forward_select',       'pseudocount', quote(forward_select(cz, ~ grp + x, meta, norm = 'clr', permutations = 9, alpha = 1, cpus = cpus))),
  list('gower',                'pseudocount', quote(gower(cz, norm = 'clr', cpus = cpus))),
  list('horn',                 'pseudocount', quote(horn(cz, norm = 'log', cpus = cpus))),
  list('ilr',                  'pseudocount', quote(ilr(cz, cpus = cpus))),
  list('kulczynski',           'pseudocount', quote(kulczynski(cz, norm = 'log', cpus = cpus))),
  list('lda',                  'pseudocount', quote(lda(cz5, 'grp', meta, norm = 'log', cpus = cpus))),
  list('limma',                'pseudocount', quote(limma(xm, groups = g12, cpus = cpus))),
  list('linda',                'pseudocount', quote(linda(cz, ~ grp, meta, zero_handling = 'pseudocount', cpus = cpus))),
  list('lorentzian',           'pseudocount', quote(lorentzian(cz, norm = 'clr', cpus = cpus))),
  list('mahalanobis_distance', 'pseudocount', quote(mahalanobis_distance(cz5, norm = 'log', cpus = cpus))),
  list('manhattan',            'pseudocount', quote(manhattan(cz, norm = 'clr', cpus = cpus))),
  list('minkowski',            'pseudocount', quote(minkowski(cz, norm = 'clr', cpus = cpus))),
  list('mmuphin',              'pseudocount', quote(mmuphin(cz, 'grp', ~ x, meta, cpus = cpus)), ignore = 'pseudocount', exact = TRUE),
  list('motyka',               'pseudocount', quote(motyka(cz, norm = 'log', cpus = cpus))),
  list('nmit',                 'pseudocount', quote(nmit(cz, 'subj', meta, norm = 'clr', cpus = cpus))),
  list('normalize',            'pseudocount', quote(normalize(cz, 'clr', cpus = cpus))),
  list('oplsda',               'pseudocount', quote(oplsda(cz, 'grp', meta, norm = 'clr', cpus = cpus))),
  list('pca',                  'pseudocount', quote(pca(cz, norm = 'clr', cpus = cpus))),
  list('pcoa_biplot',          'pseudocount', quote(pcoa_biplot(ord_c, cz, norm = 'clr', cpus = cpus))),
  list('ord_biplot',           'pseudocount', quote(ord_biplot(ord_c, cz, norm = 'clr', cpus = cpus))),
  list('ord_biplot',           'pseudocount', quote(ord_biplot(unclass(ord_c)[, , drop = FALSE], cz, norm = 'clr', cpus = cpus))),
  list('phi_s',                'pseudocount', quote(phi_s(cz, cpus = cpus))),
  list('philr',                'pseudocount', quote(philr(ec * c(0, 1, 1, 1), tree, cpus = cpus))),
  list('philr_distance',       'pseudocount', quote(philr_distance(ec * c(0, 1, 1, 1), tree, cpus = cpus))),
  list('plot_abundance',       'pseudocount', quote(plot_abundance(cz, norm = 'clr', cpus = cpus))),
  list('plot_composition',     'pseudocount', quote(plot_composition(cz, heatmap = TRUE, cpus = cpus))),
  list('plot_ternary',         'pseudocount', quote(plot_ternary(cz, parts = list(1, 2, 3), groups = 'grp', data = meta, center = TRUE))),
  list('plsda',                'pseudocount', quote(plsda(cz, 'grp', meta, norm = 'clr', cpus = cpus))),
  list('principal_response_curves', 'pseudocount', quote(principal_response_curves(cz, rep(c('c', 'd1', 'd2', 'c'), 5), rep(1:5, each = 4), norm = 'clr', n_axes = 2, permutations = 9, cpus = cpus))),
  list('random_forest',        'pseudocount', quote(random_forest(cz, 'grp', meta, norm = 'clr', n_trees = 25, n_folds = 2, cpus = cpus))),
  list('rda',                  'pseudocount', quote(rda(cz, norm = 'clr', cpus = cpus))),
  list('rho_p',                'pseudocount', quote(rho_p(cz, cpus = cpus))),
  list('soergel',              'pseudocount', quote(soergel(cz, norm = 'log', cpus = cpus))),
  list('splsda',               'pseudocount', quote(splsda(cz, 'grp', meta, norm = 'clr', cpus = cpus))),
  list('splsda_tune',          'pseudocount', quote(splsda_tune(cz, 'grp', meta, norm = 'clr', n_features = 2:3, n_folds = 2, n_repeats = 1, cpus = cpus))),
  list('squared_euclidean',    'pseudocount', quote(squared_euclidean(cz, norm = 'clr', cpus = cpus))),
  list('variation_array',      'pseudocount', quote(variation_array(cz, cpus = cpus))),
  list('varpart',              'pseudocount', quote(varpart(cz, ~ grp, ~ x, data = meta, norm = 'clr', cpus = cpus))),
  list('vlr',                  'pseudocount', quote(vlr(cz, cpus = cpus))),
  list('wave_hedges',          'pseudocount', quote(wave_hedges(cz, norm = 'log', cpus = cpus))),

  # Chosen from `y`.
  list('coda_lasso',           'family',           quote(coda_lasso(counts, 'grp', meta, n_folds = 3, cpus = cpus))),
  list('coda_lasso_pairwise',  'family',           quote(coda_lasso_pairwise(counts, 'x', meta, n_folds = 3, cpus = cpus))),
  list('elastic_net',          'family',           quote(elastic_net(counts, 'grp', meta, n_folds = 3, cpus = cpus))),
  list('coda_lasso',           'lambda_min_ratio', quote(coda_lasso(counts, 'grp', meta, n_folds = 3, cpus = cpus))),
  list('coda_lasso_pairwise',  'lambda_min_ratio', quote(coda_lasso_pairwise(counts, 'x', meta, n_folds = 3, cpus = cpus))),
  list('elastic_net',          'lambda_min_ratio', quote(elastic_net(counts, 'x', meta, n_folds = 3, cpus = cpus))),
  list('random_forest',        'criterion',        quote(random_forest(counts, 'grp', meta, n_trees = 25, n_folds = 2, cpus = cpus))),
  list('random_forest',        'max_features',     quote(random_forest(counts, 'x', meta, n_trees = 25, n_folds = 2, cpus = cpus))),
  list('random_forest',        'n_folds',          quote(random_forest(counts, 'grp', meta, n_trees = 25, cpus = cpus))),

  # From the number of samples.
  list('tsne',          'perplexity',    quote(tsne(dm, max_iters = 50, cpus = cpus)), exact = TRUE),
  list('tsne',          'gradient',      quote(tsne(dm, max_iters = 50, cpus = cpus))),
  list('tsne',          'learning_rate', quote(tsne(dm, max_iters = 50, cpus = cpus)), exact = TRUE),
  list('umap',          'n_neighbors',   quote(umap(bray(counts[1:9, ]), n_epochs = 20, cpus = cpus))),
  list('umap',          'n_epochs',      quote(umap(dm, n_neighbors = 5, cpus = cpus))),
  list('isomap',        'n_neighbors',   quote(isomap(bray(counts[1:4, ]), cpus = cpus))),
  list('diffusion_map', 'n_neighbors',   quote(diffusion_map(dm, cpus = cpus))),
  list('dmm',           'n_types',       quote(dmm(counts[1:4, ], cpus = cpus))),
  list('enterotype',    'n_types',       quote(enterotype(counts, cpus = cpus))),
  list('rarefy',        'depth',         quote(rarefy(ec))),
  list('mantel_correlogram', 'n_classes', quote(mantel_correlogram(dm, cbind(meta$x, rep(1:4, 5)), permutations = 9, cpus = cpus))),
  list('nodf_test',     'n_swaps',       quote(nodf_test(ec, n_draws = 9L, cpus = cpus))),
  list('limma_voom',    'span',          quote(limma_voom(xd * 3, groups = g12, cpus = cpus)), exact = TRUE),

  # From the method of the input.
  list('assoc_network', 'threshold',     quote(assoc_network(assoc, cpus = cpus))),
  list('assoc_pairs',   'threshold',     quote(assoc_pairs(assoc))),

  # The power analyses' study sizes.
  list('alpha_power',       'sizes', quote(alpha_power(adiv, 'grp', meta, n_draws = 10, cpus = cpus))),
  list('alpha_power',       'test',  quote(alpha_power(adiv, 'grp', meta, sizes = c(3, 5), n_draws = 10, cpus = cpus))),
  list('permanova_power',   'sizes', quote(permanova_power(dm, 'grp', meta, n_draws = 10, permutations = 29, cpus = cpus))),
  list('composition_power', 'sizes', quote(suppressWarnings(composition_power(counts, 'grp', meta, n_draws = 10, cpus = cpus))))
)

# "auto" arguments tested in their own files, and why.
AUTO_ELSEWHERE <- c(
  'coda_lasso$n_folds', 'coda_lasso_pairwise$n_folds', 'elastic_net$n_folds', 'splsda_tune$n_folds',
  'diablo_tune$n_folds', 'feature_volatility$rfe_folds', 'log_ratio_features$n',
  'alpha_div_rarefied$depth', 'beta_div_rarefied$depth', 'decontam$method',
  # Unused: the metric compares proportions, so no pseudocount is ever chosen.
  'divergence$pseudocount' )


# A result without its histories (the order in which they list the
# arguments differs), at any depth of a list.
strip <- function (x, ignore = NULL) {
  attr(x, '.mieco') <- NULL
  for (a in ignore) attr(x, a) <- NULL
  if (is.list(x) && !is.data.frame(x)) for (k in seq_along(x)) if (!is.null(x[[k]])) x[[k]] <- strip(x[[k]])
  x
}
said <- function (cl) {
  out <- list()
  res <- withCallingHandlers(
    suppressWarnings(eval(cl, fx)),
    mieco_auto = function (m) { out[[length(out) + 1L]] <<- m; invokeRestart('muffleMessage') } )
  list(result = res, said = out)
}
history_value <- function (res, arg) {
  h <- attr(res, '.mieco', exact = TRUE)$history
  h[[length(h)]]$args[[arg]]
}

grDevices::pdf(NULL)
for (cs in AUTO_CASES) {

  fn   <- cs[[1]]
  arg  <- cs[[2]]
  info <- paste0(fn, '(', arg, ')')
  f    <- get(fn, asNamespace('mieco'))

  # The default, in formals() and in the schema.
  expect_identical(formals(f)[[arg]], 'auto', info = info)
  p <- Filter(function (q) q$name == arg, mieco_schema(fn)$params)[[1L]]
  expect_identical(p$default, 'auto', info = info)
  expect_true(is.character(p$auto) && grepl('"auto"', p$auto, fixed = TRUE), info = info)

  # One message for the argument, naming the function.
  r1 <- tryCatch(said(cs[[3]]), error = function (e) e)
  if (inherits(r1, 'error')) { expect_null(conditionMessage(r1), info = info); next }
  m  <- Filter(function (x) identical(x$arg, arg), r1$said)
  expect_identical(length(m), 1L, info = info)
  if (length(m) != 1L) next
  m <- m[[1L]]
  expect_identical(class(m), c('mieco_auto', 'message', 'condition'), info = info)
  expect_identical(m$fn, fn, info = info)
  expect_true(is.atomic(m$value) && length(m$value) >= 1L && length(m$value) <= 10L, info = info)
  expect_true(startsWith(conditionMessage(m), paste0(arg, ' = ')), info = info)
  expect_true(nchar(conditionMessage(m)) <= 100L, info = info)

  # The value given back: the same result, and nothing said of it.
  v  <- if (isTRUE(cs$exact) && !is.null(history_value(r1$result, arg))) history_value(r1$result, arg) else m$value
  if (is.function(cs$give)) v <- cs$give(v)
  cl <- cs[[3]]
  if (identical(cl[[1L]], quote(suppressWarnings))) cl[[2L]][[arg]] <- v else cl[[arg]] <- v
  r2 <- tryCatch(said(cl), error = function (e) e)
  if (inherits(r2, 'error')) { expect_null(conditionMessage(r2), info = info); next }
  expect_false(any(vapply(r2$said, function (x) identical(x$arg, arg), logical(1))), info = info)
  expect_identical(strip(r2$result, cs$ignore), strip(r1$result, cs$ignore), info = info)
}
grDevices::dev.off()


# Every exported argument whose default is "auto" has a case here, or is
# tested elsewhere.
ns   <- asNamespace('mieco')
have <- vapply(AUTO_CASES, function (cs) paste0(cs[[1]], '$', cs[[2]]), '')
for (fn in getNamespaceExports('mieco')) {
  f <- get(fn, ns)
  if (!is.function(f)) next
  for (arg in names(formals(f))) {
    if (!identical(formals(f)[[arg]], 'auto')) next
    k <- paste0(fn, '$', arg)
    expect_true(k %in% c(have, AUTO_ELSEWHERE), info = k)
  }
}


# No pseudocount is said for a table without zeros, nor where the norm
# takes no logs.
expect_identical(capture.output(r <- aitchison(fx$counts)), character(0))
expect_identical(capture.output(r <- bray(fx$cz)), character(0))
expect_identical(capture.output(r <- normalize(fx$cz, 'percent')), character(0))

# A wrapper's own name, once, however many fits it makes.
m <- list()
r <- withCallingHandlers(
  beta_div_rarefied(fx$ec, 'aitchison', depth = 40, times = 3),
  mieco_auto = function (x) { m[[length(m) + 1L]] <<- x; invokeRestart('muffleMessage') })
expect_identical(vapply(m, `[[`, '', 'arg'), 'pseudocount')
expect_identical(m[[1L]]$fn, 'beta_div_rarefied')

# NULL is "auto", and isn't recorded as a value given.
expect_identical(
  strip(suppressMessages(aitchison(fx$cz, pseudocount = NULL))),
  strip(suppressMessages(aitchison(fx$cz))) )

# The pseudocount is half the smallest value above zero, to two
# significant digits.
z <- fx$counts / 7
z[1, 1] <- 0
m <- tryCatch(aitchison(z), mieco_auto = identity)
expect_identical(m$value, signif(min(z[z > 0]) / 2, 2))
