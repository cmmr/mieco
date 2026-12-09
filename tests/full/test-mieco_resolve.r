#test_that("mieco_resolve() says what a form needs, as mieco_check() checks it", {

  meta <- data.frame(
    treatment = rep(c('a', 'b', 'c', 'd', 'e', 'f'), each = 4),
    status    = rep(c('x', 'y'), 12),
    age       = seq(20, 66, by = 2),
    subject   = c(NA, rep(sprintf('s%d', 1:6), length.out = 23)),
    stringsAsFactors = FALSE )
  info <- mieco_data(data = meta)
  msgs <- function (x) vapply(x$problems, `[[`, '', 'message')
  types <- function (x) vapply(x$problems, `[[`, '', 'type')


  # The data's summary: per column, the samples of each level and those
  # missing; the table's values, features and tree.
  expect_identical(info$columns$treatment$n, rep(4, 6))
  expect_identical(info$columns$subject$n_missing, 1L)
  expect_identical(info$columns$age, list(class = 'numeric', n_distinct = 24L, n_missing = 0L))
  expect_identical(info$n_samples, 24L)

  # A numeric column's distinct values: the groups of a function that reads
  # numbers as groups (n_levels, levels_below_samples), not an outcome's
  # (min_levels, max_levels). Unknown (no `n_distinct`), they hold.
  m2 <- data.frame(dose = rep(c(1.5, 3, 4.5), 8), conc = rep(c(1.5, 3, 4.5, 6), 6), age = meta$age, status = meta$status)
  i2 <- mieco_data(data = m2)
  expect_identical(i2$columns$dose$n_distinct, 3L)
  expect_true(mieco_resolve('plot_ternary', list(groups = 'dose'), i2)$ok)
  r <- mieco_resolve('plot_ternary', list(groups = 'conc'), i2)
  expect_false(r$ok)
  expect_true(any(grepl('"conc" has 4 distinct values', msgs(r))))
  expect_true(mieco_resolve('plot_ternary', list(groups = 'conc'), list(columns = list(conc = list(class = 'numeric'))))$ok)
  expect_false(mieco_resolve('count_ord', list(method = 'lda', groups = 'age'), i2)$ok)
  expect_true(mieco_resolve('count_ord', list(method = 'lda', groups = 'dose'), i2)$ok)
  expect_true(mieco_resolve('coda_lasso', list(y = 'age'), i2)$ok)
  expect_true(mieco_resolve('dist_test', list(test = 'mirkat', groups = 'age'), i2)$ok)
  expect_identical(schema_data(list(columns = list(x = list(class = 'numeric', n_distinct = list(3)))))$columns$x$n_distinct, 3)
  expect_error(schema_data(list(columns = list(x = list(class = 'numeric', n_distinct = 'many')))),
               '`data\\$columns\\$x\\$n_distinct` must be a number')
  d <- mieco_data(ex_counts, tree = ex_tree)
  expect_identical(d$values, 'counts')
  expect_identical(d$n_features, ncol(ex_counts))
  expect_true(d$tree)
  expect_identical(mieco_data(ex_counts / rowSums(ex_counts))$values, 'proportions')
  expect_identical(mieco_data(ex_counts / 2.5)$values, 'abundances')
  expect_false(mieco_data(ex_counts)$tree)
  expect_identical(schema_data(list(features = list('a', 'b'), tips = list('a')))$n_features, 2L)
  expect_true(schema_data(list(tips = list('a')))$tree)
  expect_error(schema_data(list(values = 'reads')), class = 'mieco_input_error')
  expect_error(schema_data(list(columns = list(g = list(class = 'categorical', levels = c('a', 'b'), n = 3)))),
               class = 'mieco_input_error')
  expect_error(schema_data(list(tree = 'yes')), class = 'mieco_input_error')


  # A test of two groups, of six: refused as a data problem, with every
  # problem reported; the tests the data allow.
  x <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment'), meta)
  expect_false(x$ok)
  expect_null(x$args)
  expect_identical(x$method, 'alpha_wilcoxon')
  expect_identical(types(x), 'data')
  expect_identical(x$problems[[1]]$arg, 'groups')
  expect_true(grepl('exactly 2 levels', msgs(x)[[1]]))
  expect_true(grepl('"treatment" has 6 levels', msgs(x)[[1]], fixed = TRUE))
  expect_error(mieco_check('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment'), meta),
               'exactly 2 levels', class = 'mieco_input_error')
  ch <- x$choices$test
  expect_identical(names(ch), list_alpha_tests('id'))
  expect_null(ch$alpha_kruskal)
  expect_null(ch$alpha_lm)
  expect_true(grepl('exactly 2 levels', ch$alpha_ttest))
  expect_true(grepl('must be numeric', ch$alpha_cor))
  # With a contrast, or pairwise, it takes the groups.
  expect_true(mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment', pairwise = TRUE), meta)$ok)
  y <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment', contrast = c('a', 'b')), meta)
  expect_true(y$ok)
  expect_identical(y$args$contrast, c('a', 'b'))
  expect_null(y$choices$test$alpha_ttest)
  # Two groups.
  expect_true(mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'status'), meta)$ok)

  # The arguments a form shows, for the method chosen: the method's own,
  # whether they apply, and why not.
  p <- x$params
  expect_true(all(c('test', 'groups', 'given', 'formula', 'contrast', 'pairwise', 'p_adjust', 'strata') %in% names(p)))
  expect_false(any(c('x', 'data', '...', 'cpus') %in% names(p)))
  expect_true(p$contrast$active)
  expect_false(p$p_adjust$active)
  expect_identical(p$p_adjust$why, 'Only used when `pairwise` is TRUE.')
  expect_false(p$given$active)
  expect_true(grepl('one variable', p$given$why))
  expect_identical(p$p_adjust$default, 'holm')
  expect_true(p$test$required)
  expect_false(p$groups$required)
  z <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon'), meta)
  expect_true(z$params$groups$required)
  expect_identical(z$problems[[1]]$type, 'missing')
  expect_identical(z$problems[[1]]$arg, 'groups')
  expect_error(mieco_check('alpha_test', list(test = 'alpha_wilcoxon'), meta), 'needs `groups`')
  # A rule turned round: `strata_method` applies only with `strata`.
  expect_false(p$strata_method$active)

  # alpha_cor() takes a numeric variable; the wrapper refuses others.
  w <- mieco_resolve('alpha_test', list(test = 'alpha_cor', groups = 'status'), meta)
  expect_identical(types(w), 'data')
  expect_true(mieco_resolve('alpha_test', list(test = 'alpha_cor', groups = 'age'), meta)$ok)


  # A DA test: the method's rules under the wrapper (`zeros` and
  # `pseudocount` at most one), its needs (whole-number counts), and every
  # problem at once.
  sm <- c(mieco_data(data = meta), list(values = 'proportions', n_features = 30L))
  r <- mieco_resolve('da_test', list(test = 'linda', groups = 'treatment', zeros = 'mult', pseudocount = 0.5), sm)
  expect_identical(r$method, 'linda')
  expect_identical(msgs(r), '`pseudocount` can\'t be given when `zeros` is given.')
  expect_error(mieco_check('da_test', list(test = 'linda', groups = 'treatment', zeros = 'mult', pseudocount = 0.5)),
               'pseudocount', class = 'mieco_input_error')
  expect_false(r$params$pseudocount$active)
  r <- mieco_resolve('da_test', list(test = 'deseq2', groups = 'treatment', no_such = 1, alpha = 2), sm)
  expect_identical(types(r), c('invalid', 'invalid', 'data'))
  expect_identical(vapply(r$problems, function (p) paste0('', p$arg), ''), c('no_such', 'alpha', 'test'))
  expect_true(grepl('whole-number counts', msgs(r)[[3]]))
  expect_true(grepl('whole-number counts', r$choices$test$deseq2))
  expect_null(r$choices$test$linda)
  r2 <- mieco_resolve('da_test', list(test = 'linda', groups = 'treatment'), mieco_data(data = meta))
  expect_true(grepl('exactly 2 levels', r2$choices$test$edger_exact))
  expect_true(grepl('exactly 2 levels', r2$choices$test$metagenomeseq))
  expect_null(r2$choices$test$deseq2)
  # The settings of a method are vectors, and da_sensitivity() varies
  # them with several values (the `...`'s `vary`).
  ch <- mieco_schema('da_test')$params[[2]]$choices
  expect_identical(ch[[match('linda', vapply(ch, `[[`, '', 'id'))]]$settings, c('zero_handling', 'zeros', 'pseudocount'))
  expect_identical(ch[[match('indicator_species', vapply(ch, `[[`, '', 'id'))]]$settings, character(0))
  expect_identical(mieco_check('da_sensitivity', list(test = 'linda', pseudocount = c(0.1, 1)))$pseudocount, c(0.1, 1))
  expect_error(mieco_check('da_test', list(test = 'linda', pseudocount = c(0.1, 1))), class = 'mieco_input_error')

  # A method of one variable needs `groups` (or, for da_test(), a formula
  # of one); a model, `groups` or `formula`.
  expect_identical(mieco_resolve('da_test', list(test = 'edger_exact'))$problems[[1]]$type, 'missing')
  expect_true(mieco_resolve('da_test', list(test = 'edger_exact', formula = '~ status'), meta)$ok)
  expect_identical(mieco_resolve('da_test', list(test = 'linda'))$problems[[1]]$arg, 'groups')
  expect_true(mieco_resolve('da_test', list(test = 'linda', formula = '~ status + age'), meta)$ok)
  # A method of no design: the model's arguments have no effect.
  o <- mieco_resolve('dist_ord', list(method = 'pcoa'))
  expect_true(o$ok)
  expect_false(o$params$groups$active)
  expect_true(grepl('no model of the samples', o$params$groups$why))
  # The wrapper's `groups` is mantel()'s `y`.
  m <- mieco_resolve('dist_test', list(test = 'mantel', groups = 'status'), meta)
  expect_identical(m$problems[[1]]$type, 'data')
  expect_true(grepl('numeric', msgs(m)[[1]]))
  expect_true(mieco_resolve('dist_test', list(test = 'mantel', groups = 'age'), meta)$ok)
  expect_identical(mieco_resolve('dist_test', list(test = 'mantel_partial', groups = 'age'), meta)$problems[[1]]$arg, 'given')
  expect_true(grepl('at most 2 levels', mieco_resolve('dist_test', list(groups = 'treatment'), meta)$choices$test$mirkat))


  # Needs that are not about an argument.
  wide <- list(n_samples = 10L, n_features = 40L, values = 'counts', tree = FALSE)
  l <- mieco_resolve('count_ord', list(method = 'lda', groups = 'g'), wide)
  expect_identical(types(l), 'data')
  expect_true(grepl('more samples than features', msgs(l)[[1]]))
  expect_true(grepl('phylogenetic tree', l$choices$method$dpcoa))
  expect_null(l$choices$method$pca)
  expect_true(grepl('tree', mieco_resolve('beta_div', list(metric = 'unweighted_unifrac'), wide)$problems[[1]]$message))
  expect_identical(mieco_schema('lda')$needs$more_samples_than_features, TRUE)
  expect_identical(mieco_schema('deseq2')$needs, list(values = 'counts'))
  expect_identical(mieco_schema('faith')$needs, list(tree = TRUE))
  expect_null(mieco_schema('bray')$needs)
  # Unknown facts are taken to be met.
  expect_true(mieco_resolve('count_ord', list(method = 'lda', groups = 'g'))$ok)
  expect_silent(mieco_check('mpd', list()))
  # plot_abundance() offers no metric that needs a tree.
  pm <- vapply(mieco_schema('plot_abundance')$params[[match('metric', vapply(mieco_schema('plot_abundance')$params, `[[`, '', 'name'))]]$choices, `[[`, '', 'id')
  expect_false(any(c('unweighted_unifrac', 'weighted_unifrac', 'faith', 'beta_mpd', 'philr_distance') %in% pm))
  expect_true(all(c('bray', 'jaccard', 'aitchison') %in% pm))
  expect_error(mieco_check('plot_abundance', list(metric = 'unweighted_unifrac')), class = 'mieco_input_error')


  # Missing values: longitudinal methods refuse them.
  v <- mieco_resolve('volatility', list(x = 'age', subjects = 'subject', states = 'age'), meta)
  expect_identical(types(v), 'data')
  expect_true(grepl('"subject" has 1 missing value', msgs(v)[[1]], fixed = TRUE))
  # A level of one sample, for the neutral model.
  one <- data.frame(g = c(rep('a', 5), 'b'))
  expect_true(grepl('level "b"', mieco_resolve('neutral_model', list(groups = 'g'), one)$problems[[1]]$message, fixed = TRUE))
  # LEfSe's bootstrap subsamples must hold more samples than the groups.
  lf <- mieco_resolve('lefse', list(groups = 'treatment', boot_fraction = 0.2), meta)
  expect_identical(types(lf), 'data')
  expect_true(mieco_resolve('lefse', list(groups = 'treatment'), meta)$ok)


  # A request mieco_check() refuses, and mieco_resolve() reports, without
  # stopping; a bad `fn` stops both.
  b <- mieco_resolve('pcoa', list(n_axes = 0, correction = 'zz', 1))
  expect_identical(vapply(b$problems, function (p) paste0('', p$arg), ''), c('args', 'n_axes', 'correction'))
  expect_identical(mieco_resolve('pcoa', 'x')$problems[[1]]$arg, 'args')
  expect_identical(mieco_resolve('pcoa', list(), list(cols = 1))$problems[[1]]$arg, 'data')
  expect_identical(mieco_resolve('pcoa', list(), kind = 'ord')$problems[[1]]$arg, 'kind')
  expect_error(mieco_resolve('no_such_fn'), class = 'mieco_input_error')
  # mieco_check() and mieco_resolve() agree, request by request.
  reqs <- list(
    list('da_test', list(test = 'Mann-Whitney', groups = 'status'), meta),
    list('beta_div', list(metric = 'braycurtis', norm = 'TSS')),
    list('pcoa', list(n_axes = 0)),
    list('plot_scatter', list(groups = 'status', ellipses = 'conf'), meta, 'ord'),
    list('plot_volcano', list(), NULL, 'ord'),
    list('alpha_lm', list(groups = 'status', alternative = 'less')) )
  for (q in reqs) {
    res <- mieco_resolve(q[[1]], q[[2]], q[3][[1]], q[4][[1]])
    chk <- tryCatch(mieco_check(q[[1]], q[[2]], q[3][[1]], q[4][[1]]), mieco_input_error = function (e) e)
    expect_identical(inherits(chk, 'error'), !res$ok, info = q[[1]])
    if (res$ok) expect_identical(chk, res$args, info = q[[1]])
    else        expect_identical(conditionMessage(chk), res$problems[[1]]$message, info = q[[1]])
  }
  # A plot's arguments are its kind's.
  ps <- mieco_resolve('plot_scatter', list(groups = 'status'), meta, kind = 'ord')
  expect_true(all(c('groups', 'ellipses', 'biplot') %in% names(ps$params)))
  expect_false('x' %in% names(ps$params))


  # Rules turned round, in the schema's `when`.
  iso <- mieco_schema('isomap')$params
  nn  <- iso[[match('n_neighbors', vapply(iso, `[[`, '', 'name'))]]
  expect_true(any(vapply(nn$when, identical, logical(1), list(param = 'radius', is_null = TRUE))))
  ancom <- mieco_schema('ancom')$params
  ps <- ancom[[match('pseudocount', vapply(ancom, `[[`, '', 'name'))]]
  expect_true(any(vapply(ps$when, identical, logical(1), list(param = 'zeros', is_null = TRUE))))
  # And the ordination plots' arguments that some methods' results use.
  ord <- mieco_schema('plot_scatter')$kinds$ord$args
  ord <- stats::setNames(ord, vapply(ord, `[[`, '', 'name'))
  expect_identical(ord$biplot$methods, c('dbrda', 'capscale', 'rda', 'cca'))
  expect_identical(ord$target$methods, character(0))
  expect_true('oplsda' %in% ord$centroids$methods)

  # The conditions, in words; `any` and the conditions on the data.
  expect_true(rule_holds(when_any(when_is('a', 1), when_is('b', 2)), NULL, list(), function (nm) list(a = 0, b = 2)[[nm]]))
  expect_false(rule_holds(when_any(when_is('a', 1), when_is('b', 2)), NULL, list(), function (nm) list(a = 0, b = 0)[[nm]]))
  expect_identical(rule_text(when_min_per_level('groups', 2)), '`groups` has at least 2 samples in every level')
  expect_identical(rule_must(when_complete('subjects')), '`subjects` must have no missing values')
  expect_identical(rule_text(when_levels_below('groups', 'boot_fraction')),
                   '`groups` has fewer levels than `boot_fraction` of the samples')

  # Everything serializes as JSON.
  if (requireNamespace('jsonlite', quietly = TRUE)) {
    expect_true(nchar(jsonlite::toJSON(x, auto_unbox = TRUE, null = 'null')) > 100)
    expect_true(nchar(jsonlite::toJSON(mieco_schema(), auto_unbox = TRUE, null = 'null')) > 1e5)
  }

#})
