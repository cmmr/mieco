# (Build tier. The validation tier's tests/full/validation/test-mieco_resolve.r has the rest.)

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
  r <- mieco_resolve('plot_ternary', list(groups = 'conc'), i2)
  expect_false(r$ok)
  expect_true(any(grepl('"conc" has 4 distinct values', msgs(r))))
  expect_true(mieco_resolve('plot_ternary', list(groups = 'conc'), list(columns = list(conc = list(class = 'numeric'))))$ok)
  expect_false(mieco_resolve('count_ord', list(method = 'lda', groups = 'age'), i2)$ok)
  expect_true(mieco_resolve('count_ord', list(method = 'lda', groups = 'dose'), i2)$ok)
  expect_true(mieco_resolve('coda_lasso', list(y = 'age'), i2)$ok)
  expect_true(mieco_resolve('dist_test', list(test = 'mirkat', groups = 'age'), i2)$ok)
  # (A summary as JSON gives it, its fields read alike; and one that is none.)
  fact <- function (cond, data, x = 'x') core_condition(c(list(param = 'v'), cond), list(v = x), data)$fact
  expect_identical(fact(list(n_levels = 2), list(columns = list(x = list(class = 'numeric', n_distinct = list(3))))), '"x" has 3 distinct values')
  expect_error(core_condition(list(param = 'v', is = 1), data = list(columns = list(x = list(class = 'numeric', n_distinct = 'many')))),
               '`data\\$columns\\$x\\$n_distinct` must be a number')
  d <- mieco_data(mieco::ex_counts, tree = mieco::ex_tree)
  expect_identical(d$values, 'counts')
  expect_identical(d$n_features, ncol(mieco::ex_counts))
  expect_true(d$tree)
  expect_identical(mieco_data(mieco::ex_counts / rowSums(mieco::ex_counts))$values, 'proportions')
  expect_identical(mieco_data(mieco::ex_counts / 2.5)$values, 'abundances')
  expect_false(mieco_data(mieco::ex_counts)$tree)
  # The number of features from their names, and a tree from its tips.
  needs <- function (needs, data) msgs(core_entry(list(a = list(type = 'number')), data = data, needs = needs))
  expect_identical(needs(list(min_features = 3), list(features = list('a', 'b'), tips = list('a'))), 'Needs at least 3 features; the data have 2.')
  expect_identical(needs(list(tree = TRUE), list(tips = list('a'))), character(0))
  expect_identical(needs(list(tree = TRUE), list(tree = FALSE)), "Needs a phylogenetic tree of the features, which the data don't have.")
  bad <- function (data) core_condition(list(param = 'v', is = 1), data = data)
  expect_error(bad(list(values = 'reads')), class = 'mieco_input_error')
  expect_error(bad(list(columns = list(g = list(class = 'categorical', levels = c('a', 'b'), n = 3)))), class = 'mieco_input_error')
  expect_error(bad(list(tree = 'yes')), class = 'mieco_input_error')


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
  expect_false('...' %in% names(p))
  # Arguments only an R caller gives are there too, marked, and refused.
  expect_true(all(c(p$x$r_only, p$data$r_only, p$cpus$r_only)))
  expect_false(p$groups$r_only)
  expect_true(p$x$required)
  expect_true(p$contrast$active)
  expect_false(p$p_adjust$active)
  expect_identical(p$p_adjust$why, 'Only used when `pairwise` is TRUE or `split` is given.')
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
  expect_error(mieco_check('da_test', list(test = 'linda', groups = 'treatment', zeros = 'mult', pseudocount = 0.5)),
               'pseudocount', class = 'mieco_input_error')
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
  expect_identical(mieco_check('da_sensitivity', list(test = 'linda', groups = 'status', pseudocount = c(0.1, 1)), meta)$pseudocount, c(0.1, 1))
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
  # Every function that must have a tree, or the features' distances
  # (taxa_dm), says so: phylo_signal() and beta_nti() as mpd_ses() does,
  # and philr() as philr_distance() does.
  tree_fns <- c(schema_source_env()$TREE_OR_TAXA_DM, 'phylo_signal', 'philr', 'philr_distance')
  expect_identical(tree_fns[!vapply(tree_fns, function (f) isTRUE(mieco_schema(f)$needs$tree), logical(1))],
                   character(0))
  expect_true(grepl('phylogenetic tree', msgs(mieco_resolve('beta_nti', list(), wide))[[1]]))
  # Unknown facts are taken to be met.
  expect_true(mieco_resolve('count_ord', list(method = 'lda', groups = 'g'))$ok)
  expect_silent(mieco_check('mpd', list()))
  # plot_abundance() offers no metric that needs a tree.
  pm <- vapply(mieco_schema('plot_abundance')$params[[match('metric', vapply(mieco_schema('plot_abundance')$params, `[[`, '', 'name'))]]$choices, `[[`, '', 'id')
  expect_false(any(c('unweighted_unifrac', 'weighted_unifrac', 'faith', 'beta_mpd', 'philr_distance') %in% pm))
  expect_true(all(c('bray', 'jaccard', 'aitchison') %in% pm))
  expect_error(mieco_check('plot_abundance', list(metric = 'unweighted_unifrac')), class = 'mieco_input_error')


  # Missing values: longitudinal methods that pair samples refuse them
  # (volatility() leaves those samples out).
  expect_true(mieco_resolve('volatility', list(x = 'age', subjects = 'subject', states = 'age'), meta)$ok)
  v <- mieco_resolve('first_differences', list(x = 'age', subjects = 'subject', states = 'age'), meta)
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
  # A plot's arguments are its kind's.
  ps <- mieco_resolve('plot_scatter', list(groups = 'status'), meta, kind = 'ord')
  expect_true(all(c('groups', 'ellipses', 'biplot') %in% names(ps$params)))
  expect_true(ps$params$x$r_only)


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
  expect_identical(ord$target$methods, 'procrustes')
  expect_true('oplsda' %in% ord$centroids$methods)

  # The conditions, in words; `any` and the conditions on the data.
  either <- list(any = list(list(param = 'a', is = 1), list(param = 'b', is = 2)))
  expect_true(core_condition(either, list(a = 0, b = 2))$holds)
  expect_false(core_condition(either, list(a = 0, b = 0))$holds)
  expect_identical(core_condition(list(param = 'groups', min_per_level = 2))$text, '`groups` has at least 2 samples in every level')
  expect_identical(core_condition(list(param = 'subjects', complete = TRUE))$must, '`subjects` must have no missing values')
  expect_identical(core_condition(list(param = 'groups', levels_below_samples = 'boot_fraction'))$text,
                   '`groups` has fewer levels than `boot_fraction` of the samples')

  # da_sensitivity()'s `...` is da_test()'s too (`via`): its design
  # arguments, design check and rules.
  sm2 <- list(columns = list(
    Sex = list(class = 'categorical', levels = c('F', 'M'), n = c(10, 10), n_missing = 0),
    `Body Site` = list(class = 'categorical', levels = letters[1:5], n = rep(4, 5), n_missing = 0) ), n_samples = 20L)
  expect_identical(mieco_schema('da_sensitivity')$params[[3]]$via, 'da_test')
  ds <- mieco_resolve('da_sensitivity', list(test = 'linda', groups = 'Sex'), sm2)
  expect_true(ds$ok)
  expect_identical(ds$args, list(test = 'linda', groups = 'Sex'))
  expect_true(all(c('groups', 'given', 'formula', 'data', 'zero_handling') %in% names(ds$params)))
  expect_identical(mieco_resolve('da_sensitivity', list(test = 'linda'), sm2)$problems[[1]]$arg, 'groups')
  expect_identical(mieco_resolve('da_sensitivity', list(test = 'edger_exact', groups = 'Body Site'), sm2)$problems[[1]]$type, 'data')
  expect_error(mieco_check('da_sensitivity', list(test = 'linda', groups = 'Sex', given = 'Body Site', formula = '~ Sex')),
               class = 'mieco_input_error')
  expect_identical(mieco_check('da_sensitivity', list(test = 'linda', groups = 'Sex', pseudocount = c(0.5, 1)), sm2)$pseudocount, c(0.5, 1))

  # A rule on an argument only an R caller gives: its state in `params`.
  he <- mieco_resolve('hill_extrapolation', list(incidence = FALSE))$params
  expect_false(he$data$active)
  expect_true(he$data$r_only)
  expect_identical(he$data$why, 'Only used when `incidence` is TRUE or `split` is given.')
  expect_true(mieco_resolve('hill_extrapolation', list(incidence = TRUE))$params$data$active)

  # One grouping: `groups` or a formula of one variable, not both; a column
  # whose name needs backticks is one variable.
  at <- mieco_resolve('alpha_test', list(test = 'alpha_kruskal', groups = 'Body Site', formula = '~ `Body Site`'), sm2)
  expect_identical(at$problems[[1]]$arg, 'formula')
  expect_true(mieco_resolve('alpha_test', list(test = 'alpha_kruskal', formula = '~ `Body Site`'), sm2)$ok)
  expect_true(grepl('exactly 2 levels', mieco_resolve('da_test', list(test = 'edger_exact', formula = '~ `Body Site`'), sm2)$problems[[1]]$message))
  bs <- data.frame(check.names = FALSE, `Body Site` = rep(c('a', 'b', 'c'), 4))
  av <- stats::setNames(seq_len(12) / 3, paste0('S', 1:12))
  rownames(bs) <- names(av)
  expect_true(is_mieco(alpha_test(av, 'alpha_kruskal', formula = ~ `Body Site`, data = bs), 'alpha_test'))
  # The model wrappers other than alpha_test() and da_test() take one of
  # `groups` and `formula`; mirkat's formula is of covariates of `groups`.
  expect_identical(mieco_resolve('dist_test', list(test = 'permanova', groups = 'Sex', formula = '~ Sex'), sm2)$problems[[1]]$arg, 'formula')
  expect_true(mieco_resolve('dist_test', list(test = 'mirkat', groups = 'Sex', formula = '~ `Body Site`'), sm2)$ok)
  expect_identical(mieco_resolve('dist_test', list(test = 'mirkat', formula = '~ Sex'), sm2)$problems[[1]]$arg, 'groups')
  expect_true(mieco_resolve('da_test', list(test = 'linda', groups = 'Sex', formula = '~ Sex + `Body Site`'), sm2)$ok)

  # A rule that wants one of a set: `...` is never a web caller's, so the
  # rest is needed; the R-only arguments a caller supplies (`supplies`).
  mr <- mieco_resolve('mantel_regression', list())
  expect_identical(mr$problems[[1]][c('arg', 'message', 'type')], list(arg = 'formula', message = '`formula` is needed.', type = 'missing'))
  expect_true(mr$params$formula$required)
  expect_identical(mieco_resolve('varpart', list())$problems[[1]]$arg, 'sets')
  expect_error(mieco_check('mantel_regression', list()), '`formula` is needed', class = 'mieco_input_error')
  expect_true(mieco_resolve('envfit', list())$ok)
  expect_true(mieco_resolve('envfit', list(), supplies = 'counts')$ok)
  # Its `pseudocount` default, "auto", is not one given: no counts are asked for.
  expect_true(mieco_resolve('envfit', list(), supplies = c('ord', 'data'))$ok)
  expect_false(mieco_resolve('envfit', list(pseudocount = 1), supplies = c('ord', 'data'))$ok)
  expect_identical(mieco_resolve('envfit', list(), supplies = character(0))$problems[[1]]$type, 'missing')
  expect_true(mieco_resolve('assoc_network_compare', list(groups = 'Sex'), sm2)$ok)
  expect_identical(mieco_resolve('assoc_network_compare', list(groups = 'Sex'), sm2, supplies = c('x', 'y'))$problems[[1]]$arg, 'counts')
  expect_true(mieco_resolve('assoc_network_compare', list(groups = 'Sex'), sm2, supplies = c('x', 'y', 'counts'))$ok)
  expect_identical(mieco_resolve('pcoa', list(), supplies = 1)$problems[[1]]$arg, 'supplies')

  # The second table of two (`y`): by column names, it is judged; not
  # given, it is missing, unless the caller supplies it itself.
  yd <- data.frame(ph = c(1, 2, 4), warm = c(TRUE, FALSE, TRUE), site = c('a', 'b', 'c'))
  for (fn in c('cross_assoc', 'halla', 'coinertia')) {
    p <- mieco_resolve(fn, list(), yd)$problems
    expect_identical(p, list(list(arg = 'y', message = paste0('`', fn, '()` needs `y`.'), type = 'missing', code = 'missing')), info = fn)
    expect_true(mieco_resolve(fn, list(), yd, supplies = c('x', 'y', 'data'))$ok, info = fn)
    expect_true(mieco_resolve(fn, list(), yd, supplies = 'x')$params$y$required, info = fn)
    expect_identical(mieco_check(fn, list(y = list('ph', 'warm')), yd)$y, c('ph', 'warm'), info = fn)
    expect_error(mieco_check(fn, list(y = 'site'), yd), '`y` must name numeric columns: site is not', class = 'mieco_input_error')
    expect_error(mieco_check(fn, list(y = c('ph', 'pH')), yd), '`y`: the metadata has no column "pH"', class = 'mieco_input_error')
    # From R, a table, or a vector of numbers.
    expect_identical(mieco_check(fn, list(y = yd[1:2]), yd)$y, yd[1:2], info = fn)
    expect_identical(mieco_check(fn, list(y = c(1, 5, 2)), yd)$y, c(1, 5, 2), info = fn)
    expect_false(mieco_resolve(fn, list(y = 5), yd)$ok, info = fn)
  }
  # A `y` supplied by the caller is a value like any other to the rules.
  expect_true(mieco_resolve('mantel', list(), supplies = c('dm', 'y'))$ok)
  rule <- function (r) length(core_entry(list(y = list(type = 'number')), list(r), supplies = 'y')$problems)
  expect_identical(rule(list(requires = 'y')), 0L)
  expect_identical(rule(list(forbids = 'y')), 1L)
  expect_identical(rule(list(when = list(list(param = 'y', is_null = TRUE)), requires = list(list(param = 'y', is = 1)))), 0L)
  expect_identical(rule(list(requires = list(list(param = 'y', is = 1)))), 1L)   # (A value that isn't known.)

#})


# What `data` may be: each malformed summary is a problem with `data`,
# named; the R-side helpers stop. ====

prob <- function (data) {
  r <- mieco_resolve('pcoa', list(), data = data)
  c(ok = r$ok, arg = r$problems[[1]]$arg, msg = r$problems[[1]]$message)
}
expect_identical(prob(list(columns = 1)),
                 c(ok = 'FALSE', arg = 'data', msg = '`data$columns` must be a list named by column.'))
expect_identical(prob(list(columns = list(a = list(class = 'numeric', n_missing = 'x'))))[['msg']],
                 '`data$columns$a$n_missing` must be a number.')
expect_identical(prob(list(n_samples = -1))[['msg']], '`data$n_samples` must be a number.')
expect_error(mieco_data(data = 1:3), '`data` must be a data frame.', class = 'mieco_input_error')
expect_error(mieco_data(mieco::ex_counts, tree = 1), '`tree` must be a phylo object.', class = 'mieco_input_error')


#test_that("a wrapper's method takes, through `...`, the arguments the wrapper doesn't have", {

  # batch_correct() has no `groups`: percentile_norm()'s, which it needs,
  # go through `...`, as the call takes them.
  pm <- data.frame(study = rep(c('a', 'b'), each = 12), dx = rep(c('case', 'control'), 12),
                   stringsAsFactors = FALSE)
  pargs <- list(method = 'percentile_norm', batch = 'study', groups = 'dx', control = 'control')
  r <- mieco_resolve('batch_correct', pargs, pm)
  expect_true(r$ok)
  expect_identical(r$args$groups, 'dx')
  expect_true(r$params$groups$required)
  expect_silent(mieco_check('batch_correct', pargs, pm))
  # Needed, and checked against the data, as the method's own.
  r <- mieco_resolve('batch_correct', pargs[c('method', 'batch', 'control')], pm)
  expect_identical(r$problems[[1]][c('arg', 'message', 'type')],
                   list(arg = 'groups', message = '`percentile_norm()` needs `groups`.', type = 'missing'))
  r <- mieco_resolve('batch_correct', utils::modifyList(pargs, list(control = 'healthy')), pm)
  expect_false(r$ok)
  expect_identical(r$problems[[1]]$arg, 'control')
  # A method that takes no `groups` still refuses it.
  r <- mieco_resolve('batch_correct', list(method = 'combat', batch = 'study', groups = 'dx'), pm)
  expect_identical(r$problems[[1]]$message, '`batch_correct()` has no argument `groups`.')
  # The candidate methods, judged with what the call gives.
  expect_null(mieco_resolve('batch_correct', pargs, pm)$choices$method$percentile_norm)

  # Every wrapper's methods: an argument of the method that the wrapper
  # neither has nor sets itself (its input; alpha_test()'s and da_test()'s
  # `term`, which `groups` gives with a `formula`) is the caller's to give
  # through `...`, as the call takes it.
  sets    <- list(alpha_test = 'term', da_test = 'term')
  renamed <- list(mantel = 'y', mantel_partial = 'y')   # dist_test()'s `groups`
  for (w in c('batch_correct', 'feature_assoc', 'replace_zeros', 'dist_ord', 'count_ord', 'dist_test', 'alpha_test', 'da_test')) {
    wf  <- names(formals(get(w, mode = 'function')))
    sel <- mieco_schema(w)$params[[2L]]$name
    for (id in list_methods(w)$id) {
      fn <- registry_fn(WRAPPER_REGISTRY[[w]], id)
      if (is.na(fn)) next
      mf <- setdiff(names(formals(get(fn, mode = 'function')))[-1L], c(wf, sets[[w]], renamed[[id]], '...'))
      for (nm in mf) {
        r <- mieco_resolve(w, stats::setNames(list(id, 1), c(sel, nm)))
        expect_false(any(grepl('has no argument', vapply(r$problems, `[[`, '', 'message'), fixed = TRUE)),
                     info = paste(w, id, nm))
      }
    }
  }
  expect_identical(mieco_resolve('da_test', list(test = 'da_lm', formula = '~ dx', term = 'dx'))$problems[[1]]$message,
                   '`da_test()` has no argument `term`.')

#})



#test_that("percentile_norm()'s `batch` may be NULL, as the function takes it", {

  pm <- data.frame(study = rep(c('a', 'b'), each = 12), dx = rep(c('case', 'control'), 12),
                   stringsAsFactors = FALSE)
  b <- Filter(function (p) p$name == 'batch', mieco_schema('percentile_norm')$params)[[1L]]
  expect_null(b$required)
  expect_true('default' %in% names(b))
  expect_null(b$default)
  expect_true(grepl('one batch', b$null, fixed = TRUE))
  expect_true(mieco_resolve('percentile_norm', list(groups = 'dx', control = 'control'), pm)$ok)
  expect_true(mieco_resolve('percentile_norm', list(batch = NULL, groups = 'dx', control = 'control'), pm)$ok)
  expect_true(mieco_resolve('batch_correct', list(method = 'percentile_norm', batch = NULL, groups = 'dx', control = 'control'), pm)$ok)
  expect_true(mieco_resolve('batch_correct', list(method = 'percentile_norm', groups = 'dx', control = 'control'), pm)$ok)

  # The other methods need the batches, as batch_correct() says.
  for (m in c('combat', 'mmuphin')) {
    r <- mieco_resolve('batch_correct', list(method = m), pm)
    expect_identical(r$problems[[1L]][c('arg', 'type')], list(arg = 'batch', type = 'missing'))
    expect_true(r$params$batch$required)
    expect_false(mieco_resolve('batch_correct', list(method = m, batch = NULL), pm)$ok)
    expect_error(batch_correct(mieco::ex_counts, m), '`batch` is required', class = 'mieco_input_error')
  }
  expect_false(mieco_resolve('batch_correct', list(method = 'percentile_norm', groups = 'dx', control = 'control'), pm)$params$batch$required)

#})



#test_that("the columns that a formula not given stands for", {

  fm <- data.frame(pH = 1:12 / 3, site = rep(c('a', 'b'), 6), id = sprintf('s%d', 1:12), one = 'x', two = 2, none = NA,
                   cage = rep(letters[1:6], 2), stringsAsFactors = FALSE)
  taken <- function (fn, args = list(), data = fm) mieco_resolve(fn, args, data)$params$formula$default_columns
  a <- taken('envfit', list(strata = 'cage'))
  expect_identical(a$columns, c('pH', 'site'))
  expect_identical(a$left_out, list(id = 'fewer than 2 samples per category', one = 'one value', two = 'one value', none = 'no values'))
  # The same from the summary of the data, and what the function does.
  expect_identical(taken('envfit', list(strata = 'cage'), mieco_data(data = fm)), a)
  set.seed(1)
  fo <- matrix(stats::rnorm(24), 12)
  fe <- suppressMessages(envfit(fo, fm, strata = 'cage', permutations = 9))
  expect_identical(unique(fe$variable), a$columns)
  expect_identical(attr(fe, 'left_out'), unlist(a$left_out))
  expect_identical(taken('forward_select')$columns, c('pH', 'site', 'cage'))
  expect_identical(taken('bioenv'), list(columns = 'pH', left_out = list(two = 'one value')))
  expect_identical(taken('phylo_signal')$columns, 'pH')
  # A summary that doesn't say how many samples or values: the column stays.
  expect_identical(taken('envfit', data = list(columns = list(
    g = list(class = 'categorical', levels = c('a', 'b')), x = list(class = 'numeric')))), list(columns = c('g', 'x'), left_out = structure(list(), names = character(0))))
  # Not for a formula given, nor without a summary, nor another argument.
  p <- mieco_resolve('envfit', list(formula = '~ pH'), fm)$params
  expect_false('default_columns' %in% names(p$formula))
  expect_null(taken('envfit', data = NULL))
  expect_false('default_columns' %in% names(p$axes))
  d <- Filter(function (q) q$name == 'formula', mieco_schema('bioenv')$params)[[1L]]$default_columns
  expect_identical(d, list(class = 'numeric', except = 'given', min_values = 2L, min_mean_per_level = 2L))
  expect_false(mieco_resolve('envfit', list(formula = '~ pH'), fm, supplies = c('ord', 'counts'))$ok)

#})



#test_that("what is constant within each column, as comparing every pair says", {

  pairs <- function (d) lapply(stats::setNames(nm = names(d)), function (nm) {
    by <- d[[nm]]
    if ((is.numeric(by) && any(by %% 1 != 0, na.rm = TRUE)) || !anyDuplicated(by[!is.na(by)])) return (NULL)
    x <- setdiff(names(d), nm)
    x[vapply(x, function (o) is.null(changed_within(d[[o]], by)), logical(1))]
  })
  set.seed(11)
  sub <- rep(1:150, each = 4)
  cd  <- data.frame(
    subject = sprintf('s%03d', sub), number = sub, sex = sample(c('f', 'm'), 150, TRUE)[sub],
    arm = factor(sample(letters[1:3], 150, TRUE)[sub]), day = rep(1:4, 150), ph = round(stats::rnorm(600), 1),
    age = round(stats::runif(150, 20, 60), 1)[sub], id = sprintf('x%03d', 1:600), one = 'k', none = NA, stringsAsFactors = FALSE )
  # One sample in 600 that differs, or has no value: more than a look at some finds.
  cd$almost <- cd$arm;  cd$almost[7] <- setdiff(levels(cd$arm), cd$arm[7])[1]
  cd$gap    <- cd$sex;  cd$gap[c(1, 9, 10, 11, 12)] <- NA
  cd$gap2   <- cd$gap;  cd$gap2[4] <- setdiff(c('f', 'm'), cd$sex[4])
  cd$part   <- cd$subject; cd$part[1:10] <- NA
  now <- constant_columns(cd)
  expect_identical(now, pairs(cd))
  expect_identical(now$subject, c('number', 'sex', 'arm', 'age', 'one', 'none', 'gap', 'part'))
  expect_null(now$id)
  expect_null(now$ph)
  expect_identical(mieco_data(data = cd)$columns$subject$constant, now$subject)
  for (i in 1:40) {
    d <- as.data.frame(lapply(stats::setNames(nm = letters[1:5]), function (j) {
      v <- sample(sample(2:6, 1L), 12L, TRUE) / if (j == 'e') 2 else 1
      v[sample(12L, sample(0:3, 1L))] <- NA
      v }))
    expect_identical(constant_columns(d), pairs(d), info = i)
  }
  # No samples, no columns, and a column that is a table.
  expect_identical(constant_columns(cd[0, 1:2]), list(subject = NULL, number = NULL))
  expect_identical(length(constant_columns(cd[0])), 0L)
  ct <- cd[1:8, c('subject', 'sex')]; ct$m <- matrix(1:16, 8)
  expect_identical(constant_columns(ct)[c('subject', 'm')], list(subject = 'sex', m = NULL))

#})
