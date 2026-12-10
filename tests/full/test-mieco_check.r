#test_that("mieco_check() checks requests as the functions would", {

  meta <- data.frame(
    status = c('a', 'b', 'a', 'b'), age = c(30, 41, 52, 63), subj = c('s1', 's1', 's2', 's2'),
    stringsAsFactors = FALSE )
  arg_of <- function (expr) tryCatch({ expr; NA_character_ }, mieco_input_error = function (e) e$arg)


  # Choices: registries through their matchers, fixed ones by prefix.
  expect_identical(
    mieco_check('da_test', list(test = 'Mann-Whitney', groups = 'status'), meta),
    list(test = 'da_wilcoxon', groups = 'status') )
  expect_identical(
    mieco_check('beta_div', list(metric = 'braycurtis', norm = 'TSS', margin = 2)),
    list(metric = 'bray', norm = 'percent', margin = 2L) )
  expect_identical(mieco_check('pcoa', list(correction = 'cail')), list(correction = 'cailliez'))
  expect_identical(arg_of(mieco_check('pcoa', list(correction = 'zz'))), 'correction')
  expect_error(mieco_check('pcoa', list(correction = 'zz')), 'none, lingoes, cailliez')
  expect_identical(arg_of(mieco_check('beta_div', list(metric = 'shannon'))), 'metric')
  expect_identical(mieco_check('list_metrics', list(nm = NA)), list(nm = NA))

  # A wrapper's `...`: the chosen method's arguments.
  z <- mieco_check('da_test', list(test = 'linda', groups = 'status', zero_handling = 'imp', alpha = 0.1), meta)
  expect_identical(z$zero_handling, 'imputation')
  expect_identical(arg_of(mieco_check('da_test', list(test = 'linda', zero_handling = 'zz'))), 'zero_handling')
  expect_identical(arg_of(mieco_check('da_test', list(test = 'linda', no_such = 1))), 'no_such')
  expect_identical(arg_of(mieco_check('da_test', list(no_such = 1))), 'no_such')

  # Numbers: type, whole numbers and limits.
  expect_identical(mieco_check('pcoa', list(n_axes = 2)), list(n_axes = 2L))
  expect_identical(arg_of(mieco_check('pcoa', list(n_axes = 0))), 'n_axes')
  expect_error(mieco_check('pcoa', list(n_axes = 0)), 'at least 1')
  expect_identical(arg_of(mieco_check('nmds', list(seed = 1.5))), 'seed')
  expect_identical(arg_of(mieco_check('da_ttest', list(groups = 'status', alpha = 1.5))), 'alpha')
  expect_identical(arg_of(mieco_check('da_ttest', list(groups = 'status', conf_level = 1))), 'conf_level')
  expect_identical(arg_of(mieco_check('da_ttest', list(groups = 'status', alpha = 'x'))), 'alpha')
  expect_identical(arg_of(mieco_check('da_ttest', list(groups = 'status', var_equal = NA))), 'var_equal')
  expect_identical(arg_of(mieco_check('pcoa', list(n_axes = c(1, 2)))), 'n_axes')

  # NULL, R-only and required arguments.
  expect_identical(mieco_check('beta_div', list(metric = 'bray', pseudocount = NULL)), list(metric = 'bray', pseudocount = NULL))
  expect_identical(arg_of(mieco_check('pcoa', list(n_axes = NULL))), 'n_axes')
  expect_identical(arg_of(mieco_check('pcoa', list(dm = 1))), 'dm')
  expect_identical(arg_of(mieco_check('pcoa', list(cpus = 2))), 'cpus')
  expect_identical(arg_of(mieco_check('da_test', list())), 'test')
  expect_identical(arg_of(mieco_check('list_methods', list())), 'wrapper')

  # Columns of `data`, and their kind.
  expect_identical(arg_of(mieco_check('da_test', list(test = 'linda', groups = 'nope'), meta)), 'groups')
  expect_error(mieco_check('da_test', list(test = 'linda', groups = 'nope'), meta), 'status, age, subj')
  expect_identical(arg_of(mieco_check('alpha_cor', list(groups = 'status'), meta)), 'groups')
  expect_identical(mieco_check('alpha_cor', list(groups = 'age'), meta), list(groups = 'age'))
  expect_identical(
    mieco_check('dist_ord', list(method = 'dbrda', groups = c('status', 'age'), given = 'subj'), meta),
    list(method = 'dbrda', groups = c('status', 'age'), given = 'subj') )
  expect_identical(arg_of(mieco_check('dist_ord', list(method = 'dbrda', given = 'zz'), meta)), 'given')
  # Values, one per sample.
  expect_identical(mieco_check('permanova', list(groups = c('x', 'y', 'x', 'y')), meta)$groups, c('x', 'y', 'x', 'y'))
  expect_identical(arg_of(mieco_check('permanova', list(groups = list(1, 2, 3)), meta)), 'groups')

  # Levels of another argument's column.
  expect_identical(mieco_check('da_ttest', list(groups = 'status', contrast = list('b', 'a')), meta)$contrast, c('b', 'a'))
  expect_identical(arg_of(mieco_check('da_ttest', list(groups = 'status', contrast = c('b', 'z')), meta)), 'contrast')

  # A summary of the data instead of the data, as JSON would give it.
  info <- list(
    columns   = list(status = list(class = 'categorical', levels = list('a', 'b')), age = list(class = 'numeric')),
    features  = list('F1', 'F2', 'F3'),
    n_samples = 4 )
  expect_identical(mieco_check('log_ratio', list(numerator = list('F1'), denominator = 2:3), info),
                   list(numerator = 'F1', denominator = 2:3))
  expect_identical(arg_of(mieco_check('log_ratio', list(numerator = 'F9', denominator = 1), info)), 'numerator')
  expect_identical(arg_of(mieco_check('log_ratio', list(numerator = 1, denominator = 4), info)), 'denominator')
  expect_identical(arg_of(mieco_check('alpha_cor', list(groups = 'status'), info)), 'groups')
  expect_identical(arg_of(mieco_check('pcoa', list(), list(columns = list(a = list(class = 'text'))))), 'data')
  expect_identical(arg_of(mieco_check('pcoa', list(), list(cols = 1))), 'data')

  # Models: formulas, and their parts.
  z <- mieco_check('alpha_lm', list(formula = list(
    terms = c('status', 'age'), interactions = list(c('status', 'age')),
    random = list(group = 'subj', slope = 'age', correlated = FALSE) )), meta)
  expect_identical(z$formula, '~ status + age + status:age + (age || subj)')
  expect_identical(
    mieco_check('alpha_lm', list(formula = list(terms = 'status', splines = list(list(var = 'age', df = 2)))), meta)$formula,
    '~ status + splines::ns(age, 2)' )
  expect_identical(
    mieco_check('dbrda', list(formula = list(terms = 'status', condition = 'subj')), meta)$formula,
    '~ status + Condition(subj)' )
  expect_identical(mieco_check('linda', list(formula = '~ status + (1 | subj)'), meta)$formula, '~status + (1 | subj)')
  expect_identical(mieco_check('linda', list(formula = 'status + age'), meta)$formula, '~status + age')
  expect_identical(arg_of(mieco_check('linda', list(formula = list(terms = 'status', random = list(group = 'subj', slope = 'age'))), meta)), 'formula')
  expect_identical(arg_of(mieco_check('deseq2', list(formula = '~ status + (1 | subj)'), meta)), 'formula')
  expect_identical(arg_of(mieco_check('da_lm', list(formula = list(terms = 'status', condition = 'age')), meta)), 'formula')
  expect_identical(arg_of(mieco_check('da_lm', list(formula = list(terms = 'nope')), meta)), 'formula')
  expect_identical(arg_of(mieco_check('da_lm', list(formula = '~ status + nope'), meta)), 'formula')
  expect_identical(arg_of(mieco_check('alpha_lm', list(formula = list(terms = 'status', splines = list(list(var = 'subj')))), meta)), 'formula')
  expect_identical(arg_of(mieco_check('da_lm', list(formula = list(terms = 'status', bogus = 1)), meta)), 'formula')

  # A request that the function accepts is accepted, and runs.
  args <- mieco_check('beta_div', list(metric = 'Bray-Curtis', norm = 'percent'))
  expect_true(is_mieco(do.call(beta_div, c(list(mieco::ex_counts), args)), 'dist'))

  # Arguments of mieco_check() itself.
  expect_identical(arg_of(mieco_check('no_such_fn')), 'fn')
  expect_identical(arg_of(mieco_check(1)), 'fn')
  expect_identical(arg_of(mieco_check('pcoa', 1)), 'args')
  expect_identical(arg_of(mieco_check('pcoa', list(1))), 'args')
  expect_identical(arg_of(mieco_check('pcoa', list(n_axes = 2, n_axes = 3))), 'args')
  expect_identical(arg_of(mieco_schema('no_such_fn')), 'fn')

  # Plots: the arguments of the kind of result drawn, given by its kinds or
  # by the result itself.
  expect_identical(
    mieco_check('plot_scatter', list(groups = 'status', ellipses = 'conf', legend = 'bott'), meta, kind = 'ord'),
    list(groups = 'status', ellipses = 'confidence', legend = 'bottom') )
  # The ordination's legend is outside the plot: "right" or "bottom".
  expect_identical(arg_of(mieco_check('plot_scatter', list(legend = 'topright'), kind = 'ord')), 'legend')
  expect_identical(arg_of(mieco_check('plot_scatter', list(ellipses = 'zz'), kind = 'ord')), 'ellipses')
  expect_error(mieco_check('plot_scatter', list(ellipses = 'zz'), kind = 'ord'), 'none, confidence, prediction')
  expect_identical(arg_of(mieco_check('plot_scatter', list(groups = 'nope'), meta, kind = 'ord')), 'groups')
  expect_identical(arg_of(mieco_check('plot_scatter', list(data = meta), kind = 'ord')), 'data')
  expect_identical(arg_of(mieco_check('plot_scatter', list(conf_level = 1), kind = 'ord')), 'conf_level')
  # An argument of another plot of the same kind, or of no kind.
  expect_identical(arg_of(mieco_check('plot_scatter', list(numerator = 'F1'), kind = 'ord')), 'numerator')
  expect_error(mieco_check('plot_scatter', list(numerator = 'F1'), kind = 'ord'), 'for a result of kind "ord"')
  expect_identical(mieco_check('plot_rank', list(numerator = 'F1', axes = 2), kind = 'ord'), list(numerator = 'F1', axes = 2L))
  expect_identical(arg_of(mieco_check('plot_scatter', list(no_such = 1))), 'no_such')
  expect_error(mieco_check('plot_scatter', list(no_such = 1)), 'for any kind of result')
  # Kinds as a result has them: the first that has plots is the one drawn.
  expect_identical(
    mieco_check('plot_forest', list(n_features = 5, conf_level = 0.9), kind = c('deseq2', 'da', 'features')),
    list(n_features = 5L, conf_level = 0.9) )
  expect_identical(arg_of(mieco_check('plot_volcano', list(n_features = 5), kind = c('deseq2', 'da', 'features'))), 'n_features')
  # A plot the kind hasn't.
  expect_identical(arg_of(mieco_check('plot_volcano', list(), kind = 'ord')), 'kind')
  expect_error(mieco_check('plot_volcano', list(), kind = 'ord'), 'plot_scatter\\(\\), plot_rank\\(\\)')
  expect_error(mieco_check('plot_volcano', list(), kind = 'alpha'), 'which has no plot')
  # The result itself: its own plots.
  ord <- pcoa(bray(mieco::ex_counts))
  expect_identical(mieco_check('plot_scatter', list(spiders = 'median'), kind = ord), list(spiders = 'median'))
  expect_identical(arg_of(mieco_check('plot_rank', list(), kind = ord)), 'kind')
  expect_error(mieco_check('plot_rank', list(), kind = ord), 'its plots are plot_scatter\\(\\)')
  expect_identical(arg_of(mieco_check('plot_scatter', list(), kind = 1)), 'kind')
  # Without a kind: accepted when some kind accepts it.
  expect_identical(mieco_check('plot_scatter', list(ellipses = 'data', labels = TRUE)), list(ellipses = 'data', labels = TRUE))
  expect_identical(arg_of(mieco_check('plot_scatter', list(ellipses = 'zz'))), 'ellipses')
  # `kind` is only for plots; x and `...` are R-only.
  expect_identical(arg_of(mieco_check('pcoa', list(), kind = 'ord')), 'kind')
  expect_identical(arg_of(mieco_check('plot_scatter', list(x = 1), kind = 'ord')), 'x')
  # plot_tree(): its own arguments, and a lefse() result's.
  expect_identical(mieco_check('plot_tree', list(type = 'clad')), list(type = 'cladogram'))
  expect_identical(mieco_check('plot_tree', list(layout = 'radial'), kind = 'lefse'), list(layout = 'radial'))
  expect_identical(arg_of(mieco_check('plot_tree', list(layout = 'zz'), kind = 'lefse')), 'layout')
  # The removed names are not functions.
  for (fn in c('plot.mieco_ord', 'plot.mieco', 'abundance_plot', 'composition_plot', 'frequency_plot',
               'ternary_plot', 'tree_plot', 'plot_ord', 'plot_kernels'))
    expect_identical(arg_of(mieco_check(fn)), 'fn', info = fn)
  expect_identical(mieco_check('plot_abundance', list(n_features = 10, legend = 'bottom')), list(n_features = 10L, legend = 'bottom'))

  # A request that plot_scatter() accepts is accepted, and draws.
  args <- mieco_check('plot_scatter', list(groups = 'grp', spiders = 'median', hulls = TRUE),
                      data.frame(grp = rep(c('a', 'b'), length.out = nrow(ord))), kind = ord)
  grDevices::pdf(NULL)
  expect_silent(do.call(plot_scatter, c(list(ord, data = data.frame(grp = rep(c('a', 'b'), length.out = nrow(ord)))), args)))
  grDevices::dev.off()

  # The rules between arguments.
  rules <- list(
    list(one_of = c('a', 'b')),
    list(any_of = c('a', 'c')),
    list(when = list(list(param = 'a', is = 1)), requires = 'c', forbids = 'b') )
  specs <- list(a = list(default = NULL), b = list(default = NULL), c = list(default = NULL))
  expect_null(schema_rules(rules, list(a = 1, c = 2), specs))
  expect_error(schema_rules(rules, list(a = 1, b = 2, c = 2), specs), 'exactly one')
  expect_error(schema_rules(rules, list(b = 2), specs), 'at least one')
  expect_error(schema_rules(rules[3], list(a = 1), specs), '`c` is needed')
  expect_error(schema_rules(rules[3], list(a = 1, b = 1, c = 1), specs), "can't be given")

#})
