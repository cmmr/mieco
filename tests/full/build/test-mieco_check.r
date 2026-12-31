# (Build tier. The validation tier's tests/full/validation/test-mieco_check.r has the rest.)

#test_that("mieco_check() checks requests as the functions would", {

  meta <- data.frame(
    status = c('a', 'b', 'a', 'b'), age = c(30, 41, 52, 63), subj = c('s1', 's1', 's2', 's2'),
    stringsAsFactors = FALSE )
  arg_of <- function (expr) tryCatch({ expr; NA_character_ }, mieco_input_error = function (e) e$arg)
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
  # Names of features, several, where a number would do; and colours by name, as JSON has them.
  expect_identical(mieco_check('plot_abundance', list(n_features = c('a', 'b'))), list(n_features = c('a', 'b')))
  expect_identical(mieco_check('plot_abundance', list(n_features = list('a', 'b'))), list(n_features = c('a', 'b')))
  expect_error(mieco_check('plot_abundance', list(n_features = 3:4)), 'takes at most 1 value, not 2')
  expect_error(mieco_check('plot_abundance', list(n_features = c('a', 'z')), list(features = c('a', 'b'))), "names features that the data don't have: z")
  expect_identical(mieco_check('plot_composition', list(col = list(Other = 'black'))), list(col = c(Other = 'black')))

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
  specs <- list(a = list(type = 'number'), b = list(type = 'number'), c = list(type = 'number'))
  says  <- function (rules, args) unlist(lapply(core_entry(specs, rules, args)$problems, `[[`, 'message'))
  expect_null(says(rules, list(a = 1, c = 2)))
  expect_true(any(grepl('exactly one', says(rules, list(a = 1, b = 2, c = 2)))))
  expect_true(any(grepl('at least one', says(rules, list(b = 2)))))
  expect_identical(says(rules[3], list(a = 1)), '`c` is needed when `a` is 1.')
  expect_identical(says(rules[3], list(a = 1, b = 1, c = 1)), "`b` can't be given when `a` is 1.")

#})

# NA among the values that da_sensitivity() varies is the base run's, of every setting of every
# method; the others are checked as ever, and come back as the function reads them.
tests <- list_da_tests()
for (i in which(!is.na(tests$settings))) for (nm in strsplit(tests$settings[[i]], ', ', fixed = TRUE)[[1L]]) {
  info  <- paste(tests$id[[i]], nm)
  spec  <- schema_call('.schema_takes', fn = 'da_sensitivity', chosen = tests$id[[i]], kinds = NULL)[[nm]]
  own   <- if (nm == 'phi_formula') c('~1', '~age') else if (is.null(spec$from)) spec$choices else vapply(spec$choices, `[[`, '', 'id')
  own   <- if (is.null(own) || 'number' %in% spec$forms) c(0.25, 0.75) else own[1:min(2L, length(own))]
  asked <- function (v) schema_request('.check', 'da_sensitivity', c(list(test = tests$id[[i]], groups = 'status'), stats::setNames(list(v), nm)), meta, NULL, 'counts', NULL)
  expect_true(isTRUE(spec$vary), info = info)
  a <- asked(own); b <- asked(c(own[1L], NA, own[-1L]))
  z     <- asked(if (nm == 'phi_formula') c(NA, own) else as.list(c(NA, own)))   # (A list for a formula is its parts.)
  expect_true(length(own) > 1L, info = info)
  expect_identical(b[c('ok', 'problems')], a[c('ok', 'problems')], info = info)
  if (a$ok) { expect_identical(b$args[[nm]], c(own[1L], NA, own[-1L]), info = info); expect_identical(z$args[[nm]], c(NA, own), info = info) }
  expect_identical(asked(c(NA, NA))$problems[[1L]]$message, paste0('`', nm, '`: every value is the base run\'s, so there is nothing to vary.'), info = info)
  expect_identical(asked(NA)$problems[[1L]]$arg, nm, info = info)
  expect_identical(asked(c(NA, TRUE))$problems[[1L]]$arg, nm, info = info)
}
vary <- function (...) mieco_check('da_sensitivity', list(test = 'da_ttest', groups = 'status', ...), meta)
expect_identical(vary(zeros = c('MULT', NA))$zeros, c('mult', NA))
expect_identical(vary(pseudocount = c(1L, NA))$pseudocount, c(1L, NA))
phi <- function (v) mieco_check('da_sensitivity', list(test = 'corncob', groups = 'status', phi_formula = v), meta)$phi_formula
expect_identical(phi(c('~ 1', NA, '~ age+subj')), c('~1', NA, '~age + subj'))
expect_error(phi(c('~ 1', '~ nope')), 'nope', class = 'mieco_input_error')
expect_error(vary(pseudocount = c(NA, -1)), 'must be greater than 0', class = 'mieco_input_error')
expect_error(vary(zeros = c(NA, 'zz')), 'not "zz"', class = 'mieco_input_error')
expect_error(vary(pseudocount = c(NA, 'auto')), 'must be a number', class = 'mieco_input_error')
expect_error(vary(pseudocount = c(NA, 1), alpha = c(NA, 0.1)), '`alpha` takes at most 1 value', class = 'mieco_input_error')
expect_error(mieco_check('da_test', list(test = 'da_ttest', groups = 'status', pseudocount = c(NA, 1)), meta), '`pseudocount` takes at most 1 value', class = 'mieco_input_error')

# Numbers and words together, where an argument takes several of both; as text, or as JSON has them.
rf <- function (v) mieco_check('random_forest', list(y = 'status', max_features = v), meta, supplies = 'counts')$max_features
expect_identical(rf(c('0.3', 'sqrt')), c('0.3', 'sqrt'))
expect_identical(rf(list(0.3, 'SQRT', 5)), c('0.3', 'sqrt', '5'))
expect_identical(rf(c('log2', 'all')), c('log2', 'all'))
expect_error(rf(c('sqrt', '-1')), '`max_features` must be greater than 0.', class = 'mieco_input_error')
for (v in list(c('0.3', 'some'), c('0.3', '0.5'), c('sqrt', NA), c('sqrt', 'NaN'), c('sqrt', ''))) expect_error(rf(v), 'must be a number. It may also be "sqrt"', class = 'mieco_input_error', info = paste(v, collapse = ' '))
