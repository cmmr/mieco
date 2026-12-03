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
  expect_true(inherits(do.call(beta_div, c(list(mieco::ex_counts), args)), 'mieco_dist'))

  # Arguments of mieco_check() itself.
  expect_identical(arg_of(mieco_check('no_such_fn')), 'fn')
  expect_identical(arg_of(mieco_check(1)), 'fn')
  expect_identical(arg_of(mieco_check('pcoa', 1)), 'args')
  expect_identical(arg_of(mieco_check('pcoa', list(1))), 'args')
  expect_identical(arg_of(mieco_check('pcoa', list(n_axes = 2, n_axes = 3))), 'args')
  expect_identical(arg_of(mieco_schema('no_such_fn')), 'fn')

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
