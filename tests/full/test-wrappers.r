#test_that("the wrappers share one design: groups, data and given", {

  set.seed(1)
  x <- matrix(rpois(30 * 8, 20), 30, dimnames = list(paste0('s', 1:30), paste0('f', 1:8)))
  meta <- data.frame(
    row.names = rownames(x),
    trt       = rep(c('a', 'b', 'c'), 10),
    age       = rnorm(30),
    ph        = rnorm(30),
    `my site` = rep(c('u', 'v'), each = 15),
    check.names = FALSE )
  dm <- bray(x)


  # list_wrappers(): every wrapper, its lister and its matcher exist, and
  # its selector is its second argument.
  w <- list_wrappers()
  expect_identical(names(w), c('wrapper', 'input', 'selector', 'design', 'result', 'lister', 'matcher'))
  expect_identical(
    w$wrapper,
    c('alpha_div', 'beta_div', 'normalize', 'replace_zeros', 'batch_correct', 'feature_assoc',
      'dist_ord', 'count_ord', 'dist_test', 'alpha_test', 'da_test') )
  for (i in seq_len(nrow(w))) {
    f <- get(w$wrapper[i], asNamespace('mieco'))
    expect_identical(names(formals(f))[1:2], c(w$input[i], w$selector[i]))
    expect_true(is.function(get(w$lister[i],  asNamespace('mieco'))))
    expect_true(is.function(get(w$matcher[i], asNamespace('mieco'))))
  }

  # The wrappers with a design all have the same arguments after the second.
  for (id in w$wrapper[w$design])
    expect_identical(
      names(formals(get(id, asNamespace('mieco'))))[-(1:2)],
      c('groups', 'data', 'given', '...', 'formula') )


  # list_methods(): the standard columns, for every wrapper.
  std <- c('id', 'name', 'design')
  end <- c('seed', 'tree', 'added')
  for (id in w$wrapper) {
    m <- list_methods(id)
    k <- ncol(m)
    expect_identical(names(m)[1:3], std)
    expect_identical(names(m)[(k - 2):k], end)
    expect_true(is.character(m$id) && !anyDuplicated(m$id) && !anyNA(m$id))
    expect_true(is.character(m$name) && !anyNA(m$name))
    expect_true(all(m$design %in% c('none', 'groups', 'model', 'batch')))
    expect_true(is.logical(m$seed) && is.logical(m$tree) && !anyNA(m$seed) && !anyNA(m$tree))
    expect_true(all(m$added == '0.1.0'))
    if (!w$design[w$wrapper == id]) expect_true(all(m$design %in% c('none', 'batch')))
  }
  expect_error(list_methods('pcoa'), 'must be one of')
  expect_error(list_methods(c('dist_ord', 'da_test')), 'must be one of')

  expect_identical(list_methods('dist_ord'),  list_dist_ords())
  expect_identical(list_methods('da_test'),   list_da_tests())
  expect_identical(list_methods('alpha_div')$id, list_metrics('alpha', 'id'))
  expect_identical(list_methods('beta_div')$id,  list_metrics('beta', 'id'))
  expect_identical(list_methods('normalize')$id, setdiff(list_norms('id'), 'none'))

  # seed and tree are read from the functions.
  m <- list_methods('count_ord')
  expect_identical(m$id[m$tree], c('dpcoa', 'rpca_phylo'))
  expect_identical(m$id[m$seed], 'cca')
  m <- list_methods('beta_div')
  expect_true(m$tree[m$id == 'unweighted_unifrac'] && !m$tree[m$id == 'bray'])

  # The designs.
  expect_identical(
    list_dist_ords('design', 'id')[c('pcoa', 'capda', 'dbrda', 'capscale')],
    c(pcoa = 'none', capda = 'groups', dbrda = 'model', capscale = 'model') )
  m <- list_count_ords()
  expect_identical(m$id[m$design == 'model'],  c('cca', 'rda'))
  expect_identical(m$id[m$design == 'groups'], c('lda', 'oplsda', 'plsda', 'splsda'))
  m <- list_dist_tests()
  expect_identical(m$id[m$design == 'model'], c('mantel_partial', 'mirkat', 'permanova'))
  expect_identical(list_alpha_tests('id')[list_alpha_tests('design') == 'model'], c('alpha_lm', 'alpha_gam'))
  expect_true(all(list_da_tests('design') %in% c('groups', 'model')))

  # A matcher's list has the same fields.
  info <- match_dist_ord('dbrda')
  expect_identical(names(info), c('id', 'name', 'design', 'func', 'params', 'seed', 'tree', 'added'))
  expect_identical(info$design, 'model')
  expect_identical(match_zero_replacement('czm')$design, 'none')
  expect_identical(match_batch_correction('combat')$design, 'batch')
  expect_true(match_dist_test('permanova')$seed)


  #--------------------------------------------------------
  # Ordinations: column names are the formula.
  #--------------------------------------------------------
  expect_identical(
    dist_ord(dm, 'dbrda', c('trt', 'ph'), meta, given = c('my site', 'age')),
    dbrda(dm, ~ trt + ph + Condition(`my site` + age), meta) )
  expect_identical(dist_ord(dm, 'capscale', 'trt', meta, given = 'age'), capscale(dm, ~ trt + Condition(age), meta))
  expect_identical(dist_ord(dm, 'dbrda', 'trt', meta), dbrda(dm, groups = 'trt', data = meta))
  expect_identical(dist_ord(dm, 'dbrda', meta$trt), dbrda(dm, groups = meta$trt))
  expect_identical(dist_ord(dm, 'dbrda', data = meta, given = 'age'), dbrda(dm, ~ Condition(age), meta))
  expect_identical(dist_ord(dm, 'dbrda', data = meta, formula = ~ trt * ph), dbrda(dm, ~ trt * ph, meta))
  expect_identical(dist_ord(dm, 'capda', 'trt', meta, seed = 1), capda(dm, 'trt', meta, seed = 1))
  expect_identical(count_ord(x, 'rda', c('trt', 'ph'), meta, given = 'age'), rda(x, ~ trt + ph + Condition(age), meta))
  expect_identical(count_ord(x, 'cca', 'trt', meta, given = 'age', seed = 2), cca(x, ~ trt + Condition(age), meta, seed = 2))
  expect_identical(count_ord(x, 'rda'), rda(x))
  expect_identical(count_ord(x, 'plsda', 'trt', meta), plsda(x, 'trt', meta))
  expect_identical(dist_ord(dm, 'pcoa', data = meta), pcoa(dm))
  # The history names the method that ran, not the wrapper.
  steps <- function (r) vapply(attr(r, '.mieco')$history, function (s) s$fn, '')
  expect_identical(steps(dist_ord(dm, 'pcoa')), c('bray', 'pcoa'))
  expect_identical(attr(dist_ord(dm, 'pcoa'), '.mieco')$fn, 'pcoa')
  expect_identical(steps(count_ord(x, 'rda')), 'rda')

  expect_error(dist_ord(dm, 'pcoa', 'trt', meta), 'takes no `groups`')
  expect_error(dist_ord(dm, 'pcoa', data = meta, given = 'age'), 'takes no `groups`')
  expect_error(dist_ord(dm, 'pcoa', formula = ~ trt), 'takes no `groups`')
  expect_error(count_ord(x, 'pca', 'trt', meta), 'takes no `groups`')
  expect_error(dist_ord(dm, 'capda', 'trt', meta, given = 'age'), 'no `given`')
  expect_error(count_ord(x, 'plsda', 'trt', meta, given = 'age'), 'no `given`')
  expect_error(dist_ord(dm, 'capda', data = meta, formula = ~ trt), 'not a `formula`')
  expect_error(dist_ord(dm, 'dbrda', 'trt', meta, ~ trt), 'Give a formula by name')
  expect_error(dist_ord(dm, 'dbrda', 'trt', meta, '~ trt'), 'Give a formula by name')
  expect_error(dist_ord(dm, 'dbrda', 'trt', meta, given = 'nope'), 'Not found: nope')
  expect_error(dist_ord(dm, 'dbrda', 'trt', meta, given = 'trt'), 'In both')
  expect_error(dist_ord(dm, 'dbrda', 'trt', meta, given = 'age', formula = ~ trt), 'not both')
  expect_error(dist_ord(dm, 'dbrda', c('trt', 'ph'), meta, formula = ~ trt), 'not both')
  expect_error(dist_ord(dm, 'dbrda', meta$trt, given = 'age'), '`given` must name columns')
  expect_error(dist_ord(dm, 'dbrda', meta$trt, meta, given = 'age'), '`groups` must name columns')
  expect_error(dist_ord(dm, 'dbrda', 'trt', meta, given = 1), '`given` must name columns')
  expect_error(dist_ord(dm, 'dbrda'), '`groups` is required')
  expect_error(count_ord(x, 'plsda'), '`groups` is required')


  #--------------------------------------------------------
  # Distance tests.
  #--------------------------------------------------------
  expect_identical(
    dist_test(dm, 'permanova', 'trt', meta, given = 'age', seed = 1, cpus = 1),
    permanova(dm, ~ trt + Condition(age), meta, seed = 1, cpus = 1) )
  expect_identical(
    dist_test(dm, 'permanova', c('trt', 'ph'), meta, seed = 1, cpus = 1),
    permanova(dm, ~ trt + ph, meta, seed = 1, cpus = 1) )
  expect_identical(
    dist_test(dm, 'permanova', data = meta, formula = ~ trt * ph, seed = 1, cpus = 1),
    permanova(dm, ~ trt * ph, meta, seed = 1, cpus = 1) )
  expect_identical(
    dist_test(dm, 'mirkat', 'age', meta, given = c('ph', 'my site')),
    mirkat(dm, 'age', meta, ~ ph + `my site`) )
  expect_identical(dist_test(dm, 'mirkat', 'age', meta, formula = ~ ph), mirkat(dm, 'age', meta, ~ ph))
  expect_identical(
    dist_test(dm, 'mantel_partial', 'age', meta, given = 'ph', seed = 1, cpus = 1),
    mantel_partial(dm, 'age', 'ph', meta, seed = 1, cpus = 1) )
  expect_identical(
    dist_test(dm, 'mantel_partial', meta$age, given = stats::dist(meta$ph), seed = 1, cpus = 1),
    mantel_partial(dm, meta$age, stats::dist(meta$ph), seed = 1, cpus = 1) )
  expect_identical(dist_test(dm, 'mantel', 'age', meta, seed = 1, cpus = 1), mantel(dm, 'age', meta, seed = 1, cpus = 1))
  expect_identical(dist_test(dm, 'anosim', 'trt', meta, seed = 1, cpus = 1), anosim(dm, 'trt', meta, seed = 1, cpus = 1))

  expect_error(dist_test(dm, 'anosim', 'trt', meta, given = 'age'), 'no `given`')
  expect_error(dist_test(dm, 'anosim', data = meta, formula = ~ trt), 'not a `formula`')
  expect_error(dist_test(dm, 'mantel', 'age', meta, given = 'ph'), 'takes no `given`')
  expect_error(dist_test(dm, 'mantel', data = meta, formula = ~ age), 'not a `formula`')
  expect_error(dist_test(dm, 'mantel_partial', 'age', meta), '`given` is required')
  expect_error(dist_test(dm, 'mirkat', 'age', meta, given = 'ph', formula = ~ ph), 'not both')
  expect_error(dist_test(dm, 'anosim', 'age', meta), 'categorical')
  expect_error(dist_test(dm, 'permanova'), '`groups` is required')


  #--------------------------------------------------------
  # Differential abundance and alpha diversity: `given` are
  # further terms, and the first of `groups` is the term of
  # interest. (expect_equal: the formula a result keeps has
  # another environment than one written here.)
  #--------------------------------------------------------
  expect_equal(
    da_test(x, 'linda', 'trt', meta, given = c('age', 'my site'), cpus = 1),
    linda(x, ~ trt + age + `my site`, meta, term = 'trt', cpus = 1) )
  expect_equal(
    da_test(x, 'da_lm', c('age', 'ph'), meta, pseudocount = 1, cpus = 1),
    da_lm(x, ~ age + ph, meta, term = 'age', pseudocount = 1, cpus = 1) )
  expect_identical(
    da_test(x, 'da_lm', 'trt', meta, formula = ~ trt * age, pseudocount = 1, cpus = 1),
    da_lm(x, ~ trt * age, meta, term = 'trt', pseudocount = 1, cpus = 1) )
  expect_identical(
    da_test(x, 'da_lm', 'trt', meta, pseudocount = 1, cpus = 1),
    da_lm(x, groups = 'trt', data = meta, pseudocount = 1, cpus = 1) )

  # Every model method, with a term of interest whose name isn't syntactic.
  for (id in list_da_tests('id')[list_da_tests('design') == 'model']) {
    res <- suppressWarnings(da_test(x, id, 'my site', meta, given = 'age', cpus = 1))
    expect_true(is_mieco(res, 'da'), info = id)
    expect_identical(attr(res, '.mieco')$fn, id, info = id)
    expect_identical(attr(res, 'method'), id)
    # The term of interest is the attribute `term` (2026-12-16), never `groups`.
    expect_identical(attr(res, 'term'), 'my site', info = id)
    expect_null(attr(res, 'groups'), info = id)
  }

  expect_error(da_test(x, 'da_wilcoxon', 'my site', meta, given = 'age', pseudocount = 1), 'no `given`')
  expect_error(da_test(x, 'linda', data = meta, given = 'age'), 'needs `groups`')
  expect_error(da_test(x, 'linda', 'trt', meta, ~ trt + age), 'Give a formula by name')
  expect_error(da_test(x, 'linda', 'trt', meta, given = 'age', formula = ~ trt + age), 'not both')

  a <- shannon(x)
  expect_equal(
    alpha_test(a, 'alpha_lm', 'trt', meta, given = 'age'),
    alpha_lm(a, ~ trt + age, meta, term = 'trt') )
  expect_identical(
    alpha_test(a, 'alpha_lm', 'trt', meta, formula = ~ trt + age),
    alpha_lm(a, ~ trt + age, meta, term = 'trt') )
  expect_error(alpha_test(a, 'alpha_kruskal', 'trt', meta, given = 'age'), 'no `given`')
  expect_error(alpha_test(a, 'alpha_lm', 'trt', meta, ~ trt + age), 'Give a formula by name')

  # da_sensitivity() passes `given` on.
  res <- da_sensitivity(x, 'da_lm', 'trt', meta, given = 'age', pseudocount = c(0.5, 1), cpus = 1)
  expect_inherits(res, 'data.frame')

#})
