# (Validation tier. The build tier's tests/full/build/test-wrappers.r has the rest.)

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


  # list_wrappers(): every wrapper, its lister and its matcher exist, and
  # its selector is its second argument.
  w <- list_wrappers()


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


  #--------------------------------------------------------
  # Differential abundance and alpha diversity: `given` are
  # further terms, and the first of `groups` is the term of
  # interest. (expect_equal: the formula a result keeps has
  # another environment than one written here.)
  #--------------------------------------------------------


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

#})
