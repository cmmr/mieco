# (Build tier. The validation tier's tests/full/validation/test-method_info.r has the rest.)

#test_that("every method's input, cost and citation are known, and true", {

  use_schema_source('METHOD_INFO', 'METHOD_GUIDE')
  wrappers <- list_wrappers()$wrapper
  listed   <- do.call(rbind, lapply(wrappers, function (w) {
    m <- list_methods(w)
    data.frame(wrapper = w, id = m$id, stringsAsFactors = FALSE) }))

  # One row of METHOD_INFO per method, and none for a method that is gone.
  key <- function (d) paste(d$wrapper, d$id)
  expect_identical(sort(key(METHOD_INFO)), sort(key(listed)))
  expect_false(anyDuplicated(key(METHOD_INFO)) > 0)

  # Every method has a tier and a sentence on when to use it (METHOD_GUIDE,
  # as the owner approved them), and the listers show them.
  expect_identical(sort(key(METHOD_GUIDE)), sort(key(listed)))
  expect_false(anyDuplicated(key(METHOD_GUIDE)) > 0)
  expect_true(all(METHOD_GUIDE$tier %in% c('recommended', 'standard', 'specialist')))
  expect_true(all(grepl('^[A-Z].{20,160}[.]$', METHOD_GUIDE$use_when)),
              info = paste(METHOD_GUIDE$id[!grepl('^[A-Z].{20,160}[.]$', METHOD_GUIDE$use_when)], collapse = ' '))
  for (w in wrappers) {
    m <- list_methods(w)
    expect_true(all(m$tier %in% c('recommended', 'standard', 'specialist')), info = w)
    expect_true(all(nzchar(m$use_when)), info = w)
  }
  expect_identical(list_da_tests()$tier[list_da_tests()$id == 'ancombc2'], 'recommended')

  inputs <- c('counts', 'abundances', 'proportions', 'absolute', 'distances', 'values')
  expect_true(all(METHOD_INFO$input %in% inputs))
  expect_true(all(grepl('^(n(\\^[0-9.]+)?)?( ?p(\\^[0-9.]+)?)?$|^1$', METHOD_INFO$cost)),
              info = paste(METHOD_INFO$id[!grepl('^(n(\\^[0-9.]+)?)?( ?p(\\^[0-9.]+)?)?$|^1$', METHOD_INFO$cost)], collapse = ' '))
  keys <- unlist(strsplit(METHOD_INFO$citation[!is.na(METHOD_INFO$citation)], ' '))
  expect_true(all(keys %in% names(REFERENCES)), info = paste(setdiff(keys, names(REFERENCES)), collapse = ' '))
  expect_identical(unique(METHOD_INFO$input[METHOD_INFO$wrapper %in% c('dist_ord', 'dist_test')]), 'distances')
  expect_identical(unique(METHOD_INFO$input[METHOD_INFO$wrapper == 'alpha_test']), 'values')
  expect_true(all(METHOD_INFO_COLS %in% names(list_metrics())))
  expect_true(all(METHOD_INFO_COLS %in% names(list_norms())))
  ch <- mieco_schema('da_test')$params[[2]]$choices
  expect_true(all(METHOD_INFO_COLS %in% names(ch[[1]])))

  # What some rows say, from the functions themselves.
  da <- list_da_tests()
  expect_identical(da$random[da$id == 'linda'], 'intercept')
  expect_identical(da$random[da$id == 'da_lm'], 'slopes')
  expect_identical(da$covariates[da$id == 'da_ttest'], FALSE)
  dt <- list_dist_tests()
  expect_identical(dt$blocked[dt$id == 'permanova'], TRUE)
  expect_identical(dt$continuous[dt$id == 'mantel'], TRUE)
  expect_identical(dt$continuous[dt$id == 'anosim'], FALSE)

  # `input` generalises the old flags.
  mt <- list_metrics()
  expect_identical(mt$int_only[!is.na(mt$int_only) & mt$div == 'alpha'],
                   mt$input[!is.na(mt$int_only) & mt$div == 'alpha'] == 'counts')
  expect_identical(da$zero_free_ok, da$input != 'counts')

#})
