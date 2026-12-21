# (Validation tier. The build tier's tests/full/build/test-mieco_check.r has the rest.)

#test_that("mieco_check() checks requests as the functions would", {

  meta <- data.frame(
    status = c('a', 'b', 'a', 'b'), age = c(30, 41, 52, 63), subj = c('s1', 's1', 's2', 's2'),
    stringsAsFactors = FALSE )


  # Choices: registries through their matchers, fixed ones by prefix.
  expect_identical(
    mieco_check('da_test', list(test = 'Mann-Whitney', groups = 'status'), meta),
    list(test = 'da_wilcoxon', groups = 'status') )

#})
