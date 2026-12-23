# (Build tier. The validation tier's tests/full/validation/test-kinds.r has the rest.)

#test_that("results have a kind: the mieco class, and a shared table", {

  set.seed(1)
  x <- matrix(rpois(40 * 12, 20), 40, dimnames = list(paste0('s', 1:40), paste0('f', 1:12)))
  meta <- data.frame(
    row.names = rownames(x),
    trt = rep(c('a', 'b'), 20),
    g3  = rep(c('a', 'b', 'c', 'd'), 10),
    age = rnorm(40) )
  adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = x)


  # Every wrapper's results are of the kind list_wrappers() names.
  w   <- list_wrappers()
  res <- function (id) w$result[w$wrapper == id]
  expect_true(is_mieco(beta_div(x, 'bray'), res('beta_div')))
  expect_true(is_mieco(suppressWarnings(feature_assoc(x, 'sparcc', cpus = 1)), res('feature_assoc')))
  expect_true(is_mieco(batch_correct(x, 'combat', 'trt', data = meta), res('batch_correct')))
  expect_true(is_mieco(dist_ord(bray(x), 'pcoa'), res('dist_ord')))
  expect_true(is_mieco(count_ord(x, 'pca'), res('count_ord')))
  expect_true(is_mieco(dist_test(bray(x), 'anosim', 'trt', meta, permutations = 19, cpus = 1), res('dist_test')))
  expect_true(is_mieco(da_test(x, 'da_ttest', 'trt', meta, pseudocount = 1, cpus = 1), res('da_test')))
  expect_identical(res('alpha_test'), 'alpha_test')
  expect_true(is.matrix(normalize(x, 'clr', pseudocount = 1)) && is.matrix(replace_zeros(x, 'mult')))
  expect_true(is_mieco(normalize(x, 'clr', pseudocount = 1), 'table'))
  expect_true(is.numeric(alpha_div(x, 'shannon')))
  expect_true(is_mieco(alpha_div(x, 'shannon'), 'alpha'))
  # Every result of every wrapper is of class mieco, ahead of its base class.
  expect_identical(class(beta_div(x, 'bray')), c('mieco', 'dist'))
  expect_identical(class(count_ord(x, 'pca')), c('mieco', 'matrix', 'array'))
  expect_identical(class(dist_test(bray(x), 'anosim', 'trt', meta, permutations = 19, cpus = 1)), 'mieco')
  expect_identical(class(da_test(x, 'da_ttest', 'trt', meta, pseudocount = 1, cpus = 1)), c('mieco', 'data.frame'))
  tests <- list(
    alpha_wilcoxon = alpha_wilcoxon(adiv, 'g3', meta, pairwise = TRUE, cpus = 1),
    alpha_ttest    = alpha_ttest(adiv, 'trt', meta, cpus = 1),
    alpha_kruskal  = alpha_kruskal(adiv, 'g3', meta, cpus = 1),
    alpha_lm       = alpha_lm(adiv, ~ g3 + age, meta, cpus = 1),
    alpha_cor      = alpha_cor(adiv, 'age', meta, cpus = 1),
    alpha_clme     = alpha_clme(adiv, ~ g3 + age, transform(meta, g3 = factor(g3)), n_bootstraps = 20, cpus = 1) )
  # alpha_gam() needs mgcv (Suggests).
  if (requireNamespace('mgcv', quietly = TRUE))
    tests$alpha_gam <- alpha_gam(adiv, ~ g3 + s(age, k = 5), meta, cpus = 1)

  expect_error(alpha_table(data.frame(metric = 'a')), 'must be a result of alpha_test')

#})
