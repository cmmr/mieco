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


  # Alpha tests: kind alpha_test, and alpha_table()'s columns.
  cols  <- c('metric', 'comparison', 'effect', 'statistic', 'p_value', 'p_adjusted')
  tests <- list(
    alpha_wilcoxon = alpha_wilcoxon(adiv, 'g3', meta, pairwise = TRUE, cpus = 1),
    alpha_ttest    = alpha_ttest(adiv, 'trt', meta, cpus = 1),
    alpha_kruskal  = alpha_kruskal(adiv, 'g3', meta, cpus = 1),
    alpha_lm       = alpha_lm(adiv, ~ g3 + age, meta, cpus = 1),
    alpha_cor      = alpha_cor(adiv, 'age', meta, cpus = 1) )
  # alpha_gam() needs mgcv (Suggests).
  if (requireNamespace('mgcv', quietly = TRUE))
    tests$alpha_gam <- alpha_gam(adiv, ~ g3 + s(age, k = 5), meta, cpus = 1)
  expect_identical(sort(names(tests)), sort(setdiff(
    list_alpha_tests('id'), if (!requireNamespace('mgcv', quietly = TRUE)) 'alpha_gam' )))

  for (id in names(tests)) {
    r <- tests[[id]]
    expect_identical(class(r), c('mieco', 'data.frame'), info = id)
    expect_identical(attr(r, '.mieco')$kind, c(id, 'alpha_test'), info = id)
    t <- alpha_table(r)
    expect_identical(names(t), cols, info = id)
    expect_identical(nrow(t), nrow(r), info = id)
    expect_identical(t$metric, as.character(r$metric), info = id)
    expect_identical(t$p_value, as.double(r$p_value), info = id)
    expect_identical(attr(t, 'method'), id, info = id)
    expect_false(is.na(attr(t, 'statistic_name')), info = id)
    expect_identical(t$statistic, as.double(r[[attr(t, 'statistic_name')]]), info = id)
    expect_true(is.numeric(t$effect) && is.numeric(t$p_adjusted) && is.character(t$comparison), info = id)
  }
  expect_identical(attr(alpha_table(tests$alpha_wilcoxon), 'effect_name'), 'median_diff')
  expect_identical(alpha_table(tests$alpha_wilcoxon)$p_adjusted, tests$alpha_wilcoxon$p_adjusted)
  expect_identical(alpha_table(tests$alpha_wilcoxon)$comparison[[1]], 'a vs b')
  expect_identical(attr(alpha_table(tests$alpha_ttest), 'effect_name'), 'diff')
  expect_identical(attr(alpha_table(tests$alpha_kruskal), 'effect_name'), 'epsilon_squared')
  expect_true(all(is.na(alpha_table(tests$alpha_kruskal)$comparison)))
  expect_true(all(is.na(alpha_table(tests$alpha_ttest)$p_adjusted)))
  expect_true(all(is.na(alpha_table(tests$alpha_lm)$effect)))
  expect_identical(alpha_table(tests$alpha_lm)$comparison, as.character(tests$alpha_lm$term))
  expect_identical(attr(alpha_table(tests$alpha_cor), 'effect_name'), 'estimate')

  # Stackable.
  all <- do.call(rbind, lapply(tests, alpha_table))
  expect_identical(names(all), cols)
  expect_identical(nrow(all), sum(vapply(tests, nrow, 1L)))

  expect_error(alpha_table(data.frame(metric = 'a')), 'must be a result of alpha_test')
  expect_error(alpha_table(da_ttest(x, 'trt', meta, pseudocount = 1, cpus = 1)), 'must be a result of alpha_test')


  # Feature tables: mieco_features, and a `feature` column.
  feats <- suppressWarnings(list(
    da_ttest      = da_ttest(x, 'trt', meta, pseudocount = 1, cpus = 1),
    linda         = linda(x, ~ trt + age, meta, cpus = 1),
    simper        = simper(x, 'trt', meta, permutations = 0, cpus = 1),
    core_features = core_features(x),
    decontam      = decontam(x, conc = runif(40, 1, 10)),
    niche_breadth = niche_breadth(x),
    neutral_model = neutral_model(x),
    coda_lasso    = coda_lasso(x + 1, 'age', meta) ))
  for (id in names(feats)) {
    r <- feats[[id]]
    expect_true(is_mieco(r, 'features'), info = id)
    expect_inherits(r, 'data.frame', info = id)
    expect_identical(attr(r, '.mieco')$kind[[1]], id, info = id)
    expect_identical(attr(r, '.mieco')$fn, id, info = id)
    expect_true('feature' %in% names(r), info = id)
    expect_true(all(r$feature %in% colnames(x)), info = id)
  }
  expect_true(is_mieco(feats$da_ttest, 'da'))
  expect_false(is_mieco(feats$simper, 'da'))
  expect_identical(attr(feats$da_ttest, '.mieco')$kind, c('da_ttest', 'da', 'features'))


  # Models: kind model, and a predict() method.
  models <- suppressWarnings(list(
    random_forest = random_forest(x, 'trt', meta, n_trees = 20, seed = 1, cpus = 1),
    coda_lasso    = feats$coda_lasso,
    splsda        = splsda(x, 'trt', meta, n_features = 4, cpus = 1) ))
  for (id in names(models)) {
    m <- models[[id]]
    expect_true(is_mieco(m, 'model'), info = id)
    expect_identical(attr(m, '.mieco')$kind[[1]], id, info = id)
    expect_true(is.function(mieco_method('predict', m)), info = id)
  }
  expect_true(is_mieco(models$splsda, 'ord'))
  expect_error(predict(feats$simper), 'not a model', class = 'mieco_input_error')


  # The renamed functions, and no trace of the old names.
  ns <- getNamespaceExports('mieco')
  expect_true(all(c('combat', 'combat_seq', 'conqur', 'conqur_tune', 'mmuphin', 'secom_dcor',
                    'plot_composition', 'plot_abundance') %in% ns))
  expect_false(any(c('batch_combat', 'batch_combat_seq', 'batch_conqur', 'batch_conqur_tune', 'batch_mmuphin',
                     'secom_distance', 'composition_barplot', 'abundance_heatmap') %in% ns))
  expect_identical(list_batch_corrections('id'), c('mmuphin', 'combat', 'combat_seq', 'conqur', 'percentile_norm'))
  expect_identical(names(list_batch_corrections('func')), list_batch_corrections('id'))
  expect_identical(match_batch_correction('combat')$func, combat)
  expect_true('secom_dcor' %in% list_feature_assocs('id'))

#})
