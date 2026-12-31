# (Build tier. The validation tier's tests/full/validation/test-aliases.r has the rest.)

#test_that("the methods' other names, in the schema and matched", {

  # Every registry's choices carry `aliases`, and the matcher takes each.
  ns <- asNamespace('mieco')

  al <- function (from, id) {
    ch <- schema_source_env()$registry_choices(from)
    ch[[which(vapply(ch, `[[`, '', 'id') == id)]]$aliases
  }
  expect_true(all(c('aldex', 'aldex2') %in% al('da_tests', 'dirmult_ttest')))
  expect_true('aldex3' %in% al('da_tests', 'dirmult_lm'))
  expect_true('ldaeffectsize' %in% al('da_tests', 'lefse'))
  expect_true(all(c('adonis', 'adonis2') %in% al('dist_tests', 'permanova')))
  expect_true('betadisper' %in% al('dist_tests', 'permdisp'))
  expect_true('richness' %in% al('metrics:alpha', 'observed'))
  expect_true('unifrac' %in% al('metrics:beta', 'unweighted_unifrac'))
  expect_true('pd' %in% al('metrics:alpha', 'faith'))

  # As people write them.
  expect_identical(match_da_test('ALDEx2')$id, 'dirmult_ttest')
  expect_identical(match_da_test('LDA effect size')$id, 'lefse')
  expect_identical(match_metric('UniFrac')$id, 'unweighted_unifrac')
  expect_identical(match_metric('species richness')$id, 'observed')
  expect_identical(match_metric("Faith's PD")$id, 'faith')
  expect_identical(match_metric('Shannon-Wiener')$id, 'shannon')
  expect_identical(match_metric('inverse Simpson')$id, 'inv_simpson')
  expect_identical(match_metric('Gini-Simpson')$id, 'simpson')

  # A method's own id and name are its, in any case, whatever aliases the others have
  # ("Chao1", without its digit, is one of chao_jaccard's).
  own <- list(match_metric = list_metrics(), match_norm = list_norms(), match_alpha_test = list_alpha_tests(), match_batch_correction = list_batch_corrections(),
              match_count_ord = list_count_ords(), match_da_test = list_da_tests(), match_dist_ord = list_dist_ords(), match_dist_test = list_dist_tests(),
              match_feature_assoc = list_feature_assocs(), match_zero_replacement = list_zero_replacements())
  for (fn in names(own)) for (as in list(identity, tolower, toupper)) for (col in c('id', 'name'))
    expect_identical(vapply(as(own[[fn]][[col]]), function (x) tryCatch(get(fn)(x)$id, error = conditionMessage), '', USE.NAMES = FALSE), own[[fn]]$id, info = paste(fn, col))
  expect_identical(match_metric('Chao 1')$id, 'chao1')
  expect_error(match_metric('Chao'), 'matches multiple options: chao1, chao_jaccard')
  expect_identical(match_metric('Chao1', div = 'beta')$id, 'chao_jaccard')
  expect_identical(schema_call('.schema_match', from = 'metrics:alpha', x = 'CHAO1'), 'chao1')

#})
