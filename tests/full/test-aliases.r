#test_that("the methods' other names, in the schema and matched", {

  # Every registry's choices carry `aliases`, and the matcher takes each.
  ns <- asNamespace('mieco')
  for (from in setdiff(names(ns$SCHEMA_REGISTRIES), c('wrappers', 'gradients'))) {
    for (ch in ns$registry_choices(from)) {
      expect_true(is.character(ch$aliases), info = paste(from, ch$id))
      for (a in ch$aliases)
        expect_identical(ns$SCHEMA_MATCHERS[[from]](a), ch$id, info = paste(from, ch$id, a))
    }
  }

  al <- function (from, id) {
    ch <- ns$registry_choices(from)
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

#})
