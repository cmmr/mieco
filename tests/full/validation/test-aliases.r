# (Validation tier. The build tier's tests/full/build/test-aliases.r has the rest.)

#test_that("the methods' other names, in the schema and matched", {

  # Every registry's choices carry `aliases`, and each names its row to the core, which
  # matches names for mieco_check() as the functions' own matchers do: the ids, names and
  # aliases, their starts in any case, and words that are none of them.
  use_schema_source('SCHEMA_REGISTRIES', 'registry_choices')
  matchers <- list(
    'metrics:alpha' = function (x) match_metric(x, div = 'alpha')$id, 'metrics:beta' = function (x) match_metric(x, div = 'beta')$id,
    norms = function (x) match_norm(x)$id, dist_ords = function (x) match_dist_ord(x)$id, count_ords = function (x) match_count_ord(x)$id,
    dist_tests = function (x) match_dist_test(x)$id, alpha_tests = function (x) match_alpha_test(x)$id, da_tests = function (x) match_da_test(x)$id,
    feature_assocs = function (x) match_feature_assoc(x)$id, zero_replacements = function (x) match_zero_replacement(x)$id,
    batch_corrections = function (x) match_batch_correction(x)$id )
  expect_identical(sort(c(names(matchers), 'gradients', 'wrappers')), sort(names(SCHEMA_REGISTRIES)))
  set.seed(8)
  every <- unique(unlist(lapply(names(matchers), function (from) lapply(registry_choices(from), function (ch) c(ch$id, ch$name, ch$aliases)))))
  for (from in names(matchers)) {
    own <- registry_choices(from)
    for (ch in own) {
      expect_true(is.character(ch$aliases), info = paste(from, ch$id))
      expect_identical(schema_call('.schema_match', from = from, x = ch$aliases), rep(ch$id, length(ch$aliases)), info = paste(from, ch$id))
    }
    words <- c(every, unlist(lapply(own, function (ch) c(ch$id, ch$name, ch$aliases))))
    start <- substring(words, 1L, sample(1:12, length(words), replace = TRUE))
    words <- unique(c(words, toupper(words), start, tolower(start), paste0(start, sample(0:9, length(start), replace = TRUE)), '', ' ', '3', 'x y'))
    by_r  <- vapply(words, function (x) tryCatch(matchers[[from]](x), error = function (e) NA_character_), '', USE.NAMES = FALSE)
    core  <- schema_call('.schema_match', from = from, x = words)
    expect_identical(core, by_r, info = paste(from, paste(utils::head(words[!mapply(identical, core, by_r)], 5L), collapse = ' | ')))
  }

#})
