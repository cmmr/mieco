# (Validation tier. The build tier's tests/full/build/test-aliases.r has the rest.)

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

#})
