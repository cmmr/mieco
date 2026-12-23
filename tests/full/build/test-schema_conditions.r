#test_that("the conditions' test vectors are mieco's own semantics", {

  # inst/schema/conditions.json (made by data-raw/schema_conditions.r) is
  # what a program that evaluates mieco_schema()'s conditions itself, such
  # as atima's JavaScript, is tested against. Each case must hold exactly
  # when rule_holds() says it does, read from the JSON as a web caller
  # sends it; and the cases must cover every kind of condition.

  path <- system.file('schema', 'conditions.json', package = 'mieco')
  if (!nzchar(path)) path <- file.path('..', '..', '..', 'inst', 'schema', 'conditions.json')
  if (!file.exists(path)) path <- file.path('inst', 'schema', 'conditions.json')
  expect_true(file.exists(path))

  if (requireNamespace('jsonlite', quietly = TRUE) && file.exists(path)) {

    cases <- jsonlite::fromJSON(path, simplifyVector = FALSE)$cases
    expect_true(length(cases) > 50L)

    # A JSON array of values is a vector; null in it, a missing value.
    vec <- function (x) {
      if (!is.list(x) || !length(x) || !all(vapply(x, function (e) is.null(e) || (is.atomic(e) && length(e) == 1L), logical(1))))
        return (x)
      unlist(lapply(x, function (e) if (is.null(e)) NA else e))
    }
    as_cond <- function (c) {
      if (!is.null(c$any)) c$any <- lapply(c$any, as_cond)
      for (k in c('is', 'not', 'some', 'none')) if (!is.null(c[[k]])) c[[k]] <- vec(c[[k]])
      c
    }

    for (cs in cases) {
      cond  <- as_cond(cs$condition)
      vals  <- lapply(cs$values, vec)
      info  <- schema_data(if (length(cs$data)) cs$data)
      value <- function (nm) vals[[nm]]
      expect_identical(rule_holds(cond, value(paste0('', cond$param)), info, value), cs$holds, info = cs$name)
    }

    # Every kind of condition, holding and not.
    kinds <- c('is', 'not', 'some', 'none', 'above', 'not_null', 'is_null', 'min', 'max', 'exclusive_min', 'exclusive_max', 'any', DATA_CONDITIONS)
    for (k in kinds) {
      of <- Filter(function (cs) k %in% names(cs$condition), cases)
      expect_true(any(vapply(of, function (cs) isTRUE(cs$holds), logical(1))), info = paste(k, 'holds'))
      expect_true(any(vapply(of, function (cs) isFALSE(cs$holds), logical(1))), info = paste(k, 'fails'))
    }
  }

#})
