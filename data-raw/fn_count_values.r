# What values the count table of each function may hold: mieco_schema()'s
# `count_values` (plans/fn_schema.md), observed rather than declared, for
# every function that takes a count table and is neither a method of a
# registry (whose `input` comes from METHOD_INFO, see method_input.r) nor a
# wrapper (whose method decides). Run by hand from the package root with
# mieco installed; prints FN_COUNT_VALUES for tests/full/schema/specs.r.
# tests/full/{build,validation}/test-mieco_schema.r observes the same functions again, with
# the same code (schema_observe_values() in tests/full/schema_probes.r).

library(mieco)
ns <- asNamespace('mieco')
attach(ns, name = 'mieco_internals')
rm(list = '.__NAMESPACE__.', envir = as.environment('mieco_internals'))  # (see tests/tinytest.r)
source('tests/full/helper.r')
source('tests/full/schema_probes.r')
use_schema_source('schema_counts_arg', 'schema_values_by', 'method_values')

fx     <- schema_fixtures()
schema <- mieco_schema()
fns    <- names(schema)[vapply(names(schema), function (f) {
  e <- schema[[f]]
  !is.null(schema_counts_arg(e$params)) && is.null(schema_values_by(f, e$params)) &&
    is.na(method_values()[f])
}, logical(1))]

seen <- vapply(fns, function (f) schema_observe_values(f, fx, schema[[f]]), '')
print(seen[startsWith(seen, 'error:')])

wrap <- function (x) paste(strwrap(paste0("'", x, "'", collapse = ', '), 76, prefix = '    '), collapse = '\n')
groups <- split(names(seen), seen)
cat('FN_COUNT_VALUES <- list(\n', paste0(
  '  ', names(groups), ' = c(\n', vapply(groups, wrap, ''), ' )', collapse = ',\n'), ' )\n', sep = '')
