# What the functions need of the data (FN_NEEDS and DATA_RULES in
# tests/full/schema/specs.r, and the registries' `input`, `tree` and `phylo`),
# against what they do: each method of each wrapper, and each function
# atima's pages call, on datasets that each fail one need (see
# tests/full/schema_needs.r). Prints the runs where mieco_resolve() and
# the function disagree: a run that fails although mieco_resolve() found
# no problem with the data (a need missing from the schema), and a run
# that works although it found one (a need declared that the function
# doesn't have). Run by hand from the package root with mieco installed;
# tests/full/validation/test-schema_needs.r runs the same table.

library(mieco)
ns <- asNamespace('mieco')
attach(ns, name = 'mieco_internals')
rm(list = '.__NAMESPACE__.', envir = as.environment('mieco_internals'))  # (see tests/tinytest.r)
source('tests/full/schema_needs.r')

tab <- needs_table()
bad <- tab[!tab$agree, ]

cat('\nRuns:', nrow(tab), ' disagreeing:', nrow(bad), '\n\n')
for (i in seq_len(nrow(bad)))
  cat(sprintf('%s(%s) on %s\n  resolve: %s\n  run:     %s\n',
              bad$fn[[i]], bad$method[[i]], bad$variant[[i]], bad$resolve[[i]], bad$error[[i]]))
