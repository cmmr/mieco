# Stored values for tests/full/build/test-probes.r: what every
# function's probe call (tests/full/schema_probes.r) returns, as
# regression_values() (tests/full/regression.r) flattens it. Run from the
# package root, with the version of mieco to record installed, after its
# validation tier passes (MIECO_TESTS=validation):
#
#     Rscript data-raw/expected/regression.r
#
# Writes tests/full/expected/regression.rds.

attach(loadNamespace('mieco'), name = 'all_mieco')
rm(list = '.__NAMESPACE__.', envir = as.environment('all_mieco'))  # (see tests/tinytest.r)
source('tests/full/helper.r')
source('tests/full/schema_probes.r')
source('tests/full/regression.r')

res <- regression_run()
saveRDS(res, 'tests/full/expected/regression.rds', version = 2)
cat(length(res), 'functions,', sum(lengths(res)), 'values\n')
