# The test vectors of plans/formula_spec.md: tests/full/expected/formula_spec.json,
# what R's terms(), model.frame() and model.matrix(), and mieco's own layer on
# them, make of several hundred formulas. The cases, and how each is recorded,
# are in tests/full/formula_spec.r, which tests/full/build/test-formula_spec.r
# also runs, to say when the file is stale.
#
# Run from the package root, in a UTF-8 locale, with the package as it is now
# installed:
#
#   LC_ALL=C.UTF-8 Rscript data-raw/expected/formula_spec.r
#
# With an argument, writes there instead.

stopifnot(l10n_info()[['UTF-8']])

# formula_spec.r's functions, seeing mieco's internal ones.
env <- new.env(parent = asNamespace('mieco'))
sys.source('tests/full/formula_spec.r', env)

to    <- commandArgs(trailingOnly = TRUE)
to    <- if (length(to)) to[[1L]] else 'tests/full/expected/formula_spec.json'
lines <- env$formula_spec_lines('tests/full/expected/formula_spec.txt', letters = TRUE)

con <- file(to, 'wb')   # LF, as the repository
writeLines(lines, con, useBytes = TRUE)
close(con)

cat(R.version.string, '\n')
if (requireNamespace('jsonlite', quietly = TRUE)) {
  read <- jsonlite::fromJSON(to, simplifyVector = FALSE)
  print(lengths(read))
  print(table(sub('-?[0-9]*$', '', vapply(read$cases, `[[`, '', 'id'))))
}
cat(file.size(to), 'bytes\n')
