# (Build tier.)

# The test files themselves. An old R's CI job may get tinytest 1.4.1, whose
# package tests don't have expect_match() (tinytest 1.4.3 added it there):
# a call stops the whole run with "could not find function". Use
# expect_true(grepl(..., fixed = TRUE)). And its exit_if_not() always
# exits, skipping the rest of the file whatever the condition: use
# if (!cond) exit_file('why').

files <- c(list.files('.', '^test.*\\.[rR]$', full.names = TRUE),
           list.files(file.path('..', 'validation'), '^test.*\\.[rR]$', full.names = TRUE),
           list.files(file.path('..', '..', 'cran'), '^test.*\\.[rR]$', full.names = TRUE))
expect_true(length(files) > 100L)

for (fn in c('expect_match', 'exit_if_not')) {
  uses <- vapply(files, function (f) any(grepl(paste0(fn, '\\('), readLines(f, warn = FALSE))), logical(1))
  uses[basename(names(uses)) == 'test-test_files.r'] <- FALSE
  expect_identical(names(uses)[uses], character(0), info = fn)
}

# The runner's attached copy of the namespace doesn't stop R's byte compiler
# (tests/tinytest.r says why it matters): it compiles a function of a test.
if ('all_mieco' %in% search())
  expect_identical(typeof(compiler::cmpfun(eval(quote(function (x) x + 1), globalenv()))), 'closure')
