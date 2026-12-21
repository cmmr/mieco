# (Build tier.)

# The test files themselves. R 3.6's CI job gets tinytest 1.4.1, whose
# package tests don't have expect_match() (tinytest 1.4.3 added it there):
# a call stops the whole run with "could not find function". Use
# expect_true(grepl(..., fixed = TRUE)).

files <- c(list.files('.', '^test.*\\.[rR]$', full.names = TRUE),
           list.files(file.path('..', 'validation'), '^test.*\\.[rR]$', full.names = TRUE),
           list.files(file.path('..', '..', 'cran'), '^test.*\\.[rR]$', full.names = TRUE))
expect_true(length(files) > 100L)

uses <- vapply(files, function (f) any(grepl('expect_match\\(', readLines(f, warn = FALSE))), logical(1))
uses[basename(names(uses)) == 'test-test_files.r'] <- FALSE
expect_identical(names(uses)[uses], character(0))
