# The core computes in doubles alone, so that every platform does the same
# arithmetic (src/core/sum.h; plans/core_doubles.md): no long double in its
# code or in the glue's, and none of its functions. Only where the sources
# are: not in an installed package's tests. (.github/workflows/core.yaml
# checks the same without R.)

src <- file.path('..', '..', '..', 'src')
if (!file.exists(file.path(src, 'core', 'sum.h'))) exit_file('no sources here')

files <- list.files(src, '[.][ch]$', recursive = TRUE, full.names = TRUE)
expect_true(length(files) > 200L)
LONG <- '\\blong +double\\b|\\bLDBL_|\\b(fabs|sqrt|exp|log|log2|log10|log1p|expm1|pow|floor|ceil|round|fmax|fmin|fmod|frexp|ldexp|hypot|lgamma)l *\\(|\\b[0-9]+[.][0-9]*([eE][-+]?[0-9]+)?[lL]\\b|\\b[0-9]+[eE][-+]?[0-9]+[lL]\\b'
expect_true(all(grepl(LONG, c('long double x', 'LDBL_EPSILON', 'y = sqrtl(x)', 'x > 1e-14L', '0.5L'))))
expect_false(any(grepl(LONG, c('long x', 'double x', 'sqrt(x)', '1L', 'val(x)', '0x1p-60'))))
for (f in files) {
  code <- readLines(f, warn = FALSE, encoding = 'UTF-8')
  code <- sub('//.*', '', code[!grepl('^ *(/?[*])', code)], useBytes = TRUE)
  bad  <- grep(LONG, code, value = TRUE, useBytes = TRUE)
  if (length(bad)) expect_identical(bad, character(0), info = f)
}
