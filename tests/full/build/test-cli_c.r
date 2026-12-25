# (Build tier. The validation tier's tests/full/validation/test-cli_c.r has more.)

# The command-line program in C (src/cli/) beside R's: the same words must
# give the same bytes, the same exit status and the same messages. MIECO_CLI
# names the program (CMake builds it: .github/workflows/core.yaml).

source('../schema_probes.r', local = TRUE)
source('../cli_probes.r', local = TRUE)
source('../cli_c.r', local = TRUE)


# What the program in C knows of the functions is what the schema says. Only
# where the sources are, not in an installed package's tests.
script <- file.path('..', '..', '..', 'data-raw', 'cli_schema.r')
if (file.exists(script)) {
  env <- new.env()
  sys.source(script, env)
  expect_identical(readLines(file.path('..', '..', '..', 'src', 'cli', 'schema_data.c'), encoding = 'UTF-8'), enc2utf8(strsplit(paste(env$cli_schema_c(), collapse = '\n'), '\n', fixed = TRUE)[[1L]]),
                   info = 'src/cli/schema_data.c is stale: run data-raw/cli_schema.r')
  expect_identical(charToRaw(env$cli_schema_unpack(readLines(file.path('..', '..', '..', 'src', 'cli', 'schema_json.c')))), charToRaw(env$cli_schema_text()),
                   info = 'src/cli/schema_json.c is stale: run data-raw/cli_schema.r')

  # ... and so is what it is tested on without R (R's own version aside, the
  # numbers' last digits are those of Linux on x86-64).
  if (Sys.info()[['sysname']] == 'Linux' && R.version$arch == 'x86_64') {
    sys.source(file.path('..', '..', '..', 'data-raw', 'cli_cases.r'), env)
    expect_identical(readLines(file.path('..', '..', '..', 'src', 'cli', 'tests', 'cases.json'), encoding = 'UTF-8'), env$cli_cases_json(),
                     info = 'src/cli/tests/cases.json is stale: run data-raw/cli_cases.r')
  }
}

if (!nzchar(CLI_C)) exit_file('MIECO_CLI does not name the program in C')

dir <- tempfile('cli_c')
dir.create(dir)
files <- cli_case_files()
for (nm in names(files)) cli_put_file(dir, nm, files[[nm]])
for (words in cli_cases()) expect_both(dir, words)
unlink(dir, recursive = TRUE)
