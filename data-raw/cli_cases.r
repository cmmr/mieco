# Writes src/cli/tests/cases.json: commands (cli_shared(), tests/full/cli_c.r),
# the files they are run on, and what mieco's program on R writes and says for
# each. src/cli/tests/run_cases.py holds the program in C to it where there is
# no R.
#
#   R_LIBS=<where mieco is installed> Rscript data-raw/cli_cases.r
#
# On Linux on x86-64, with a package installed from the same sources.

# `shared`, `results`: cli_shared(), and what R's program gives (cli_shared_run()).
cli_cases_json <- function (shared, results, env) {

  ns    <- asNamespace('mieco')
  lines <- function (x) I(as.character(x))
  files <- shared$files
  cases <- Map(function (words, r, k) {
    c(list(words = I(words), status = r$status), if (k %in% shared$close) list(close = TRUE), if (length(r$out)) list(out = lines(r$out)),
      if (length(r$said)) list(said = lines(r$said)), if (length(r$files)) list(files = lapply(r$files, lines)),
      if (length(r$content)) list(content = r$content))   # (For python/tests/test_files.py.)
  }, shared$cases, results, seq_along(results))
  # Bytes that are no text, as base64.
  packed <- function (b) list(base64 = env$cli_base64(b))
  # (The version is the program's own.)
  one <- function (x) gsub(as.character(utils::packageVersion('mieco')), '@VERSION@', ns$json_text(x), fixed = TRUE)
  c(paste0('{"version":', ns$json_string(as.character(utils::packageVersion('mieco'))), ',"files":{'), paste0(vapply(names(files), function (nm) paste0(ns$json_string(nm), ':', one(if (is.raw(files[[nm]])) packed(files[[nm]]) else lines(files[[nm]]))), ''), c(rep(',', length(files) - 1L), '')),
    '},"cases":[', paste0(vapply(cases, one, ''), c(rep(',', length(cases) - 1L), '')), ']}')
}

if (sys.nframe() == 0L) {
  library(mieco)   # (For the data of schema_probes.r.)
  env <- new.env(parent = asNamespace('mieco'))
  for (f in c('schema_probes.r', 'cli_probes.r', 'cli_c.r')) sys.source(file.path('tests', 'full', f), env)
  shared <- env$cli_shared()
  con <- file('src/cli/tests/cases.json', 'wb')
  writeLines(cli_cases_json(shared, env$cli_shared_run(shared, 'R'), env), con, sep = '\n', useBytes = TRUE)
  close(con)
}
