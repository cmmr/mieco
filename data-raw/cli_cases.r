# Writes src/cli/tests/cases.json: commands (cli_cases(), tests/full/cli_c.r),
# the files they are run on, and what mieco's program on R writes and says for
# each. src/cli/tests/run_cases.py holds the program in C to it where there is
# no R.
#
#   R_LIBS=<where mieco is installed> Rscript data-raw/cli_cases.r
#
# On Linux on x86-64, with a package installed from the same sources.

cli_cases_json <- function (full = file.path('..', '..', 'full')) {

  env <- new.env(parent = asNamespace('mieco'))
  sys.source(file.path(full, 'cli_probes.r'), env)
  sys.source(file.path(full, 'cli_c.r'), env)
  ns  <- asNamespace('mieco')

  dir <- tempfile('cases')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  files <- env$cli_case_files()
  for (nm in names(files)) env$cli_put_file(dir, nm, files[[nm]])

  lines <- function (x) I(as.character(x))
  cases <- lapply(env$cli_cases(), function (words) {
    # (Messages as JSON, for their level, class and argument.)
    r <- env$cli_run_in(dir, 'R', words)
    c(list(words = I(words), status = r$status), if (length(r$out)) list(out = lines(r$out)), if (length(r$said)) list(said = lines(r$said)),
      if (length(r$files)) list(files = lapply(r$files, lines)))
  })
  # Bytes that are no text, as base64.
  packed <- function (b) {
    pad <- (3L - length(b) %% 3L) %% 3L
    v   <- matrix(c(as.integer(b), integer(pad)), 3L)
    v   <- v[1L, ] * 65536L + v[2L, ] * 256L + v[3L, ]
    out <- ns$BASE64[1L + rbind(v %/% 262144L, v %/% 4096L %% 64L, v %/% 64L %% 64L, v %% 64L)]
    if (pad) out[length(out) + 1L - seq_len(pad)] <- charToRaw('=')
    list(base64 = rawToChar(out))
  }
  # (The version is the program's own.)
  one <- function (x) gsub(as.character(utils::packageVersion('mieco')), '@VERSION@', ns$json_text(x), fixed = TRUE)
  c('{"files":{', paste0(vapply(names(files), function (nm) paste0(ns$json_string(nm), ':', one(if (is.raw(files[[nm]])) packed(files[[nm]]) else lines(files[[nm]]))), ''), c(rep(',', length(files) - 1L), '')),
    '},"cases":[', paste0(vapply(cases, one, ''), c(rep(',', length(cases) - 1L), '')), ']}')
}

if (sys.nframe() == 0L) {
  con <- file('src/cli/tests/cases.json', 'wb')
  writeLines(cli_cases_json(file.path('tests', 'full')), con, sep = '\n', useBytes = TRUE)
  close(con)
}
