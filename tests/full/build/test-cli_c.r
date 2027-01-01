# (Build tier. The validation tier's tests/full/validation/test-cli_c.r has more.)

# The command-line program in C (src/cli/) beside R's: the same words must
# give the same bytes, the same exit status and the same messages. MIECO_CLI
# names the program (CMake builds it: .github/workflows/core.yaml).

source('../schema_probes.r', local = TRUE)
source('../cli_probes.r', local = TRUE)
source('../cli_c.r', local = TRUE)


# The shared commands, and what R's program gives for each, once.
shared <- cli_shared()
by_r   <- cli_shared_run(shared, 'R')


# What the program in C knows of the functions is what the schema says. Only
# where the sources are, not in an installed package's tests.
script <- file.path('..', '..', '..', 'data-raw', 'cli_schema.r')
if (file.exists(script)) {
  env <- new.env()
  sys.source(script, env)
  expect_identical(readLines(file.path('..', '..', '..', 'src', 'cli', 'schema_data.c'), encoding = 'UTF-8'), enc2utf8(strsplit(paste(env$cli_schema_c(), collapse = '\n'), '\n', fixed = TRUE)[[1L]]),
                   info = 'src/cli/schema_data.c is stale: run data-raw/cli_schema.r')

  # ... and so is what it is tested on without R (R's own version aside, the
  # numbers' last digits are those of Linux on x86-64).
  # (The C library chooses exp() and log() by the processor: MIECO_SAME_BITS=1
  # says that this is the machine the cases were made on.)
  if (identical(Sys.getenv('MIECO_SAME_BITS'), '1')) {
    sys.source(file.path('..', '..', '..', 'data-raw', 'cli_cases.r'), env)
    expect_identical(readLines(file.path('..', '..', '..', 'src', 'cli', 'tests', 'cases.json'), encoding = 'UTF-8'), env$cli_cases_json(shared, by_r, environment()),
                     info = 'src/cli/tests/cases.json is stale: run data-raw/cli_cases.r')
  }
}

if (!nzchar(CLI_C)) exit_file('MIECO_CLI does not name the program in C')

by_c <- cli_shared_run(shared, 'C')
for (k in seq_along(by_r)) {
  expect_identical(by_c[[k]], by_r[[k]], info = paste0(paste(c('mieco', shared$cases[[k]]), collapse = ' '), '\n', cli_first(list(R = by_r[[k]], C = by_c[[k]]))))
}


# A user's own attributes, of any name, are in the files that the program in C writes.
dir <- tempfile('cli_named')
dir.create(dir)
cli_put_file(dir, 'named.moxi', shared$files[['named.moxi']])
named <- read_moxi(file.path(dir, 'named.moxi'))$attributes
named <- named[!names(named) %in% c('file_writer', 'file_written')]
expect_true(all(c('Sampling Site', 'pH (water)', 'default_x', ' ') %in% names(named)))
for (words in list(c('convert', '--counts', 'named.moxi', '--out'), c('convert', '--counts', 'named.moxi', '--keys', 'subject=who', '--out'), c('bray', '--counts', 'named.moxi', '--result'))) {
  b <- cli_run_in(dir, 'C', c(words, 'new.moxi'), as_is = TRUE)
  expect_identical(b$status, 0L, info = words[[1L]])
  cli_put_file(dir, 'made.moxi', b$files[['new.moxi']])
  expect_identical(read_moxi(file.path(dir, 'made.moxi'))$attributes[names(named)], named, info = paste(words, collapse = ' '))
}
unlink(dir, recursive = TRUE)


#------------------------------------------------------------------------------
# What a file says of its samples stands for arguments when the environment variable says
# so, and a flag goes before it (?mieco_key_defaults).
#------------------------------------------------------------------------------
dir <- tempfile('cli_keys')
dir.create(dir)
for (nm in c('v20.moxi', 'n20.moxi')) cli_put_file(dir, nm, shared$files[[nm]])
was <- Sys.getenv('MIECO_KEY_DEFAULTS', NA)
for (env in c('1', 'true', '0', '', 'yes')) for (flag in list(NULL, '--key-defaults', c('--key-defaults', 'false'))) {
  Sys.setenv(MIECO_KEY_DEFAULTS = env)
  words <- c('nmit', '--counts', 'v20.moxi', flag, '--call', '-')
  b     <- cli_both(dir, words)
  on    <- if (is.null(flag)) env %in% c('1', 'true') else length(flag) == 1L
  expect_identical(b$C, b$R, info = paste(c(env, words, cli_first(b)), collapse = ' '))
  expect_identical(b$R$status, if (on) 0L else 2L, info = paste(c(env, words), collapse = ' '))
  expect_true(any(grepl(if (on) "subjects: column 'who' (the file's subject_key)." else if (env == 'yes' && is.null(flag)) 'must be 1 or true' else 'taken only when key defaults are on',
                        b$R$said, fixed = TRUE)), info = paste(c(env, words), collapse = ' '))
  if (on) expect_true(any(grepl('"key_defaults":true', gsub(' ', '', b$R$out), fixed = TRUE)))
}
if (is.na(was)) Sys.unsetenv('MIECO_KEY_DEFAULTS') else Sys.setenv(MIECO_KEY_DEFAULTS = was)
# A result file is the same in both, but for the sentence of the methods paragraph that names what ran the
# analyses (which cli_run_in() has R's program leave to the core, for the files above), and what the step
# says of its run: its time, its duration, and the environment.
files <- lapply(c(R = 'R', C = 'C'), function (by) {
  file <- file.path(dir, paste0(by, '.moxi'))
  words <- c('nmit', '--counts', file.path(dir, 'v20.moxi'), '--subjects', 'who', '--result', file)
  expect_identical(if (by == 'R') cli_try(words)$status else system2(CLI_C, shQuote(words), stdout = FALSE, stderr = FALSE), 0L, info = by)
  unclass(read_moxi(file))[c('version', 'attributes', 'axes', 'matrices', 'history')]
})
said  <- vapply(files, function (f) f$attributes[['mieco:methods']], '')
who   <- 'Analyses were run with [^)]*[)]( in R [0-9.]+)?[.]$'
expect_identical(sub(who, '', said[['C']]), sub(who, '', said[['R']]))
expect_identical(regmatches(said[['C']], regexpr(who, said[['C']])), paste0('Analyses were run with mieco (version ', native_version(), ').'))
expect_true(grepl('Analyses were run with the R package mieco (version ', said[['R']], fixed = TRUE))
expect_true(length(files$C$attributes[['mieco:references']]) > 0L)
own <- c('mieco:methods', 'file_written')
expect_identical(replace(files$C$attributes, own, NULL), replace(files$R$attributes, own, NULL))
expect_identical(files$C[c('version', 'axes', 'matrices')], files$R[c('version', 'axes', 'matrices')])
ran <- c('time', 'environment', 'duration')
expect_identical(names(files$C$history), names(files$R$history))
expect_true(all(ran %in% names(files$C$history)))
expect_identical(files$C$history[setdiff(names(files$C$history), ran)], files$R$history[setdiff(names(files$R$history), ran)])
for (by in names(files)) {
  h <- files[[by]]$history
  v <- if (by == 'R') c('R', paste(R.version$major, R.version$minor, sep = '.')) else c('C program', native_version())
  expect_true(grepl(paste0('^[{]"os":"[A-Za-z]+","arch":"[a-z0-9_]+","mieco":"', native_version(), '","core":"', native_version(), '","binding":[{]"name":"', v[[1L]], '","version":"', v[[2L]],
                           '"[}],"packages":[{]"moxi-c":"[0-9.]+"[}][}]$'), utils::tail(h$environment, 1L)), info = utils::tail(h$environment, 1L))
  expect_true(utils::tail(h$duration, 1L) > 0 && utils::tail(h$duration, 1L) < 60, info = by)
  expect_true(abs(as.numeric(utils::tail(h$time, 1L)) - as.numeric(Sys.time())) < 600, info = by)
}
# `mieco convert`: the same content, when each says its own of these, and no content is without them.
made <- vapply(c(R = 'R', C = 'C'), function (by) {
  file  <- file.path(dir, paste0('convert', by, '.moxi'))
  words <- c('convert', '--counts', file.path(dir, 'v20.moxi'), '--out', file)
  expect_identical(if (by == 'R') cli_try(words)$status else system2(CLI_C, shQuote(words), stdout = FALSE, stderr = FALSE), 0L, info = by)
  c(cli_content(file), unname(tools::md5sum(file)))
}, character(2L))
expect_identical(made[[1L, 'C']], made[[1L, 'R']])
expect_false(made[[2L, 'C']] == made[[2L, 'R']])
# A call that is run again has what it had, whatever the setting.
b <- cli_both(dir, c('nmit', '--counts', 'v20.moxi', '--key-defaults', '--call', 'new.json', '--out', '-'))
for (by in c('R', 'C')) {
  writeLines(utils::head(b[[by]]$files$new.json, -1L), file.path(dir, 'call.json'))   # (cli_lines() says where a file ends.)
  again <- cli_run_in(dir, by, c('run', 'call.json', '--out', '-'))
  expect_identical(again[c('status', 'out', 'said')], b[[by]][c('status', 'out', 'said')], info = by)
}
unlink(dir, recursive = TRUE)


#------------------------------------------------------------------------------
# Figures: the same files. (No device of R's is opened for them: any R can write each.)
#------------------------------------------------------------------------------
local({
  dir <- tempfile('cli_figures')
  dir.create(dir)
  for (nm in c('bray20.moxi', 'm20.tsv', 'n20.tsv', 'pcoa20.moxi')) cli_put_file(dir, nm, shared$files[[nm]])
  pc <- c('pcoa', '--dm', 'bray20.moxi', '--data', 'm20.tsv')
  for (words in list(pc, c(pc, '--split', 'grp', '--plot.groups', 'g3', '--plot.ellipses', 'conf', '--plot.width', '9'),
                     c('rda', '--counts', 'n20.tsv', '--data', 'm20.tsv', '--formula', '~ grp + x', '--plot.groups', 'grp'),
                     # (Names of colours are CSS's in both; what is none is refused by both.)
                     c('plot_scatter', '--x', 'pcoa20.moxi', '--groups', 'grp', '--data', 'm20.tsv', '--col', 'green', 'maroon'),
                     c('plot_scatter', '--x', 'pcoa20.moxi', '--col', 'skyblue3')))
    expect_identical(figures_differ(dir, words), '', info = paste(words, collapse = ' '))
  # A gzipped figure (cli_bytes() unpacks it); and one that is too large, before the work starts.
  for (words in list(c('--plot', 'new.pdf.gz', '--plot.format', 'pdf'), c('--plot', 'new.png', '--plot.dpi', '6000'), c('--plot', 'new.png', '--plot.width', '1e300'),
                     c('--plot', 'new.png', '--plot.dpi', '6000', '--plot.type', 'none'))) {
    words <- c('pcoa', '--dm', 'bray20.moxi', words)
    r <- lapply(c('R', 'C'), function (by) cli_run_in(dir, by, words, as_is = TRUE))
    expect_identical(r[[1L]], r[[2L]], info = paste(words, collapse = ' '))
  }
  unlink(dir, recursive = TRUE)

  # Every plot of a result, from its file. (All of them in the validation tier.)
  source('../plot_results.r', local = TRUE)
  jobs <- plot_jobs(more = FALSE)
  expect_true(length(jobs) > 150L)
  expect_identical(cli_plots_differ(jobs[seq(1L, length(jobs), 6L)]), character(0))
})
