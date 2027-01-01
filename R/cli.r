# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' The mieco Command-Line Program
#'
#' Runs one command of the `mieco` program: any mieco function on files, for
#' a shell, a workflow (Galaxy, Nextflow) or another language. The program
#' itself is a small script that comes with the package and calls
#' `mieco_cli()`.
#'
#' @param args  The words of the command after `mieco`, as a character
#'        vector, such as `c("shannon", "--counts", "counts.tsv")`. Default:
#'        those that `Rscript` was given.
#'
#' @return The exit status, invisibly: `0` when the command did what it was
#'   asked, `1` when a computation failed on valid input, `2` when the
#'   command or its input is wrong, and `3` when it asks for what this program
#'   or this installation can't do. Errors don't stop R: they are written to
#'   the standard error, as warnings and notes are.
#'
#' @section Installing the program:
#' The script is `system.file("exec", "mieco", package = "mieco")`. Link it
#' into a folder of your `PATH`:
#'
#' ```
#' ln -s "$(Rscript -e 'cat(system.file("exec", "mieco", package = "mieco"))')" ~/.local/bin/mieco
#' ```
#'
#' On Windows, add its folder to the `PATH`: `mieco.cmd` there runs it.
#'
#' @section Commands:
#' * `mieco <function> [--argument value ...]` runs a function.
#' * `mieco --help` lists the functions, and `mieco <function> --help` a
#'   function's flags.
#' * `mieco run <call.json>` runs a recorded call: one that `--call` wrote, or
#'   the one inside a result file.
#' * `mieco check <function> [--argument value ...]` says, as JSON, whether
#'   the call is valid, without running it.
#' * `mieco schema [<function> ...]` writes [mieco_schema()] as JSON.
#' * `mieco predict --model <file> --counts <file>` says what a fitted model, the
#'   result file of [random_forest()], [coda_lasso()], [coda_lasso_pairwise()],
#'   [elastic_net()], [splsda()] or [diablo()], predicts for new samples: see
#'   [predict.mieco()], and `mieco predict --help`.
#' * `mieco convert --counts <file> --out <file>` writes a count table, with
#'   what is known of its samples and features, as a moxi file or as a BIOM table. A moxi
#'   file made from a moxi file keeps all that it holds, but for what `--data`, `--tree` and
#'   `--keys` replace: `mieco convert --help`.
#' * `mieco --version` writes mieco's version.
#'
#' @section Flags:
#' Every argument of the function is a flag of the same name:
#' `--permutations 999`. A flag takes the words up to the next one that
#' starts with `--`, so several values follow one another (`--groups site
#' day`); `--name=value` gives one value that may start with `--`. `TRUE` is
#' the flag alone or `true`, `FALSE` is `false`, and `--null norm` gives `norm`
#' as `NULL`. Among several values of a setting that [da_sensitivity()] varies, `NA` is the
#' base run's (`--pseudocount NA 0.5 1`). Text is never split or evaluated. A formula is text:
#' `--formula "~ site + (1 | subject)"`.
#'
#' An argument that is an R object takes a file: a count table, metadata or
#' distances as tab-separated text, a moxi file ([read_moxi()]; `file::matrix`
#' names one of its matrices), a BIOM table ([read_biom()]), a tree in Newick format, or a result file that
#' an earlier command wrote. Any of them may be gzipped. Where an argument also takes column names or
#' other values, a file is written `@file`, and `@file::column` is one of its
#' columns. The first column of a table holds the names of its rows.
#'
#' A count table written as text has its features in rows and its samples in
#' columns, as sequencing pipelines and BIOM write them; `--samples rows` says
#' that its samples are in rows. A last column named `taxonomy` or `Consensus
#' Lineage` is left out when the samples are in columns. (A matrix given to the R functions has them
#' in rows. The program turns the table, and has no `--margin`.) A table that
#' is written back, such as rarefied counts, has its samples where the input
#' had them. Metadata has a row per sample, as have tables of alpha diversity
#' and ordinations.
#'
#' What the command writes:
#'
#' * `--out <file>`: the result's table, as [as.data.frame()] gives it,
#'   tab-separated. Without any of these flags it goes to the standard output.
#' * `--part <name> <file>`: another of its tables ([result_parts()]); `matrix`
#'   for distances as a square table.
#' * `--result <file>`: the whole result, for the next command, for R or Python,
#'   or for any program that reads moxi files (<https://github.com/cmmr/moxi>): the
#'   study that the command was given and, beside it, the result as matrices and
#'   tables of the format. Of a moxi file that was given, all goes along, its history
#'   too, to which the command is added; columns of `--data` take the place of those of the
#'   same names, and `--tree` that of the file's tree. Where an argument takes such a file, it takes the result
#'   when that is of its kind (`--dm bray.moxi`), else the study (`--data bray.moxi`).
#' * `--plot <file>`: a figure, `.svg`, `.pdf` or `.png`. `--plot.type`
#'   chooses which, and `--plot.<argument>` gives the plot's own arguments
#'   (`--plot.groups site`). `--plot.dpi` is of a `.png`: pixels to the inch, 150 by
#'   default. No graphics device is needed. Colours have CSS's names (`green` is
#'   `#008000`), as in Python.
#' * `--call <file>`: the call, for `mieco run`.
#'
#' `--cpus` sets the number of threads. `--messages json` writes errors and
#' warnings as JSON, one per line. The columns of a metadata table are numeric
#' when all of their values are numbers; `--data.categorical year`,
#' `--data.numeric dose`, `--data.levels size small medium large` and
#' `--data.missing "not collected"` say otherwise.
#'
#' @seealso [mieco_schema()], from which the flags are made.
#'
#' @export
#' @examples
#'     # The files that a shell would name.
#'     dir    <- tempfile()
#'     dir.create(dir)
#'     counts <- file.path(dir, 'counts.tsv')
#'     dm     <- file.path(dir, 'bray.moxi')
#'     write.table(t(ex_counts), counts, sep = '\t', quote = FALSE, col.names = NA)
#'
#'     # mieco shannon --counts counts.tsv
#'     mieco_cli(c('shannon', '--counts', counts))
#'
#'     # mieco bray --counts counts.tsv --result bray.moxi
#'     # mieco pcoa --dm bray.moxi --n_axes 2
#'     mieco_cli(c('bray', '--counts', counts, '--result', dm))
#'     mieco_cli(c('pcoa', '--dm', dm, '--n_axes', '2'))
#'
#'     # What went wrong is on the standard error, and in the status.
#'     print(mieco_cli(c('pcoa', '--dm', dm, '--n_axes', 'two')))
#'
mieco_cli <- function (args = commandArgs(trailingOnly = TRUE)) {

  if (!is.character(args) || anyNA(args)) stop_input('`args` must be the words of a command, as a character vector.', arg = 'args')

  # Text is UTF-8 whatever the locale (a container's is often "C"), and
  # sorts by code point, so that the reference level of a column, its first,
  # is the same on every machine.
  old <- c(LC_COLLATE = Sys.getlocale('LC_COLLATE'), LC_CTYPE = Sys.getlocale('LC_CTYPE'))
  op  <- options(mieco.plot_note = FALSE)
  on.exit({ for (k in names(old)) suppressWarnings(Sys.setlocale(k, old[[k]])); options(op) })
  suppressWarnings(Sys.setlocale('LC_COLLATE', 'C'))
  if (!l10n_info()[['UTF-8']]) {
    utf8 <- validUTF8(args) & Encoding(args) == 'unknown'
    if (any(utf8)) Encoding(args)[utf8] <- 'UTF-8'
    args <- enc2utf8(args)
    for (l in c('C.UTF-8', 'en_US.UTF-8')) if (nzchar(suppressWarnings(Sys.setlocale('LC_CTYPE', l)))) break
  }
  args <- enc2utf8(args)

  CLI$json   <- cli_wants_json(args)
  CLI$names  <- character(0)
  CLI$prefix <- ''
  CLI$key_defaults <- NULL   # (--key-defaults: cli_job(). For this command alone.)
  on.exit(CLI$key_defaults <- NULL, add = TRUE)
  CLI$labels <- NULL

  fail <- function (status) function (e) { cli_say('error', e); status }
  status <- tryCatch(
    withCallingHandlers(
      cli_main(args),
      warning = function (w) { cli_say('warning', w); invokeRestart('muffleWarning') },
      message = function (m) { cli_say('note', m);    invokeRestart('muffleMessage') } ),
    mieco_input_error      = fail(2L),
    mieco_cli_unsupported  = fail(3L),
    mieco_dependency_error = fail(3L),
    error                  = fail(1L) )
  invisible(status)
}


# The state of the command now running: `json`, whether messages are JSON,
# `names`, the arguments that messages name as flags, `prefix`, what is
# before them ("plot." for the arguments of --plot's figure), and `labels`, their
# flags by name while a job's inputs are read.
CLI <- new.env(parent = emptyenv())

# An argument in a message about its file: its flag, "--counts", or its name.
msg_arg <- function (nm) CLI$labels[[nm]] %||% paste0('`', nm, '`')


# Whether `--messages json` is among the words, before they are parsed: an
# error in parsing them is a message too.
cli_wants_json <- function (args) {
  i <- which(args == '--messages')
  '--messages=json' %in% args || 'json' %in% args[i + 1L]
}


# A condition on the standard error: a line that starts "mieco: error: ", or
# a JSON object.
cli_say <- function (level, cond) {
  text <- trimws(conditionMessage(cond))
  for (nm in CLI$names) text <- gsub(paste0('`', nm, '`'), paste0('--', CLI$prefix, nm), text, fixed = TRUE)
  if (CLI$json) {
    out  <- c(list(level = level, class = I(class(cond)), message = text), cli_fields(unclass(cond)))
    text <- json_text(out[!vapply(out, is.null, NA)])
  }
  else text <- paste0('mieco: ', level, ': ', gsub('\n', '\n  ', text, fixed = TRUE))
  writeLines(enc2utf8(text), stderr(), useBytes = TRUE)
}

# The fields of a message, or of a problem that `mieco check` finds, beside its text: those that
# it has, `samples` and the like always as arrays.
cli_fields <- function (x) {
  x <- lapply(x[intersect(c('arg', 'code', 'samples', 'columns', 'levels', 'features'), names(x))], function (v) if (length(v)) as.character(v))
  for (nm in setdiff(names(x), c('arg', 'code'))) if (length(x[[nm]])) x[[nm]] <- I(x[[nm]])
  x[!vapply(x, is.null, NA)]
}

cli_print <- function (...) cli_write('-', function (add) add(paste0(paste0(..., collapse = '\n'), '\n')))



#------------------------------------------------------------------------------
# The command: its first word, then its flags.
#------------------------------------------------------------------------------
cli_main <- function (args) {

  if (!length(args) || args[[1L]] %in% c('--help', '-h', 'help')) {
    # `mieco help pcoa` is `mieco pcoa --help`.
    if (length(args) > 1L && args[[1L]] == 'help') return (cli_main(c(args[-1L], '--help')))
    cli_print(cli_help())
    return (if (length(args)) 0L else 2L)
  }
  word <- args[[1L]]
  rest <- args[-1L]

  if (word == '--version') { cli_print('mieco ', as.character(utils::packageVersion('mieco'))); return (0L) }
  if (word == 'schema')    return (cli_schema(rest))
  if (word == 'convert')   return (cli_convert(rest))
  if (startsWith(word, '-'))
    stop_input('The first word must be a function or a command, not "', word, '": see `mieco --help`.')

  check  <- word == 'check'
  record <- NULL
  if (check || word == 'run') {
    if (!length(rest) || startsWith(rest[[1L]], '-'))
      stop_input('`mieco ', word, '` needs ', if (check) 'a function, or ', 'the file of a call.')
    word <- rest[[1L]]
    rest <- rest[-1L]
    if (!check || grepl('[.]json([.]gz)?$', word) || (!word %in% schema_functions() && file.exists(word)))
      record <- cli_call_read(word)
  }
  fn <- if (!is.null(record)) record$fn else cli_function(word)

  reason <- cli_reason(fn)
  if (!is.null(reason)) stop_unsupported(fn, '() can\'t be run from the command line: ', reason)

  flags <- cli_flags(rest)
  if (any(vapply(flags, `[[`, '', 'name') == 'help')) {
    cli_print(cli_help_function(fn, flags))
    return (0L)
  }
  job <- cli_job(fn, flags, record)
  if (check) cli_check(job) else cli_run(job)
}


# The function a word names, "-" standing for "_".
cli_function <- function (word) {
  fn <- gsub('-', '_', word, fixed = TRUE)
  all <- c(schema_functions(), 'predict')
  if (fn %in% all) return (fn)
  near <- all[utils::adist(fn, all)[1L, ] <= max(1, nchar(fn) %/% 4)]
  stop_input('mieco has no function "', word, '"',
             if (length(near)) paste0('. Did you mean ', paste(utils::head(near, 3L), collapse = ', '), '?') else ': see `mieco --help`.')
}


# Why a function can't be run here, or NULL. (test-cli.r tries all others.)
CLI_REASONS <- local({
  schema  <- 'it describes the functions to a program: use `mieco schema` and `mieco check`.'
  session <- 'it is about a session of R.'
  reads   <- 'the functions that take such a file read it themselves.'
  c(mieco_schema = schema, mieco_check = schema, mieco_resolve = schema, mieco_data = schema,
    is_mieco = session, result_parts = session, n_cpus = session, blas_threads = session, mieco_cli = session,
    read_moxi = reads, read_biom = reads, read_tree = reads,
    write_biom = 'use `mieco convert`.', read_result = reads, write_result = 'every command writes its result with --result.',
    save_plot = 'every command saves its figure with --plot.' )
})

cli_reason <- function (fn) if (fn %in% names(CLI_REASONS)) CLI_REASONS[[fn]]


# The words after the command as a list of flags, in order: each list(name,
# values). "-" in a flag's name stands for "_".
cli_flags <- function (words) {
  out <- list()
  for (w in words) {
    if (startsWith(w, '--') && nchar(w) > 2L) {
      name  <- sub('=.*$', '', substring(w, 3L))
      value <- if (grepl('=', w, fixed = TRUE)) sub('^[^=]*=', '', w)
      name  <- gsub('-', '_', name, fixed = TRUE)
      out[[length(out) + 1L]] <- list(name = name, values = as.character(value))
    }
    else if (w == '--') stop_input('"--" is not a flag.')
    else if (!length(out)) stop_input('"', w, '" is not a flag: arguments are given as `--name value`.')
    else out[[length(out)]]$values <- c(out[[length(out)]]$values, w)
  }
  out
}



#------------------------------------------------------------------------------
# The flags of the program itself, and how many values each takes. No
# argument of any function has one of these names (test-cli.r checks), but
# plot_curve()'s `samples`, which takes no table of counts; `cpus` is the
# functions' own, which every command accepts.
#------------------------------------------------------------------------------
CLI_FLAGS <- list(
  help = c(0, 0), out = c(1, 1), part = c(2, 2), result = c(1, 1), plot = c(1, 1), call = c(1, 1),
  messages = c(1, 1), null = c(1, Inf), cpus = c(1, 1),
  data.categorical = c(1, Inf), data.numeric = c(1, Inf), data.levels = c(2, Inf), data.missing = c(1, Inf),
  tree.underscores = c(0, 1), key_defaults = c(0, 1), samples = c(1, 1),
  plot.type = c(1, 1), plot.format = c(1, 1), plot.width = c(1, 1), plot.height = c(1, 1), plot.dpi = c(1, 1) )

# Graphical parameters that every figure takes, beside its own arguments.
CLI_GRAPHICS <- lapply(
  c(main = 'string', sub = 'string', caption = 'string', xlab = 'string', ylab = 'string', cex = 'number'),
  function (type) list(type = type, max_n = 1L, graphic = TRUE, desc = 'As in R\'s plot functions, in place of mieco\'s own.') )


# What a command asks for: list(record, out, plot, cpus), the record of the
# call (plans/cli.md, "Call records") with what the flags add to `record`,
# the files to write, and the figure.
cli_job <- function (fn, flags, record = NULL) {

  names_of <- vapply(flags, `[[`, '', 'name')
  own <- names_of %in% names(CLI_FLAGS)
  if ('samples' %in% names_of && 'samples' %in% names(cli_specs(fn))) own[names_of == 'samples'] <- FALSE
  for (f in flags[own]) {
    n <- CLI_FLAGS[[f$name]]
    if (length(f$values) < n[[1L]] || length(f$values) > n[[2L]])
      stop_input('--', f$name, ' takes ', if (n[[1L]] == 0) 'at most 1 value'
                 else paste0(if (is.infinite(n[[2L]])) 'at least ', n[[1L]], ' value', if (n[[1L]] > 1) 's'), ', not ', length(f$values), '.')
    if (f$name != 'part' && f$name != 'null' && !startsWith(f$name, 'data.') && sum(names_of == f$name) > 1L)
      stop_input('--', f$name, ' is given twice.')
  }
  values <- function (name) unlist(lapply(flags[names_of == name], `[[`, 'values'))
  number <- function (name, default, least) {
    v <- values(name)
    if (is.null(v)) return (default)
    x <- if (grepl(CLI_NUMBER, v)) strtod(v) else NA
    if (is.na(x) || !is.finite(x) || x < least) stop_input('--', name, ' must be a number of at least ', least, ', not "', v, '".')
    x
  }
  side <- if (any(own & names_of == 'samples')) values('samples')
  if (!is.null(side) && !side %in% CLI_SIDES) stop_input('--samples must be "rows" or "columns", not "', side, '".', arg = 'samples')
  if (!is.null(m <- values('messages')) && !m %in% c('text', 'json')) stop_input('--messages must be "text" or "json", not "', m, '".')

  # The function's arguments: words, by argument, in the order given.
  figure <- cli_draws(fn)
  mine   <- flags[!own & !startsWith(names_of, 'plot.')]
  theirs <- flags[!own & startsWith(names_of, 'plot.')]
  words  <- cli_words(mine)
  sel    <- cli_selector(fn)
  specs  <- cli_specs(fn, if (!is.null(sel)) words[[sel]] %||% record$args[[sel]])
  CLI$names <- names(specs)

  record$fn     <- fn
  had <- record$args
  record$inputs <- as.list(record$inputs)
  record$args   <- as.list(record$args)
  given  <- cli_values_of(fn, words, specs)
  record <- cli_replace(record, given)
  for (nm in values('null')) {
    nm <- gsub('-', '_', nm, fixed = TRUE)
    if (is.null(specs[[nm]])) stop_input('--null: ', fn, '() has no argument "', nm, '".')
    record$inputs[[nm]] <- NULL
    record$args[nm] <- list(NULL)
  }

  # Whether what a file says of its samples stands for arguments: ?mieco_key_defaults.
  if ('key_defaults' %in% names_of) {
    CLI$key_defaults <- cli_logical(c(values('key_defaults'), 'true')[[1L]])
    if (is.na(CLI$key_defaults)) stop_input('--key-defaults must be true or false.')
  }

  # The types of the metadata's columns, and how trees are read.
  types <- list(
    categorical = values('data.categorical'), numeric = values('data.numeric'),
    levels  = { l <- flags[names_of == 'data.levels']
                if (length(l)) stats::setNames(lapply(l, function (f) I(f$values[-1L])), vapply(l, function (f) f$values[[1L]], '')) },
    missing = values('data.missing') )
  types <- types[lengths(types) > 0L]
  if (anyDuplicated(names(types$levels)))
    stop_input('--data.levels gives the levels of "', names(types$levels)[duplicated(names(types$levels))][[1L]], '" twice.')
  for (k in intersect(names(types), c('categorical', 'numeric', 'missing'))) types[[k]] <- I(types[[k]])
  under <- if ('tree.underscores' %in% names_of) cli_logical(c(values('tree.underscores'), 'true')[[1L]])
  if (identical(under, NA)) stop_input('--tree.underscores must be true or false.')
  takes <- function (kinds) Filter(function (nm) any(kinds %in% cli_wants(specs[[nm]])), names(record$inputs))
  if (length(types)) {
    to <- takes(c('metadata', 'table'))
    if (!length(to)) stop_input('--data.', names(types)[[1L]], ' needs a table of metadata, --data.')
    for (nm in to) record$inputs[[nm]][names(types)] <- types
  }
  if (!is.null(under)) {
    to <- takes('tree')
    if (!length(to)) stop_input('--tree.underscores needs a tree.')
    for (nm in to) record$inputs[[nm]]$underscores <- under
  }

  # Where the samples are, for every table of counts.
  if (!is.null(side)) {
    if (!any(vapply(specs, cli_sided, NA))) stop_input('--samples: ', fn, '() takes no table of counts.', arg = 'samples')
    to <- Filter(function (nm) cli_sided(specs[[nm]]), names(record$inputs))
    if (!length(to)) stop_input('--samples needs a table of counts.', arg = 'samples')
    for (nm in to) {
      i <- record$inputs[[nm]]
      if (is.null(i$tables)) i$samples <- side else i$tables <- lapply(i$tables, function (t) { t$samples <- side; t })
      record$inputs[[nm]] <- i
    }
  }

  # In the order of the function's arguments, whatever the order given.
  put <- function (x) x[order(match(names(x), names(specs)))]
  record <- list(
    mieco_call    = CLI_CALL_VERSION,
    mieco_version = as.character(utils::packageVersion('mieco')),
    fn            = fn,
    inputs        = if (length(record$inputs)) put(record$inputs) else stats::setNames(list(), character(0)),
    args          = if (length(record$args))   put(record$args)   else stats::setNames(list(), character(0)),
    # (Of a call that is run again: what a file's keys gave, and no flag has changed since.)
    keys          = if (length(kept <- Filter(function (nm) identical(record$args[[nm]], had[[nm]]), names(record$keys)))) record$keys[kept] )
  if (length(record$keys)) record$key_defaults <- TRUE else record$keys <- NULL

  # The files to write.
  returns <- cli_returns(fn)
  parts   <- lapply(flags[names_of == 'part'], `[[`, 'values')
  have    <- c(returns$parts, if ('dist' %in% returns$kind) 'matrix')
  for (p in parts) if (!p[[1L]] %in% have)
    stop_input('--part: a result of ', fn, '() has no part "', p[[1L]], '"',
               if (length(have)) paste0('. Its parts: ', paste(have, collapse = ', ')), '.')
  out <- list(out = values('out'), parts = parts, result = values('result'), call = values('call'))
  if (identical(out$result, '-')) stop_input('--result must be a file: a moxi file can\'t go to the standard output.')

  plot <- NULL
  if (!is.null(file <- values('plot'))) {
    if (file == '-') stop_input('--plot must be a file: a figure can\'t go to the standard output.')
    format <- tolower(values('plot.format') %||% sub('^.*[.]', '', basename(file)))
    if (!format %in% CLI_FIGURES)
      stop_input('--plot: a figure is an SVG, PDF or PNG file: end its name in .svg, .pdf or .png, or give --plot.format.')
    plot <- list(file = file, format = format, width = number('plot.width', 7, 0.1), height = number('plot.height', 7, 0.1), dpi = number('plot.dpi', 150, 1))
    if (format == 'png') cli_check_pixels(plot$width, plot$height, plot$dpi)
    type <- values('plot.type')
    if (figure) {
      if (!is.null(type) || length(theirs)) stop_input(fn, '() draws one figure, and its arguments are flags of their own: leave out "plot." before them.')
    }
    else if (!length(returns$plots)) stop_input('--plot: a result of ', fn, '() has no plot.')
    else if (!is.null(type) && !type %in% returns$plots)
      stop_input('--plot.type: a result of ', fn, '() has the plots ', paste(returns$plots, collapse = ', '), ', not "', type, '".')
    plot <- c(plot, list(type = type, words = cli_words(theirs, 'plot.')))
    # An argument that no such figure has is known before the work starts.
    if (length(plot$words)) {
      known <- unlist(lapply(type %||% returns$plots, function (t) names(cli_specs(paste0('plot_', t), kinds = returns$kind))))
      if (length(miss <- setdiff(names(plot$words), known)))
        stop_input('--plot.', miss[[1L]], ': the ', if (is.null(type)) 'plots' else paste0('plot "', type, '"'), ' of a result of ', fn, '() ',
                   if (is.null(type)) 'have' else 'has', ' no such argument.', arg = miss[[1L]])
    }
  }
  else if (length(theirs) || any(startsWith(names_of, 'plot.')))
    stop_input('--', names_of[startsWith(names_of, 'plot.')][[1L]], ' needs --plot, the file of the figure.')

  dests <- c(out$out, vapply(parts, `[[`, '', 2L), out$result, out$call, plot$file)
  if (anyDuplicated(dests)) stop_input('Two flags write to "', dests[duplicated(dests)][[1L]], '".')
  # With nothing to write, the table goes to the standard output.
  if (!length(dests) && !figure) out$out <- '-'

  list(record = record, specs = specs, out = out, plot = plot, figure = figure, writes = dests, samples = side, cpus = {
    n <- values('cpus')
    if (!is.null(n)) { if (!grepl('^[1-9][0-9]{0,4}$', n)) stop_input('--cpus must be a whole number of at least 1, not "', n, '".'); as.integer(n) }
  })
}


# Flags as words by argument: those of a flag given twice, together.
cli_words <- function (flags, prefix = '') {
  out <- list()
  for (f in flags) {
    nm  <- substring(f$name, nchar(prefix) + 1L)
    out[[nm]] <- c(out[[nm]], f$values)
  }
  out
}

cli_logical <- function (x) {
  x <- tolower(x)
  ifelse(x %in% c('true', 'false'), x == 'true', NA)
}


# The arguments that a function has here, as specs by name: its own; for a
# wrapper, those of the method that `chosen` (the words of its selector)
# names; for a figure, those of the kinds of result it draws, or of `kinds`
# alone.
cli_specs <- function (fn, chosen = NULL, kinds = NULL) {
  specs <- if (fn == 'convert') cli_convert_specs() else schema_call('.schema_takes', fn = fn, chosen = if (length(chosen)) chosen[[1L]], kinds = kinds)
  if (cli_draws(fn)) for (nm in setdiff(names(CLI_GRAPHICS), names(specs))) specs[[nm]] <- CLI_GRAPHICS[[nm]]
  # (--samples says it, and every table is handed over with samples in rows.)
  specs[c('...', 'margin')] <- NULL
  # A table of counts that its type doesn't tell.
  if (fn == 'prune_tree') specs$tips$forms <- c(specs$tips$forms, 'counts')
  specs
}

# Whether a function draws a figure.
cli_draws <- function (fn) isTRUE(cli_returns(fn)$figure)

# Whether what a command takes goes by the kind of the result in its first argument: a plot's, and
# that of `mieco predict`.
cli_by_kind <- function (entry) !is.null(entry$kinds)

# What a command's function returns. (`mieco convert` is none.)
cli_returns <- function (fn) if (fn != 'convert') mieco_schema(fn)$returns

# The argument that chooses a wrapper's method, or NULL.
cli_selector <- function (fn) {
  entry <- if (fn != 'convert') mieco_schema(fn)
  if (!cli_by_kind(entry)) for (p in entry$params) if (p$name == '...' && !is.null(p$to)) return (p$to)
  NULL
}



#------------------------------------------------------------------------------
# From words to values.
#------------------------------------------------------------------------------

# The types of argument that are R objects, and so files here.
CLI_FILES <- c('counts', 'metadata', 'dist', 'tree', 'result', 'ordination', 'alpha', 'table', 'object')

# How an argument takes a file: 'path' (its value is one), 'at' ("@path",
# as other values are possible), 'tables' (`name=path`, several) or 'no'.
cli_file_form <- function (spec) {
  if (spec$type == 'list') return (if (spec$name == 'counts') 'tables' else 'no')
  if (spec$type %in% CLI_FILES)
    return (if (any(c('columns', 'string', 'logical', 'choice') %in% spec$forms)) 'at' else 'path')
  if (spec$type %in% c('samples', 'rank') || any(c('matrix', 'table', 'dist', 'counts', 'values', 'ordination', 'result', 'tree') %in% spec$forms)) 'at'
  else 'no'
}

# What cli_read() may make of the file.
cli_wants <- function (spec) {
  if (is.null(spec)) return (character(0))
  switch(
    spec$type,
    metadata = 'metadata', dist = 'dist', tree = 'tree', result = 'result', samples = , rank = 'values', table = , alpha = 'matrix',
    counts     = c('counts', spec$forms),
    list       = 'counts',
    ordination = c('matrix', spec$forms),
    object     = if (length(spec$forms)) spec$forms else 'values',
    spec$forms )
}

# Whether an argument takes a file of samples by features, whose samples may
# be on either side when it is text (plans/cli.md, "Where the samples are").
CLI_SIDES <- c('rows', 'columns')
cli_sided <- function (spec) cli_file_form(c(spec, list(name = ''))) != 'no' && 'counts' %in% cli_wants(spec)

cli_no_margin <- function (where = '')
  stop_input(where, 'there is no `margin` on the command line: --samples rows or --samples columns (the default) says where a table of text has its samples.', arg = 'margin')


# The words of each argument as list(inputs, args).
cli_values_of <- function (fn, words, specs) {
  out <- list(inputs = list(), args = list())
  for (nm in names(words)) {
    spec <- specs[[nm]]
    if (is.null(spec) && nm == 'margin' && any(vapply(specs, cli_sided, NA))) cli_no_margin('--margin: ')
    if (is.null(spec)) {
      near <- names(specs)[utils::adist(nm, names(specs))[1L, ] <= max(1, nchar(nm) %/% 4)]
      stop_input(fn, '() has no argument --', nm, if (length(near)) paste0('. Did you mean --', near[[1L]], '?') else
                 paste0(': see `mieco ', fn, ' --help`.'), arg = nm)
    }
    v <- cli_value(nm, spec, words[[nm]])
    if (is.null(v$input)) out$args[nm] <- list(v$value) else out$inputs[[nm]] <- v$input
  }
  out
}

# Puts arguments in a record, in place of those it has.
cli_replace <- function (record, given) {
  all <- c(names(given$inputs), names(given$args))
  record$inputs <- c(record$inputs[setdiff(names(record$inputs), all)], given$inputs)
  record$args   <- c(record$args[setdiff(names(record$args), all)], given$args)
  record
}


cli_value <- function (name, spec, words) {

  spec$name <- name
  form <- cli_file_form(spec)
  bad  <- function (...) stop_input('--', name, ' ', ..., arg = name)

  if (!length(words)) {
    if ('logical' %in% c(spec$type, spec$forms)) return (list(value = TRUE))
    bad('needs a value.')
  }

  # (One table by a name, where there can be several: a block of a model of diablo().)
  named <- form == 'path' && 'list' %in% spec$forms && length(words) == 1L && grepl('^[^=]+=.', words) && !file.exists(words)
  if (form == 'tables' || named || (form == 'path' && length(words) > 1L))
    return (list(input = list(tables = lapply(cli_named(name, words, once = TRUE), cli_file))))
  if (form == 'path') return (list(input = cli_file(sub('^@', '', words))))

  # An R object that may be other values too (lefse()'s `taxonomy`: a lineage for each
  # feature, or true): one word is its file.
  if (form == 'at' && spec$type %in% CLI_FILES && length(words) == 1L && is.na(cli_logical(words)) && !startsWith(words, '@'))
    words <- paste0('@', words)

  at <- startsWith(words, '@')
  if (form == 'at' && any(at & !startsWith(words, '@@'))) {
    if (length(words) > 1L) bad('takes one file, or other values, not both.')
    return (list(input = cli_file(substring(words, 2L))))
  }
  if (form == 'at') words <- sub('^@@', '@', words)

  if (spec$type == 'column_sets') return (list(value = lapply(cli_named(name, words), I)))
  if (spec$type == 'list')
    return (list(value = if (any(grepl('=', words, fixed = TRUE))) lapply(cli_named(name, words), cli_untyped) else cli_untyped(words)))
  list(value = cli_typed(spec, words))
}


# "name=value" words as a named list, the values of a name together.
cli_named <- function (name, words, once = FALSE) {
  if (!all(grepl('^[^=]+=.', words)))
    stop_input('--', name, ' takes named values, as in "', name, ' a=... b=...": "', words[!grepl('^[^=]+=.', words)][[1L]], '" has no name.', arg = name)
  keys <- sub('=.*$', '', words)
  if (once && anyDuplicated(keys)) stop_input('--', name, ' names "', keys[duplicated(keys)][[1L]], '" twice.', arg = name)
  split(sub('^[^=]*=', '', words), factor(keys, unique(keys)))
}

# "path" or "path::part". A name that a file has is never taken apart.
cli_file <- function (path) {
  if (!nzchar(path)) stop_input('The name of a file is empty.')
  if (file.exists(path) || !grepl('.::.', path)) return (list(file = path))
  list(file = sub('^(.*)::(.*)$', '\\1', path), part = sub('^(.*)::(.*)$', '\\2', path))
}

# Whether the values of an argument, text or features, can have names, "name=value".
cli_by_name <- function (spec) spec$type %in% c('string', 'features') && 'list' %in% spec$forms

# Values of no declared type: numbers, true and false when all of them are.
cli_untyped <- function (x) {
  if (all(grepl(CLI_NUMBER, x))) return (strtod(x))
  lgl <- cli_logical(x)
  if (!anyNA(lgl)) lgl else x
}


# Words as the first of the argument's types (its `type`, then its `forms`)
# that they all are; else as text, for mieco_check() to refuse.
cli_typed <- function (spec, words) {
  if (!is.null(spec$auto) && identical(words, 'auto')) return ('auto')
  # (Of a setting that da_sensitivity() varies, one of several values: the base run's.)
  if (isTRUE(spec$vary) && length(words) > 1L && any(na <- words == 'NA')) {
    if (all(na)) return (rep(NA, length(words)))
    v <- cli_typed(spec, words[!na])
    return (v[replace(rep(NA_integer_, length(words)), !na, seq_len(sum(!na)))])
  }
  # Colours, or parts of features, by name: when every word has one.
  if (cli_by_name(spec) && all(grepl('^[^=]+=.', words))) return (as.list(cli_named(spec$name, words, once = spec$type == 'string')))
  for (type in unique(c(spec$type, spec$forms))) {
    v <- switch(
      type,
      integer = , number = if (all(grepl(CLI_NUMBER, words))) strtod(sub('^[+]', '', words)),
      logical = if (!anyNA(l <- cli_logical(words))) l,
      choice  = {
        ids <- if (is.null(spec$from)) spec$choices
        if (is.numeric(ids)) { if (all(grepl(CLI_NUMBER, words))) strtod(words) }
        else if (length(spec$forms) < 2L || all(words %in% ids)) words
      },
      samples = if (!'number' %in% spec$forms) words,
      list    = if (all(grepl('^[^=]+=.', words))) lapply(cli_named(spec$name, words), cli_untyped),
      string = , columns = , features = , rank = , levels = , model = , formula = words )
    if (!is.null(v)) return (v)
  }
  words
}



#------------------------------------------------------------------------------
# Call records.
#------------------------------------------------------------------------------
CLI_CALL_VERSION <- 1L

# The record in a file: a call that --call wrote, or that of a result file.
cli_call_read <- function (file) {
  if (!file.exists(file) || dir.exists(file)) stop_input('There is no file "', file, '".')
  open <- cli_open(file, 'file')
  doc  <- if (open$kind == 'moxi') cli_result_read(file, 'file', open, value = FALSE)$call
          else json_parse(cli_text(file, 'file', open), paste0('The file "', file, '"'))
  if (!is.list(doc) || is.null(doc$mieco_call)) stop_input('The file "', file, '" holds no call of mieco.')
  cli_call_check(doc)
}

cli_call_check <- function (doc) {
  if (!is.numeric(doc$mieco_call) || doc$mieco_call > CLI_CALL_VERSION)
    stop_input('The call has version ', format(doc$mieco_call), ' of the format, which a later mieco wrote: this one reads version ', CLI_CALL_VERSION, '.')
  known <- c('mieco_call', 'mieco_version', 'fn', 'inputs', 'args', 'keys', 'key_defaults')
  if (length(miss <- setdiff(names(doc), known))) stop_input('A call has no "', miss[[1L]], '". It has: ', paste(known, collapse = ', '), '.')
  if (!is.character(doc$fn) || length(doc$fn) != 1L) stop_input('The call names no function (`fn`).')
  for (k in c('inputs', 'args', 'keys'))
    if (!is.null(doc[[k]]) && !(is.list(doc[[k]]) && (!length(doc[[k]]) || !is.null(names(doc[[k]])))))
      stop_input('The call\'s `', k, '` must be an object, named by argument.')
  doc$fn <- cli_function(doc$fn)
  for (nm in names(doc$inputs)) {
    i <- doc$inputs[[nm]]
    if (!is.list(i) || is.null(i$file) == is.null(i$tables)) stop_input('The call\'s input "', nm, '" needs a `file`, or `tables`.', arg = nm)
    for (t in if (is.null(i$tables)) list(i) else i$tables)
      if (is.list(t) && !is.null(t$samples) && !(is.character(t$samples) && length(t$samples) == 1L && t$samples %in% CLI_SIDES))
        stop_input('The call\'s input "', nm, '" must have "rows" or "columns" as its `samples`.', arg = nm)
  }
  doc[intersect(c('fn', 'inputs', 'args', 'keys'), names(doc))]
}


# Reads one input: list(value, input), `input` completed with the file's
# MD5, the side of a text table that its samples were on, and, for a result
# file, the call that made it, from which the input is made again where the
# file is gone.
cli_input <- function (input, spec, arg) {

  if (!is.null(input$tables)) {
    got <- lapply(input$tables, cli_input, spec = spec, arg = arg)
    return (list(value = lapply(got, `[[`, 'value'), input = list(tables = lapply(got, `[[`, 'input')), file = list(tables = lapply(got, `[[`, 'file'))))
  }
  if (!is.character(input$file) || length(input$file) != 1L) stop_input('The call\'s input "', arg, '" names no file.', arg = arg)

  if (!file.exists(input$file) && !is.null(input$call)) {
    cli_say('note', simpleCondition(paste0(msg_arg(arg), ': there is no file "', input$file, '": making it again with ', input$call$fn, '().')))
    job <- cli_job(cli_call_check(input$call)$fn, list(), cli_call_check(input$call))
    return (list(value = cli_compute(cli_prepare(job)), input = input, file = list()))
  }

  # A moxi file may have a result, and the call that made it. (`file` is what its own
  # result file takes from this one: cli_study().)
  open <- cli_open(input$file, arg)
  file <- if (open$kind %in% c('moxi', 'biom')) list(kind = open$kind, file = input$file, path = input$file, part = input$part)
  if (open$kind == 'moxi' && open$zipped) {
    file$path <- tempfile(fileext = '.moxi')   # (Until R ends.)
    writeBin(open$bytes, file$path)
  }
  got  <- if (open$kind == 'moxi' && is.null(input$part) && !length(unlist(input[c('categorical', 'numeric', 'levels', 'missing')])))
    cli_result_read(input$file, arg, open)
  if (!is.null(got) && cli_takes(got$value, cli_wants(spec), got$alone)) file$taken <- TRUE
  else got <- list(value = cli_read(input, cli_wants(spec), arg, open))
  if (open$kind == 'biom') file$text <- cli_text(input$file, arg, open)
  input$samples <- attr(got$value, 'side', exact = TRUE)
  if (!is.null(input$samples)) attr(got$value, 'side') <- NULL
  sum   <- unname(tools::md5sum(input$file))
  if (!is.null(input$md5) && !identical(input$md5, sum))
    warning('The file "', input$file, '" is not the one that the call was made with: its MD5 differs.', call. = FALSE)
  input$md5  <- sum
  input$call <- got$call
  list(value = got$value, input = input, file = file %||% list())
}
