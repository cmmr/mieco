# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# The help of the command-line program (R/cli.r), from the schema.



CLI_USAGE <- c(
  'mieco: microbial ecology, from a count table to figures and p-values.',
  '',
  'Usage:',
  '  mieco <function> [--argument value ...]   Run a function.',
  '  mieco <function> --help                   Its arguments.',
  '  mieco run <call.json> [--argument ...]    Run a recorded call again.',
  '  mieco check <function> [--argument ...]   Check a call without running it.',
  '  mieco schema [<function> ...]             Describe functions, as JSON.',
  '  mieco predict --model <file> --counts <file> [--argument ...]',
  '                                            What a fitted model, a result file, says',
  '                                            of new samples.',
  '  mieco convert --counts <file> --out <file>',
  '                                            A moxi file, BIOM table or table of',
  '                                            text, as another of these.',
  '  mieco --version' )

CLI_USAGE_FLAGS <- c(
  'What to write (without any of these, the table, to the standard output):',
  '  --out <file>            The result\'s table, as tab-separated text.',
  '  --part <name> <file>    Another of its tables. Can be repeated.',
  '  --result <file>         The whole result, with the study that it was made from,',
  '                          as a moxi file, for another command, R or Python.',
  '  --plot <file>           A figure: .svg, .pdf or .png. With --plot.type,',
  '                          --plot.width, --plot.height (inches), --plot.dpi,',
  '                          --plot.format, and --plot.<argument> for the',
  '                          plot\'s own arguments.',
  '  --call <file>           The call, as JSON, for `mieco run`.',
  '',
  'For any function:',
  '  --cpus <n>              The number of threads.',
  '  --null <argument ...>   Give these arguments as NULL.',
  '  --key-defaults          Take the subjects, the times, the batches and the negative',
  '                          controls of the samples from the columns that a moxi file',
  '                          names for them (`mieco convert --keys`), where they aren\'t',
  '                          given; a note says which. `--key-defaults false`: don\'t, the',
  '                          default. Also: the environment variable MIECO_KEY_DEFAULTS=1.',
  '  --messages json         Errors and warnings as JSON, one per line.',
  '  --data.categorical <column ...>, --data.numeric <column ...>,',
  '  --data.levels <column> <level ...>, --data.missing <text ...>',
  '                          How to read the columns of metadata.',
  '  --tree.underscores      Keep the "_" of unquoted names in a tree.' )

CLI_USAGE_SAMPLES <- c(
  '  --samples rows|columns  Where the samples are in a count table written as',
  '                          text. Default: columns, with the features in rows.',
  '                          A table written back has them on the same side.',
  '                          BIOM tables, moxi files and result files say it',
  '                          themselves.' )

CLI_USAGE_CONVERT <- c(
  'mieco convert: a study as a moxi file or a BIOM table',
  '',
  'Usage: mieco convert --counts <file> --out <file> [--to moxi|biom|table]',
  '',
  'What to read:',
  '  --counts <file>  (required)',
  '      A count table: a moxi file (file::matrix names one of its matrices), a',
  '      BIOM table, JSON or text, or another table of tab-separated text. What a',
  '      moxi file or a BIOM table says of the samples and the features, their',
  '      taxonomy among it, goes with the counts.',
  '  --data <file>',
  '      Sample metadata, in place of what the file of the counts has: all columns',
  '      of its samples.',
  '  --tree <file>',
  '      A tree of the features, in Newick format, in place of the one that the file',
  '      of the counts has. Only moxi files hold one.',
  '  --keys subject=<column> time=<column> batch=<column>',
  '      The columns of the metadata that say whom each sample is of, when it was',
  '      taken, and in which batch it was processed. With --key-defaults, a function',
  '      that needs them takes them from the file when they aren\'t given. Only moxi',
  '      files have them.',
  '',
  'What to write:',
  '  --out <file>  (required)',
  '  --to moxi|biom|table',
  '      A moxi file, a BIOM table in JSON (BIOM 1.0), or one as text, which',
  '      holds the counts and the taxonomy alone. By default the name says it:',
  '      .moxi; .biom or .json; .tsv or .txt. HDF5 (BIOM 2) is not written.',
  '',
  'What is kept:',
  '  A moxi file made from a moxi file keeps all that it holds: every matrix, the',
  '  tables of subjects and of anything else with their columns, the trees, the',
  '  classifications, all attributes, and the history, to which a step is added.',
  '  --data, --tree and --keys replace what they name, and nothing else. What the',
  '  file says of a column, such as its unit, holds for a new one of the same name.',
  '  A matrix named with file::matrix becomes the one that the new file uses by',
  '  default. `derived_from` has the hashes of the moxi files that were read, and',
  '  attributes whose names begin with file_ are the new file\'s own.',
  '  What can\'t be kept is said in a note: in a BIOM table, all but the counts of',
  '  one matrix and the metadata of its samples and features.',
  '',
  'Also --samples, --data.categorical, --data.numeric, --data.levels,',
  '--data.missing and --tree.underscores, as for any function (`mieco --help`).',
  'The step that is added to the history of a moxi file says when it was made, how',
  'long it took, and with what: the system and the versions of mieco and of the',
  'program. So two runs of one command give files of the same content, but not the',
  'same bytes. With the environment variable SOURCE_DATE_EPOCH, seconds since 1970,',
  'they do: the time in the file is that, and how long it took is left out.' )

cli_wrap <- function (x, indent) strwrap(x, 79L, indent = indent, exdent = indent)


# `mieco --help`: the commands, the program's own flags, and the functions
# by task (R/topics.r).
cli_help <- function () {
  rows <- TOPICS[nzchar(TOPICS$task) & !TOPICS$name %in% names(CLI_REASONS), , drop = FALSE]
  fns  <- unlist(lapply(intersect(TOPIC_TASKS$task, rows$task), function (task)
    c('', paste0(task, ':'), cli_wrap(paste(rows$name[rows$task == task], collapse = ' '), 2L)) ))
  c(CLI_USAGE, '', CLI_USAGE_FLAGS, '', 'For functions that take a count table:', CLI_USAGE_SAMPLES, fns)
}


# What stands for an argument's value in its help, by type.
CLI_PLACES <- c(
  counts = 'table', metadata = 'table', dist = 'distances', tree = 'tree', result = 'result', ordination = 'result',
  alpha = 'table', table = 'table', object = 'file', samples = 'column', columns = 'column', features = 'feature',
  levels = 'level', rank = 'rank', model = 'formula', formula = 'formula', logical = 'true|false', integer = 'integer',
  number = 'number', string = 'text', choice = 'choice', list = 'name=value ...', column_sets = 'name=column ...' )

# The types of which an argument can take several values.
CLI_SEVERAL <- c('string', 'integer', 'number', 'choice', 'columns', 'features', 'levels')


# `mieco <fn> --help`. The words of `flags` choose a wrapper's method, whose
# arguments are then listed too.
cli_help_function <- function (fn, flags) {

  words <- cli_words(flags)
  sel   <- cli_selector(fn)
  specs <- cli_specs(fn, if (!is.null(sel)) words[[sel]] %||% '')
  form  <- vapply(names(specs), function (nm) cli_file_form(c(specs[[nm]], list(name = nm))), '')
  sided <- vapply(specs, cli_sided, NA)
  specs <- specs[order(!form %in% c('path', 'tables'))]
  entry <- mieco_schema(fn)

  one <- function (nm, s = specs[[nm]]) {
    what <- CLI_PLACES[[s$type]]
    if (form[[nm]] == 'tables') what <- 'name=table ...'
    else if (s$type %in% CLI_SEVERAL && !identical(as.integer(s$max_n), 1L)) what <- paste(what, '...')
    ids  <- if (is.null(s$from)) s$choices else vapply(s$choices, function (k) paste0('', k$id), '')
    lim  <- c(if (!is.null(s[['min']])) paste(if (isTRUE(s$exclusive_min)) 'More than' else 'At least', s[['min']]),
              if (!is.null(s[['max']])) paste(if (isTRUE(s$exclusive_max)) 'less than' else 'at most', s[['max']]))
    dflt <- s[['default']]
    note <- c(
      if (length(ids))    paste0('One of: ', paste(ids[!is.na(ids)], collapse = ', '), '.'),
      if (length(lim))    paste0(sub('^at', 'At', sub('^less', 'Less', paste(lim, collapse = ', '))), '.'),
      if (length(dflt) && !anyNA(dflt)) paste0('Default: ', paste(if (is.logical(dflt)) tolower(dflt) else dflt, collapse = ' '), '.'),
      if (isTRUE(s$vary)) 'Several values, or true, to vary it: NA among them is the base run\'s.',
      if (cli_by_name(s)) paste0('Or by name: name=', CLI_PLACES[[s$type]], ' ...'),
      if (s$type != 'features' && 'features' %in% s$forms) 'Or features: <feature ...>.',
      if (form[[nm]] == 'at' && !s$type %in% CLI_FILES) 'Or a file: @file.',
      if (sided[[nm]])    'As a table of text: samples in columns, unless --samples is rows.' )
    # (`margin` is for matrices in R.)
    desc <- if (sided[[nm]]) gsub('[,;]? [(]?see `margin`[)]?', '', s$desc) else s$desc
    c(paste0('  --', nm, ' <', what, '>', if (isTRUE(s$required)) '  (required)'),
      cli_wrap(desc, 6L), if (length(note)) cli_wrap(paste(note, collapse = ' '), 6L))
  }

  title <- Find(function (x) identical(attr(x, 'Rd_tag'), '\\title'), rd_page(if (fn == 'predict') 'predict.mieco' else fn))
  title <- if (!is.null(title)) paste0(': ', trimws(gsub('\\s+', ' ', rd_text(title))))
  need  <- names(specs)[vapply(specs, function (s) isTRUE(s$required), NA)]
  parts <- c(entry$returns$parts, if ('dist' %in% entry$returns$kind) 'matrix')
  c(cli_wrap(paste0('mieco ', fn, title), 0L), '',
    cli_wrap(paste0('Usage: mieco ', fn, ' ', paste0(sprintf('--%s ... ', need), collapse = ''), '[--argument value ...]',
                    if (cli_draws(fn)) ' --plot <file>'), 0L), '',
    if (length(specs)) 'Arguments:', unlist(lapply(if (fn == 'predict') need else names(specs), one)),
    if (fn == 'predict') cli_help_models(entry, one),
    if (!is.null(sel) && is.null(words[[sel]])) c('', cli_wrap(paste0(
      'Each choice of --', sel, ' has arguments of its own: `mieco ', fn, ' --', sel, ' <choice> --help` lists them too.'), 2L)),
    if (length(parts) || length(entry$returns$plots)) '',
    if (length(parts)) cli_wrap(paste0('Tables (--part): ', paste(parts, collapse = ', '), '.'), 0L),
    if (length(entry$returns$plots)) cli_wrap(paste0('Plots (--plot.type): ', paste(entry$returns$plots, collapse = ', '), '.'), 0L),
    '', CLI_USAGE_FLAGS, if (any(sided)) c('', 'For its tables of counts:', CLI_USAGE_SAMPLES) )
}


# What `mieco predict` takes beside the model and the table, by the function that made the
# model: those that take the same are together.
cli_help_models <- function (entry, one) {
  takes <- lapply(entry$kinds, function (k) Filter(function (a) a$name != 'margin', k$args))
  first <- match(takes, takes)
  unlist(lapply(unique(first), function (i) c(
    '', cli_wrap(paste0('For a model of ', sub(', ([^,]*)$', ' or \\1', paste0(names(takes)[first == i], '()', collapse = ', ')), ':'), 0L),
    unlist(lapply(takes[[i]], function (a) one(a$name, a))) )))
}
