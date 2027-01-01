# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Running a command of the command-line program, once R/cli.r has made a job
# of its words: list(record, specs, out, plot, figure, writes, cpus).



# The job with its inputs read (`values`, to which the objects `given` are
# added) and its arguments checked. A problem is an input error, or, with
# `all`, among the job's `problems`.
cli_prepare <- function (job, given = list(), all = FALSE) {

  fn     <- job$record$fn
  entry  <- mieco_schema(fn)
  specs  <- job$specs
  record <- job$record
  CLI$names  <- names(specs)
  CLI$prefix <- job$prefix %||% ''
  labels <- lapply(stats::setNames(nm = as.character(names(specs))), function (nm) paste0('--', CLI$prefix, nm))
  before <- CLI$labels
  on.exit(CLI$labels <- before)   # (An input that is made again is a job inside this one.)
  CLI$labels <- labels
  named  <- c(names(record$inputs), names(record$args))

  # (A record can name arguments that the function hasn't.)
  if ('margin' %in% named && any(vapply(specs, cli_sided, NA))) cli_no_margin('The call\'s `args`: ')
  # Nor can the settings that are for another function turn its table.
  for (nm in grep('_args$', names(record$args), value = TRUE))
    if ('margin' %in% names(record$args[[nm]])) cli_no_margin(paste0('--', nm, ': '))
  for (nm in setdiff(named, names(specs)))
    stop_input(fn, '() has no argument "', nm, '".', arg = nm)
  for (nm in setdiff(names(specs), c(names(given), named)))
    if (isTRUE(specs[[nm]]$required) && isTRUE(specs[[nm]]$r_only)) stop_input(fn, '() needs --', nm, '.', arg = nm)

  read <- lapply(stats::setNames(nm = names(record$inputs)), function (nm)
    cli_input(record$inputs[[nm]], specs[[nm]], nm))
  record$inputs[] <- lapply(read, `[[`, 'input')
  job$files <- lapply(read, `[[`, 'file')
  values <- c(given, lapply(read, `[[`, 'value'))

  # The columns that the keys of the study in a file stand for, as if they had been named.
  keyed <- native_keys(fn, c(values, record$args))
  for (nm in setdiff(names(keyed), c(names(values), names(record$args)))) {
    record$args[[nm]] <- as.vector(keyed[[nm]])
    record$keys         <- c(as.list(record$keys), stats::setNames(list(attr(keyed[[nm]], '.key')), nm))
    record$key_defaults <- TRUE
  }

  data <- cli_samples(values)
  cli_check_sides(values, record$inputs, specs, data)
  # (What the check is told of a study's keys, for the words of what is missing.)
  told <- data
  from <- study_keys(values$data %||% values$counts)
  if (!is.null(from)) {
    if (is.null(told)) told <- list(keys = from) else attr(told, '.keys') <- from
  }

  # Values for R objects (columns for moran_i()'s `space`) are for the
  # function to check, and graphical parameters aren't in its schema.
  args <- record$args
  # So are named values where one would do (alpha_lm()'s `at`).
  own  <- vapply(names(args), function (nm) isTRUE(specs[[nm]]$r_only) || isTRUE(specs[[nm]]$graphic) ||
                 (is.list(args[[nm]]) && !is.null(names(args[[nm]])) && !specs[[nm]]$type %in% c('model', 'column_sets')), NA)
  for (nm in names(args)[own])
    if (isTRUE(specs[[nm]]$graphic)) args[[nm]] <- cli_graphic(nm, specs[[nm]], args[[nm]], labels)

  for (nm in names(args)[own]) if (is.list(args[[nm]]) && specs[[nm]]$type == 'string' && cli_by_name(specs[[nm]]) && !all(vapply(args[[nm]], function (v) is.character(v) && length(v) == 1L, NA)))
    stop_input(labels[[nm]], ' takes one value for each name.', arg = nm)

  # Values per sample from a file are checked as a column is, once in the
  # order of the samples.
  for (nm in names(values)) {
    v <- values[[nm]]
    if (!identical(specs[[nm]]$type, 'samples') || !is.atomic(v)) next
    if (!is.null(data)) v <- if (all(rownames(data) %in% names(v))) v[rownames(data)]
    if (!is.null(v)) { args[[nm]] <- v; own[[nm]] <- FALSE }
  }

  first <- if (length(entry$params)) values[[entry$params[[1L]]$name]]
  # What a plot, or a model, takes for this kind of result.
  kind  <- if (cli_by_kind(entry) && is_mieco(first) && (is.null(entry$plot) || entry$plot %in% mieco_plots(first))) intersect(mieco_kind(first), names(entry$kinds))
  kind  <- if (length(kind)) kind[[1L]]
  if (!is.null(kind)) {
    for_it <- cli_specs(fn, kinds = mieco_kind(first))
    for (nm in names(args)) if (isTRUE(for_it[[nm]]$r_only)) own[[nm]] <- TRUE
  }
  res   <- schema_request(
    '.check', fn, args[!own], told, kind = if (cli_by_kind(entry) && is_mieco(first) && length(mieco_kind(first))) first,
    supplies = c(setdiff(names(values), names(args)[!own]), Filter(function (nm) !is.null(args[[nm]]), names(args)[own])), labels = labels )
  # (Files that a plot of this kind of result has no use for, which the schema isn't told of.)
  if (!is.null(kind)) {
    extra <- setdiff(names(record$inputs), names(for_it))
    res$problems <- Filter(function (p) !p$arg %in% extra, res$problems)
    res$problems <- c(lapply(extra, function (nm) list(arg = nm, message = sprintf('`%s()` has no argument --%s for a result of kind "%s".', fn, nm, kind), type = 'invalid', code = 'unknown_argument')), res$problems)
    res$ok <- res$ok && !length(extra)
  }
  job$values <- values
  if (!res$ok) {
    if (!all) stop_problems(res$problems)
    job$problems <- res$problems
    return (job)
  }
  # (A formula stays as it was written, not as R writes it.)
  text <- function (nm) identical(specs[[nm]]$type, 'model') && is.character(args[[nm]]) && any(grepl('~', args[[nm]], fixed = TRUE))
  for (nm in Filter(function (nm) !text(nm), names(res$args))) args[nm] <- res$args[nm]
  record$args <- args[setdiff(names(args), names(values))]
  job$record  <- record
  job
}


# A graphical parameter, checked against its description, as mieco_check() checks an
# argument.
cli_graphic <- function (nm, spec, value, labels) {
  res <- schema_call('.check_value', arg = nm, spec = spec, value = value, labels = labels)
  if (length(res$problems)) stop_problems(res$problems)
  if (res$.same) value else res$value
}


# The metadata of the samples that the input has, for the checks (every
# function ignores the rows of `data` for other samples), or NULL.
cli_samples <- function (values) {
  data <- values$data %||% Find(function (x) inherits(x, 'moxi'), values)
  if (!is.null(data)) data <- tryCatch(sample_data(data), mieco_input_error = function (e) NULL)
  if (!is.data.frame(data) || !ncol(data)) return (NULL)
  for (x in values[names(values) != 'data']) {
    ids <- if (inherits(x, 'moxi')) cli_names(x)[[1L]]
           else if (inherits(x, 'dist')) attr(x, 'Labels')
           else if (is.data.frame(x)) NULL
           else if (length(dim(x)) == 2L) rownames(x)
           else if (is.atomic(x)) names(x)
    if (length(ids) && all(ids %in% rownames(data))) return (data[ids, , drop = FALSE])
  }
  data
}

# The names of the samples and of the features of a table of counts, a matrix with
# its samples in rows or a moxi object.
cli_names <- function (x) {
  if (!inherits(x, 'moxi')) return (list(rownames(x), colnames(x)))
  ids <- moxi_ids(x, x$matrices[[moxi_matrix_name(x)]])
  if (moxi_part(x, 'margin') == 1L) ids else rev(ids)
}


# Refuses a table of counts whose samples are not on the side that was said,
# by --samples or by default, but on the other. The samples are known from
# the metadata `data`, else from the other inputs that name them, and the
# features from a tree. (`inputs` are the record's: those with a `samples`
# are tables of text, whose samples are in the rows of `values` by now.)
cli_check_sides <- function (values, inputs, specs, data) {

  tables <- list()
  for (nm in names(inputs)) {
    several <- !is.null(inputs[[nm]]$tables)
    files   <- if (several) inputs[[nm]]$tables else inputs[nm]
    for (k in names(files)) if (!is.null(files[[k]]$samples))
      tables[[length(tables) + 1L]] <- list(
        flag = paste0('--', nm, if (several) paste0(' ', k)), side = files[[k]]$samples,
        x    = if (several) values[[nm]][[k]] else values[[nm]] )
  }
  if (!length(tables)) return (invisible())

  known <- rownames(data)
  if (is.null(known)) known <- unlist(lapply(names(values), function (nm)
    if ((specs[[nm]]$type %||% '') %in% c('samples', 'alpha', 'ordination')) rownames(values[[nm]]) %||% names(values[[nm]])))
  tips <- unlist(lapply(values, function (v) if (inherits(v, 'phylo')) v$tip.label))

  state <- vapply(tables, function (t) {
    r <- cli_names(t$x)[[1L]]
    k <- cli_names(t$x)[[2L]]
    if (any(r %in% known)) 'right' else if (any(k %in% known)) 'samples'
    else if (any(r %in% tips) && !any(k %in% tips)) 'tips' else ''
  }, '')
  bad <- which(state %in% c('samples', 'tips'))
  if (!length(bad)) return (invisible())

  one   <- tables[[bad[[1L]]]]
  other <- setdiff(CLI_SIDES, one$side)
  stop_input(
    one$flag, ': ', if (state[[bad[[1L]]]] == 'tips') paste0('the tips of the tree are in the ', one$side, ' of the table, where its samples should be')
    else paste0('the samples', if (!is.null(data)) ' of the metadata', ' are in the ', other, ' of the table, not in its ', one$side),
    if (any(state == 'right' & vapply(tables, `[[`, '', 'side') == one$side))
      paste0(', as those of ', tables[[which(state == 'right')[[1L]]]]$flag, ' are. --samples holds for every table: turn one of them.')
    else paste0(': give --samples ', other, '.'), arg = 'samples' )
}


# What a lister gives with `--val func` or `list`, and match_metric() and the like: mieco's
# functions by their names, as text can hold them (and as the core, and the program in C,
# have them).
cli_function_names <- function (x) {
  if (is.function(x)) return (Find(function (nm) identical(get(nm, envir = ENV), x), schema_functions()))
  if (is.list(x) && !is.data.frame(x)) x[] <- lapply(x, cli_function_names)
  x
}


# What the function returns. What it prints becomes notes: only results go
# to the standard output. The call names its objects, so that nothing large
# is written out in it.
cli_compute <- function (job) {
  fn   <- job$record$fn
  if (fn == 'predict') return (cli_predict(job)$value)
  # (A result file with a table that isn't of numbers alone, where counts are wanted.)
  for (nm in names(job$values)) if (identical(job$specs[[nm]]$type, 'counts') && is.data.frame(job$values[[nm]]) && !all(vapply(job$values[[nm]], is.numeric, NA)))
    stop_input('`', nm, '` must be a valid numeric matrix, with at least one sample and one feature.', arg = nm)
  env  <- list2env(job$values, parent = asNamespace('mieco'))
  own  <- job$record$args
  for (nm in names(job$record$keys)) attr(own[[nm]], '.key') <- job$record$keys[[nm]]
  # (The record has a formula as it was written; the function takes a formula.)
  for (nm in names(own)) if (cli_is_formula(job$specs[[nm]], own[[nm]])) own[[nm]] <- stats::as.formula(own[[nm]], env = baseenv())
  # (Colours by name are a vector.)
  for (nm in names(own)) if (is.list(own[[nm]]) && job$specs[[nm]]$type == 'string' && cli_by_name(job$specs[[nm]])) own[[nm]] <- unlist(own[[nm]])
  args <- c(sapply(names(job$values), as.name, simplify = FALSE), own)
  if (!is.null(job$cpus) && 'cpus' %in% c(names(job$specs), names(formals(get(fn, envir = asNamespace('mieco'), mode = 'function'))))) args$cpus <- job$cpus
  call <- as.call(c(list(as.name(fn)), args))
  said <- utils::capture.output(out <- withVisible(eval(call, env))$value)
  if (grepl('^(list|match)_', fn)) out <- cli_function_names(out)
  for (s in said[nzchar(trimws(said))]) message(s)  # nocov: no function prints anything but its notes
  out
}


# `mieco predict`: list(value = what predict() gives, table = ), of the core's (`.predict_new`,
# src/core/call_predict.c), which finds the new samples' covariates by name.
cli_predict <- function (job) {
  args <- c(job$values, job$record$args)
  if (!is.null(job$cpus)) args$cpus <- job$cpus
  if (is.null(args$data) && is.null(args$given) && !is.null(attr(args$model, 'given_model')) && inherits(args$counts, 'moxi'))
    args$data <- tryCatch(sample_data(args$counts), mieco_input_error = function (e) NULL)
  native_run('.predict_new', args, list())
}


# Whether a value for an argument of another type (`given`: columns) is a formula as text.
cli_is_formula <- function (spec, value)
  'formula' %in% spec$forms && !identical(spec$type, 'model') && is.character(value) && length(value) == 1L && !is.na(value) && startsWith(value, '~')


# Runs the job and writes what it asks for. Gives the exit status.
cli_run <- function (job) {

  if (job$figure && is.null(job$plot))
    stop_input(job$record$fn, '() draws a figure: say where with --plot, a .svg, .pdf or .png file.')
  for (path in job$writes) cli_can_write(path)

  job  <- cli_prepare(job)
  out  <- job$out
  x    <- NULL
  draw <- function (f) cli_figure(job$plot$file, job$plot$format, job$plot$width, job$plot$height, job$plot$dpi, f)

  tab   <- NULL
  began <- seconds()
  if (job$record$fn == 'predict') { p <- cli_predict(job); x <- p$value; tab <- p$table }
  else if (job$figure) draw(function () x <<- cli_compute(job))
  else                 x <- cli_compute(job)
  lasted <- seconds() - began

  # A table is written back with its samples where the input had them.
  had  <- unlist(lapply(job$record$inputs, function (i) i$samples %||% unlist(lapply(i$tables, `[[`, 'samples'))))
  side <- job$samples %||% c(had, 'columns')[[1L]]
  if (!is.null(out$out)) cli_write(out$out, function (add)
    add(if (inherits(x, 'phylo')) cli_newick(x) else cli_table_text(tab %||% cli_table(x, side = side))))
  for (p in out$parts)      cli_write(p[[2L]], function (add) add(cli_table_text(cli_table(x, p[[1L]]))))
  if (!is.null(out$result)) tryCatch(cli_result_write(x, job$record, out$result, cli_study(job), lasted), mieco_cli_unsupported = function (e) {
    # (ord_surface(keep_gam = TRUE) keeps mgcv's model, which holds functions.)
    keep <- grep('^keep_', names(job$specs), value = TRUE)
    if (length(keep)) e$message <- paste0(e$message, ' Leave it out with --', keep[[1L]], ' false.')
    stop(e)
  })
  if (!is.null(out$call))   cli_write(out$call, function (add) add(json_text(job$record, indent = TRUE), '\n'))
  if (!is.null(job$plot) && !job$figure) {
    fig <- cli_plot_job(job, x)
    draw(function () cli_compute(fig))
  }
  0L
}


# The study that the call was given, for its result file (plans/core_moxi.md, 4): the
# first moxi file or BIOM table, whole, unless the counts are a table of text; and the
# tables that were.
cli_study <- function (job) {

  files  <- given <- job$files
  # (Of a model's predictions, that of the new samples.)
  if (job$record$fn == 'predict') files <- files[names(files) != 'model']
  values <- job$values[names(files)]
  specs  <- job$specs[names(files)]
  whole  <- vapply(files, function (f) !is.null(f$kind), NA)
  counts <- names(files)[vapply(names(files), function (nm)
    !whole[[nm]] && cli_sided(specs[[nm]]) && is.numeric(values[[nm]]) && length(dim(values[[nm]])) == 2L && !'ord' %in% mieco_kind(values[[nm]]), NA)]
  base   <- if (!length(counts)) names(files)[whole]
  out    <- list()
  if (length(counts)) out$counts <- values[[counts[[1L]]]]
  if (length(base)) {
    f   <- files[[base[[1L]]]]
    out <- switch(f$kind, moxi = list(file = f$file, path = f$path), biom = list(file = f$file, text = f$text))
    out <- c(out, list(matrix = f$part, taken = f$taken))
  }
  for (nm in setdiff(names(files), utils::head(base, 1L))) {
    v <- values[[nm]]
    if (identical(specs[[nm]]$type, 'metadata')) out$data <- sample_data(v)
    else if (identical(specs[[nm]]$type, 'tree')) out$tree <- if (inherits(v, 'moxi')) moxi_part(v, 'tree') else v
    else if (inherits(v, 'dist') && !whole[[nm]] && is.null(out$dm)) out$dm <- v
  }
  if (!is.data.frame(out$data)) out$data <- NULL
  out$others <- cli_others(given[setdiff(names(given), utils::head(base, 1L))])
  out
}


# The moxi files among those of a call's inputs, named by argument, for the core's `.convert`
# and `.write_result`.
cli_others <- function (files) {
  paths <- lapply(files, function (f) {
    several <- is.null(f$kind) && !is.null(f$tables)
    unlist(lapply(if (several) f$tables else list(f), function (f) if (identical(f$kind, 'moxi')) enc2utf8(normalizePath(f$path))), use.names = FALSE)
  })
  stats::setNames(as.character(unlist(paths, use.names = FALSE)), rep(names(paths), lengths(paths)))
}


# The job of drawing the result `x`, as --plot and its flags ask. Columns
# that they name are of the metadata of the call itself, unless --plot.data
# gives others.
cli_plot_job <- function (job, x) {
  plots <- mieco_plots(x)
  if (!length(plots)) stop_input('--plot: this result has no plot.')
  type  <- job$plot$type %||% plots[[1L]]
  if (!type %in% plots) stop_input('--plot.type: this result has the plots ', paste(plots, collapse = ', '), ', not "', type, '".')
  fn    <- paste0('plot_', type)
  specs <- cli_specs(fn, kinds = mieco_kind(x))
  CLI$prefix <- 'plot.'
  given <- cli_values_of(fn, job$plot$words, specs)
  has   <- stats::setNames(list(x), mieco_schema(fn)$params[[1L]]$name)
  names_columns <- any(vapply(specs[names(given$args)], function (s) s$type %in% c('samples', 'columns'), NA))
  if (names_columns && 'data' %in% names(specs) && is.null(given$inputs$data))
    has$data <- job$values$data %||% Find(function (v) inherits(v, 'moxi'), job$values)
  cli_prepare(list(record = c(list(fn = fn), given), specs = specs, cpus = job$cpus, prefix = 'plot.'), has)
}


# `mieco check`: whether the call is valid, with every problem, as JSON.
cli_check <- function (job) {
  job <- tryCatch(
    cli_prepare(job, all = TRUE),
    mieco_input_error = function (e) {
      job$problems <- list(c(list(arg = e$arg, message = conditionMessage(e), type = 'invalid', code = e$code %||% 'input'), unclass(e)[c('samples', 'columns')]))
      job
    } )
  ok  <- !length(job$problems)
  job$problems <- lapply(job$problems, function (p) { own <- cli_fields(p); c(list(arg = p$arg, message = p$message, type = p$type), own[names(own) != 'arg']) })
  out <- c(list(ok = ok, problems = unname(as.list(job$problems))), if (ok) list(call = job$record))
  cli_print(json_text(out, indent = TRUE))
  if (ok) 0L else 2L
}


# `mieco convert`: a study in one form, as a file in another (biom_convert(),
# R/biom.r). Its arguments are as these functions have them.
cli_convert_specs <- function () list(
  counts = schema_spec('faith', 'counts'), data = schema_spec('alpha_wilcoxon', 'data'), tree = schema_spec('faith', 'tree') )

cli_convert <- function (words) {

  began  <- seconds()
  flags <- cli_flags(words)
  is_to  <- vapply(flags, `[[`, '', 'name') == 'to'
  is_key <- vapply(flags, `[[`, '', 'name') == 'keys'
  if (any(vapply(flags, `[[`, '', 'name') == 'help')) {
    cli_print(CLI_USAGE_CONVERT)
    return (0L)
  }
  to <- NULL
  for (f in flags[is_to]) {
    if (!is.null(to))           stop_input('--to is given twice.')
    if (length(f$values) != 1L) stop_input('--to takes 1 value, not ', length(f$values), '.')
    to <- f$values
    if (!to %in% c('moxi', 'biom', 'table')) stop_input('--to must be "moxi", "biom" or "table", not "', to, '".')
  }

  if (sum(is_key) > 1L) stop_input('--keys is given twice.')
  keys <- if (any(is_key)) unlist(cli_named('keys', flags[[which(is_key)]]$values, once = TRUE))
  job  <- cli_job('convert', flags[!is_to & !is_key])
  out <- job$out$out
  if (!is.null(job$out$result) || !is.null(job$out$call) || length(job$out$parts)) stop_input('`mieco convert` writes one file, --out.')
  if (is.null(job$record$inputs$counts)) stop_input('`mieco convert` needs --counts.', arg = 'counts')
  if (is.null(to)) {
    name <- sub('[.]gz$', '', out)
    to <- if (grepl('.[.]moxi$', name)) 'moxi' else if (grepl('.[.](biom|json)$', name)) 'biom' else if (grepl('.[.](tsv|txt)$', name)) 'table'
    if (is.null(to)) stop_input('Say what to write, with --to moxi, --to biom or --to table: the name of --out doesn\'t.')
  }
  if (to == 'moxi' && out == '-') stop_input('--out must be a file: a moxi file can\'t go to the standard output.')
  if (!is.null(keys) && to != 'moxi') stop_input('--keys is for a moxi file: a BIOM table has none.')
  cli_can_write(out)

  specs <- job$specs
  CLI$names <- names(specs)
  given  <- job$record$inputs
  read   <- lapply(stats::setNames(nm = names(given)), function (nm) cli_input(given[[nm]], specs[[nm]], nm))
  values <- lapply(read, `[[`, 'value')
  cli_check_sides(values, lapply(read, `[[`, 'input'), specs, cli_samples(values))

  # The counts from the file itself, when it holds more than them. (Of a result that isn't a
  # table of counts, the core may want the values.)
  files <- lapply(read, `[[`, 'file')
  f     <- files$counts
  from  <- switch(f$kind %||% 'text',
    moxi = c(list(file = f$file, matrix = f$part, path = f$path), if (isTRUE(f$taken)) list(taken = TRUE, counts = values$counts)),
    biom = list(file = f$file, matrix = f$part, text = f$text),
    list(counts = values$counts) )
  from$data <- if (!is.null(values$data)) sample_data(values$data)
  from$tree <- if (!is.null(values$tree)) moxi_tree(values$tree)
  from <- c(from, list(arg = 'counts', label = '--counts', keys = keys, others = cli_others(files[names(files) != 'counts'])))
  if (to == 'moxi') {
    cli_put_moxi(out, function (file) biom_convert(from, 'moxi', file, began))
  }
  else {
    text <- biom_convert(from, c(biom = 'json', table = 'table')[[to]])
    cli_write(out, function (add) add(text))
  }
  0L
}


# `mieco schema`: the entry of one function, or an object of several.
cli_schema <- function (words) {
  if (any(startsWith(words, '-'))) stop_input('`mieco schema` takes the names of functions, and no flags.')
  fns <- vapply(words, cli_function, '', USE.NAMES = FALSE)
  if (!length(fns)) fns <- schema_functions()
  out <- lapply(stats::setNames(nm = fns), mieco_schema)
  cli_print(json_text(if (length(out) == 1L) out[[1L]] else out, indent = TRUE))
  0L
}
