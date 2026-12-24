# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Running a command of the command-line program, once R/cli.r has made a job
# of its words: list(record, specs, out, plot, figure, writes, cpus).



# The job with its inputs read (`values`, to which the objects `given` are
# added) and its arguments checked. A problem is an input error, or, with
# `all`, among the job's `problems`.
cli_prepare <- function (job, given = list(), all = FALSE) {

  fn     <- job$record$fn
  entry  <- schema_entry(fn)
  specs  <- job$specs
  record <- job$record
  CLI$names  <- names(specs)
  CLI$prefix <- job$prefix %||% ''
  labels <- as.list(stats::setNames(paste0('--', CLI$prefix, names(specs)), names(specs)))
  named  <- c(names(record$inputs), names(record$args))

  # (A record can name arguments that the function hasn't.)
  for (nm in setdiff(named, names(specs)))
    stop_input(fn, '() has no argument "', nm, '".', arg = nm)
  for (nm in setdiff(names(specs), c(names(given), named)))
    if (isTRUE(specs[[nm]]$required) && isTRUE(specs[[nm]]$r_only)) stop_input(fn, '() needs --', nm, '.', arg = nm)

  read <- with_msg_labels(labels, lapply(stats::setNames(nm = names(record$inputs)), function (nm)
    cli_input(record$inputs[[nm]], specs[[nm]], nm)))
  record$inputs[] <- lapply(read, `[[`, 'input')

  # A BIOM table as text has its features in rows. It is turned, unless
  # --margin says where the samples are.
  turn <- function (x) {
    if (is.null(attr(x, 'biom', exact = TRUE))) return (x)
    attr(x, 'biom') <- NULL
    if (is.null(record$args$margin)) t(x) else x
  }
  values <- lapply(names(read), function (nm)
    if (is.null(record$inputs[[nm]]$tables)) turn(read[[nm]]$value) else lapply(read[[nm]]$value, turn))
  values <- c(given, stats::setNames(values, names(read)))

  data <- cli_samples(values, record$args$margin)
  if (!is.null(data)) cli_check_margin(values, record$args$margin, specs, data)

  # Values for R objects (columns for moran_i()'s `space`) are for the
  # function to check, and graphical parameters aren't in its schema.
  args <- record$args
  # So are named values where one would do (alpha_lm()'s `at`).
  own  <- vapply(names(args), function (nm) isTRUE(specs[[nm]]$r_only) || isTRUE(specs[[nm]]$graphic) ||
                 (is.list(args[[nm]]) && !is.null(names(args[[nm]])) && !specs[[nm]]$type %in% c('model', 'column_sets')), NA)
  for (nm in names(args)[own])
    if (isTRUE(specs[[nm]]$graphic)) args[[nm]] <- with_msg_labels(labels, schema_value(nm, specs[[nm]], args[[nm]], args, list()))

  # Values per sample from a file are checked as a column is, once in the
  # order of the samples.
  for (nm in names(values)) {
    v <- values[[nm]]
    if (!identical(specs[[nm]]$type, 'samples') || !is.atomic(v)) next
    if (!is.null(data)) v <- if (all(rownames(data) %in% names(v))) v[rownames(data)]
    if (!is.null(v)) { args[[nm]] <- v; own[[nm]] <- FALSE }
  }

  first <- if (length(entry$params)) values[[entry$params[[1L]]$name]]
  res   <- schema_resolve(
    fn, args[!own], data, kind = if (!is.null(entry$plot) && is_mieco(first)) first, full = FALSE,
    supplies = c(setdiff(names(values), names(args)[!own]), names(args)[own]), labels = labels )
  job$values <- values
  if (!res$ok) {
    if (!all) stop_input(res$problems[[1L]]$message, arg = res$problems[[1L]]$arg)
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


# The metadata of the samples that the input has, for the checks (every
# function ignores the rows of `data` for other samples), or NULL.
cli_samples <- function (values, margin) {
  data <- values$data %||% Find(function (x) inherits(x, 'moxi'), values)
  if (!is.null(data)) data <- tryCatch(sample_data(data), mieco_input_error = function (e) NULL)
  if (!is.data.frame(data) || !ncol(data)) return (NULL)
  for (x in values[names(values) != 'data']) {
    ids <- if (inherits(x, 'dist')) attr(x, 'Labels')
           else if (is.data.frame(x)) NULL
           else if (length(dim(x)) == 2L) dimnames(x)[[if (identical(as.integer(margin), 2L)) 2L else 1L]]
           else if (is.atomic(x)) names(x)
    if (length(ids) && all(ids %in% rownames(data))) return (data[ids, , drop = FALSE])
  }
  data
}

# Refuses a table of counts whose columns, not rows, are the samples.
cli_check_margin <- function (values, margin, specs, data) {
  if (!is.null(margin) || is.null(specs$margin)) return (invisible())
  for (nm in names(values)) {
    x <- values[[nm]]
    if (identical(specs[[nm]]$type, 'counts') && is.matrix(x) &&
        !any(rownames(x) %in% rownames(data)) && any(colnames(x) %in% rownames(data)))
      stop_input('--', nm, ': the samples of the metadata are in its columns: give --margin 2.', arg = 'margin')
  }
  invisible()
}


# What the function returns. What it prints becomes notes: only results go
# to the standard output. The call names its objects, so that nothing large
# is written out in it.
cli_compute <- function (job) {
  fn   <- job$record$fn
  env  <- list2env(job$values, parent = asNamespace('mieco'))
  args <- c(sapply(names(job$values), as.name, simplify = FALSE), job$record$args)
  if (!is.null(job$cpus) && 'cpus' %in% c(names(job$specs), names(formals(schema_fun(fn))))) args$cpus <- job$cpus
  call <- as.call(c(list(as.name(fn)), args))
  said <- utils::capture.output(out <- withVisible(eval(call, env))$value)
  for (s in said[nzchar(trimws(said))]) message(s)  # nocov: no function prints anything but its notes
  out
}


# Runs the job and writes what it asks for. Gives the exit status.
cli_run <- function (job) {

  if (job$figure && is.null(job$plot))
    stop_input(job$record$fn, '() draws a figure: say where with --plot, a .svg, .pdf or .png file.')
  for (path in job$writes) cli_can_write(path)

  job  <- cli_prepare(job)
  out  <- job$out
  x    <- NULL
  draw <- function (f) cli_figure(job$plot$file, job$plot$format, job$plot$width, job$plot$height, job$plot$dpi, f)

  if (job$figure) draw(function () x <<- cli_compute(job))
  else            x <- cli_compute(job)

  # (A table made from a moxi object has its samples in rows.)
  moxi <- any(vapply(job$values, inherits, NA, 'moxi'))
  side <- if (identical(as.integer(job$record$args$margin), 2L) && !moxi) 'feature' else 'sample'
  if (!is.null(out$out)) cli_write(out$out, function (add)
    add(if (inherits(x, 'phylo')) cli_newick(x) else cli_table_text(cli_table(x, side = side))))
  for (p in out$parts)      cli_write(p[[2L]], function (add) add(cli_table_text(cli_table(x, p[[1L]]))))
  if (!is.null(out$result)) tryCatch(cli_result_write(x, job$record, out$result), mieco_cli_unsupported = function (e) {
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
  has   <- stats::setNames(list(x), schema_entry(fn)$params[[1L]]$name)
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
      job$problems <- list(list(arg = e$arg, message = conditionMessage(e), type = 'invalid'))
      job
    } )
  ok  <- !length(job$problems)
  out <- c(list(ok = ok, problems = unname(as.list(job$problems))), if (ok) list(call = job$record))
  cli_print(json_text(out, indent = TRUE))
  if (ok) 0L else 2L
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
