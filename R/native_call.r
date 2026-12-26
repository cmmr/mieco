# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# mieco's functions as its C core runs them, by name (plans/core_call.md):
# what every binding of the core calls. Not exported.
#
#   native_fn()         the whole body of an R function that is a call of its
#                       native one: alpha_lm(), backward_select().
#   native_predict()    that of a method of predict().
#   native_call()       runs one by name; its result is the R function's. For
#                       the functions that still have an R body: tests/full/
#                       {build,validation}/test-native_*.r hold the two to
#                       each other.
#   native_functions()  those the core has.
#   native_version()    the core's version.
#
# A valid argument that asks for what the core lacks is an error of class
# mieco_not_native, with its `arg` (stop_not_native()).


# The exported function `fn`, whose body this call is, run by the core with the
# arguments that its caller gave.
native_fn <- function (fn) {
  env   <- parent.frame()
  from  <- sys.call(-1L)
  has   <- names(formals(sys.function(-1L)))
  given <- has[vapply(has, function (nm) nm != '...' && !eval(call('missing', as.name(nm)), env), NA)]
  args  <- lapply(stats::setNames(nm = given), get, envir = env, inherits = FALSE)
  exprs <- lapply(args, function (a) NULL)
  for (nm in intersect(given, 'x')) exprs[nm] <- list(eval(call('substitute', as.name(nm)), env))
  if ('...' %in% has) {
    args  <- c(args, eval(quote(list(...)), env))
    exprs <- c(exprs, as.list(eval(quote(substitute(list(...))), env))[-1L])
  }
  native_run(fn, args, exprs, from, times = TRUE)
}


# The whole body of a method of predict(): the core's `.predict`, with what the
# method's caller gave it. (What is in `...` no method reads.)
native_predict <- function () {
  env   <- parent.frame()
  has   <- setdiff(names(formals(sys.function(-1L))), '...')
  given <- has[vapply(has, function (nm) !eval(call('missing', as.name(nm)), env), NA)]
  native_run('.predict', lapply(stats::setNames(nm = given), get, envir = env, inherits = FALSE), list(), from = sys.call(-1L))
}


# native_call('shannon', counts = m): the arguments by name, as the R
# function takes them; those not given keep their defaults.
native_call <- function (fn, ...) native_run(fn, list(...), as.list(substitute(list(...)))[-1L])


# Function `fn` with the list of arguments `args`; `exprs`, how each was written
# (of `x` and those in place of `...`: what they are called by). `from`: the
# user's call, for an error in base R's words (native_stop()). `times`: whether
# values that only R can put in order are given with it (native_order()).
native_run <- function (fn, args, exprs, from = NULL, times = FALSE) {
  args   <- native_label(args, exprs[['x']])
  args   <- native_dots(fn, args, exprs)
  args   <- native_data(fn, args)
  if (times) args <- native_order(args)
  formula_env <- if (inherits(args[['formula']], 'formula')) environment(args[['formula']])
  left   <- native_left(fn, args)
  if (!is.null(left)) args[left$arg] <- list(left$value)
  formula_env <- if (fn == 'forward_select') parent.frame(2L)   # (What it selects is a formula of the caller's.)
                 else if (inherits(args[['formula']], 'formula')) environment(args[['formula']])
  args   <- native_distances(fn, args)
  method <- native_method(fn, args[['metric']])
  takes  <- if (method %in% native_functions()) native_call('.args', name = method)$name
  has    <- function (arg) arg %in% takes && !is.null(args[[arg]])

  # What the core refuses before it looks at any of these: a metric of no such
  # name, and distances among the features given twice. (A result with several
  # levels comes first of all.)
  if (is.null(takes) && method != fn || has('tree') && has('taxa_dm') && fn != 'assembly_processes') {
    if (!is_mieco(args$counts, 'split')) args <- args[names(args) != 'counts']
  }
  else {
    if (has('tree') && inherits(args$tree, 'moxi')) args$tree <- native_record(moxi_tree(args$tree), args$tree)
    if (has('taxa_dm'))            args['taxa_dm'] <- list(native_dm(args$taxa_dm))
    if ('counts' %in% names(args)) {
      given <- args$counts
      args['counts'] <- list(native_counts(given, 'tree' %in% takes, args[['tree']]))
      # (Of a data frame that is no table, these say which column.)
      if (is.data.frame(given) && native_assoc(fn, args[['method']]) %in% c('assoc_spearman', 'assoc_pearson')) args['counts'] <- list(native_table(given))
      # What only these read of an object: its taxonomy, and that it is a data frame.
      if (fn %in% c('count_rollup', 'lefse', 'da_test') && !is.null(args$counts) && inherits(given, OBJECTS))
        attr(args$counts, '.taxonomy') <- native_taxonomy(given)
      if (fn == 'filter_features' && is.data.frame(given) && !is.null(args$counts)) attr(args$counts, '.frame') <- given
    }
  }
  # (Several tables. What is wrong with one is the core's to say, of that one.)
  if (fn %in% c('diablo', 'diablo_tune', 'rpca_joint', '.predict') && is.list(args$counts) && !is.object(args$counts))
    args$counts[] <- lapply(args$counts, function (x) tryCatch(native_counts(if (is.data.frame(x)) as.matrix(x) else x), error = function (e) NULL) %||% x)
  if (fn == 'prune_tree' && !is.null(args[['tips']]) && !is.atomic(args$tips)) args['tips'] <- list(native_counts(args$tips) %||% args$tips)
  if (fn == 'neutral_model' && !is.null(args[['pool']])) args['pool'] <- list(native_pool(args$pool))
  if (fn == 'read_tree') args['newick'] <- list(native_newick(args[['newick']]))
  if (fn %in% c('ancombc2', 'da_test') && !is.null(b <- args[['bias_counts']])) {
    args$bias_counts <- native_counts(b) %||% b
    if (is.null(dim(b)) && !is.null(dim(args$bias_counts))) attr(args$bias_counts, '.object') <- TRUE   # (What `split` looks at.)
  }
  if (isS4(args[['basis']])) args$basis <- tryCatch(as.matrix(args$basis), error = function (e) args$basis)
  if (fn == 'rarefy' && !'warn' %in% names(args)) args$warn <- interactive()   # The default.
  dm <- args[['dm']]   # (A vector is no table: the core's to refuse.)
  if (!is.null(dm) && (is.data.frame(dm) || !is.list(dm) && !(is.atomic(dm) && is.null(dim(dm))))) args['dm'] <- list(native_dm(args$dm))
  if (fn == 'enterotype' && !is.null(args[['x']]) && !inherits(args$x, 'dist')) args$x <- native_counts(args$x) %||% args$x
  if (fn == 'valencia' && !'centroids' %in% names(args))   # (The package's own: no argument that history would keep.)
    args$centroids <- structure(getExportedValue('mieco', 'valencia_centroids'), .found = TRUE)
  if (fn == 'coinertia') for (nm in intersect(c('x', 'y'), names(args)))
    if (!is.atomic(args[[nm]]) && !is.data.frame(args[[nm]])) args[nm] <- list(native_counts(args[[nm]]) %||% args[[nm]])
  # (Of these a vector is one variable, and a data frame has columns that they check.)
  tables <- list(cross_assoc = c('x', 'y'), halla = c('x', 'y'), secom_pearson = 'bias_counts', secom_spearman = 'bias_counts', secom_dcor = 'bias_counts',
                 first_differences = if (!is.atomic(args[['x']]) || !is.null(dim(args[['x']]))) 'x')[[fn]]
  for (nm in intersect(tables, names(args))) if (nm != 'y' || inherits(args$y, c('rbiom', 'phyloseq', 'SummarizedExperiment', 'Matrix', 'simple_triplet_matrix')))
    args[nm] <- list(native_table(args[[nm]]))
  if (!is.null(left)) {
    if (is.null(args[[left$arg]])) args[[left$arg]] <- list()
    for (nm in names(left$said)) attr(args[[left$arg]], nm) <- left$said[[nm]]
  }
  if (is.function(args[['pairs']])) args$pairs <- native_pairs(args, fn)
  if (method %in% METRICS$id)
    for (nm in intersect(intersect(c('alpha', 'power'), takes), names(args))) args[nm] <- list(native_number(args[[nm]]))
  if (fn == 'beta_div_rarefied')   # (Whose metric, not itself, reads these.)
    for (nm in intersect(c('alpha', 'power'), names(args))) args[nm] <- list(suppressWarnings(native_number(args[[nm]])))
  .Call(C_mieco_call, fn, args, cpu_limits())
}


native_functions <- function () {
  fns <- .Call(C_mieco_functions)[[2L]]
  fns[!startsWith(fns, '.')]  # Those are for tests.
}


native_version <- function () .Call(C_mieco_functions)[[1L]]


# The function that reads the arguments of `fn`: itself, or the metric that
# alpha_div() and beta_div() run ('' when `metric` names none).
native_method <- function (fn, metric) {
  if (!fn %in% c('alpha_div', 'beta_div')) return (fn)
  tryCatch(match_metric(as.vector(metric), div = sub('_div', '', fn, fixed = TRUE))$id, error = function (e) '')
}


# `counts` as the core reads one: a matrix, sparse or not, or one sample's
# values, as it is; any other object (rbiom, phyloseq, moxi, a data frame,
# ...) as the matrix that validate_counts() takes from it, with
#
#   .margin   where its samples are, when the object says so itself,
#   .object   and that it is the object that does (which `split` records as the
#             levels' `margin`; a table that a binding turned, it doesn't);
#   .given    what history keeps of the object, when that is its values;
#   .mieco    the object's history (native_record());
#   tree      the object's tree, for a function that takes one (`treed`) and
#             was given none (`tree`).
native_counts <- function (counts, treed = FALSE, tree = NULL) {

  if (inherits(counts, c('matrix', 'dgCMatrix', 'dgTMatrix', 'dgeMatrix', 'simple_triplet_matrix')) ||
      is.vector(counts) || is_mieco(counts, 'split')) return (counts)

  env <- list2env(list(counts = counts, margin = 0L), parent = environment())
  if (is.null(tree) && treed)
    assign('tree', NULL, envir = env)
  # What is no table at all is the core's to refuse, after what else it checks
  # first (as divergence() does).
  ok <- tryCatch(
    { validate_counts(env); TRUE },
    mieco_input_error = function (e) if (startsWith(conditionMessage(e), '`counts` must be a valid')) FALSE else stop(e) )
  if (!ok) return (NULL)
  out <- env$counts

  if (env$margin != 0L) {
    attr(out, '.margin') <- env$margin
    attr(out, '.object') <- TRUE
  }

  kept <- if (is.atomic(counts)) step_value(counts)
  if (!is.null(kept)) attr(out, '.given') <- kept

  attr(out, 'tree') <- get0('tree', envir = env, inherits = FALSE)
  native_record(out, counts)
}


# The same of an argument whose errors the core has: a data frame with a column of
# no numbers, and what is no table, as they are.
native_table <- function (x) {
  if (is.data.frame(x) && !all(vapply(x, function (v) is.numeric(v) || is.logical(v), NA))) return (x)
  native_counts(x) %||% x
}


# The method that feature_assoc() runs, for `fn` that is it.
native_assoc <- function (fn, method) {
  if (fn != 'feature_assoc') return (fn)
  tryCatch(match_feature_assoc(method)$id, error = function (e) '')
}


# The taxonomy that the object `counts` holds, or NA, as feature_groups_rank()
# finds it.
native_taxonomy <- function (counts) {
  tax <- tryCatch(taxonomy_embedded(counts), mieco_input_error = function (e) if (!identical(e$arg, 'taxonomy')) stop(e))
  if (is.null(tax)) NA else tax
}


# The table or distances given as the left side of a formula, `rda(counts ~ ph,
# data)`, as only R can look them up: list(arg, value, said), with what the core
# is told of the value: `.lhs`, the formula, for history; `.rhs`, its right side;
# and `.error`, why it has none, which the core raises in its turn. NULL for any
# other call.
native_left <- function (fn, args) {
  arg <- c(rda = 'counts', cca = 'counts', count_ord = 'counts', dbrda = 'dm', capscale = 'dm', dist_ord = 'dm')[fn]
  f   <- if (!is.na(arg)) args[[arg]]
  if (!inherits(f, 'formula') || length(f) != 3L) return (NULL)
  said  <- list(.lhs = f, .rhs = f[-2L])
  value <- tryCatch(eval(f[[2L]], envir = environment(f) %||% globalenv()), error = function (e) { said$.error <<- conditionMessage(e); NULL })
  list(arg = unname(arg), value = value, said = said)
}


# `x`, a vector of values of the samples, with the name of the variable that
# it was given as (alpha_label()), by which the functions call it: `.label`.
native_label <- function (args, expr) {
  x <- args[['x']]
  if (is.name(expr) && is.atomic(x) && !is.null(x) && is.null(dim(x)) && !inherits(x, 'dist'))
    attr(args[['x']], '.label') <- as.character(expr)
  args
}


# The arguments in place of `...` (the sets of varpart(), the terms of
# mantel_regression()), with how each was written: `.label`.
native_dots <- function (fn, args, exprs) {
  fmls <- if (fn %in% c('varpart', 'varpart_hierarchical', 'mantel_regression', 'forward_select')) names(formals(get(fn))) else return (args)
  nms  <- if (is.null(names(args))) rep('', length(args)) else names(args)
  for (i in which(!nms %in% fmls)) if (!is.null(args[[i]]))
    attr(args[[i]], '.label') <- paste(deparse(exprs[[i]], width.cutoff = 500L), collapse = ' ')
  if ('x' %in% fmls && 'x' %in% nms && !inherits(args$x, c('dist', 'formula'))) args['x'] <- list(native_counts(args$x))
  args
}


# `data` as the core reads it, a data frame (or a matrix, or a vector): the
# sample metadata of an rbiom, phyloseq, SummarizedExperiment or moxi object;
# and, when it isn't given and `counts` is such an object, that of `counts`,
# if another argument names a column of it, as data_from_counts() has it: then
# with `.found`, for history doesn't say that it was given.
OBJECTS <- c('rbiom', 'phyloseq', 'SummarizedExperiment', 'moxi')

native_data <- function (fn, args) {
  if (inherits(args[['data']], OBJECTS)) args['data'] <- list(native_record(sample_data(args[['data']]), args[['data']]))
  if (!is.null(args[['data']]) || !inherits(args[['counts']], OBJECTS) || fn %in% FROM_COUNTS_SKIP) return (args)
  if (!fn %in% native_functions() || !'data' %in% native_call('.args', name = fn)$name) return (args)
  meta <- tryCatch(sample_data(args$counts), error = function (e) NULL)
  if (fn == 'phylo_signal' && is.data.frame(meta)) args$data <- structure(meta, .found = TRUE)
  if (fn == 'phylo_signal' || !is.data.frame(meta) || !ncol(meta)) return (args)
  for (nm in setdiff(names(args), c('counts', 'data', ''))) {
    spec <- tryCatch(schema_spec(fn, nm), error = function (e) NULL)
    if (identical(spec$type, 'choice') || !is.null(spec$from)) next
    v <- args[[nm]]
    if (is_formula_string(v)) v <- tryCatch(eval(str2lang(v)), error = function (e) NULL)
    if (if (inherits(v, 'formula')) any(all.vars(v) %in% names(meta))
        else is.character(v) && length(v) >= 1L && !anyNA(v) && all(v %in% names(meta))) {
      args$data <- structure(meta, .found = TRUE)
      break
    }
  }
  args
}


# Values of the samples of a class that the core doesn't know, times above all,
# with their order and their text, by which it makes groups of them
# (alpha_factor()): `.order`, of each such argument and column of `data`.
native_order <- function (args) {
  known <- c('factor', 'ordered', 'Date', 'AsIs', 'mieco', 'numeric', 'integer', 'character', 'logical', 'dist')
  mark  <- function (v) {
    if (!is.object(v) || !is.numeric(unclass(v)) || !is.null(dim(v)) || all(class(v) %in% known)) return (v)
    lev <- tryCatch(sort(unique(v), method = 'radix'), error = function (e) NULL)
    lab <- tryCatch(as.character(lev), error = function (e) NULL)
    if (is.null(lev) || length(lab) != length(lev)) return (v)
    attr(v, '.order') <- list(values = as.double(unclass(lev)), labels = lab)
    v
  }
  for (nm in setdiff(names(args), c('x', 'data', 'counts', 'dm'))) if (is.object(args[[nm]])) args[[nm]] <- mark(args[[nm]])
  d <- args[['data']]
  if (is.data.frame(d)) for (k in which(vapply(d, is.object, NA))) args$data[[k]] <- mark(d[[k]])
  args
}


# Distances among the features as the core reads them, a dist object or a
# matrix: another object (a data frame, a matrix of the Matrix package, a mieco
# result, ...) as the matrix that dist_vector() makes of it, with `.given` and
# `.mieco` as native_counts() has them. What has none is the core's to refuse.
native_dm <- function (x) {
  if (inherits(x, c('dist', 'formula')) || is.matrix(x) && !is.object(x) || is_mieco(x, 'split')) return (x)
  out <- tryCatch(as.matrix(x), error = function (e) NULL)
  if (is.null(out)) return (x)
  kept <- if (is.atomic(x)) step_value(x)
  if (!is.null(kept)) attr(out, '.given') <- kept
  native_record(out, x)
}


# The arguments of the tests of distances that hold distances (`dm`, and what it
# is compared with): an S4 object that nodes have no form for as a matrix; of
# each, where there are several (mirkat()). `dm ~ a + b` with its left side
# looked up, as formula_dm() does (`.left`, or its error's text, `.error`).
native_distances <- function (fn, args) {
  if (!fn %in% native_functions()) return (args)
  takes <- native_call('.args', name = fn)$name
  if (!'dm' %in% takes) return (args)
  form  <- function (x, dm = FALSE) if (isS4(x) && (dm || !inherits(x, c('dgCMatrix', 'dgTMatrix', 'dgeMatrix'))))
    structure(native_dm(x), .object = if (!dm) TRUE) else x
  dots  <- if ('...' %in% takes) setdiff(seq_along(args), match(takes, names(args)))
  nms   <- names(args) %||% rep('', length(args))
  for (i in union(which(nms %in% c('dm', 'y', 'given', 'space')), dots)) {
    x <- args[[i]]
    if (is.null(x)) next
    if (nms[[i]] == 'dm' && inherits(x, 'formula') && length(x) == 3L) {
      env <- environment(x)
      attr(x, '.left') <- tryCatch(form(dm = TRUE, x = eval(x[[2L]], envir = if (is.null(env)) globalenv() else env)), error = function (e) {
        attr(x, '.error') <<- conditionMessage(e)
        NULL
      })
    }
    else if (nms[[i]] == 'dm' && is.list(x) && !is.object(x)) x[] <- lapply(x, form, dm = TRUE)
    else x <- form(x, dm = nms[[i]] == 'dm')
    args[[i]] <- x
  }
  args
}

# `pairs`, a function, as what it says of the pairs of samples of
# `args$counts` (native_counts()'s). History keeps no function, and `.given`
# is a value that it doesn't keep either.
#
# The core checks `pairs` after most of the other arguments, so an error of
# the function's is left for it to raise (`.error`); and where the samples
# can't be counted, the core has an error of its own to raise first.
native_pairs <- function (args, fn = '') {
  margin <- attr(args$counts, '.margin', exact = TRUE)
  if (is.null(margin)) margin <- if (is.null(args$margin)) 1L else args$margin
  n   <- tryCatch(dim(args$counts)[[margin]], error = function (e) 0L)
  if (fn == 'beta_div_rarefied') n <- tryCatch({   # (Of the samples that rarefying keeps.)
    sums <- sample_sums(args$counts, margin)
    sum(sums >= if (is_auto(args$depth %||% 'auto')) auto_depth(sums) else args$depth)
  }, error = function (e) 0L)
  out <- if (isTRUE(n >= 2)) tryCatch(
    pairs_from(args$pairs, n),
    error = function (e) {
      if (inherits(e, 'mieco_input_error')) stop(e)
      structure(list(), .error = conditionMessage(e))
    })
  if (is.null(out)) out <- list()
  attr(out, '.given') <- list()
  out
}


# `pool`, another table of counts (neutral_model()). What is no table is the core's
# to refuse.
native_pool <- function (x) {
  out <- tryCatch(
    native_counts(x), error = function (e) restate_error(e, paste0('`pool`: ', conditionMessage(e)), arg = 'pool') )
  out %||% x
}


# The text of a tree: `newick`, or that of the file it names, which the core
# doesn't read, with the attribute `.file`.
native_newick <- function (x) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) return (x)
  text <- trimws(x)
  if (!nzchar(text) || startsWith(text, '(') || startsWith(text, '[')) return (x)
  structure(paste(readLines(text, warn = FALSE), collapse = '\n'), .file = TRUE)
}


# A number given as something else (text, a list), as as.numeric() reads it
# (validate_power(), validate_alpha()), with what history keeps of it.
native_number <- function (x) {
  if (typeof(x) %in% c('NULL', 'logical', 'integer', 'double')) return (x)
  num <- tryCatch(as.numeric(x), error = function (e) NULL)
  if (is.null(num)) x else structure(num, .given = x)
}


# The core's status "not native for these arguments" (src/conditions.c).
stop_not_native <- function (message, arg) {
  stop(mieco_condition(
    message, c('mieco_not_native', 'mieco_error', 'error', 'condition'), arg = arg ))
}


# The core's other conditions, which have fields (src/mieco_call.c). An input
# error, of class `class` (or NULL), and a warning:
native_error <- function (message, class, arg, samples, columns, counted) {
  if (identical(class, 'mieco_error')) stop_mieco(message)
  stop_input(message, arg = arg, samples = samples, columns = columns, class = class)
}

# An error that is none of mieco's: in the core's words for base R's own, such as
# that of an argument that is missing.
native_stop <- function (message) {
  from <- NULL
  for (i in rev(seq_len(sys.nframe()))) if (exists('formula_env', envir = sys.frame(i), inherits = FALSE)) { from <- sys.frame(i)$from; break }
  stop(simpleError(message, from))
}

native_warning <- function (message, class, arg, samples, columns, counted) {
  if (is.null(class)) warning(message, call. = FALSE)
  else if (class == 'mieco_na_dropped') warn_na_dropped(message, samples, columns, counted[[1L]], counted[[2L]])
  else warn_classed(message, class, samples)
}

# A line of text, as message() says it; or, with a class, a message that a
# level of a split analysis gave, as split_signal() passes it on.
native_message <- function (text, class, fn, arg, value) {
  if (is.null(class)) return (message(text))
  cnd <- mieco_condition(
    paste0(text, '\n'), c(class, 'message', 'condition'),
    fn = fn, arg = arg, value = native_value(value), columns = attr(value, '.columns', exact = TRUE) )
  cnd$call <- NULL
  message(cnd)
}


# What "auto" chose, without what the core says beside it (`.columns`, those
# left out; `.record`, its form in the history).
native_value <- function (x) {
  attr(x, '.columns') <- attr(x, '.record') <- NULL
  x
}

native_said <- function (text, class, fn, arg, value)
  signal_line(text, class, fn, arg, native_value(value), attr(value, '.columns', exact = TRUE))

# `x`, taken from the object `from`, with the record that mieco_begin()
# reads from that object. (Without its kind it is no table's record, which
# norm_gate() would read.)
native_record <- function (x, from) {
  info <- mieco_attr(from)
  if (is.list(info) && !is.null(x) && is.null(attr(x, '.mieco', exact = TRUE)))
    attr(x, '.mieco') <- info[setdiff(names(info), 'kind')]
  x
}


#------------------------------------------------------------------------------
# For src/mieco_call.c: what only R can read or make.
#------------------------------------------------------------------------------

# The text of a formula or a call, as result files hold it (moxi_result.c).
native_text <- function (x) {
  attributes(x) <- NULL
  paste(deparse(x, width.cutoff = 500L), collapse = '\n')
}

native_language <- function (text) str2lang(text)

# (Its environment is that of the argument `formula`, when that is a formula,
# as the R functions have it: in the frame of native_call(), which called.)
native_formula <- function (text) {
  x   <- str2lang(text)
  env <- NULL
  for (i in rev(seq_len(sys.nframe()))) if (!is.null(env <- get0('formula_env', envir = sys.frame(i), inherits = FALSE))) break
  attributes(x) <- list(class = 'formula', .Environment = if (is.null(env)) globalenv() else env)
  x
}
