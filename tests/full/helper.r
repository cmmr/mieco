
counts <- structure(
  .Data = c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0), 
  dim = 4:5, dimnames = list(LETTERS[1:4], paste0('OTU', 1:5)) )

counts_int <- structure(
  .Data = as.integer(c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0)), 
  dim = 4:5, dimnames = list(LETTERS[1:4], paste0('OTU', 1:5)) )

big_mtx <- structure(
  .Data = rep(c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0), 26), 
  dim = c(104, 5), dimnames = list(paste0('S', 1:104), paste0('OTU', 1:5)) )

nz_counts <- counts + 1

counts_p    <- t(apply(counts,    1L, function (x) x / sum(x)))
nz_counts_p <- t(apply(nz_counts, 1L, function (x) x / sum(x)))

tree_str <- "((OTU4:0.676,(('OTU2':0.548,OTU3:0.629):0.25,OTU1:0.751):0.276):0.056,OTU5:0.432);"
tree     <- read_tree(tree_str)



# A result without its `.mieco` list (?mieco): to compare results made in
# different ways, whose titles and histories differ (such as an ordination
# of a distance matrix and of the same matrix as a plain matrix). The class
# stays.
no_mieco <- function (x) {
  procrustes <- is_mieco(x, 'test') && is_mieco(x$procrustes, 'ord')
  attr(x, '.mieco') <- NULL
  if (procrustes) x$procrustes <- no_mieco(x$procrustes)
  x
}


# A "moxi" object, as read_moxi() returns, of one count table with the samples
# in rows, or in columns with `flip = TRUE`; and of the samples' metadata and
# the features' taxonomy, data frames with row names.
moxi_object <- function (counts, data = NULL, taxonomy = NULL, flip = FALSE) {
  ids    <- if (flip) rev(dimnames(counts)) else dimnames(counts)
  none   <- function (id) structure(list(), names = character(0), row.names = id, class = 'data.frame')
  axis   <- function (role, fields) list(role = role, fields = fields, field_info = list(), attributes = list())
  sides  <- if (flip) c('taxon', 'sample') else c('sample', 'taxon')
  structure(class = c('moxi', 'mieco'), list(
    version = '0.2', sha256 = NULL, attributes = list(),
    axes = list(
      sample = axis('sample',  if (is.null(data))     none(ids[[1]]) else data),
      taxon  = axis('feature', if (is.null(taxonomy)) none(ids[[2]]) else taxonomy) ),
    matrices = list(table = list(
      row_axis = sides[[1]], col_axis = sides[[2]], values = counts, type = NULL, symmetric = FALSE,
      row_fields = NULL, row_field_info = list(), col_fields = NULL, col_field_info = list(), attributes = list() )),
    trees = list(),
    hierarchies = if (is.null(taxonomy)) list() else list(taxonomy = list(
      axis = 'taxon', levels = names(taxonomy), confidence = rep(NA_character_, length(taxonomy)), attributes = list() )),
    history = NULL, history_info = list() ))
}


# For a test file comparing alpha diversity values with plain numbers:
# alpha_div(), alpha_div_rarefied() and every alpha metric function (in
# the calling file) give their values as plain named vectors, without the
# class mieco_alpha and its attributes (which test-alpha_values.r tests).
plain_alpha_metrics <- function (envir = parent.frame()) {
  ns  <- asNamespace('mieco')
  ids <- c(ns$METRICS$id[ns$METRICS$div == 'alpha'], 'alpha_div', 'alpha_div_rarefied')
  for (id in ids) {
    f <- get0(id, envir = ns, inherits = FALSE)
    if (!is.function(f)) next
    assign(id, local({
      fun <- f
      function (...) {
        v <- fun(...)
        if (is_mieco(v, 'alpha')) {
          a <- attributes(v)
          attributes(v) <- a[setdiff(names(a), c('class', 'method', '.mieco'))]
        }
        v
      }
    }), envir = envir)
  }
  invisible()
}

# Whether the reason a split result gives for a level without a result is a
# sentence for a reader who may not know R (R/split_reasons.r): it starts and
# ends as one, and has no code in it.
reads_well <- function (reason)
  !is.na(reason) & grepl("^['A-Z0-9]", reason) & grepl('[.]$', reason) & !grepl('`|[a-z0-9]\\(|::|NULL|TRUE|FALSE', reason)


# What evaluating `expr` comes to, for comparing two ways to run a function:
# its value, or its error (class, message, and the argument and samples it
# names), with its warnings and messages, each with its fields.
call_outcome <- function (expr) {
  warns <- list()
  said  <- list()
  res <- withCallingHandlers(
    tryCatch(
      list(value = expr),
      error = function (e) c(
        # (An error of base R's own has the classes of its version: R 4.5
        # names a missing argument's, R 4.7 an object's that isn't found. The
        # core hears their words, not their classes: they compare as plain.)
        list(error = if (inherits(e, 'mieco_error')) class(e) else c('simpleError', 'error', 'condition'),
             message = conditionMessage(e), arg = e$arg, samples = e$samples),
        if (!is.null(e$columns)) list(columns = e$columns) )),
    warning = function (w) {
      warns[[length(warns) + 1L]] <<- c(
        list(class(w), conditionMessage(w), samples = w$samples), unclass(w)[c('columns', 'n_dropped', 'n_used')[c('columns', 'n_dropped', 'n_used') %in% names(w)]] )
      invokeRestart('muffleWarning')
    },
    message = function (m) {
      # (message()'s own have the call that made them, which differs.)
      if (inherits(m, 'simpleMessage')) m$call <- NULL
      said[[length(said) + 1L]] <<- list(class(m), unclass(m))
      invokeRestart('muffleMessage')
    })
  c(res, list(warnings = warns, messages = said))
}

# Whether the core's function `fn` does with `args` what the R function
# does (R/native_call.r): the same object to the last bit, its attributes
# in the same order, or the same error; and the same warnings and messages.
native_agrees <- function (fn, args) {
  r <- call_outcome(do.call(fn, args, quote = TRUE))
  n <- call_outcome(do.call('native_call', c(list(fn), args), quote = TRUE))
  if (identical(r, n, attrib.as.set = FALSE)) return (TRUE)
  # R's own sqrt() on Windows before R 4.6 rounds twice (the x87's fsqrt,
  # then to a double), so what an R function still computes with it can be a
  # last bit from the core's, which is the right one: sqrt of
  # 0.015624999999999998 is 0.12499999999999999, and R's there 0.125. There
  # the same but for last bits is asked.
  # (1e-13: a last bit of a correlation is ten of the p-value made from it.)
  NATIVE_LAST_BIT && isTRUE(all.equal(r, n, tolerance = 1e-13))
}
# And where R has no long double (Arm): its mean() then refines a quotient that
# was right, by a last bit; the core's is the quotient.
NATIVE_LAST_BIT <- (.Platform$OS.type == 'windows' && getRversion() < '4.6.0') || !isTRUE(.Machine$longdouble.digits > 53)


# The names of the cases (lists of a function and its arguments) in which the
# two differ.
native_differ <- function (cases) {
  # (With options(mieco.trace_cases = TRUE) each case is named before it runs,
  # for the log of a machine where one of them ends R.)
  trace <- isTRUE(getOption('mieco.trace_cases'))
  ok <- vapply(seq_along(cases), function (i) {
    if (trace) { cat('case:', cases[[i]][[1L]], names(cases)[[i]], '\n'); utils::flush.console() }
    native_agrees(cases[[i]][[1L]], cases[[i]][-1L])
  }, NA)
  # What differs is printed, for the log of a machine that can't be had here.
  for (i in which(!ok)) {
    case <- cases[[i]]
    r <- call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))
    n <- call_outcome(do.call('native_call', c(list(case[[1L]]), case[-1L]), quote = TRUE))
    cat('native_differ:', case[[1L]], names(cases)[[i]], '\n')
    cat(paste0('  ', utils::head(utils::capture.output(print(all.equal(r, n))), 6L)), sep = '\n')
    # (Equal to all.equal(): then where the bits differ, a number at a time.)
    where <- function (a, b, at) {
      if (is.list(a) && is.list(b) && length(a) == length(b)) {
        for (k in seq_along(a)) where(a[[k]], b[[k]], paste0(at, '$', if (is.null(names(a))) k else names(a)[[k]]))
      } else if (is.double(a) && is.double(b) && length(a) == length(b)) {
        d <- which(!mapply(identical, a, b))
        if (length(d)) cat('   ', at, utils::head(sprintf('[%d] R %.17g native %.17g', d, a[d], b[d]), 3L), sep = '\n      ')
      } else if (!identical(a, b)) cat('   ', at, ': not the same (', class(a)[[1L]], ', ', class(b)[[1L]], ')\n', sep = '')
      for (k in union(names(attributes(a)), names(attributes(b))))
        if (!identical(attr(a, k), attr(b, k)) && !k %in% c('names', 'row.names')) where(attr(a, k), attr(b, k), paste0(at, '@', k))
    }
    if (isTRUE(all.equal(r, n))) tryCatch(where(r, n, ''), error = function (e) cat('    (', conditionMessage(e), ')\n'))
    for (part in c('warnings', 'messages', 'error', 'message'))
      if (!identical(r[[part]], n[[part]])) {
        cat('  R\'s', part, ':', utils::head(utils::capture.output(utils::str(r[[part]], give.attr = FALSE)), 6L), sep = '\n    ')
        cat('  native', part, ':', utils::head(utils::capture.output(utils::str(n[[part]], give.attr = FALSE)), 6L), sep = '\n    ')
      }
    if (is.double(r$value) && is.double(n$value) && length(r$value) == length(n$value)) {
      d <- which(!mapply(identical, as.list(r$value), as.list(n$value)))
      if (length(d)) cat('  values:', utils::head(sprintf('[%d] R %.17g native %.17g', d, r$value[d], n$value[d]), 4L), sep = '\n    ')
    }
  }
  names(cases)[!ok]
}

# For a function whose R code is gone, whose body is a call of the native one
# (native_fn(), R/native_call.r): what it did before, in every case that was
# stored (data-raw/expected/native_stored.r). Returns the numbers of the cases
# in which it no longer does, after printing the first few. Where another
# machine's logarithms and powers have other last digits, the numbers may differ
# by `tol` of their size, and nothing else may.
native_stored_differ <- function (fn, tol = 1e-9) {
  ref  <- readRDS(file.path('..', 'expected', paste0('native_', fn, '.rds')))
  bare <- function (x) {   # All but the numbers.
    a <- attributes(x)
    if (is.double(x)) x <- is.na(x)
    else if (is.list(x)) x <- lapply(unclass(x), bare)
    c(list(x), if (!is.null(a)) list(lapply(a, bare)))
  }
  same <- function (a, b) identical(a, b, attrib.as.set = FALSE) || identical(bare(a), bare(b)) && isTRUE(all.equal(a, b, tolerance = tol))
  ok <- vapply(ref$cases, function (case) {
    args <- lapply(case$args, function (k) ref$pool[[k]])
    same(call_outcome(do.call(fn, args, quote = TRUE)), case[names(case) != 'args'])
  }, NA)
  for (i in utils::head(which(!ok), 5L)) {
    case <- ref$cases[[i]]
    args <- lapply(case$args, function (k) ref$pool[[k]])
    now  <- call_outcome(do.call(fn, args, quote = TRUE))
    cat(fn, 'case', i, ':', substr(paste(deparse(args[setdiff(names(args), c('x', 'counts', 'data', 'dm'))]), collapse = ' '), 1, 200), '\n')
    cat(paste0('  ', utils::head(utils::capture.output(print(all.equal(case[names(case) != 'args'], now))), 8L)), sep = '\n')
  }
  which(!ok)
}

# Where `a` (R's) and `b` (the core's) differ, for whoever makes a function
# native: the path to each part that isn't the same, with both, and where only
# the order of the attributes differs, both orders.
#   native_where(alpha_ttest(x, g), native_call('alpha_ttest', x = x, groups = g))
native_where <- function (a, b, path = 'result') {
  same <- function (x, y) identical(x, y, attrib.as.set = FALSE)
  if (same(a, b)) return (invisible(TRUE))
  aa <- attributes(a); ab <- attributes(b); told <- FALSE
  if (!identical(names(aa), names(ab))) {
    cat(path, ' has the attributes\n  R:      ', paste(names(aa), collapse = ' '), '\n  native: ', paste(names(ab), collapse = ' '), '\n', sep = '')
    told <- TRUE
  }
  for (nm in intersect(names(aa), names(ab))) if (!same(aa[[nm]], ab[[nm]])) {
    native_where(aa[[nm]], ab[[nm]], paste0(path, '@', nm))
    told <- TRUE
  }
  if (is.list(a) && is.list(b)) for (i in seq_len(min(length(a), length(b)))) if (!same(a[[i]], b[[i]])) {
    native_where(a[[i]], b[[i]], paste0(path, '[[', if (is.null(names(a))) i else names(a)[[i]], ']]'))
    told <- TRUE
  }
  if (!told) {
    cat(path, 'differs\n')
    utils::str(unclass(a))
    utils::str(unclass(b))
  }
  invisible(FALSE)
}


#------------------------------------------------------------------------------
# The schema. Its source (tests/full/schema/) is no part of the package, whose
# core holds the entries made of it: use_schema_source('FN_RULES') gives a test
# file these names of it. And the core's evaluator in parts, for conditions, specs
# and entries that a test makes up.
#------------------------------------------------------------------------------
schema_source_env <- local({
  env <- NULL
  dir <- normalizePath(Filter(dir.exists, file.path(c('.', 'full', 'tests/full'), 'schema'))[1L])
  function () {
    if (is.null(env)) {
      load <- new.env()
      sys.source(file.path(dir, 'load.r'), load)
      env <<- load$schema_source(dir)
    }
    env
  }
})
use_schema_source <- function (..., into = parent.frame()) {
  list2env(mget(c(...), envir = schema_source_env(), inherits = FALSE), envir = into)
  invisible()
}

# Whether a condition holds for `values`, a list by argument, and what it is in words:
# list(holds, text, must, must_not, fact).
core_condition <- function (cond, values = list(), data = NULL, labels = NULL)
  schema_call('.condition', condition = cond, values = values, data = schema_frame(data), labels = labels)

# Whether it holds, where `value(nm)` is an argument's value.
core_holds <- function (cond, value) {
  of <- function (x) if (is.null(x$any)) c(x$param, x$above, x$constant_within, if (is.character(x$levels_below_samples)) x$levels_below_samples) else unlist(lapply(x$any, of))
  core_condition(cond, sapply(unique(of(cond)), value, simplify = FALSE))$holds
}

# A value against a spec, as mieco_check() has it: the value that the function would read,
# or the error.
core_value <- function (spec, value, data = NULL, labels = NULL, arg = 'a') {
  res <- schema_call('.check_value', arg = arg, spec = spec, value = value, data = schema_frame(data), labels = labels)
  if (length(res$problems)) stop_problems(res$problems)
  if (res$.same) value else res$value
}

# mieco_resolve() of an entry made up: `params`, a list of specs by name, and `rules`.
core_entry <- function (params, rules = NULL, args = list(), data = NULL, supplies = NULL, ...) {
  for (nm in names(params)) params[[nm]] <- c(list(name = nm), params[[nm]], if (is.null(params[[nm]]$type)) list(type = 'object'))
  entry <- c(list(fn = 'made_up', returns = list(), params = unname(params)), if (!is.null(rules)) list(rules = rules), list(...))
  schema_call('.resolve', fn = 'made_up', entry = entry, args = args, data = schema_frame(data), supplies = supplies)
}
