# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# Descriptions of arguments, from the installed help pages.
#
# The text is the roxygen text, as R CMD INSTALL parsed it: nothing is
# copied into R/. A help page that documents several functions may give an
# argument a sentence per function, written "`alpha_lm()`: the model, ...";
# rd_param_text() keeps the part for the function asked about.
#------------------------------------------------------------------------------
SCHEMA_CACHE <- new.env(parent = emptyenv())


# The parsed help pages, by alias (a function's name, or a method's, such
# as "plot.mieco_ord"). Read once per session.
rd_pages <- function () {

  if (!is.null(SCHEMA_CACHE$rd)) return (SCHEMA_CACHE$rd)

  db <- tryCatch(tools::Rd_db('mieco'), error = function (e) list())

  # A source checkout (pkgload) has man/ instead.
  if (!length(db)) {
    pkg <- system.file(package = 'mieco')
    for (d in c(pkg, dirname(pkg)))
      if (dir.exists(file.path(d, 'man'))) {
        db <- tryCatch(tools::Rd_db(dir = d), error = function (e) list())
        break
      }
  }

  pages <- list()
  for (rd in db) {
    tags    <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
    aliases <- trimws(unlist(lapply(rd[tags == '\\alias'], rd_text)))
    for (a in aliases) pages[[a]] <- rd
  }

  SCHEMA_CACHE$rd <- pages
  pages
}


# The full text of each argument of `fn`'s help page, named by argument.
# An item documenting several arguments ("x, y") is given to each.
rd_param_texts <- function (fn) {

  key <- paste0('args:', fn)
  if (!is.null(SCHEMA_CACHE[[key]])) return (SCHEMA_CACHE[[key]])

  rd  <- rd_pages()[[fn]]
  out <- list()
  if (!is.null(rd)) {
    for (sec in rd) {
      if (!identical(attr(sec, 'Rd_tag'), '\\arguments')) next
      for (item in sec) {
        if (!identical(attr(item, 'Rd_tag'), '\\item') || length(item) < 2L) next
        nms  <- trimws(strsplit(rd_text(item[[1L]]), ',', fixed = TRUE)[[1L]])
        text <- trimws(gsub('\\s+', ' ', rd_text(item[[2L]])))
        for (nm in nms) out[[nm]] <- text
      }
    }
  }

  SCHEMA_CACHE[[key]] <- out
  out
}


# Plain text of an Rd fragment, with code in backticks.
rd_text <- function (x) {

  tag <- paste0('', attr(x, 'Rd_tag'))

  if (tag %in% c('COMMENT', '\\dontrun', '\\dontshow', '\\testonly')) return ('')
  if (tag %in% c('\\dots', '\\ldots')) return ('...')
  if (tag == '\\R')  return ('R')
  if (tag == '\\cr') return (' ')
  if (tag == '\\eqn' || tag == '\\deqn')
    return (rd_text(x[[length(x)]]))
  if (tag %in% c('\\href', '\\link') && length(x) >= 2L && tag == '\\href')
    return (rd_text(x[[2L]]))

  txt <- if (is.list(x)) paste(vapply(x, rd_text, ''), collapse = '')
         else            paste(x, collapse = '')

  if (tag %in% c('\\code', '\\verb', '\\env', '\\file', '\\samp', '\\option'))
    txt <- paste0('`', txt, '`')
  if (tag == '\\sQuote') txt <- paste0("'", txt, "'")
  if (tag == '\\dQuote') txt <- paste0('"', txt, '"')
  if (tag == '\\item')   txt <- paste0(' ', txt)

  txt
}


# The part of an argument's text that is about `fn`. Text written for
# several functions has parts that start with the functions they are for,
# "`f()`, `g()`: ...". The part naming `fn` wins; else the text before the
# first such part; else all of it.
rd_param_text <- function (fn, arg, depth = 0L) {

  text <- rd_param_texts(fn)[[arg]]
  if (is.null(text)) return (NULL)

  # "`spiec_easi_mb()` only. How to ..." says which function; the rest
  # describes the argument.
  text <- sub('^`[A-Za-z0-9_.]+\\(\\)` only[.:] *', '', text)

  # A part for some functions starts a sentence: "`f()`: ...", "`f()`,
  # `g()`: ...", "For `f()` and `g()`: ...", "For `f()`, the same ...".
  fns    <- '`[A-Za-z0-9_.]+\\(\\)`(?:(?:, | and | or |, and |, or )`[A-Za-z0-9_.]+\\(\\)`)*'
  prefix <- paste0('(?:^|(?<=[.;] ))(?:For |With )?', fns, '(?: \\([^)]*\\))?(?:: |, )')
  starts <- gregexpr(prefix, text, perl = TRUE)[[1L]]
  if (starts[[1L]] < 0) return (text)

  lens  <- attr(starts, 'match.length')
  ends  <- c(starts[-1L] - 1L, nchar(text))
  heads <- substring(text, starts, starts + lens - 1L)
  parts <- trimws(substring(text, starts + lens, ends))
  parts <- sub('[;,]\\s*$', '.', parts)
  parts <- paste0(toupper(substr(parts, 1L, 1L)), substring(parts, 2L))

  names <- paste0('`', c(fn, if (startsWith(fn, 'plot.')) 'plot'), '()`')
  hit   <- which(vapply(heads, function (h) any(vapply(names, grepl, logical(1), h, fixed = TRUE)), logical(1)))
  if (length(hit)) {
    part <- parts[[hit[[1L]]]]
    # "As `edger()`.": that function's text for the argument.
    m <- regmatches(part, regexec('^As (?:for )?`([A-Za-z0-9_.]+)\\(\\)`[.]?$', part, perl = TRUE))[[1L]]
    if (length(m) == 2L && depth < 3L && m[[2L]] != fn) {
      other <- rd_param_text(m[[2L]], arg, depth + 1L)
      if (!is.null(other)) return (other)
    }
    return (part)
  }

  # Not named: the text before the parts, else the first part (a plot
  # method's page names the functions whose results it plots).
  lead <- trimws(substr(text, 1L, starts[[1L]] - 1L))
  if (nchar(lead) > 0L) return (lead)
  parts[[1L]]
}


# The first sentence of a text. A very short one ("Logical.") takes the
# next with it.
first_sentence <- function (txt) {
  if (is.null(txt)) return ('')
  txt  <- trimws(gsub('\\s+', ' ', txt))
  ends <- gregexpr('(?<!\\be\\.g|\\bi\\.e|\\bvs|\\betc|\\bal|\\bcf)\\.(?=\\s|$)', txt, perl = TRUE)[[1L]]
  ends <- ends[ends > 0L]
  end  <- ends[ends >= 20L][1L]
  if (is.na(end)) end <- nchar(txt)
  # A colon introducing a list ends the sentence too.
  substr(txt, 1L, end)
}


# The sentence of a text that says what NULL means, if there is one.
null_sentence <- function (txt) {
  if (is.null(txt)) return (NULL)
  txt   <- trimws(gsub('\\s+', ' ', txt))
  sents <- regmatches(txt, gregexpr('[^.]*(?:\\.(?![ ]|$)[^.]*)*(?:\\.|$)', txt, perl = TRUE))[[1L]]
  sents <- trimws(sents[nzchar(trimws(sents))])
  hit   <- grep('`NULL`|\\bNULL\\b', sents, value = TRUE)
  if (length(hit)) hit[[1L]] else NULL
}



#------------------------------------------------------------------------------
# The functions described: every export, and every plot() method.
#------------------------------------------------------------------------------
schema_functions <- function () {

  if (!is.null(SCHEMA_CACHE$fns)) return (SCHEMA_CACHE$fns)

  ns   <- asNamespace('mieco')
  exps <- sort(getNamespaceExports(ns))
  exps <- exps[vapply(exps, function (f) is.function(get(f, ns)), logical(1))]

  s3    <- ns[['.__NAMESPACE__.']][['S3methods']]
  plots <- sort(s3[s3[, 1L] == 'plot', 3L])

  SCHEMA_CACHE$fns <- c(exps, plots)
  SCHEMA_CACHE$fns
}


# The function itself, exported or a plot() method.
schema_fun <- function (fn) get(fn, envir = asNamespace('mieco'), mode = 'function')



#------------------------------------------------------------------------------
# A formal's spec: its name's, changed by the function's own (FN_PARAMS).
# NULL when it has none, which the tests report.
#------------------------------------------------------------------------------
schema_spec <- function (fn, name) {

  spec <- PARAM_SPECS[[name]]
  if (startsWith(fn, 'plot.') && name == 'x') spec <- RESULT

  over <- FN_PARAMS[[fn]][[name]]
  if (!is.null(over)) {
    if (!is.null(over$type)) {
      spec <- over
    } else if (!is.null(spec)) {
      for (i in names(over)) spec[i] <- list(over[[i]])
    }
  }

  spec
}



#------------------------------------------------------------------------------
# The registries a selector's choices come from, as the listers give them.
# `fn` is the function a method's id names.
#------------------------------------------------------------------------------
SCHEMA_REGISTRIES <- list(
  'metrics:alpha'     = function () list_methods('alpha_div'),
  'metrics:beta'      = function () list_methods('beta_div'),
  'norms'             = function () list_norms(),
  'dist_ords'         = function () list_methods('dist_ord'),
  'count_ords'        = function () list_methods('count_ord'),
  'dist_tests'        = function () list_methods('dist_test'),
  'alpha_tests'       = function () list_methods('alpha_test'),
  'da_tests'          = function () list_methods('da_test'),
  'feature_assocs'    = function () list_methods('feature_assoc'),
  'zero_replacements' = function () list_methods('replace_zeros'),
  'batch_corrections' = function () list_methods('batch_correct'),
  'wrappers'          = function () list_wrappers() )

# The matcher that turns a name into a registry's id, as the function does.
SCHEMA_MATCHERS <- list(
  'metrics:alpha'     = function (x) match_metric(x, div = 'alpha')$id,
  'metrics:beta'      = function (x) match_metric(x, div = 'beta')$id,
  'norms'             = function (x) match_norm(x)$id,
  'dist_ords'         = function (x) match_dist_ord(x)$id,
  'count_ords'        = function (x) match_count_ord(x)$id,
  'dist_tests'        = function (x) match_dist_test(x)$id,
  'alpha_tests'       = function (x) match_alpha_test(x)$id,
  'da_tests'          = function (x) match_da_test(x)$id,
  'feature_assocs'    = function (x) match_feature_assoc(x)$id,
  'zero_replacements' = function (x) match_zero_replacement(x)$id,
  'batch_corrections' = function (x) match_batch_correction(x)$id,
  'wrappers'          = function (x) {
    if (!x %in% WRAPPERS$wrapper) stop_input('not a wrapper')
    x } )

registry_rows <- function (from, subset = NULL) {
  df <- SCHEMA_REGISTRIES[[from]]()
  if (from == 'wrappers') df$id <- df$wrapper
  if (!is.null(subset)) df <- df[df$id %in% subset, , drop = FALSE]
  df
}

# The function that runs a registry's method, or NA (norms aren't functions).
registry_fn <- function (from, id) {
  fn <- switch(
    from,
    zero_replacements = paste0('replace_zeros_', id),
    wrappers          = id,
    norms             = NA_character_,
    id )
  if (!is.na(fn) && !exists(fn, envir = asNamespace('mieco'), mode = 'function', inherits = FALSE))
    fn <- NA_character_
  fn
}

# A registry's rows as choices: one list per row, with `fn`.
registry_choices <- function (from, subset = NULL) {
  df <- registry_rows(from, subset)
  lapply(seq_len(nrow(df)), function (i) {
    row <- lapply(df[i, , drop = FALSE], function (v) if (is.factor(v)) as.character(v) else v)
    row <- lapply(row, unname)
    c(row, list(fn = registry_fn(from, df$id[[i]])))
  })
}



#------------------------------------------------------------------------------
# One function's entry.
#------------------------------------------------------------------------------

# The order of an argument's fields in an entry.
SCHEMA_FIELDS <- c(
  'name', 'type', 'desc', 'required', 'default', 'default_expr', 'default_note',
  'null', 'choices', 'from', 'min', 'max', 'exclusive_min', 'exclusive_max',
  'max_n', 'class', 'of', 'forms', 'model', 'to', 'r_only', 'when', 'note' )

SCALAR_TYPES <- c('logical', 'integer', 'number', 'string', 'choice')


# A default that can be written as a value: a constant, or c(), -, :, or
# seq() of constants. Anything else (`n_cpus()`, `attr(fit, "alpha")`) is
# an expression.
is_literal <- function (x) {
  if (is.null(x) || (is.atomic(x) && !is.symbol(x))) return (TRUE)
  if (is.symbol(x)) return (identical(x, quote(Inf)) || identical(x, quote(NA)))
  if (!is.call(x) || !is.symbol(x[[1L]])) return (FALSE)
  if (!as.character(x[[1L]]) %in% c('c', '-', ':', 'seq', '~')) return (FALSE)
  if (identical(x[[1L]], quote(`~`))) return (TRUE)
  all(vapply(as.list(x)[-1L], is_literal, logical(1)))
}

literal_value <- function (x) {
  if (inherits(x, 'formula') || (is.call(x) && identical(x[[1L]], quote(`~`))))
    return (paste(deparse(x), collapse = ' '))
  eval(x, baseenv())
}


schema_param <- function (fn, name, fml) {

  spec <- schema_spec(fn, name)
  if (is.null(spec))
    stop_mieco('Internal error: no schema spec for `', name, '` of `', fn, '()`.')

  out  <- list(name = name, type = spec$type)
  text <- rd_param_text(fn, name)
  out$desc <- first_sentence(text)

  # The default, from formals().
  has_default <- !identical(fml, quote(expr = )) && name != '...'
  if (name != '...' && !has_default) out$required <- TRUE
  default <- NULL
  if (has_default) {
    if (is_literal(fml)) {
      default <- literal_value(fml)
      out['default'] <- list(default)
    } else {
      out['default'] <- list(NULL)
      out$default_expr <- paste(deparse(fml), collapse = ' ')
    }
  }

  # Choices from the default, as match.arg() reads them: the first is the
  # effective default.
  if (identical(spec$choices, FORMALS)) {
    if (!is.atomic(default) || length(default) < 2L)
      stop_mieco('Internal error: `', name, '` of `', fn, '()` takes its choices ',
                 'from a default that is not a vector of them.')
    spec$choices <- default
    if (is.null(spec$max_n) || identical(as.integer(spec$max_n), 1L))
      out['default'] <- list(default[[1L]])
  }

  if (!is.null(spec$from)) {
    spec$choices <- registry_choices(spec$from, spec$subset)
  }

  # NULL: allowed by a NULL default or the spec; the help text says what
  # it means.
  null_ok <- (has_default && is.null(fml)) || !is.null(spec$null)
  if (null_ok) {
    note <- if (is.character(spec$null)) spec$null else null_sentence(text)
    out$null <- if (is.null(note)) 'Allowed.' else note
  }

  # `pseudocount` is used only for the log-ratio norms, where a function
  # has a `norm`.
  if (name == 'pseudocount' && is.null(spec$when) && spec$type == 'number' &&
      'norm' %in% names(formals(schema_fun(fn))))
    spec$when <- list(when_is('norm', 'clr'))

  if (spec$type %in% SCALAR_TYPES && is.null(spec$max_n)) spec$max_n <- 1L

  # A one-value choice whose default lists the choices: the first.
  if (spec$type == 'choice' && identical(spec$max_n, 1L) && is.atomic(default) && length(default) > 1L)
    out['default'] <- list(default[[1L]])
  if (identical(spec$max_n, NA)) spec$max_n <- NULL

  for (f in setdiff(SCHEMA_FIELDS, c(names(out), 'null')))
    if (!is.null(spec[[f]])) out[f] <- list(spec[[f]])

  out[intersect(SCHEMA_FIELDS, names(out))]
}


schema_entry <- function (fn) {

  key <- paste0('entry:', fn)
  if (!is.null(SCHEMA_CACHE[[key]])) return (SCHEMA_CACHE[[key]])

  fmls   <- formals(schema_fun(fn))
  params <- lapply(names(fmls), function (nm) schema_param(fn, nm, fmls[[nm]]))

  first  <- if (length(params)) params[[1L]] else NULL
  entry  <- list(
    fn      = fn,
    returns = schema_returns(fn),
    input   = if (!is.null(first) && isTRUE(first$r_only) && first$type != 'dots') first$type,
    wrapper = schema_wrapper(fn),
    rules   = FN_RULES[[fn]],
    params  = params )
  entry <- entry[!vapply(entry, is.null, logical(1))]

  SCHEMA_CACHE[[key]] <- entry
  entry
}


# What a function returns: its class, and the methods that exist for it.
schema_returns <- function (fn) {

  if (startsWith(fn, 'plot.')) return (list(class = 'NULL', kind = 'plot'))

  cls <- FN_RETURNS[[fn]]
  if (is.null(cls)) return (NULL)

  has <- function (generic) {
    any(vapply(cls, function (k)
      !is.null(utils::getS3method(generic, k, optional = TRUE, envir = asNamespace('mieco'))),
      logical(1)))
  }

  list(
    class         = cls,
    kind          = result_kind(cls),
    plot          = has('plot'),
    as_data_frame = has('as.data.frame') || 'data.frame' %in% cls,
    predict       = has('predict') )
}

# ?mieco_kinds: the parent class that makes a result's kind.
result_kind <- function (cls) {
  kinds <- c(
    mieco_dist = 'distances', mieco_ord = 'ordination', mieco_test = 'test',
    mieco_alpha = 'alpha values', mieco_alpha_test = 'alpha test',
    mieco_da = 'differential abundance', mieco_features = 'feature table',
    mieco_types = 'types', mieco_model = 'model' )
  hit <- intersect(cls, names(kinds))
  if (length(hit)) unname(kinds[[hit[[1L]]]]) else NULL
}

# For a method of a wrapper: the wrapper and the method's id.
schema_wrapper <- function (fn) {
  for (from in c('dist_ords', 'count_ords', 'dist_tests', 'alpha_tests', 'da_tests',
                 'feature_assocs', 'zero_replacements', 'batch_corrections')) {
    df  <- registry_rows(from)
    ids <- vapply(df$id, function (id) paste0('', registry_fn(from, id)), '')
    if (fn %in% ids)
      return (list(
        wrapper = WRAPPERS$wrapper[WRAPPERS$lister == paste0('list_', from)][1L],
        id      = df$id[[match(fn, ids)]] ))
  }
  NULL
}



#' Describe mieco's Functions for Other Programs
#'
#' A machine-readable description of what each mieco function returns and
#' what each of its arguments accepts: its type, its fixed choices (or the
#' registry they come from), its numeric limits, whether `NULL` is allowed
#' and what it means, and where choices that depend on the data come from
#' (columns of `data`, levels of `groups`, features, tree tips). A program
#' that builds on mieco, such as a web interface, can draw an input control
#' for every argument from it and check a request with [mieco_check()]
#' without calling the function.
#'
#' @param fn  The name of a function, such as `"da_test"` or
#'        `"plot.mieco_ord"` (a `plot()` method). `NULL` (the default)
#'        describes every exported function and every `plot()` method.
#'
#' @return With `fn`, one entry, a list. Without, a named list of entries,
#'   one per function, so that `names(mieco_schema())` lists the functions
#'   described. Every entry is made of lists, character, numeric and
#'   logical vectors, and `NULL`s only, so that any JSON library writes it
#'   (jsonlite's `toJSON(x, auto_unbox = TRUE, null = "null")`, for
#'   instance).
#'
#' @section Entries:
#'
#' Each entry has:
#'
#' * `fn`: The function's name.
#' * `returns`: What it returns: `class`, the result's classes, its own
#'   first; `kind`, its kind from [mieco_kinds] (absent for a result that
#'   has none); and `plot`, `as_data_frame` and `predict`, whether those
#'   methods exist for it. For a `plot()` method, `kind` is `"plot"`.
#' * `input`: The type of the first argument, when it is an R object:
#'   `"counts"`, `"dist"`, `"alpha"`, `"result"`, ....
#' * `wrapper`: For a method that a wrapper runs: the `wrapper` (such as
#'   `"da_test"`) and the method's `id` there.
#' * `rules`: Constraints between arguments, when there are any: `one_of`
#'   (exactly one of these is set), `any_of` (at least one is), or `when`
#'   (conditions, as for an argument) with `requires` (these must then be
#'   set) or `forbids` (these must then be `NULL`).
#' * `params`: One entry per argument, in the order of [formals()].
#'
#' @section Arguments:
#'
#' Every argument has `name`, `type` and `desc`, the first sentence of its
#' text in the help page. The other fields are there only when they apply.
#'
#' * `type`: One of:
#'   - `"logical"`, `"integer"`, `"number"`, `"string"`;
#'   - `"choice"`: one of `choices`;
#'   - `"samples"`: one value per sample, given as the name of a column of
#'     `data` (whose kind `class` gives: `"categorical"`, `"numeric"` or
#'     `"any"`) or as the values;
#'   - `"columns"`: names of columns of `data`;
#'   - `"features"`: features of the count table, by name, (1-based)
#'     index, or a logical vector;
#'   - `"levels"`: values of the column that the argument named in `of`
#'     names, such as `contrast`'s two groups;
#'   - `"model"`: a model formula, which [mieco_check()] also builds from
#'     parts (see "Models");
#'   - `"counts"`, `"dist"`, `"tree"`, `"ordination"`, `"alpha"` (alpha
#'     diversity values), `"result"` (a result of another function),
#'     `"table"`, `"list"`, `"function"`, `"metadata"`, `"object"`,
#'     `"dots"` (`...`): R objects, which a program supplies itself
#'     (`r_only`).
#' * `required`: `TRUE` when the argument has no default.
#' * `default`: The default, when it is a value. For a `"choice"` whose
#'   default lists the choices, as [match.arg()] reads it, the first.
#' * `default_expr`, `default_note`: A default that is an expression, such
#'   as `n_cpus()`, and what it means.
#' * `null`: Present when `NULL` is accepted: what it means (the sentence
#'   of the help text that says so, where there is one).
#' * `choices`: The fixed choices, or, for a method, metric or
#'   normalization chosen by name, the rows of its registry
#'   ([list_methods()], [list_metrics()], [list_norms()]), each a list of
#'   the registry's columns with `fn`, the function that runs it (`NA` for
#'   a normalization). `from` then names the registry. Matching ignores
#'   case and accepts an unambiguous prefix (and, for a registry, its
#'   aliases).
#' * `min`, `max`, `exclusive_min`, `exclusive_max`: Numeric limits,
#'   inclusive unless the `exclusive_` field is `TRUE`.
#' * `max_n`: How many values may be given; absent, any number.
#' * `class`: For `"samples"` and `"columns"`, the kind of column.
#' * `of`: For `"levels"`, the argument whose column they are levels of.
#' * `forms`: Other forms the argument accepts: `"logical"`, `"integer"`,
#'   `"number"`, `"string"`, `"choice"`, `"values"`, `"columns"`,
#'   `"features"`, `"matrix"`, `"table"`, `"list"`, `"function"`,
#'   `"formula"`, `"dist"`, `"counts"`, `"tree"`, `"ordination"`,
#'   `"result"`.
#' * `model`: For `"model"`: which parts the function accepts (see
#'   "Models").
#' * `to`: For the `...` of a wrapper: the argument that chooses the method
#'   whose own arguments `...` takes, as listed by `mieco_schema()` for the
#'   method's `fn`.
#' * `r_only`: `TRUE` when only an R caller can give it: an R object, or a
#'   setting of the host, such as `cpus`. [mieco_check()] refuses it.
#' * `when`: Conditions under which the argument has any effect, all of
#'   which must hold: each names a `param` and `is` (its value is one of
#'   these) or `not_null`.
#' * `note`: Anything else a caller needs to know.
#'
#' @section Models:
#'
#' An argument of type `"model"` is a one-sided formula over the columns of
#' `data`, such as `~ status * age + (1 | subject)`. Its `model` field says
#' what the function accepts beyond fixed terms and their interactions:
#' `random` (`"none"`, `"intercept"` for one random intercept such as
#' `(1 | subject)`, or `"slopes"` for random slopes of one numeric
#' variable too, such as `(day | subject)`), `condition` (whether
#' `Condition()` terms, partialled out first, are accepted) and `splines`
#' (whether natural spline terms, `splines::ns(day, 3)`, are). A web form
#' can give [mieco_check()] the parts instead of a formula:
#'
#' ```
#' list(
#'   terms        = c("status", "age"),
#'   interactions = list(c("status", "age")),
#'   splines      = list(list(var = "day", df = 3)),
#'   random       = list(group = "subject", slope = "day", correlated = TRUE),
#'   condition    = "batch" )
#' ```
#'
#' @seealso [mieco_check()] to check a request; [list_wrappers()] and
#'   [list_methods()] for the methods each wrapper runs.
#'
#' @export
#' @examples
#'     x <- mieco_schema('beta_div')
#'     x$returns
#'     vapply(x$params, `[[`, '', 'type')
#'
#'     # The metrics, with their registry's columns.
#'     metric <- x$params[[2]]
#'     metric$choices[[1]][c('id', 'name', 'phylo')]
#'
#'     # Every function described.
#'     length(mieco_schema())
#'
mieco_schema <- function (fn = NULL) {

  if (is.null(fn)) {
    fns <- schema_functions()
    return (stats::setNames(lapply(fns, schema_entry), fns))
  }

  schema_check_fn(fn)
  schema_entry(fn)
}



#' Check a Request Against mieco's Function Descriptions
#'
#' Checks the arguments of a call of a mieco function against its
#' [mieco_schema()] entry, without running it, so that a program can
#' refuse a bad request before passing it on, with a message that names
#' the argument and what it accepts. The function itself still checks its
#' arguments when it runs: `mieco_check()` catches what can be known from
#' the arguments and a summary of the data.
#'
#' @param fn  The name of a function described by [mieco_schema()].
#'
#' @param args  A named list of the arguments to check, as they would be
#'        passed to `fn`, such as one read from JSON. Arguments not given
#'        take their defaults. Arguments that only an R caller can give
#'        (`r_only` in the schema: the data, `cpus`, ...) are refused.
#'
#' @param data  What is known of the data: `NULL` (the default) for
#'        nothing, so that only the arguments themselves are checked; a
#'        data frame of sample metadata; or a list with any of `columns`
#'        (named by column, each a list with `class`, `"numeric"` or
#'        `"categorical"`, and for a categorical column its `levels`),
#'        `features` (the feature names), `tips` (the tree's tip labels) and
#'        `n_samples`, which can come from JSON.
#'
#' @return The arguments in `args`, as the function would read them: a
#'   method, metric or normalization's name replaced by its id
#'   (`"Mann-Whitney"` by `"da_wilcoxon"`), a choice's prefix by the choice, whole
#'   numbers as integers, and a model given as parts by its formula, as a
#'   string. An invalid argument is an error of class `mieco_input_error`
#'   whose `arg` names it.
#'
#' @details
#'
#' The checks: each argument's type, number of values, choices and limits;
#' column names against `data`, and their kind; levels; features; whether
#' a model's parts are ones the function accepts; and the `rules` between
#' arguments. For a wrapper, such as [da_test()], arguments beyond its own
#' are checked against the chosen method's entry. A phylogenetic metric or
#' method with no tree is left to the function, which knows whether the
#' data carry one.
#'
#' @seealso [mieco_schema()]
#'
#' @export
#' @examples
#'     meta <- data.frame(status = c('a', 'b', 'a', 'b'), age = c(30, 41, 52, 63))
#'
#'     mieco_check('da_test', list(test = 'Mann-Whitney', groups = 'status'), meta)
#'
#'     mieco_check('alpha_lm', list(
#'       formula = list(terms = c('status', 'age'), interactions = list(c('status', 'age'))) ), meta)
#'
#'     try(mieco_check('pcoa', list(correction = 'none', n_axes = 0)))
#'
mieco_check <- function (fn, args = list(), data = NULL) {

  schema_check_fn(fn)

  if (!is.list(args) || is.data.frame(args))
    stop_input('`args` must be a named list.', arg = 'args')
  if (length(args) && (is.null(names(args)) || !all(nzchar(names(args)))))
    stop_input('Every element of `args` must be named.', arg = 'args')
  if (anyDuplicated(names(args)))
    stop_input('`args` names ', paste0('`', unique(names(args)[duplicated(names(args))]), '`', collapse = ', '),
               ' more than once.', arg = 'args')

  entry <- schema_entry(fn)
  specs <- stats::setNames(entry$params, vapply(entry$params, `[[`, '', 'name'))
  info  <- schema_data(data)

  # Arguments that `...` passes to a wrapper's method: that method's specs.
  dots  <- specs[['...']]
  extra <- setdiff(names(args), names(specs))
  if (length(extra) && !is.null(dots$to) && !is.null(args[[dots$to]])) {
    sel    <- specs[[dots$to]]
    id     <- schema_value(dots$to, sel, args[[dots$to]], args, info)
    method <- registry_fn(sel$from, id)
    if (!is.na(method)) {
      mspecs <- schema_entry(method)$params
      mspecs <- stats::setNames(mspecs, vapply(mspecs, `[[`, '', 'name'))
      for (nm in intersect(extra, names(mspecs))) specs[[nm]] <- mspecs[[nm]]
      extra <- setdiff(extra, names(mspecs))
    }
  }
  if (length(extra))
    stop_input(
      '`', fn, '()` has no argument ', paste0('`', extra, '`', collapse = ', '), '.',
      arg = extra[[1L]] )

  r_only <- names(args)[vapply(specs[names(args)], function (s) isTRUE(s$r_only), logical(1))]
  if (length(r_only))
    stop_input(
      paste0('`', r_only, '`', collapse = ', '), ' can only be given by an R caller.',
      arg = r_only[[1L]] )

  for (nm in names(specs)) {
    s <- specs[[nm]]
    if (isTRUE(s$required) && !isTRUE(s$r_only) && !hasName(args, nm))
      stop_input('`', fn, '()` needs `', nm, '`.', arg = nm)
  }

  out <- list()
  for (nm in names(args))
    out[nm] <- list(schema_value(nm, specs[[nm]], args[[nm]], args, info))

  schema_rules(entry$rules, out, specs)
  out
}


# `fn` must name a function the schema describes.
schema_check_fn <- function (fn) {
  if (!is.character(fn) || length(fn) != 1L || is.na(fn))
    stop_input('`fn` must be the name of a function.', arg = 'fn')
  if (!fn %in% schema_functions())
    stop_input(
      '`', fn, '` is not a function that mieco_schema() describes: see ',
      '`names(mieco_schema())`.', arg = 'fn' )
  invisible()
}


# What mieco_check() knows of the data: list(columns, features, tips,
# n_samples), each NULL when unknown.
schema_data <- function (data) {

  if (is.null(data)) return (list())

  if (is.data.frame(data)) {
    cols <- lapply(data, function (v) {
      if (is.numeric(v)) list(class = 'numeric')
      else list(class = 'categorical', levels = if (is.factor(v)) levels(v) else sort(unique(as.character(v[!is.na(v)]))))
    })
    return (list(columns = cols, n_samples = nrow(data)))
  }

  if (!is.list(data) || is.null(names(data)) ||
      !all(names(data) %in% c('columns', 'features', 'tips', 'n_samples')))
    stop_input(
      '`data` must be NULL, a data frame of sample metadata, or a list with ',
      '`columns`, `features`, `tips` and `n_samples`.', arg = 'data' )

  cols <- data$columns
  if (!is.null(cols) && (!is.list(cols) || is.null(names(cols))))
    stop_input('`data$columns` must be a list named by column.', arg = 'data')
  for (nm in names(cols))
    if (!identical(cols[[nm]]$class, 'numeric') && !identical(cols[[nm]]$class, 'categorical'))
      stop_input('`data$columns$', nm, '$class` must be "numeric" or "categorical".', arg = 'data')

  list(
    columns   = cols,
    features  = if (!is.null(data$features)) as.character(unlist(data$features)),
    tips      = if (!is.null(data$tips))     as.character(unlist(data$tips)),
    n_samples = if (!is.null(data$n_samples)) as.integer(data$n_samples) )
}



#------------------------------------------------------------------------------
# Check one value against its spec; return it as the function would read
# it. `args` are all the arguments given (for `levels`), `info` what is
# known of the data.
#------------------------------------------------------------------------------
schema_value <- function (name, spec, value, args, info) {

  bad <- function (...) stop_input('`', name, '` ', ..., arg = name)

  if (is.null(value)) {
    if (is.null(spec$null)) bad('must not be NULL.')
    return (NULL)
  }

  # JSON arrays come as lists of single values.
  if (is.list(value) && !spec$type %in% c('model', 'list') &&
      length(value) && all(vapply(value, function (v) is.atomic(v) && length(v) == 1L, logical(1))) &&
      !(spec$type == 'features' && 'list' %in% spec$forms))
    value <- unlist(value, use.names = FALSE)

  n    <- length(value)
  maxn <- spec[['max_n']]
  if (!is.null(maxn) && n > maxn && !is.list(value) && spec$type != 'samples')
    bad('takes at most ', maxn, ' value', if (maxn > 1) 's', ', not ', n, '.')

  checked <- tryCatch(
    schema_type(name, spec$type, spec, value, args, info),
    mieco_input_error = function (e) e )
  if (!inherits(checked, 'error')) return (checked)

  # Another form the argument accepts.
  for (form in spec$forms) {
    if (form == spec$type) next
    v <- tryCatch(schema_type(name, form, spec, value, args, info), mieco_input_error = function (e) e)
    if (!inherits(v, 'error')) return (v)
  }

  if (length(spec$forms))
    checked$message <- paste0(
      checked$message, ' It may also be: ',
      paste(setdiff(spec$forms, spec$type), collapse = ', '), '.' )
  stop(checked)
}


schema_type <- function (name, type, spec, value, args, info) {

  bad  <- function (...) stop_input('`', name, '` ', ..., arg = name)
  cols <- info$columns

  switch(
    type,

    logical = {
      if (!is.logical(value) || anyNA(value) || !length(value)) bad('must be TRUE or FALSE.')
      value
    },

    integer = ,
    number = {
      if (!is.numeric(value) || anyNA(value) || !length(value)) bad('must be a number.')
      if (type == 'integer' && any(is.finite(value) & value %% 1 != 0)) bad('must be a whole number.')
      schema_limits(name, spec, value)
      if (type == 'integer' && all(is.finite(value)) && all(abs(value) <= .Machine$integer.max))
        value <- as.integer(value)
      value
    },

    string = {
      if (!is.character(value) || anyNA(value) || !length(value)) bad('must be a character string.')
      value
    },

    choice = schema_choice(name, spec, value),

    values = {
      if (!is.atomic(value) || !length(value)) bad('must be a vector of values.')
      if (!is.null(info$n_samples) && length(value) != info$n_samples)
        bad('must have one value per sample (', info$n_samples, '), not ', length(value), '.')
      value
    },

    # Column names, or one value per sample: names when they are all
    # columns (or, with no columns known, few enough).
    samples = {
      ns   <- info$n_samples
      maxn <- spec[['max_n']] %||% Inf
      as_columns <- is.character(value) && !anyNA(value) && (
        if (!is.null(cols)) all(value %in% names(cols)) || is.null(ns) || length(value) != ns
        else length(value) <= maxn && (is.null(ns) || length(value) != ns) )
      if (as_columns) {
        if (length(value) > maxn) bad('names at most ', maxn, ' column', if (maxn > 1) 's', '.')
        schema_columns(name, spec, value, cols)
      }
      else schema_type(name, 'values', spec, value, args, info)
    },

    columns = {
      if (!is.character(value) || anyNA(value) || !length(value)) bad('must name columns of `data`.')
      schema_columns(name, spec, value, cols)
    },

    features = {
      nf <- length(info$features)
      if (is.character(value)) {
        if (nf && length(miss <- setdiff(value, info$features)))
          bad('names features that the data don\'t have: ', paste(utils::head(miss, 5), collapse = ', '), '.')
      }
      else if (is.numeric(value)) {
        if (anyNA(value) || any(value %% 1 != 0) || any(value < 1) || (nf && any(value > nf)))
          bad('must be feature indices', if (nf) paste0(', from 1 to ', nf), '.')
        value <- as.integer(value)
      }
      else if (is.logical(value)) {
        if (anyNA(value) || (nf && length(value) != nf))
          bad('as a logical vector, must have one value per feature', if (nf) paste0(' (', nf, ')'), '.')
      }
      else bad('must be feature names, indices or a logical vector.')
      value
    },

    levels = {
      of  <- args[[spec$of]]
      lev <- if (is.character(of) && length(of) == 1L) cols[[of]]$levels
      if (!is.atomic(value) || anyNA(value)) bad('must be values of `', spec$of, '`.')
      if (length(lev) && length(miss <- setdiff(as.character(value), lev)))
        bad('must be values of `', spec$of, '` ("', of, '": ', paste(lev, collapse = ', '),
            '), not ', paste(miss, collapse = ', '), '.')
      value
    },

    model = schema_model(name, spec, value, cols),

    formula = {
      if (inherits(value, 'formula')) return (value)
      if (!is.character(value) || length(value) != 1L || !grepl('~', value, fixed = TRUE))
        bad('must be a formula.')
      value
    },

    list = {
      if (!is.list(value)) bad('must be a list.')
      value
    },

    # R objects, which only reach here as forms of another argument.
    matrix = , table = {
      if (!is.matrix(value) && !is.data.frame(value)) bad('must be a matrix or data frame.')
      value
    },
    'function' = {
      if (!is.function(value)) bad('must be a function.')
      value
    },
    dist = {
      if (!inherits(value, 'dist') && !is.matrix(value)) bad('must be distances.')
      value
    },
    counts = , tree = , ordination = , result = , alpha = , object = , metadata = , dots = value,

    stop_mieco('Internal error: unknown schema type "', type, '".')
  )
}


`%||%` <- function (a, b) if (is.null(a)) b else a


# Numeric limits.
schema_limits <- function (name, spec, value) {
  lo <- spec[['min']]
  hi <- spec[['max']]
  lo_x <- isTRUE(spec[['exclusive_min']])
  hi_x <- isTRUE(spec[['exclusive_max']])
  below <- !is.null(lo) && any(if (lo_x) value <= lo else value < lo)
  above <- !is.null(hi) && any(if (hi_x) value >= hi else value > hi)
  if (below || above) {
    range <- if (!is.null(lo) && !is.null(hi))
      paste0(if (lo_x) 'greater than ' else 'at least ', lo, ' and ', if (hi_x) 'less than ' else 'at most ', hi)
    else if (!is.null(lo)) paste0(if (lo_x) 'greater than ' else 'at least ', lo)
    else paste0(if (hi_x) 'less than ' else 'at most ', hi)
    stop_input('`', name, '` must be ', range, '.', arg = name)
  }
  invisible()
}


# Column names of `data`, of the right kind.
schema_columns <- function (name, spec, value, cols) {
  if (!is.character(value) || anyNA(value)) stop_input('`', name, '` must name columns of `data`.', arg = name)
  if (is.null(cols)) return (value)
  if (length(miss <- setdiff(value, names(cols))))
    stop_input(
      '`', name, '`: `data` has no column ', paste0('"', miss, '"', collapse = ', '),
      '. Its columns: ', paste(names(cols), collapse = ', '), '.', arg = name )
  if (identical(spec$class, 'numeric')) {
    num <- vapply(cols[value], function (k) identical(k$class, 'numeric'), logical(1))
    if (!all(num))
      stop_input('`', name, '` must name numeric columns: ', paste(value[!num], collapse = ', '), ' is not.', arg = name)
  }
  value
}


# A choice: from a registry, through its matcher; else a fixed choice,
# exactly, ignoring case, or by an unambiguous prefix.
schema_choice <- function (name, spec, value) {

  bad <- function (choices)
    stop_input(
      '`', name, '` must be one of: ', paste(choices, collapse = ', '),
      ', not ', paste0('"', paste(value, collapse = '", "'), '"'), '.', arg = name )

  if (!is.null(spec$from)) {
    ids <- vapply(spec$choices, function (k) paste0('', k$id), '')
    if (!is.character(value) || anyNA(value)) bad(ids)
    return (vapply(value, function (v) {
      id <- tryCatch(SCHEMA_MATCHERS[[spec$from]](v), error = function (e) NULL)
      if (is.null(id) || !id %in% ids) bad(ids)
      id
    }, '', USE.NAMES = FALSE))
  }

  choices <- spec$choices
  if (is.numeric(choices)) {
    if (!is.numeric(value) || anyNA(value) || !all(value %in% choices)) bad(choices)
    return (if (is.integer(choices)) as.integer(value) else value)
  }

  if (anyNA(choices) && length(value) == 1L && is.na(value)) return (NA)
  if (!is.character(value) || anyNA(value)) bad(choices[!is.na(choices)])
  choices <- choices[!is.na(choices)]

  vapply(value, function (v) {
    if (v %in% choices) return (v)
    hit <- choices[tolower(choices) == tolower(v)]
    if (length(hit) != 1L) hit <- choices[startsWith(tolower(choices), tolower(v))]
    if (length(hit) != 1L || !nzchar(v)) bad(choices)
    hit
  }, '', USE.NAMES = FALSE)
}


# A model: a formula (or its string), or its parts. Returns the formula
# as a string.
schema_model <- function (name, spec, value, cols) {

  bad  <- function (...) stop_input('`', name, '` ', ..., arg = name)
  caps <- spec$model
  bt   <- function (x) ifelse(make.names(x) == x, x, paste0('`', x, '`'))

  if (is.list(value) && !inherits(value, 'formula')) {

    ok <- c('terms', 'interactions', 'splines', 'random', 'condition')
    if (length(miss <- setdiff(names(value), ok)) || is.null(names(value)))
      bad('as parts, takes only ', paste(ok, collapse = ', '), '.')
    un <- function (x) as.character(unlist(x))

    terms <- un(value$terms)
    inter <- lapply(value$interactions, un)
    spl   <- value$splines
    rnd   <- value$random
    cond  <- un(value$condition)

    if (length(cond) && !isTRUE(caps$condition)) bad('takes no `condition` terms here.')
    if (length(spl)  && !isTRUE(caps$splines))   bad('takes no spline terms here.')
    if (length(rnd)  && identical(caps$random, 'none')) bad('takes no random effects here.')
    if (length(rnd) && !is.null(rnd$slope) && !identical(caps$random, 'slopes'))
      bad('takes a random intercept only, not random slopes.')

    used <- c(terms, unlist(inter), cond, vapply(spl, function (s) paste0('', s$var), ''),
              rnd$group, rnd$slope)
    schema_columns(name, list(), unique(used), cols)
    if (length(spl) || !is.null(rnd$slope))
      schema_columns(name, list(class = 'numeric'),
                     unique(c(vapply(spl, function (s) paste0('', s$var), ''), rnd$slope)), cols)

    rhs <- c(
      bt(terms),
      vapply(inter, function (x) {
        if (length(x) < 2L) bad(': each interaction joins two or more columns.')
        paste(bt(x), collapse = ':')
      }, ''),
      vapply(spl, function (s) {
        df <- s$df %||% 3
        if (!is.numeric(df) || df < 1 || df %% 1 != 0) bad(': a spline\'s `df` must be a whole number of at least 1.')
        paste0('splines::ns(', bt(s$var), ', ', df, ')')
      }, ''),
      if (length(cond)) paste0('Condition(', paste(bt(cond), collapse = ' + '), ')'),
      if (length(rnd)) {
        if (is.null(rnd$group)) bad(': `random` needs a `group`.')
        paste0('(', if (is.null(rnd$slope)) '1' else bt(rnd$slope),
               if (identical(rnd$correlated, FALSE)) ' || ' else ' | ', bt(rnd$group), ')')
      } )
    if (!length(rhs)) bad('has no terms.')
    return (paste('~', paste(rhs, collapse = ' + ')))
  }

  f <- if (inherits(value, 'formula')) value
       else if (is.character(value) && length(value) == 1L && !is.na(value))
         tryCatch(
           stats::as.formula(if (grepl('~', value, fixed = TRUE)) value else paste('~', value), env = baseenv()),
           error = function (e) bad('is not a formula: ', conditionMessage(e)) )
       else bad('must be a formula, or its parts.')

  txt   <- paste(deparse(f, width.cutoff = 500L), collapse = ' ')
  calls <- all.names(f)
  if (any(calls %in% c('|', '||')) && identical(caps$random, 'none')) bad('takes no random effects here.')
  if ('Condition' %in% calls && !isTRUE(caps$condition)) bad('takes no `Condition()` terms here.')
  if ('ns' %in% calls && !isTRUE(caps$splines)) bad('takes no spline terms here.')

  if (!is.null(cols)) {
    vars <- setdiff(all.vars(if (length(f) == 3L) f[-2L] else f), names(cols))
    if (length(vars))
      bad('names columns that `data` doesn\'t have: ', paste(vars, collapse = ', '), '.')
  }
  txt
}


# The rules between arguments (an entry's `rules`).
schema_rules <- function (rules, args, specs) {

  set <- function (nm) {
    if (hasName(args, nm)) return (!is.null(args[[nm]]))
    !is.null(specs[[nm]]$default)
  }
  holds <- function (w) all(vapply(w, function (c) {
    v <- if (hasName(args, c$param)) args[[c$param]] else specs[[c$param]]$default
    if (!is.null(c$is)) return (length(v) == 1L && isTRUE(v %in% c$is))
    if (isTRUE(c$not_null)) return (!is.null(v))
    TRUE
  }, logical(1)))

  for (r in rules) {
    if (!is.null(r$one_of) && sum(vapply(r$one_of, set, logical(1))) != 1L)
      stop_input('Give exactly one of ', paste0('`', r$one_of, '`', collapse = ', '), '.', arg = r$one_of[[1L]])
    if (!is.null(r$any_of) && !any(vapply(r$any_of, set, logical(1))))
      stop_input('Give at least one of ', paste0('`', r$any_of, '`', collapse = ', '), '.', arg = r$any_of[[1L]])
    if (!is.null(r$when) && holds(r$when)) {
      for (nm in r$requires) if (!set(nm)) stop_input('`', nm, '` is needed here.', arg = nm)
      for (nm in r$forbids)  if (set(nm))  stop_input('`', nm, '` can\'t be given here.', arg = nm)
    }
  }
  invisible()
}
