# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The schema's version, and the shape that it is of.
#
# SCHEMA_VERSION is `schema_version` in every entry of mieco_schema() and in
# schema.json. It goes up by 1 when the schema's SHAPE changes: when a program
# that reads the schema may have to change. That is when
#
#   - a field is added, taken out, or given another name, in an entry or in
#     anything that an entry holds (`returns`, `needs`, a rule, a condition, an
#     argument, a registry's row, ...);
#   - a field holds another type of value than before, or several values where
#     it always held one, or NULL where it never did;
#   - there is another word for an argument's `type` or among its `forms`.
#
# It doesn't change when a function, an argument, a choice, a rule, a registry's
# row or a text is added, taken out or changed: those are what the schema is for.
#
# The shape is stored in tests/full/expected/schema_shape.txt, a line for each
# field. tests/full/build/test-schema_json.r fails when the schema has another,
# and data-raw/schema_json.r doesn't write one under the same version. ?mieco_schema
# ("Version") says what each version changed.
SCHEMA_VERSION <- 1L


# What an R value is: "string", "number", "logical" or "null", and whether there
# can be other than one.
shape_of <- function (x) {
  if (is.null(x)) return ('null')
  what <- if (is.list(x)) 'list' else if (is.character(x)) 'string' else if (is.numeric(x)) 'number' else 'logical'
  c(paste0(what, if (length(x) != 1L && !is.list(x)) 's'), if (!is.list(x) && anyNA(x)) 'missing')
}


# The lines of the shape: "argument.max_n: number".
schema_shape_lines <- function (schema = lapply(stats::setNames(nm = schema_functions()), schema_entry)) {

  seen <- new.env()
  add  <- function (what, x) seen[[what]] <- union(seen[[what]], x)
  # The fields of one object; those that `inside` names are objects, or lists of them.
  object <- function (what, x, inside = list(), any = character(0)) {
    for (f in names(x)) {
      v   <- x[[f]]
      key <- paste0(what, '.', f)
      if (f %in% names(inside)) { add(key, 'object'); inside[[f]](v) }
      else if (f %in% any) add(key, 'any value')
      else add(key, shape_of(v))
    }
  }
  each      <- function (fn) function (l) for (x in l) fn(x)
  named     <- function (what) function (x) add(what, 'strings by name')
  condition <- function (x) {
    if (is.list(x)) object('condition', x, list(any = each(condition)), any = c('is', 'not', 'some', 'none', 'levels_below_samples'))
    else add('condition', "or an argument's name")
  }
  rule      <- function (x) object('rule', lapply(x, function (v) v), list(
    when = each(condition), one_of = each(condition), any_of = each(condition), requires = each(condition), forbids = each(condition) ))
  needs     <- function (x) object('needs', x)
  choice    <- function (x) object('choice', x, list(needs = needs))
  argument  <- function (x) {
    add('argument.type is one of', x$type)
    add('argument.forms has any of', x$forms)
    of <- list(when = each(condition), model = function (m) object('model', m), default_columns = function (d) object('default_columns', d))
    if (!is.null(x$from)) of$choices <- each(choice)
    if (!is.null(x$from)) add('argument.choices', 'or with `from`:')
    object('argument', x, of, any = c('default', if (is.null(x$from)) 'choices'))
  }
  split     <- function (what) function (x) object(what, x, list(args = each(argument), plots = named(paste0(what, '.plots')), one_figure = each(condition)))
  kind      <- function (x) object('kind', x, list(args = each(argument), rules = each(rule), split = split('kind.split')))
  for (e in schema)
    object('entry', e, list(
      returns = function (x) object('returns', x), needs = needs, wrapper = function (x) object('wrapper', x), kinds = each(kind),
      split = split('split'), rules = each(rule), params = each(argument) ))

  keys <- sort(ls(seen, all.names = TRUE), method = 'radix')
  vapply(keys, function (k) paste0(k, ': ', paste(sort(seen[[k]], method = 'radix'), collapse = ', ')), '', USE.NAMES = FALSE)
}

# ... after the version, as they are stored.
schema_shape_text <- function (...) c(paste('version', SCHEMA_VERSION), schema_shape_lines(...))
