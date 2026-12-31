# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# An entry of the schema, made of a function's formals(), the specifications of
# its arguments (specs.r), the registries' rows and the help pages:
# schema_entry(). What the core holds, and mieco_schema() gives, is these
# (src/core/schema_data.c).

# What is made once. (Of the package's own SCHEMA_CACHE only the help pages, which
# rd_page() keeps there.)
SCHEMA_CACHE <- new.env(parent = emptyenv())


#------------------------------------------------------------------------------
# Descriptions of arguments, from the installed help pages.
#
# The text is the roxygen text, as R CMD INSTALL parsed it: nothing is
# copied into R/. A help page that documents several functions may give an
# argument a sentence per function, written "`alpha_lm()`: the model, ...";
# rd_param_text() keeps the part for the function asked about.
#------------------------------------------------------------------------------

# The full text of each argument of `fn`'s help page, named by argument.
# An item documenting several arguments ("x, y") is given to each.
rd_param_texts <- function (fn) {

  key <- paste0('args:', fn)
  if (!is.null(SCHEMA_CACHE[[key]])) return (SCHEMA_CACHE[[key]])

  rd  <- rd_page(fn)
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


# The items of the markdown lists in a page's section `title` (a result's
# plots page, `<page>_plots`, describes the drawing function's arguments in
# its section "Arguments", as "* `name`: text"; a function's page may do
# so in its section "Plots"), named by argument. An item naming several
# arguments ("`a`, `b`: text") is given to each.
rd_section_items <- function (page, title = 'Arguments') {

  key <- paste0('section:', page, ':', title)
  if (!is.null(SCHEMA_CACHE[[key]])) return (SCHEMA_CACHE[[key]])

  rd  <- rd_page(page)
  out <- list()
  for (sec in rd) {
    if (!identical(attr(sec, 'Rd_tag'), '\\section') || length(sec) < 2L) next
    if (!identical(trimws(rd_text(sec[[1L]])), title)) next
    for (node in sec[[2L]]) {
      if (!identical(attr(node, 'Rd_tag'), '\\itemize')) next
      items <- list()
      for (part in node) {
        if (identical(attr(part, 'Rd_tag'), '\\item')) items[[length(items) + 1L]] <- ''
        else if (length(items)) items[[length(items)]] <- paste0(items[[length(items)]], rd_text(part))
      }
      for (txt in items) {
        txt  <- trimws(gsub('\\s+', ' ', txt))
        head <- regmatches(txt, regexpr('^`[^`]+`(?:(?:, | and |, and )`[^`]+`)*: ', txt, perl = TRUE))
        if (!length(head)) next
        nms  <- regmatches(head, gregexpr('(?<=`)[^`]+(?=`)', head, perl = TRUE))[[1L]]
        nms  <- nms[!nms %in% c(', ', ' and ', ', and ')]
        for (nm in nms) if (is.null(out[[nm]])) out[[nm]] <- substring(txt, nchar(head) + 1L)
      }
    }
  }

  SCHEMA_CACHE[[key]] <- out
  out
}


# The part of an argument's text that is about `fn`. Text written for
# several functions has parts that start with the functions they are for,
# "`f()`, `g()`: ...". The part naming `fn` wins; else the text before the
# first such part; else all of it.
rd_param_text <- function (fn, arg, depth = 0L) {
  rd_text_for(rd_param_texts(fn)[[arg]], fn, arg, depth)
}


# The part of `text`, an argument's text, about the functions `who` (the
# first is the one whose text "As `f()`." refers to another's).
rd_text_for <- function (text, who, arg, depth = 0L) {

  if (is.null(text)) return (NULL)
  fn <- who[[1L]]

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

  names <- paste0('`', who, '()`')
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

  # Not named: the text before the parts, else the first part (a plots
  # page names the functions whose results it plots).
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
  # "Default: `NULL`." alone says nothing.
  hit   <- hit[!grepl('^(Default:? *)?`?NULL`?\\.?$', hit)]
  if (length(hit)) hit[[1L]] else NULL
}


# The sentence of a text that says what "auto" chooses, if there is one.
auto_sentence <- function (txt) {
  if (is.null(txt)) return (NULL)
  txt   <- trimws(gsub('\\s+', ' ', txt))
  sents <- regmatches(txt, gregexpr('[^.]*(?:\\.(?![ ]|$)[^.]*)*(?:\\.|$)', txt, perl = TRUE))[[1L]]
  hit   <- grep('"auto"', trimws(sents), value = TRUE, fixed = TRUE)
  hit   <- hit[!grepl('^Default', hit)]
  if (length(hit)) hit[[1L]] else NULL
}



#------------------------------------------------------------------------------
# The functions described: every export. (The S3 methods for `mieco`
# results, print() and plot() among them, are not: a program calls the
# plot_*() functions.)
#------------------------------------------------------------------------------
schema_functions <- function () {

  if (!is.null(SCHEMA_CACHE$fns)) return (SCHEMA_CACHE$fns)

  ns   <- asNamespace('mieco')
  exps <- sort(getNamespaceExports(ns), method = 'radix')
  exps <- exps[vapply(exps, function (f) is.function(get(f, ns)), logical(1))]

  SCHEMA_CACHE$fns <- exps
  SCHEMA_CACHE$fns
}


# The function itself: an export, or the drawing function of a kind of
# result (plot_mieco_<kind>).
schema_fun <- function (fn) get(fn, envir = asNamespace('mieco'), mode = 'function')



#------------------------------------------------------------------------------
# Plots. Each plot_<type>() function (PLOT_NAMES) draws every kind of result
# whose drawing function, plot_mieco_<kind>(x, type = , ...), has that
# plot; the arguments after `x` are that function's.
#------------------------------------------------------------------------------

# The kinds of result that have a drawing function, in order.
plot_kinds <- function () {
  if (!is.null(SCHEMA_CACHE$kinds)) return (SCHEMA_CACHE$kinds)
  ns <- asNamespace('mieco')
  dr <- grep('^plot_mieco_', ls(ns, all.names = TRUE), value = TRUE)
  dr <- dr[vapply(dr, function (f) is.function(get(f, ns)), logical(1))]
  SCHEMA_CACHE$kinds <- sort(sub('^plot_mieco_', '', dr), method = 'radix')
  SCHEMA_CACHE$kinds
}


# Every plot a kind of result can have, the default first: its drawing
# function's `type` values, or, for one that draws one thing, its plot in
# MIECO_PLOTS. A result lists those it has in `attr(x, ".mieco")$plots`.
kind_plots <- function (kind) {
  f  <- formals(schema_fun(paste0('plot_mieco_', kind)))
  ty <- if ('type' %in% names(f)) tryCatch(eval(f$type, baseenv()), error = function (e) NULL)
  if (is.character(ty) && length(ty)) return (ty)
  as.character(MIECO_PLOTS[[kind]])
}


# The kinds that `plot` (a name of PLOT_NAMES) draws.
plot_kinds_of <- function (plot) {
  plot_kinds()[vapply(plot_kinds(), function (k) plot %in% kind_plots(k) || plot_split_only(k, plot), logical(1))]
}

# Whether `plot` draws only split results of kind `kind` (the dot chart of
# distance tests).
plot_split_only <- function (kind, plot) kind %in% split_kinds() && plot %in% split_own_plots(kind)


# The plot that an exported function draws for results: 'scatter' for
# plot_scatter(); NULL for a function that is not one of PLOT_NAMES.
schema_plot <- function (fn) {
  if (!startsWith(fn, 'plot_')) return (NULL)
  p <- substring(fn, 6L)
  if (p %in% PLOT_NAMES) p
}


# The help page that describes a kind's plots and their arguments.
plot_page <- function (kind) {
  pg <- PLOT_PAGES[[kind]]
  if (is.null(pg)) pg <- paste0(kind, '_plots')
  pg
}


# The functions whose results are of `kind` (FN_RETURNS).
kind_fns <- function (kind) {
  names(FN_RETURNS)[vapply(FN_RETURNS, function (r) kind %in% r$kind, logical(1))]
}


# The text of argument `arg` of the drawing function of `kind`, for the
# plot `plot`: from the section "Arguments" (or "Plots") of its page, else
# from the page's arguments; else, for `...`, from the plot_*() functions'
# page.
plot_arg_text <- function (kind, arg, plot) {
  fn   <- paste0('plot_', plot)
  pg   <- plot_page(kind)
  text <- rd_section_items(pg, 'Arguments')[[arg]]
  if (is.null(text)) text <- rd_section_items(pg, 'Plots')[[arg]]
  if (is.null(text)) text <- rd_param_texts(pg)[[arg]]
  # "As for an ordination (see ord_plots)": that page's text.
  if (!is.null(text) && startsWith(text, 'As for an ordination'))
    text <- rd_section_items('ord_plots', 'Arguments')[[arg]]
  if (is.null(text) && arg == '...') return (rd_param_text(fn, '...'))
  rd_text_for(text, c(fn, kind_fns(kind)), arg)
}


# The arguments that a kind's drawing function takes for `plot`, as schema
# params (their `when` on `type` decides which apply, and is dropped).
plot_kind_args <- function (kind, plot) {
  drawer <- paste0('plot_mieco_', kind)
  fmls   <- formals(schema_fun(drawer))
  out    <- list()
  for (nm in setdiff(names(fmls), c('x', 'type'))) {
    p <- schema_param(drawer, nm, fmls[[nm]], plot = plot, text = plot_arg_text(kind, nm, plot))
    if (!is.null(p)) out[[length(out) + 1L]] <- p
  }
  out
}


# An entry's `kinds`: for each kind of result that the plot draws, the
# page that describes it, whether the plot is the kind's default, and the
# arguments.
plot_entry_kinds <- function (plot) {
  kinds <- plot_kinds_of(plot)
  stats::setNames(lapply(kinds, function (k) Filter(Negate(is.null), list(
    page    = plot_page(k),
    default = identical(kind_plots(k)[[1L]], plot),
    plots   = kind_plots(k),
    args    = rules_as_when(KIND_RULES[[k]], plot_kind_args(k, plot)),
    rules   = KIND_RULES[[k]],
    split   = schema_kind_split(k, plot),
    split_only = if (plot_split_only(k, plot)) TRUE ))), kinds)
}


# The kinds of result of the functions that take `split`.
split_kinds <- function () unique(unlist(lapply(FN_RETURNS[names(SPLIT_FNS)], `[[`, 'kind')))

# How `plot` shows a split result of kind `kind` (`shows`: 'panels' or
# 'combined'), the axes its panels share by default, and the arguments it
# takes for it. NULL when it can't, or when no function makes one yet.
schema_kind_split <- function (kind, plot) {
  tier <- if (kind %in% split_kinds()) split_plot_tier(kind, plot) else 'none'
  if (tier == 'none') return (NULL)
  Filter(Negate(is.null), list(
    shows       = tier,
    shared_axes = if (tier == 'panels') split_axes(kind, plot),
    one_figure  = if (tier == 'panels') SPLIT_ONE_FIGURE[[kind]],
    args        = schema_split_args(plot, tier == 'combined', result = TRUE) ))
}

# A function's `split`: how many columns it takes, whether it has p-values
# to adjust over the levels, and how each plot of its results shows them.
# NULL for a function that doesn't take it.
schema_split <- function (fn) {
  # A function that goes through the levels of a split ordination.
  follows <- isTRUE(SPLIT_FNS[[fn]]$follows)
  if (!follows && !'split' %in% names(formals(schema_fun(fn)))) return (NULL)
  kind  <- FN_RETURNS[[fn]]$kind
  # The functions that draw the levels themselves.
  if (is.null(kind)) {
    shows <- SPLIT_DRAWERS[[fn]]
    plot  <- sub('^plot_', '', fn)
    return (c(
      list(max_columns = 1L, adjust = FALSE, plots = stats::setNames(list(shows), plot)),
      if (shows == 'panels') list(shared_axes = SPLIT_DRAWER_AXES[[fn]]),
      list(args = schema_split_args(plot, shows == 'combined')) ))
  }
  plots <- c(split_own_plots(kind), plots_of(kind))
  shows <- vapply(stats::setNames(nm = plots), function (p) split_plot_tier(kind, p), '')
  c(if (follows) list(follows = SPLIT_FNS[[fn]]$input), list(
    max_columns = if (follows) 0L else 1L,
    adjust      = length(SPLIT_FNS[[fn]]$tables) > 0L || fn %in% setdiff(names(WRAPPER_REGISTRY), c('dist_ord', 'count_ord')),
    plots       = as.list(shows[shows != 'none']) ))
}

# The arguments that a figure of panels takes beside its plot's own. Of a
# `result`, the levels to draw are in its table of levels, whose first column
# has the split column's name.
schema_split_args <- function (plot, combined = FALSE, result = FALSE) {
  fmls <- formals(plot_split)[SPLIT_PLOT_ARGS]
  if (combined) fmls$shared_axes <- NULL
  text <- rd_section_items('mieco_split', 'Plots')
  unname(lapply(stats::setNames(nm = names(fmls)), function (nm) {
    p <- schema_param('plot_split', nm, fmls[[nm]], plot = plot, text = text[[nm]])
    if (result && nm == 'panels') p[c('choices_in', 'choices_part')] <- list(1L, 'levels')
    p[intersect(SCHEMA_FIELDS, names(p))]
  }))
}



#------------------------------------------------------------------------------
# A formal's spec: its name's, changed by the function's own (FN_PARAMS).
# NULL when it has none, which the tests report.
#------------------------------------------------------------------------------
schema_spec <- function (fn, name) {

  spec <- PARAM_SPECS[[name]]
  if (!is.null(schema_plot(fn))) {
    if (name == 'x') spec <- RESULT
    if (name == '...') spec$to <- names(formals(schema_fun(fn)))[[1L]]
  }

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
  'gradients'         = function () list_gradients(),
  'wrappers'          = function () list_wrappers() )

# `subset`: the ids to keep, or a function that gives them.
registry_rows <- function (from, subset = NULL) {
  df <- SCHEMA_REGISTRIES[[from]]()
  # (Two of its columns are made of the specifications: of these ones, not of what
  # the installed package's core still has.)
  if (!is.null(df$continuous)) {
    comp <- method_info_computed(
      df, from, if (is.null(df$design)) rep('none', nrow(df)) else df$design,
      if (is.null(df$groups)) rep(NA_character_, nrow(df)) else df$groups, spec_of = schema_spec )
    df$continuous <- comp$continuous
    df$random     <- comp$random
  }
  if (from == 'wrappers') df$id <- df$wrapper
  if (is.function(subset)) subset <- subset()
  if (!is.null(subset)) df <- df[df$id %in% subset, , drop = FALSE]
  df
}

# The other names a registry's method is known by, which its matcher
# takes (lower case, letters only, as the matchers compare names; "aldex"
# for dirmult_ttest(), "adonis" for permanova()): its table's `alt_ids`,
# and the DA tests' aliases with digits (DA_DIGIT_ALIASES). A character
# vector, empty for none. For a search box: a query is compared after the
# same folding (tolower, letters only).
REGISTRY_TABLES <- c(
  'metrics:alpha' = 'METRICS', 'metrics:beta' = 'METRICS', norms = 'NORMS',
  dist_ords = 'ORDINATIONS', count_ords = 'COUNT_ORDS', dist_tests = 'DIST_TESTS',
  alpha_tests = 'ALPHA_TESTS', da_tests = 'DA_TESTS', feature_assocs = 'FEATURE_ASSOCS',
  zero_replacements = 'ZERO_REPLACEMENTS', batch_corrections = 'BATCH_CORRECTIONS' )
registry_aliases <- function (from, id) {
  tab <- REGISTRY_TABLES[from]
  if (is.na(tab)) return (character(0))
  df  <- get(tab, envir = asNamespace('mieco'))
  alt <- df$alt_ids[match(id, df$id)]
  out <- if (length(alt) && !is.na(alt)) strsplit(trimws(alt), '[[:space:]]+')[[1L]] else character(0)
  if (from == 'da_tests') out <- c(out, names(DA_DIGIT_ALIASES)[DA_DIGIT_ALIASES == id])
  unique(out[nzchar(out)])
}


# A registry's rows as choices: one list per row, with `fn`, `aliases`
# (registry_aliases()), and `needs`
# (what the method needs of the data, where it needs anything:
# choice_needs()). The columns that list settings (`settings`,
# `default_settings`) are character vectors.
REGISTRY_LISTS <- c('settings', 'default_settings', 'colors')
registry_choices <- function (from, subset = NULL) {
  df <- registry_rows(from, subset)
  lapply(seq_len(nrow(df)), function (i) {
    row <- lapply(df[i, , drop = FALSE], function (v) if (is.factor(v)) as.character(v) else v)  # nocov: factors under R < 4.0's stringsAsFactors only
    row <- lapply(row, unname)
    for (nm in intersect(REGISTRY_LISTS, names(row)))
      row[[nm]] <- if (is.na(row[[nm]])) character(0) else trimws(strsplit(row[[nm]], ',', fixed = TRUE)[[1L]])
    row <- c(row, list(fn = registry_fn(from, df$id[[i]])))
    row$aliases <- registry_aliases(from, df$id[[i]])
    needs <- choice_needs(row)
    if (length(needs)) row$needs <- needs
    row
  })
}



# When the `pseudocount` of a function with a `norm` has an effect: when
# the norm takes logs (`list_norms()`'s `pseudocount`; of the norms the
# function offers), or, for a wrapper,
# when its method takes logs itself: those of its choices whose function
# has a `pseudocount` and no `norm` (such as aitchison()).
pseudocount_when <- function (fn) {
  # The norms this function offers (its `norm`'s `subset`).
  norms   <- registry_rows('norms', schema_spec(fn, 'norm')$subset)
  by_norm <- when_is('norm', norms$id[as.logical(norms$pseudocount)])
  for (sel in intersect(c('metric', 'method', 'test'), names(formals(schema_fun(fn))))) {
    from <- schema_spec(fn, sel)$from
    if (is.null(from)) next
    logs <- unlist(lapply(registry_choices(from), function (ch) {
      f <- tryCatch(schema_fun(ch$fn), error = function (e) NULL)
      if (!is.null(f) && 'pseudocount' %in% names(formals(f)) && !'norm' %in% names(formals(f))) ch$id
    }))
    if (length(logs)) return (list(when_any(by_norm, when_is(sel, logs))))
  }
  list(by_norm)
}


#------------------------------------------------------------------------------
# One function's entry.
#------------------------------------------------------------------------------

# The order of an argument's fields in an entry.
SCHEMA_FIELDS <- c(
  'name', 'type', 'desc', 'required', 'default', 'default_expr', 'default_note',
  'null', 'default_columns', 'auto', 'choices', 'from', 'choices_in', 'choices_part', 'choices_not', 'choices_attr', 'min', 'max', 'exclusive_min', 'exclusive_max',
  'min_n', 'max_n', 'class', 'of', 'forms', 'model', 'to', 'vary', 'via', 'r_only', 'when', 'methods', 'made_by', 'note' )

SCALAR_TYPES <- c('logical', 'integer', 'number', 'string', 'choice')


#   plot, text  For an argument of a kind's drawing function: the plot it
#               is described for (NULL is returned when the spec's `when`
#               on `type` leaves that plot out), and its text.
schema_param <- function (fn, name, fml, plot = NULL, text = NULL) {

  spec <- schema_spec(fn, name)
  if (is.null(spec))
    stop_mieco('Internal error: no schema spec for `', name, '` of `', fn, '()`.')

  # What only some methods' results use in this plot (PLOT_ARG_METHODS'
  # `<kind>:<plot>`).
  if (!is.null(plot)) {
    only <- PLOT_ARG_METHODS[[paste0(sub('^plot_mieco_', '', fn), ':', plot)]][[name]]
    if (!is.null(only)) spec$methods <- only
  }

  # A drawing function's `type` is the plot, which the plot_*() function
  # chose: conditions on it say which plots the argument is for.
  if (!is.null(plot) && length(spec$when)) {
    on_type <- vapply(spec$when, function (w) identical(w$param, 'type'), logical(1))
    for (w in spec$when[on_type]) if (!plot %in% w$is) return (NULL)
    spec$when <- if (any(!on_type)) spec$when[!on_type]  # nocov: no argument has a condition on `type` and another
  }

  # The most that an argument that counts may be (validate.r).
  if (is.null(plot) && !startsWith(fn, 'plot_') && is.null(spec[['max']])) spec$max <- count_most(fn, name)

  out  <- list(name = name, type = spec$type)
  if (is.null(plot)) text <- rd_param_text(fn, name)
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
      stop_mieco('Internal error: `', name, '` of `', fn, '()` takes its choices ',  # nocov start: internal error; the validation tier's schema sweep builds every entry
                 'from a default that is not a vector of them.')                     # nocov end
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
    if (is.null(note)) note <- NULL_NOTES[[paste0(fn, '$', name)]]
    if (is.null(note)) note <- NULL_NOTES[[name]]
    out$null <- if (is.null(note)) 'Allowed.' else note  # nocov: no current function reaches this fallback (the validation sweep builds every entry)
  }

  # `pseudocount` is used only where a log is taken, where a function has
  # a `norm` (`pseudocount_when()`).
  if (name == 'pseudocount' && is.null(spec$when) && spec$type == 'number' &&
      'norm' %in% names(formals(schema_fun(fn))))
    spec$when <- pseudocount_when(fn)

  if (spec$type %in% SCALAR_TYPES && is.null(spec$max_n)) spec$max_n <- 1L

  # A one-value choice whose default lists the choices: the first.
  if (spec$type == 'choice' && identical(spec$max_n, 1L) && is.atomic(default) && length(default) > 1L)
    out['default'] <- list(default[[1L]])
  if (identical(spec$max_n, NA)) spec$max_n <- NULL
  # One that the function works out, whatever its formal says (the spec's).
  if (!is.null(spec[['default']])) out['default'] <- list(spec[['default']])
  if (!is.null(spec$default_expr)) {
    out['default'] <- list(NULL)
    out$default_expr <- spec$default_expr
  }

  # "auto": the function chooses from the data; the help text says how.
  if (identical(out[['default']], 'auto')) {
    out$auto <- if (is.character(spec$auto)) spec$auto else auto_sentence(text)  # nocov: no current function reaches this fallback (the validation sweep builds every entry)
    if (is.null(out$auto))
      stop_mieco('Internal error: `', name, '` of `', fn, '()` defaults to "auto", but its help ',  # nocov start: internal error; the validation tier's schema sweep builds every entry
                 'does not say what "auto" chooses.')                                              # nocov end
  }

  for (f in setdiff(SCHEMA_FIELDS, c(names(out), 'null', 'auto')))
    if (!is.null(spec[[f]])) out[f] <- list(spec[[f]])

  out[intersect(SCHEMA_FIELDS, names(out))]
}


# What is no function of R's and has an entry all the same: the commands of the
# command-line program that run a method of R's. mieco_schema() gives them by name, and
# doesn't list them.
SCHEMA_COMMANDS <- 'predict'

# `mieco predict`: the model and the new samples' table, and, by the kind of model, what its
# method of predict() takes beside them (predict_mieco_<kind>()), in the words of the
# "Predictions" on its page.
schema_predict_entry <- function () {
  text  <- rd_section_items('predict.mieco', 'On the command line')
  first <- function (nm, spec) c(list(name = nm, type = spec$type, desc = first_sentence(text[[nm]]), required = TRUE), spec[-1L])
  drawn <- grep('^predict_mieco_', ls(asNamespace('mieco')), value = TRUE)
  kinds <- sort(sub('^predict_mieco_', '', drawn), method = 'radix')
  list(
    fn      = 'predict',
    returns = list(as_data_frame = FALSE, predict = FALSE),
    input   = 'result',
    kinds   = lapply(stats::setNames(nm = kinds), function (k) {
      fn   <- paste0('predict_mieco_', k)
      fmls <- formals(schema_fun(fn))
      said <- rd_section_items(k, 'Predictions')
      list(page = k, args = lapply(setdiff(names(fmls), c('object', 'counts', '...')), function (nm)
        schema_param(fn, nm, fmls[[nm]], plot = 'predict', text = paste0(toupper(substr(said[[nm]], 1L, 1L)), substring(said[[nm]], 2L)))))
    }),
    params  = list(
      first('model',  arg('result', r_only = TRUE, made_by = kinds)),
      first('counts', arg('counts', forms = 'list', r_only = TRUE)),
      list(name = '...', type = 'dots', desc = first_sentence(rd_param_text('predict.mieco', '...')), to = 'model', r_only = TRUE) ),
    schema_version = SCHEMA_VERSION )
}


schema_entry <- function (fn) {

  key <- paste0('entry:', fn)
  if (!is.null(SCHEMA_CACHE[[key]])) return (SCHEMA_CACHE[[key]])
  if (fn == 'predict') return (SCHEMA_CACHE[[key]] <- schema_predict_entry())

  fmls   <- formals(schema_fun(fn))
  params <- lapply(names(fmls), function (nm) schema_param(fn, nm, fmls[[nm]]))
  plot   <- schema_plot(fn)
  rules  <- c(FN_RULES[[fn]], DATA_RULES[[fn]])

  first  <- if (length(params)) params[[1L]] else NULL  # nocov: no current function reaches this fallback (the validation sweep builds every entry)
  values <- schema_count_values(fn, params)
  wrap   <- schema_wrapper(fn)
  entry  <- list(
    fn      = fn,
    returns = schema_returns(fn),
    input   = if (!is.null(first) && isTRUE(first$r_only) && first$type != 'dots') first$type,
    count_values    = values$count_values,
    count_values_by = values$count_values_by,
    needs   = schema_needs(fn, values$count_values, wrap),
    wrapper = wrap,
    plot    = plot,
    kinds   = if (!is.null(plot)) plot_entry_kinds(plot),
    split   = schema_split(fn),
    takes_split = takes_split(fn),
    rules   = rules,
    params  = rules_as_when(rules, params),
    schema_version = SCHEMA_VERSION )
  entry <- entry[!vapply(entry, is.null, logical(1))]

  SCHEMA_CACHE[[key]] <- entry
  entry
}


# What a function returns: its class; the kinds of result (see
# ?mieco_kinds) and the plots it can have, the default first; whether it
# has a data frame form and predictions. A plot_*() function draws a
# figure (`figure`), and returns its input or what the kind's page says.
schema_returns <- function (fn) {

  ret <- FN_RETURNS[[fn]]
  if (!is.null(schema_plot(fn)) && is.null(ret)) return (list(figure = TRUE))
  if (is.null(ret)) return (NULL)  # nocov: no current function reaches this fallback (the validation sweep builds every entry)

  cls   <- ret[['class']]
  kind  <- ret[['kind']]
  plots <- if (!is.null(ret[['plots']])) ret[['plots']] else if (length(kind)) plots_of(kind)
  fake  <- structure(list(), .mieco = list(kind = kind))

  out <- list(
    class         = cls,
    kind          = kind,
    plots         = if (length(plots)) as.character(plots),
    plots_depend  = if (isTRUE(ret[['plots_depend']])) TRUE,
    as_data_frame = 'data.frame' %in% cls || !is.null(mieco_method('as_data_frame', fake)),
    parts         = schema_parts(fn, FN_PARTS[[fn]] %||% (if (length(kind_parts(kind))) kind_parts(kind))),
    predict       = !is.null(mieco_method('predict', fake)),
    figure        = if (startsWith(fn, 'plot_')) TRUE )
  out[!vapply(out, is.null, logical(1))]
}

# ... and of a function that takes `split` (or a split result), the levels, beside a
# name for its own table when it has no other.
schema_parts <- function (fn, parts) {
  spec <- SPLIT_FNS[[fn]]
  if (!isTRUE(spec$follows) && !'split' %in% names(formals(schema_fun(fn)))) return (parts)
  if (is.null(FN_RETURNS[[fn]]$kind)) return (parts)
  c(parts, setdiff(spec$main, parts), 'levels')
}

#------------------------------------------------------------------------------
# What values a function's count table may hold (`count_values`), in the
# vocabulary of the registries' `input` column (METHOD_INFO):
#
#   counts       whole numbers only: values that aren't are refused, or the
#                function models counts and warns about them;
#   proportions  only each sample's relative abundances matter;
#   abundances   any non-negative values, read as they are;
#   absolute     absolute abundances (no function yet).
#
# A method of a registry (shannon(), deseq2(), ...) has its row's `input`.
# A wrapper's depends on the method chosen: "method", with
# `count_values_by` naming the argument whose choice's row says. Every other
# function's is observed by data-raw/fn_count_values.r and stored in
# FN_COUNT_VALUES; tests/full/{build,validation}/test-mieco_schema.r observes it again.
#------------------------------------------------------------------------------

# The argument that takes the count table: the first that is one, or may
# be one. NULL when the function takes none.
schema_counts_arg <- function (params) {
  for (p in params)
    if (identical(p$type, 'counts') || 'counts' %in% p$forms ||
        (identical(p$name, 'counts') && identical(p$type, 'list')))
      return (p$name)
  NULL
}

# For a wrapper, the argument that chooses the method that reads the
# counts: the selector of its own registry, or the one its `...` goes to.
schema_values_by <- function (fn, params) {
  names(params) <- vapply(params, `[[`, '', 'name')
  if (fn %in% names(WRAPPER_REGISTRY))
    for (p in params)
      if (identical(p$from, WRAPPER_REGISTRY[[fn]])) return (p$name)
  to <- params[['...']]$to
  if (!is.null(to) && !is.null(params[[to]]$from)) return (to)
  NULL
}

# The `input` of every method that has a function of its own, by function.
method_values <- function () {
  if (!is.null(SCHEMA_CACHE$method_values)) return (SCHEMA_CACHE$method_values)
  out <- character(0)
  for (w in names(WRAPPER_REGISTRY)) {
    info <- METHOD_INFO[METHOD_INFO$wrapper == w, , drop = FALSE]
    fns  <- vapply(info$id, function (id) registry_fn(WRAPPER_REGISTRY[[w]], id), '', USE.NAMES = FALSE)
    keep <- !is.na(fns) & !fns %in% names(out)
    out[fns[keep]] <- info$input[keep]
  }
  SCHEMA_CACHE$method_values <- out
  out
}

# An entry's `count_values` and `count_values_by` (NULL for a function that
# takes no count table, or whose values aren't recorded: the tests catch
# that).
schema_count_values <- function (fn, params) {
  if (is.null(schema_counts_arg(params))) return (list())
  by <- schema_values_by(fn, params)
  if (!is.null(by)) return (list(count_values = 'method', count_values_by = by))
  v <- unname(method_values()[fn])
  if (is.na(v))
    for (k in names(FN_COUNT_VALUES)) if (fn %in% FN_COUNT_VALUES[[k]]) v <- k
  if (is.na(v)) return (list())  # nocov: no current function reaches this fallback (the validation sweep builds every entry)
  list(count_values = v)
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



#------------------------------------------------------------------------------
# Conditions (an argument's `when`, a rule's elements): rule_holds() says
# whether one holds, rule_text() and rule_must() say it in words, and
# cond_fact() what the data hold instead. A condition about the data (one
# of DATA_CONDITIONS) that the summary can't settle is taken to hold.
#------------------------------------------------------------------------------
DATA_CONDITIONS <- c('class', 'n_levels', 'max_levels', 'min_levels', 'min_per_level',
                     'complete', 'levels_below_samples', 'ordered', 'constant_within')

is_data_cond <- function (c) is.list(c) && any(names(c) %in% DATA_CONDITIONS)


make_needs <- function (input = NULL, tree = FALSE, fn = NULL) {
  own <- if (!is.null(fn) && !is.na(fn)) FN_NEEDS[[fn]]
  out <- list(
    values       = own$values %||% (if (identical(input, 'counts')) 'counts'),
    tree         = if (isTRUE(tree) || isTRUE(own$tree)) TRUE,
    min_samples  = own$min_samples,
    min_features = own$min_features,
    more_samples_than_features = if (isTRUE(own$more_samples_than_features)) TRUE )
  out <- out[!vapply(out, is.null, logical(1))]
  if (length(out)) out
}

# A registry row's needs (a list of its columns, with `fn`).
choice_needs <- function (row) {
  make_needs(
    input = row$input,
    tree  = isTRUE(as.logical(row$tree)) || isTRUE(as.logical(row$phylo)),
    fn    = row$fn )
}

# The negation of a condition, or NULL.
cond_negate <- function (c) {
  p <- c[['param']]
  if (!is.null(c[['any']])) {
    parts <- lapply(c[['any']], cond_negate)
    if (any(vapply(parts, is.null, logical(1)))) return (NULL)
    return (parts)   # a list of conditions, all of which must hold
  }
  if (is_data_cond(c)) return (NULL)
  if (!is.null(c[['some']])) return (list(param = p, none = c[['some']]))
  if (!is.null(c[['none']])) return (list(param = p, some = c[['none']]))
  if (!is.null(c[['is']])) {
    if (is.logical(c[['is']]) && length(c[['is']]) == 1L && !is.na(c[['is']]))
      return (list(param = p, is = !c[['is']]))
    return (list(param = p, not = c[['is']]))
  }
  if (!is.null(c[['not']]))    return (list(param = p, is = c[['not']]))
  if (isTRUE(c[['not_null']])) return (list(param = p, is_null = TRUE))
  if (isTRUE(c[['is_null']]))  return (list(param = p, not_null = TRUE))
  NULL
}

rules_as_when <- function (rules, params) {

  names(params) <- vapply(params, `[[`, '', 'name')
  have <- function (nm) !is.null(params[[nm]])
  conds_on <- function (cs) all(vapply(cs, function (x) {
    if (!is.null(x$any)) return (all(vapply(x$any, function (y) have(y$param), logical(1))))
    have(x$param)
  }, logical(1)))

  for (r in rules) {

    # Forbidden when all of `when` hold: allowed when any fails.
    if (length(r$when) && !is.null(r$forbids) && conds_on(r$when)) {
      neg <- lapply(r$when, cond_negate)
      if (!any(vapply(neg, is.null, logical(1)))) {
        neg <- lapply(neg, function (x) if (is.null(x$param)) list(any = x) else x)
        cond <- if (length(neg) == 1L) neg[[1L]] else list(any = neg)
        if (!is.null(cond$any) && length(cond$any) == 1L) cond <- cond$any[[1L]]
        for (nm in intersect(as.character(Filter(is.character, as.list(r$forbids))), names(params)))
          if (!nm %in% vapply(r$when, function (x) paste0('', x$param), ''))
            params[[nm]] <- param_when(params[[nm]], cond)
      }
    }

    # Given, it needs others to have some values: it has an effect when
    # they do.
    w <- r$when
    if (is.null(r$forbids) && length(w) == 1L && isTRUE(w[[1L]]$not_null) && length(r$requires) &&
        is.list(r$requires) && all(vapply(r$requires, function (x) is.list(x) && !is_data_cond(x), logical(1))) &&
        conds_on(r$requires) && have(w[[1L]]$param))
      for (cond in r$requires) params[[w[[1L]]$param]] <- param_when(params[[w[[1L]]$param]], cond)
  }

  unname(params)
}

# An argument with one more condition in its `when`, its fields in order.
param_when <- function (p, cond) {
  for (w in p$when) if (identical(w, cond)) return (p)
  p$when <- c(p$when, list(cond))
  p[intersect(SCHEMA_FIELDS, names(p))]
}


# An entry's `needs`: a method's, from its registry row (choice_needs());
# another function's, from its `count_values` and FN_NEEDS.
schema_needs <- function (fn, count_values = NULL, wrapper = NULL) {
  row <- fn_choice(fn)
  if (!is.null(row)) return (row$needs)
  make_needs(input = count_values, fn = fn)
}

# The registry row (as a choice) of the method whose function is `fn`, or
# NULL.
fn_choice <- function (fn) {
  if (is.null(SCHEMA_CACHE$fn_choices)) {
    rows <- list()
    for (from in setdiff(unique(WRAPPER_REGISTRY), 'norms'))
      for (ch in registry_choices(from))
        if (!is.na(ch$fn) && is.null(rows[[ch$fn]])) rows[[ch$fn]] <- ch
    SCHEMA_CACHE$fn_choices <- rows
  }
  SCHEMA_CACHE$fn_choices[[fn]]
}



