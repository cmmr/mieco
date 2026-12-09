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


# The parsed help pages, by alias (a function's name, or a page's, such
# as "ord_plots"). Read once per session.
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


# The items of the markdown lists in a page's section `title` (a result's
# plots page, `<page>_plots`, describes the drawing function's arguments in
# its section "Arguments", as "* `name`: text"; a function's page may do
# so in its section "Plots"), named by argument. An item naming several
# arguments ("`a`, `b`: text") is given to each.
rd_section_items <- function (page, title = 'Arguments') {

  key <- paste0('section:', page, ':', title)
  if (!is.null(SCHEMA_CACHE[[key]])) return (SCHEMA_CACHE[[key]])

  rd  <- rd_pages()[[page]]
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


# Plain text of an Rd fragment, with code in backticks.
rd_text <- function (x) {

  tag <- paste0('', attr(x, 'Rd_tag'))

  if (tag %in% c('COMMENT', '\\dontrun', '\\dontshow', '\\testonly')) return ('')
  if (tag %in% c('\\dots', '\\ldots')) return ('...')
  if (tag == '\\R')  return ('R')
  if (tag == '\\cr') return (' ')
  # Maths: its plain-text form where the help gives one, else the LaTeX
  # rendered as text.
  if (tag == '\\eqn' || tag == '\\deqn')
    return (if (length(x) >= 2L) rd_text(x[[2L]]) else latex_plain(rd_text(x[[1L]])))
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


# LaTeX maths as plain text, for a program to show as it is: symbols as
# their Unicode characters (code points, so that this file stays ASCII),
# function names and \mathrm{} as words, sub- and superscripts as _ and ^
# (with parentheses round more than one character), \sqrt{} as a root
# sign. A command not listed loses its backslash.
LATEX_SYMBOLS <- c(
  times = 0xd7, pm = 0xb1, cdot = 0xb7, div = 0xf7,
  le = 0x2264, leq = 0x2264, ge = 0x2265, geq = 0x2265, ne = 0x2260, neq = 0x2260,
  approx = 0x2248, sim = 0x223c, propto = 0x221d, infty = 0x221e, to = 0x2192,
  sum = 0x3a3, prod = 0x3a0, sqrt = 0x221a, partial = 0x2202, ldots = 0x2026, cdots = 0x22ef,
  lceil = 0x2308, rceil = 0x2309, lfloor = 0x230a, rfloor = 0x230b,
  alpha = 0x3b1, beta = 0x3b2, gamma = 0x3b3, delta = 0x3b4, epsilon = 0x3b5,
  varepsilon = 0x3b5, zeta = 0x3b6, eta = 0x3b7, theta = 0x3b8, kappa = 0x3ba,
  lambda = 0x3bb, mu = 0x3bc, nu = 0x3bd, xi = 0x3be, pi = 0x3c0, rho = 0x3c1,
  sigma = 0x3c3, tau = 0x3c4, phi = 0x3c6, varphi = 0x3c6, chi = 0x3c7,
  psi = 0x3c8, omega = 0x3c9, Gamma = 0x393, Delta = 0x394, Theta = 0x398,
  Lambda = 0x39b, Sigma = 0x3a3, Phi = 0x3a6, Psi = 0x3a8, Omega = 0x3a9 )

latex_plain <- function (txt) {

  sym <- function (code) intToUtf8(code)

  # Text inside \mathrm{} and the like is plain already; escaped
  # characters and spacing commands.
  txt <- gsub('\\\\(mathrm|textrm|text|mathit|mathbf|mathsf|textit|textbf|operatorname)\\s*', '', txt)
  txt <- gsub('\\\\([_%&#$])', '\\1', txt)
  txt <- gsub('\\\\[,;: ]', ' ', txt)
  txt <- gsub('\\\\!', '', txt)
  txt <- gsub('\\\\[|]', sym(0x2016), txt)
  txt <- gsub('\\\\left|\\\\right', '', txt)

  # Named commands: symbols, else their names (\log, \max, \arcsin, ...).
  cmds <- unique(regmatches(txt, gregexpr('\\\\[A-Za-z]+', txt))[[1L]])
  for (cmd in cmds[order(-nchar(cmds))]) {
    nm  <- substring(cmd, 2L)
    rep <- if (nm %in% names(LATEX_SYMBOLS)) sym(LATEX_SYMBOLS[[nm]]) else nm
    txt <- gsub(paste0('\\', cmd, '(?![A-Za-z])'), rep, txt, perl = TRUE)
  }

  # Groups, innermost first: x_{ij} is x_ij, n^{-1/2} is n^(-1/2), and a
  # root of more than one character takes parentheses.
  root <- sym(LATEX_SYMBOLS[['sqrt']])
  pat  <- paste0('([_^]|', root, ')?\\{([^{}]*)\\}')
  while (grepl(pat, txt, perl = TRUE)) {
    m   <- regmatches(txt, regexpr(pat, txt, perl = TRUE))
    pre <- sub(pat, '\\1', m, perl = TRUE)
    inn <- sub(pat, '\\2', m, perl = TRUE)
    one <- grepl('^[[:alnum:].]+$', inn) || nchar(inn) == 1L
    rep <- if (!nzchar(pre)) inn else if (one) paste0(pre, inn) else paste0(pre, '(', inn, ')')
    txt <- sub(m, rep, txt, fixed = TRUE)
  }

  txt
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



#------------------------------------------------------------------------------
# The functions described: every export. (The S3 methods for `mieco`
# results, print() and plot() among them, are not: a program calls the
# plot_*() functions.)
#------------------------------------------------------------------------------
schema_functions <- function () {

  if (!is.null(SCHEMA_CACHE$fns)) return (SCHEMA_CACHE$fns)

  ns   <- asNamespace('mieco')
  exps <- sort(getNamespaceExports(ns))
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
  SCHEMA_CACHE$kinds <- sort(sub('^plot_mieco_', '', dr))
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
  plot_kinds()[vapply(plot_kinds(), function (k) plot %in% kind_plots(k), logical(1))]
}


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
    args    = plot_kind_args(k, plot),
    rules   = KIND_RULES[[k]] ))), kinds)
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



# When the `pseudocount` of a function with a `norm` has an effect: when
# the norm takes logs (`list_norms()`'s `pseudocount`), or, for a wrapper,
# when its method takes logs itself: those of its choices whose function
# has a `pseudocount` and no `norm` (such as aitchison()).
pseudocount_when <- function (fn) {
  norms   <- registry_rows('norms')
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
  'null', 'choices', 'from', 'choices_in', 'choices_attr', 'min', 'max', 'exclusive_min', 'exclusive_max',
  'max_n', 'class', 'of', 'forms', 'model', 'to', 'vary', 'r_only', 'when', 'note' )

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


#   plot, text  For an argument of a kind's drawing function: the plot it
#               is described for (NULL is returned when the spec's `when`
#               on `type` leaves that plot out), and its text.
schema_param <- function (fn, name, fml, plot = NULL, text = NULL) {

  spec <- schema_spec(fn, name)
  if (is.null(spec))
    stop_mieco('Internal error: no schema spec for `', name, '` of `', fn, '()`.')

  # A drawing function's `type` is the plot, which the plot_*() function
  # chose: conditions on it say which plots the argument is for.
  if (!is.null(plot) && length(spec$when)) {
    on_type <- vapply(spec$when, function (w) identical(w$param, 'type'), logical(1))
    for (w in spec$when[on_type]) if (!plot %in% w$is) return (NULL)
    spec$when <- if (any(!on_type)) spec$when[!on_type]
  }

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
    if (is.null(note)) note <- NULL_NOTES[[paste0(fn, '$', name)]]
    if (is.null(note)) note <- NULL_NOTES[[name]]
    out$null <- if (is.null(note)) 'Allowed.' else note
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

  for (f in setdiff(SCHEMA_FIELDS, c(names(out), 'null')))
    if (!is.null(spec[[f]])) out[f] <- list(spec[[f]])

  out[intersect(SCHEMA_FIELDS, names(out))]
}


schema_entry <- function (fn) {

  key <- paste0('entry:', fn)
  if (!is.null(SCHEMA_CACHE[[key]])) return (SCHEMA_CACHE[[key]])

  fmls   <- formals(schema_fun(fn))
  params <- lapply(names(fmls), function (nm) schema_param(fn, nm, fmls[[nm]]))
  plot   <- schema_plot(fn)

  first  <- if (length(params)) params[[1L]] else NULL
  values <- schema_count_values(fn, params)
  entry  <- list(
    fn      = fn,
    returns = schema_returns(fn),
    input   = if (!is.null(first) && isTRUE(first$r_only) && first$type != 'dots') first$type,
    count_values    = values$count_values,
    count_values_by = values$count_values_by,
    wrapper = schema_wrapper(fn),
    plot    = plot,
    kinds   = if (!is.null(plot)) plot_entry_kinds(plot),
    rules   = FN_RULES[[fn]],
    params  = params )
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
  if (is.null(ret)) return (NULL)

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
    parts         = if (length(kind_parts(kind))) kind_parts(kind),
    predict       = !is.null(mieco_method('predict', fake)),
    figure        = if (startsWith(fn, 'plot_')) TRUE )
  out[!vapply(out, is.null, logical(1))]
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
# FN_COUNT_VALUES; tests/full/test-mieco_schema.r observes it again.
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
  if (is.na(v)) return (list())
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
#' @param fn  The name of an exported function, such as `"da_test"` or
#'        `"plot_scatter"`. `NULL` (the default) describes every exported
#'        function.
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
#' * `returns`: What it returns: `class`, the result's R classes, such as
#'   `c("mieco", "data.frame")`; for a mieco result, `kind`, its kinds
#'   (`attr(x, ".mieco")$kind`, most specific first, see [mieco_kinds]),
#'   and `plots`, the `plot_*()` functions that can draw it (their
#'   suffixes, the default first: `"scatter"` is [plot_scatter()]); and
#'   `as_data_frame` and `predict`, whether [as.data.frame()] and
#'   [predict()] give more than the plain values; and `parts`, for a
#'   result made of several tables, the tables `as.data.frame(x, part = )`
#'   gives, the default first (see [as.data.frame.mieco()]: a result may
#'   lack some). Where `plots_depend` is
#'   `TRUE`, the function chooses a result's plots, and their order, from
#'   what it holds: `plots` lists every one it can have, and the result's
#'   own `attr(x, ".mieco")$plots` the ones it has, the default first. A
#'   function that draws has `figure`, `TRUE`.
#' * `input`: The type of the first argument, when it is an R object:
#'   `"counts"`, `"dist"`, `"alpha"`, `"result"`, ....
#' * `count_values`: For a function that takes a count table, what values
#'   the table may hold, in the words of the registries' `input` column
#'   ([list_methods()]): `"counts"` (whole numbers only: the function
#'   refuses other values, or models counts), `"proportions"` (any
#'   non-negative values, of which only each sample's relative abundances
#'   matter), `"abundances"` (any non-negative values, read as they are) or
#'   `"absolute"` (absolute abundances). These are observed from the
#'   function with its defaults. For a wrapper, such as [da_test()],
#'   `"method"`: the method chosen decides, and `count_values_by` names the
#'   argument that chooses it, whose choices each have an `input`.
#' * `wrapper`: For a method that a wrapper runs: the `wrapper` (such as
#'   `"da_test"`) and the method's `id` there.
#' * `plot`, `kinds`: For a function that draws results, [plot_scatter()]
#'   and the others of [mieco_plots], and [plot_tree()]: `plot`, the plot
#'   (`"scatter"`), and `kinds`, named by the kinds of result it draws,
#'   each a list of `page` (the help page on that kind's plots, such as
#'   `"ord_plots"`), `default` (whether this is the kind's default plot),
#'   `plots` (every plot of the kind, the default first) and `args`: the
#'   arguments it takes after `x` for this kind and this plot, described
#'   as `params` are: `mieco_schema("plot_scatter")$kinds$ord$args` for an
#'   ordination. A result is drawn as the first of its kinds
#'   (`attr(x, ".mieco")$kind`) that has plots at all; when `kinds` doesn't
#'   name that one, the function can't draw the result. A kind's `rules`,
#'   when it has any, are rules between those arguments, as the entry's
#'   own `rules` are (`plot_curve()` of a [rarefaction_curve()] can't
#'   take `depth` with `by = "coverage"`); [mieco_check()] applies them
#'   when given the `kind`.
#' * `rules`: Constraints between arguments, when there are any: a list of
#'   rules, each with `when` (conditions, as for an argument, all of which
#'   must hold for the rule to apply; absent, it always applies) and one
#'   or more of `one_of` (exactly one of these is set), `any_of` (at least
#'   one is), `requires` (each is set) and `forbids` (none is given). Their
#'   elements are argument names, or conditions. A name is set when it is
#'   given, or its default is, other than `NULL`; for `forbids`, only a
#'   value given counts. A condition is met by the value given, else the
#'   default. For example, [rarefy()]'s
#'   `list(when = list(list(param = "depth", not_null = TRUE)), forbids =
#'   "coverage")` says that `depth` and `coverage` can't both be given.
#' * `params`: One entry per argument, in the order of [formals()]. A plot
#'   function's `...` (see `kinds`) has `to`, `"x"`.
#'
#' @section Arguments:
#'
#' Every argument has `name`, `type` and `desc`, the first sentence of its
#' text in the help page. The other fields are there only when they apply.
#' All text is plain, ready to show as it is: code is in backticks, and
#' the help pages' mathematics is written with Unicode symbols ("samples
#' x features" with a multiplication sign, Greek letters, `_` and `^` for
#' sub- and superscripts), never as markup.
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
#'   - `"rank"`: the name of a rank of the taxonomy held by the counts (a
#'     phyloseq, rbiom or SummarizedExperiment object), such as
#'     `"Phylum"`; [mieco_check()] checks it against `data$ranks`;
#'   - `"column_sets"`: named sets of columns of `data`, as a list of
#'     character vectors, such as `list(env = c("ph", "temp"), space =
#'     c("x", "y"))` (a JSON object of arrays), at most `max_n` sets;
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
#'   An argument whose `null` is present also accepts `NULL`, which is not
#'   among the `choices`: a form offers it as one more option, described
#'   by `null` (such as [alpha_power()]'s `test`, chosen from the groups).
#' * `choices_in`: For an argument of a plot whose choices are in the
#'   result drawn: the column of `as.data.frame(x)` whose distinct values
#'   they are, such as `"pair"` for the pairs of groups of [simper()]
#'   (`unique(as.data.frame(x)$pair)`).
#' * `choices_attr`: For an argument of a plot whose choices are the names
#'   of an attribute of the result drawn: that attribute, such as
#'   `"settings"` for the settings [da_sensitivity()] varied
#'   (`names(attr(x, "settings"))`). The `choices` are then every value the
#'   argument can take, of which a result has some.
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
#'   method's `fn`. For the `...` of a plot function, `"x"`: the arguments
#'   are those of the kind of `x`, in the entry's `kinds`.
#' * `vary`: For the `...` of [da_sensitivity()], `TRUE`: the method's
#'   settings that it can vary (the `settings` of its choice of `test`)
#'   take several values, or `TRUE`, as well as the method's one value.
#' * `r_only`: `TRUE` when only an R caller can give it: an R object, or a
#'   setting of the host, such as `cpus`. [mieco_check()] refuses it.
#' * `when`: Conditions under which the argument has any effect, all of
#'   which must hold: each names a `param` and `is` (its value is one of
#'   these), `not` (it is none of these), `not_null` (it is not `NULL`),
#'   `is_null` (it is `NULL`), `n_levels` (for samples: the column, or the
#'   values, has exactly this many distinct values; [mieco_check()] counts
#'   a column's levels from its `data`), `max_levels` (for samples: they
#'   are numeric, or have at most this many distinct values), or `min` and
#'   `max` (it is a number
#'   within these, inclusive unless `exclusive_min` or `exclusive_max` is
#'   `TRUE`). A condition `any` instead holds when any of its conditions
#'   does: `pseudocount` of [beta_div()] has an effect when `norm` takes
#'   logs or the `metric` does, `list(list(any = list(list(param = "norm",
#'   is = c("clr", "log")), list(param = "metric", is = c("aitchison",
#'   "philr_distance")))))`.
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
#'     # What pcoa() returns, and the plots that draw it.
#'     mieco_schema('pcoa')$returns
#'
#'     # The kinds of result plot_scatter() draws, and the form of one.
#'     p <- mieco_schema('plot_scatter')
#'     names(p$kinds)
#'     vapply(p$kinds$ord$args, `[[`, '', 'name')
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
#'        `features` (the feature names), `tips` (the tree's tip labels),
#'        `ranks` (the ranks of the counts' taxonomy, for an argument of
#'        type `"rank"`) and `n_samples`, which can come from JSON.
#'
#' @param kind  For a function that draws results ([plot_scatter()] and
#'        the others of [mieco_plots], and [plot_tree()]): the result to
#'        draw, or its kinds (`attr(x, ".mieco")$kind`, such as
#'        `c("deseq2", "da", "features")`), whose arguments `args` are
#'        checked against. A plot that the result doesn't have is an
#'        error. `NULL` (the default) checks each argument against every
#'        kind of result that the function draws, and accepts it when one
#'        accepts it.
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
#' are checked against the chosen method's entry; for a plot function,
#' against the arguments of the kind of result in `kind`. A phylogenetic
#' metric or method with no tree is left to the function, which knows
#' whether the data carry one; so is a rule that depends on an argument
#' only an R caller gives (such as `tree`, or `counts`), and such an
#' argument in what a rule requires or forbids.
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
#'     # A plot of an ordination.
#'     mieco_check('plot_scatter', list(groups = 'status', ellipses = 'conf'), meta, kind = 'ord')
#'     try(mieco_check('plot_volcano', list(), kind = 'ord'))
#'
mieco_check <- function (fn, args = list(), data = NULL, kind = NULL) {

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
  extra <- setdiff(names(args), names(specs))

  if (!is.null(kind) && is.null(entry$plot))
    stop_input('`kind` is only for the functions that draw results, such as plot_scatter().', arg = 'kind')

  # A plot: the arguments of the kind of result drawn; without a kind, of
  # any kind that the plot draws.
  union <- NULL
  k     <- NULL
  if (!is.null(entry$plot)) {
    k <- schema_plot_kind(entry, kind)
    if (!is.null(k)) {
      kspecs <- entry$kinds[[k]]$args
      kspecs <- stats::setNames(kspecs, vapply(kspecs, `[[`, '', 'name'))
      for (nm in setdiff(names(kspecs), c(names(specs), '...'))) specs[[nm]] <- kspecs[[nm]]
    } else {
      union <- list()
      for (ks in entry$kinds)
        for (s in ks$args)
          if (s$name %in% extra) union[[s$name]] <- c(union[[s$name]], list(s))
      for (nm in names(union)) specs[[nm]] <- union[[nm]][[1L]]
    }
    extra <- setdiff(names(args), names(specs))
    if (length(extra))
      stop_input(
        '`', fn, '()` has no argument ', paste0('`', extra, '`', collapse = ', '),
        if (is.null(k)) ' for any kind of result' else paste0(' for a result of kind "', k, '"'),
        '.', arg = extra[[1L]] )
  }

  # Arguments that `...` passes to a wrapper's method: that method's specs.
  dots  <- specs[['...']]
  if (length(extra) && !is.null(dots$to) && !is.null(args[[dots$to]]) && !is.null(specs[[dots$to]]$from)) {
    sel    <- specs[[dots$to]]
    id     <- schema_value(dots$to, sel, args[[dots$to]], args, info)
    method <- registry_fn(sel$from, id)
    if (!is.na(method)) {
      mspecs <- schema_entry(method)$params
      mspecs <- stats::setNames(mspecs, vapply(mspecs, `[[`, '', 'name'))
      for (nm in intersect(extra, names(mspecs))) specs[[nm]] <- mspecs[[nm]]
      # da_sensitivity(): a setting it varies takes several values, or TRUE.
      if (isTRUE(dots$vary) && identical(sel$from, 'da_tests'))
        for (nm in intersect(extra, DA_SETTINGS$setting[DA_SETTINGS$id == id])) {
          specs[[nm]]['max_n'] <- NULL
          specs[[nm]]$forms <- union(c(specs[[nm]]$type, specs[[nm]]$forms), 'logical')
        }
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
    if (isTRUE(s$required) && !isTRUE(s$r_only) && !utils::hasName(args, nm) && !nm %in% names(union))
      stop_input('`', fn, '()` needs `', nm, '`.', arg = nm)
  }

  out <- list()
  for (nm in names(args)) {
    if (nm %in% names(union)) {
      # The first kind that accepts it; else the first kind's error.
      err <- NULL
      for (s in union[[nm]]) {
        v <- tryCatch(schema_value(nm, s, args[[nm]], args, info), mieco_input_error = function (e) e)
        if (!inherits(v, 'error')) { err <- NULL; break }
        if (is.null(err)) err <- v
      }
      if (!is.null(err)) stop(err)
      out[nm] <- list(v)
    }
    else out[nm] <- list(schema_value(nm, specs[[nm]], args[[nm]], args, info))
  }

  schema_rules(entry$rules, out, specs, info)
  if (!is.null(k)) schema_rules(entry$kinds[[k]]$rules, out, specs, info)
  schema_design(fn, out, specs, info)
  out
}


# A wrapper's arguments against the method chosen: what its registry row's
# `design` takes of `groups`, `given` and `formula` ("none": none of them;
# "groups": one variable, as `groups` or, for alpha_test() and da_test(),
# a formula of one; "model": any), and the random effects its `random`
# allows ("none", "intercept" or "slopes"), as the wrapper checks them.
DESIGN_WRAPPERS <- c(dist_ord = 'method', count_ord = 'method', dist_test = 'test',
                     alpha_test = 'test', da_test = 'test')
schema_design <- function (fn, out, specs, info = list()) {

  sel <- DESIGN_WRAPPERS[fn]
  if (is.na(sel) || is.null(out[[sel]]) || is.null(specs[[sel]]$from)) return (invisible())
  rows <- registry_rows(specs[[sel]]$from)
  row  <- rows[rows$id == out[[sel]], , drop = FALSE]
  if (nrow(row) != 1L) return (invisible())
  id     <- row$id
  design <- row$design
  random <- if (!is.null(row$random)) row$random else 'none'
  given  <- function (nm) !is.null(out[[nm]])
  f      <- if (given('formula')) paste(out[['formula']], collapse = ' ') else NULL
  why    <- ' (see the `design` column of the methods\' list).'

  if (design == 'none') {
    for (nm in c('groups', 'given', 'formula'))
      if (given(nm)) stop_input('`', id, '` takes no `', nm, '`: it has no model of the samples', why, arg = nm)
    return (invisible())
  }

  if (design == 'groups') {
    if (given('given'))
      stop_input('`', id, '` takes one variable, `groups`, and no `given`', why, arg = 'given')
    if (given('groups') && length(out$groups) > 1L && is.character(out$groups) &&
        all(out$groups %in% names(info$columns)))
      stop_input('`', id, '` takes one variable as `groups`, not several', why, arg = 'groups')
    if (!is.null(f)) {
      if (!fn %in% c('alpha_test', 'da_test'))
        stop_input('`', id, '` takes one variable, as `groups`, not a `formula`', why, arg = 'formula')
      tt <- tryCatch(stats::terms(stats::as.formula(f)), error = function (e) NULL)
      if (grepl('|', f, fixed = TRUE) || is.null(tt) || length(attr(tt, 'term.labels')) != 1L)
        stop_input('`', id, '` takes a `formula` of one variable only, such as `~ status`', why, arg = 'formula')
    }
    return (invisible())
  }

  # A model: its random effects.
  if (!is.null(f) && grepl('|', f, fixed = TRUE)) {
    if (random == 'none')
      stop_input('`', id, '` takes no random effects in `formula` (its `random` is "none").', arg = 'formula')
    bars <- regmatches(f, gregexpr('\\(([^()|]+)\\|', f))[[1L]]
    lhs  <- trimws(gsub('^\\(|\\|$', '', bars))
    if (random == 'intercept' && any(!lhs %in% c('1', '0 + 1')))
      stop_input('`', id, '` takes a random intercept, such as `(1 | subject)`, not random slopes ',
                 '(its `random` is "intercept").', arg = 'formula')
  }
  invisible()
}


# The kind of result, among a plot entry's `kinds`, that `kind` (a mieco
# result, or its kinds) is drawn as; NULL for `kind = NULL`. An error when
# the result has no such plot.
schema_plot_kind <- function (entry, kind) {

  if (is.null(kind)) return (NULL)
  fn <- paste0(entry$fn, '()')

  if (is_mieco(kind) || is.list(attr(kind, '.mieco', exact = TRUE))) {
    chain <- mieco_kind(kind)
    have  <- mieco_plots(kind)
  } else {
    if (!is.character(kind) || !length(kind) || anyNA(kind))
      stop_input('`kind` must be a mieco result, or its kinds (attr(x, ".mieco")$kind).', arg = 'kind')
    chain <- kind
    have  <- NULL
  }

  # The first of its kinds that has a drawing function draws it, as
  # plot_route() does.
  k <- intersect(chain, plot_kinds())[1L]
  if (is.na(k) || !k %in% names(entry$kinds)) {
    plots <- if (!is.null(have)) have else if (!is.na(k)) kind_plots(k)
    stop_input(
      fn, ' cannot draw a result of kind "', chain[[1L]], '"',
      if (length(plots)) paste0(', whose plots are ', plot_fn_names(plots)) else ', which has no plot',
      '.', arg = 'kind' )
  }
  if (!is.null(have) && !entry$plot %in% have)
    stop_input(
      fn, ' cannot draw this result: its plots are ', plot_fn_names(have),
      if (!length(have)) 'none', '.', arg = 'kind' )
  k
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
      !all(names(data) %in% c('columns', 'features', 'tips', 'ranks', 'n_samples')))
    stop_input(
      '`data` must be NULL, a data frame of sample metadata, or a list with ',
      '`columns`, `features`, `tips`, `ranks` and `n_samples`.', arg = 'data' )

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
    ranks     = if (!is.null(data$ranks))    as.character(unlist(data$ranks)),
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
  if (is.list(value) && !spec$type %in% c('model', 'list', 'column_sets') &&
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

    # The name of a rank of the taxonomy that the counts hold.
    rank = {
      if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value))
        bad('must name a rank of the taxonomy, such as "Phylum".')
      if (length(info$ranks) && !tolower(value) %in% tolower(info$ranks))
        bad('must be one of the ranks: ', paste(info$ranks, collapse = ', '), '.')
      value
    },

    # Named sets of columns of `data`.
    column_sets = {
      if (!is.list(value) || is.data.frame(value) || is.null(names(value)) ||
          anyNA(names(value)) || !all(nzchar(names(value))) || anyDuplicated(names(value)))
        bad('must be a list of sets of columns of `data`, each named, such as ',
            'list(env = c("ph", "temp"), space = c("x", "y")).')
      maxn <- spec[['max_n']] %||% Inf
      if (length(value) < 2L || length(value) > maxn)
        bad('must have from 2 to ', maxn, ' sets, not ', length(value), '.')
      lapply(value, function (v) {
        v <- unlist(v, use.names = FALSE)
        if (!is.character(v) || !length(v)) bad('must hold column names of `data` in each set.')
        schema_columns(name, list(), v, cols)
      })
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


# The rules between arguments (an entry's `rules`; see FN_RULES). Only an R
# caller gives the R-only arguments, so mieco_check() can't know whether
# they are set: a rule that depends on one is left to the function, and an
# R-only argument that a rule requires or forbids is not checked.
schema_rules <- function (rules, args, specs, info = list()) {

  r_only <- function (nm) isTRUE(specs[[nm]]$r_only)
  value  <- function (nm) if (utils::hasName(args, nm)) args[[nm]] else specs[[nm]][['default']]
  set    <- function (nm) {
    if (utils::hasName(args, nm)) return (!is.null(args[[nm]]))
    !is.null(specs[[nm]][['default']]) || !is.null(specs[[nm]]$default_expr)
  }
  given  <- function (nm) utils::hasName(args, nm) && !is.null(args[[nm]])

  # An element of one_of, any_of, requires: a name that is set, or a
  # condition that holds. Of forbids: a name given, or a condition.
  ok   <- function (x) if (is.list(x)) rule_holds(x, value(x$param), info) else set(x)
  hit  <- function (x) if (is.list(x)) rule_holds(x, value(x$param), info) else given(x)
  name <- function (x) if (is.list(x)) x$param else x
  says <- function (x) if (is.list(x)) rule_text(x) else paste0('`', x, '`')

  for (r in rules) {

    when <- r$when
    if (any(vapply(when, function (c) r_only(c$param), logical(1)))) next
    if (!all(vapply(when, function (c) rule_holds(c, value(c$param), info), logical(1)))) next
    while_ <- if (length(when)) paste0(' when ', paste(vapply(when, rule_text, ''), collapse = ' and '))

    for (key in c('one_of', 'any_of')) {
      el <- as.list(r[[key]])
      if (!length(el) || any(vapply(el, function (x) r_only(name(x)), logical(1)))) next
      n  <- sum(vapply(el, ok, logical(1)))
      if ((key == 'one_of' && n != 1L) || (key == 'any_of' && n < 1L))
        stop_input(
          if (key == 'one_of') 'Give exactly one of: ' else 'Give at least one of: ',
          paste(vapply(el, says, ''), collapse = ', '), while_, '.', arg = name(el[[1L]]) )
    }

    for (x in as.list(r$requires)) {
      if (r_only(name(x)) || ok(x)) next
      if (is.list(x)) stop_input(rule_must(x), while_, '.', arg = x$param)
      stop_input('`', x, '` is needed', while_, '.', arg = x)
    }

    for (x in as.list(r$forbids)) {
      if (r_only(name(x)) || !hit(x)) next
      if (is.list(x)) stop_input(rule_must(x, negate = TRUE), while_, '.', arg = x$param)
      stop_input('`', x, '` can\'t be given', while_, '.', arg = x)
    }
  }
  invisible()
}


# Whether a condition (`param` and `is`, `not`, `not_null`, `is_null`,
# `n_levels`, or `min` / `max`) holds for the value `v`. `info` (from
# schema_data()) gives a column's levels, for `n_levels`; a column it
# doesn't describe, or a numeric one, is taken to hold.
rule_holds <- function (c, v, info = list()) {
  one <- length(v) == 1L && !is.list(v)
  if (isTRUE(c[['is_null']])) return (is.null(v))
  if (!is.null(c[['n_levels']])) {
    if (is.null(v)) return (FALSE)
    if (is.character(v) && length(v) == 1L) {
      col <- info$columns[[v]]
      if (is.null(col) || !identical(col$class, 'categorical')) return (TRUE)
      return (length(col$levels) == c[['n_levels']])
    }
    return (length(unique(v[!is.na(v)])) == c[['n_levels']])
  }
  if (!is.null(c[['max_levels']])) {
    if (is.null(v)) return (TRUE)
    if (is.character(v) && length(v) == 1L) {
      col <- info$columns[[v]]
      if (is.null(col) || !identical(col$class, 'categorical')) return (TRUE)
      return (length(col$levels) <= c[['max_levels']])
    }
    return (is.numeric(v) || length(unique(v[!is.na(v)])) <= c[['max_levels']])
  }
  if (!is.null(c[['is']]))  return (one && isTRUE(v %in% c[['is']]))
  if (!is.null(c[['not']])) return (!(one && isTRUE(v %in% c[['not']])))
  if (isTRUE(c[['not_null']])) return (!is.null(v))
  if (!is.null(c[['min']]) || !is.null(c[['max']])) {
    if (!one || !is.numeric(v) || is.na(v)) return (FALSE)
    if (!is.null(c[['min']]) && (if (isTRUE(c[['exclusive_min']])) v <= c[['min']] else v < c[['min']])) return (FALSE)
    if (!is.null(c[['max']]) && (if (isTRUE(c[['exclusive_max']])) v >= c[['max']] else v > c[['max']])) return (FALSE)
  }
  TRUE
}

rule_values <- function (v) {
  v <- vapply(v, function (x) if (is.character(x)) paste0('"', x, '"') else as.character(x), '')
  if (length(v) < 2L) v else paste(paste(v[-length(v)], collapse = ', '), 'or', v[[length(v)]])
}

# A condition, in words: "`alternative` is \"equivalence\"".
rule_text <- function (c) {
  p <- paste0('`', c[['param']], '`')
  if (!is.null(c[['is']]))  return (paste(p, 'is', rule_values(c[['is']])))
  if (!is.null(c[['not']])) return (paste(p, 'is not', rule_values(c[['not']])))
  if (isTRUE(c[['not_null']])) return (paste(p, 'is given'))
  if (isTRUE(c[['is_null']]))  return (paste(p, 'is not given'))
  if (!is.null(c[['n_levels']])) return (paste(p, 'has exactly', c[['n_levels']], 'levels'))
  if (!is.null(c[['max_levels']])) return (paste(p, 'is numeric or has at most', c[['max_levels']], 'levels'))
  rng <- c(
    if (!is.null(c[['min']])) paste(if (isTRUE(c[['exclusive_min']])) 'greater than' else 'at least', c[['min']]),
    if (!is.null(c[['max']])) paste(if (isTRUE(c[['exclusive_max']])) 'less than' else 'at most', c[['max']]) )
  paste(p, 'is', paste(rng, collapse = ' and '))
}

# What a condition asks of its argument: "`lfc_threshold` must be greater
# than 0"; negated, "`norm` can't be \"rclr\"".
rule_must <- function (c, negate = FALSE) {
  if (!is.null(c[['n_levels']]))
    return (paste0('`', c[['param']], '` ', if (negate) 'can\'t have' else 'must have',
                   ' exactly ', c[['n_levels']], ' levels'))
  if (!is.null(c[['max_levels']]))
    return (paste0('`', c[['param']], '` must be numeric or have at most ', c[['max_levels']], ' levels'))
  txt <- sub('^(`[^`]+`) is ', '\\1 ', rule_text(c))
  sub('^(`[^`]+`) ', if (negate) '\\1 can\'t be ' else '\\1 must be ', txt)
}
