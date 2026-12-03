# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' A Methods Paragraph for a Result
#'
#' Describes how a result was made, as text for the methods section of a
#' manuscript: one sentence per mieco function in the result's history
#' (see [mieco]), each with the method's name, the call with the arguments
#' that were given a value other than the default, and the method's
#' references, followed by those references in full.
#'
#' The text is a draft to edit, not a finished paragraph. It can only say
#' what the history holds:
#'
#' * Count tables, metadata, trees and other large arguments are not in
#'   the history, so the text does not say what they were.
#' * What was done to the data outside mieco, or before a result passed
#'   through another package, is not in it either.
#' * Arguments left at their defaults are not shown, apart from the number
#'   of permutations.
#' * Methods that [list_methods()] lists are named and cited from their
#'   registry rows. Other functions are named by their help page's
#'   title, without a citation: add the references from that page.
#'
#' @param x  A mieco result (or a count table that mieco transformed).
#' @param format  `"text"` (the default) for plain text, or `"markdown"`,
#'        which marks code with backticks, sets journal names in italics
#'        and writes DOIs as links.
#'
#' @return A character vector of class `mieco` (kind `methods_text`). Its
#'   first value, named `text`, is the paragraph. The others are the
#'   references it cites, in full, sorted and named by their keys in
#'   [list_references()]. `print()` wraps it to the width of the console;
#'   `writeLines()` writes one value per line.
#'
#' @seealso [mieco] for the history, [list_references()].
#' @export
#' @examples
#'     counts <- rarefy(ex_counts, seed = 1)
#'     dm     <- bray(counts)
#'     meta   <- data.frame(
#'       row.names = rownames(ex_counts),
#'       depth     = rowSums(ex_counts) )
#'
#'     methods_text(pcoa(dm))
#'
#'     test <- permanova(dm ~ depth, meta, permutations = 199, seed = 1)
#'     txt  <- methods_text(test, format = 'markdown')
#'     txt[['text']]
#'     names(txt)
#'
methods_text <- function (x, format = c('text', 'markdown')) {

  format  <- match.arg(format)
  history <- get_mieco(x, 'history')
  if (!is.list(history) || !length(history))
    stop_input(
      '`x` has no history: it is not a mieco result, or it was changed ',
      'outside mieco (see ?mieco).', arg = 'x' )

  steps <- methods_flatten(history)
  parts <- lapply(steps, methods_sentence)
  keys  <- unique(unlist(lapply(parts, `[[`, 'keys')))
  cites <- methods_cite(keys)

  text <- vapply(parts, function (p) {
    cite <- if (length(p$keys)) paste0('; ', paste(cites[p$keys], collapse = '; ')) else ''
    paste0(p$lead, ' (`', p$call, '`', cite, ')', p$tail, '.')
  }, '')

  text <- c(text, sprintf(
    'Analyses were run with the R package mieco (version %s) in R %s.',
    as.character(utils::packageVersion('mieco')),
    paste(R.version$major, R.version$minor, sep = '.') ))
  text <- paste(text, collapse = ' ')
  if (format == 'text') text <- gsub('`', '', text, fixed = TRUE)

  keys <- sort(keys)
  refs <- if (length(keys)) methods_reference(unname(REFERENCES[keys]), format) else character(0)
  out  <- c(text, refs)
  names(out) <- c('text', keys)

  new_mieco(out, 'methods_text', step = list())
}


# Leads of the sentences. A method of a wrapper: "<lead> <method's name>".
METHODS_WRAPPER_LEADS <- c(
  alpha_div     = 'Alpha diversity was measured by',
  beta_div      = 'Dissimilarities between samples were measured by',
  normalize     = 'Counts were transformed by',
  replace_zeros = 'Zeros were replaced by',
  batch_correct = 'Batch effects were removed by',
  feature_assoc = 'Associations between features were measured by',
  dist_ord      = 'Samples were ordinated by',
  count_ord     = 'Samples were ordinated by',
  dist_test     = 'Dissimilarities were tested by',
  alpha_test    = 'Alpha diversity was tested by',
  da_test       = 'Differential abundance of the features was tested by' )

# Other functions: the whole lead. The rest take their help page's title.
METHODS_FN_LEADS <- c(
  rarefy       = 'Counts were rarefied',
  qmp_rarefy   = 'Counts were rarefied to an even sampling depth (quantitative microbiome profiling)',
  qmp_scale    = 'Counts were scaled to the microbial load of each sample',
  alr          = 'Counts were transformed to additive log ratios',
  ilr          = 'Counts were transformed to isometric log ratios',
  philr        = 'Counts were transformed to phylogenetic isometric log ratios (PhILR)',
  count_rollup = 'The counts of the features in each group were summed' )


# The steps of `history` in the order to describe them: before each step,
# the steps of its further inputs (`inputs`); each distinct step once.
methods_flatten <- function (history) {
  out <- list()
  add <- function (steps) {
    for (s in steps) {
      if (!is.list(s) || !is.character(s$fn)) next
      for (h in s$inputs) add(h)
      if (!any(vapply(out, identical, logical(1), s))) out[[length(out) + 1L]] <<- s
    }
  }
  add(history)
  out
}


# Every method that a wrapper runs, by the name of its function: `wrapper`,
# `id`, `name` and `citation` (keys, space separated). Norms, which have no
# functions of their own, are named "normalize:<id>".
methods_registry <- function () {

  if (!is.null(SCHEMA_CACHE$methods_registry)) return (SCHEMA_CACHE$methods_registry)

  rows <- lapply(names(WRAPPER_REGISTRY), function (w) {
    df <- list_methods(w)
    fn <- vapply(df$id, function (id) registry_fn(WRAPPER_REGISTRY[[w]], id), '', USE.NAMES = FALSE)
    if (w == 'normalize') fn <- paste0('normalize:', df$id)
    data.frame(
      fn = fn, wrapper = w, id = df$id, name = df$name, citation = df$citation,
      stringsAsFactors = FALSE )
  })
  reg <- do.call(rbind, rows)
  reg <- reg[!is.na(reg$fn) & !duplicated(reg$fn), , drop = FALSE]
  rownames(reg) <- reg$fn

  SCHEMA_CACHE$methods_registry <- reg
  reg
}


# One step's sentence, in parts: `lead` (the text before the parenthesis),
# `call` (the call, as code), `keys` (its references) and `tail` (the text
# after the parenthesis).
methods_sentence <- function (step) {

  fn  <- step$fn
  reg <- methods_registry()
  key <- fn

  # normalize() names its method in `norm`.
  if (identical(fn, 'normalize')) {
    norm <- step$args$norm
    if (is.null(norm)) norm <- tryCatch(eval(formals(normalize)$norm), error = function (e) NULL)
    id   <- tryCatch(match_norm(norm[[1L]])$id, error = function (e) NA_character_)
    key  <- paste0('normalize:', id)
  }

  keys <- character(0)
  if (key %in% rownames(reg)) {
    row  <- reg[key, ]
    lead <- paste(METHODS_WRAPPER_LEADS[[row$wrapper]], row$name)
    keys <- strsplit(trimws(row$citation), '\\s+')[[1L]]
    keys <- keys[nzchar(keys) & keys %in% names(REFERENCES)]
  }
  else if (fn %in% names(METHODS_FN_LEADS)) {
    lead <- METHODS_FN_LEADS[[fn]]
  }
  else {
    title <- methods_title(fn)
    lead  <- if (is.null(title)) 'A further step was run'
             else paste0('The step "', title, '" was run')
  }

  args <- vapply(step$args, methods_value, '')
  if (length(args)) args <- paste(names(step$args), '=', args)
  call <- paste0(fn, '(', paste(args, collapse = ', '), ')')

  tail <- ''
  from <- vapply(step$inputs, function (h) {
    last <- h[[length(h)]]$fn
    if (is.character(last)) paste0(last, '()') else NA_character_
  }, '')
  from <- from[!is.na(from)]
  if (length(from))
    tail <- paste0(tail, ', with ', paste0('`', names(from), '` from `', from, '`', collapse = ' and '))

  n <- methods_permutations(step)
  if (!is.null(n)) tail <- paste0(tail, ', with ', n, ' permutations')

  list(lead = lead, call = call, keys = keys, tail = tail)
}


# The number of permutations of a step whose function takes them, as
# given or by default; NULL when there are none.
methods_permutations <- function (step) {
  f <- get0(step$fn, envir = ENV, mode = 'function', inherits = FALSE)
  if (is.null(f) || !'permutations' %in% names(formals(f))) return (NULL)
  n <- if ('permutations' %in% names(step$args)) step$args$permutations else formals(f)$permutations
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1) return (NULL)
  format(n, scientific = FALSE, trim = TRUE)
}


# The title of the help page of `fn`, or NULL.
methods_title <- function (fn) {
  rd <- rd_pages()[[fn]]
  if (is.null(rd)) return (NULL)
  tags  <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
  title <- rd[tags == '\\title']
  if (!length(title)) return (NULL)
  title <- trimws(gsub('\\s+', ' ', paste(rd_text(title[[1L]]), collapse = ' ')))
  if (nzchar(title)) title
}


# An argument's value as code. A string that holds a formula is shown bare.
methods_value <- function (val) {
  if (is.null(val)) return ('NULL')
  if (is.character(val) && length(val) == 1L && is.null(names(val)) &&
      !is.na(val) && grepl('~', val, fixed = TRUE))
    return (val)
  txt <- if (is.character(val)) ifelse(is.na(val), 'NA', paste0("'", val, "'"))
         else vapply(val, function (v) format(v, digits = 7L, trim = TRUE), '')
  if (!is.null(names(val))) txt <- paste(names(val), '=', txt)
  if (length(val) != 1L || !is.null(names(val))) txt <- paste0('c(', paste(txt, collapse = ', '), ')')
  txt
}


# References as cited in the text, named by key: "Bray & Curtis 1957",
# "Zhao et al. 2015". Two with the same label take their key's letter.
methods_cite <- function (keys) {

  if (!length(keys)) return (character(0))
  refs <- list_references(keys)

  label <- vapply(seq_along(keys), function (i) {
    authors <- refs$authors[[i]]
    if (is.na(authors) || is.na(refs$year[[i]])) return (keys[[i]])
    parts   <- strsplit(authors, '(?<=\\.),\\s+(?:&\\s+)?|,?\\s+&\\s+', perl = TRUE)[[1L]]
    et_al   <- grepl('^et al', parts)
    names   <- trimws(sub(',.*$', '', parts[!et_al]))
    who     <- if (any(et_al) || length(names) > 2L) paste(names[[1L]], 'et al.')
               else paste(names, collapse = ' & ')
    paste(who, refs$year[[i]])
  }, '')

  same <- label %in% label[duplicated(label)] & grepl('[0-9][a-z]$', keys)
  label[same] <- paste0(label[same], substring(keys[same], nchar(keys[same])))

  names(label) <- keys
  label
}


# The references' texts (markdown, with Rd's \doi{} and \url{}) as plain
# text or as markdown.
methods_reference <- function (text, format) {
  if (format == 'markdown') {
    text <- gsub('\\\\doi\\{([^}]*)\\}', '<https://doi.org/\\1>', text)
    text <- gsub('\\\\url\\{([^}]*)\\}', '<\\1>', text)
  } else {
    text <- gsub('\\\\doi\\{([^}]*)\\}', 'https://doi.org/\\1', text)
    text <- gsub('\\\\url\\{([^}]*)\\}', '\\1', text)
    text <- gsub('*', '', text, fixed = TRUE)
  }
  text
}


# The paragraph, wrapped, then the references with a hanging indent.
print_mieco_methods_text <- function (x, width = NULL, ...) {
  if (is.null(width)) width <- getOption('width', 80L)
  txt  <- unclass(mieco_plain(x))
  refs <- txt[-1L]
  writeLines(strwrap(txt[[1L]], width = width))
  if (length(refs)) {
    writeLines(c('', 'References', ''))
    for (r in refs) writeLines(strwrap(r, width = width, exdent = 4L))
  }
  invisible(x)
}
