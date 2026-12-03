# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# The `norm` choices, for programmatic access. The codes and the C code are
# in validate.r (NORM_NAMES) and src/normalize.c; this table describes them.
#
#   kind         'none', 'scaling' (divides each sample's values),
#                'presence' (0/1), 'log_ratio', or 'size_factor' (divides
#                each sample's counts by a library-size factor).
#   pseudocount  Whether `pseudocount` is used.
#   dense        Whether zeros get a value, so the result is dense.
#   alt_ids      Other names, space separated (lower case, letters only).
#------------------------------------------------------------------------------
NORMS <- utils::read.csv(
  quote            = "",
  strip.white      = TRUE,
  stringsAsFactors = FALSE,
  na.strings       = "",
  text             = "
    name,                               id,            kind,        pseudocount, dense, alt_ids
    None,                               none,          none,        FALSE,       FALSE, raw counts identity
    Relative Abundance,                 percent,       scaling,     FALSE,       FALSE, tss totalsumscaling proportion proportions relative
    Chord,                              chord,         scaling,     FALSE,       FALSE,
    Hellinger,                          hellinger,     scaling,     FALSE,       FALSE,
    Presence/Absence,                   binary,        presence,    FALSE,       FALSE, presenceabsence pa
    Centered Log Ratio,                 clr,           log_ratio,   TRUE,        TRUE,  centeredlogratio
    Robust Centered Log Ratio,          rclr,          log_ratio,   FALSE,       FALSE, robustcenteredlogratio robustclr
    Log Relative Abundance,             log,           log_ratio,   TRUE,        TRUE,  logtss logrelativeabundance
    Chi-Square,                         chisq,         scaling,     FALSE,       FALSE, chisquare
    Cumulative Sum Scaling,             css,           size_factor, FALSE,       FALSE, cumulativesumscaling cumnorm
    Trimmed Mean of M-values,           tmm,           size_factor, FALSE,       FALSE, trimmedmeanofmvalues
    Relative Log Expression,            rle,           size_factor, FALSE,       FALSE, relativelogexpression medianofratios
    Relative Log Expression (poscounts), rle_poscounts, size_factor, FALSE,      FALSE, poscounts
    Geometric Mean of Pairwise Ratios,  gmpr,          size_factor, FALSE,       FALSE, geometricmeanofpairwiseratios
  " )



#' Find and Browse the Normalizations
#'
#' Programmatic access to the transformations that `norm` names, in
#' [normalize()] and in every function with a `norm` argument.
#'
#' @param norm  The name of a normalization to search for. Supports partial
#'        matching and is not case sensitive.
#'
#' @param val   Sets the return value for `list_norms()`. One of
#'        `"data.frame"` (the default), `"list"`, `"id"`, or `"name"`.
#'
#' @param nm   What value to use for the names of the returned object: `NA`
#'        (no names), `"id"`, or `"name"`. Default: `"id"` when
#'        `val = "list"`, otherwise `NA`.
#'
#' @param kind  Limit `list_norms()` to one kind of normalization:
#'        `"scaling"`, `"presence"`, `"log_ratio"`, `"size_factor"`, or
#'        `"none"`. Default: `NULL` (all).
#'
#' @return
#'
#' **`match_norm()`**
#'
#' A `list` with the following elements.
#'
#' * `id` : Its ID, the value `norm` takes, e.g. `"clr"`
#' * `name` : The normalization's name, e.g. `"Centered Log Ratio"`
#' * `kind` : `"scaling"` (each sample's values divided by one number),
#'   `"presence"`, `"log_ratio"`, `"size_factor"` (each sample's counts
#'   divided by a library-size factor; see [size_factors()]), or `"none"`
#' * `pseudocount` : Whether it uses `pseudocount`
#' * `dense` : Whether zeros get a value, so that a sparse table becomes
#'   dense
#'
#' **`list_norms()`**
#'
#' * `val = "data.frame"` : A data.frame with the columns above.
#' * `val = "list"` : A list of objects as returned by `match_norm()`.
#' * `val = "id"` : A character vector of IDs.
#' * `val = "name"` : A character vector of names.
#'
#' Not every function takes every normalization: each function's `norm`
#' argument says which it accepts, and [normalize()] takes all but
#' `"none"`.
#'
#' @seealso [normalize()], [size_factors()]
#'
#' @rdname norms
#' @export
#'
#' @examples
#'
#'     # A data.frame of all the normalizations.
#'     list_norms()
#'
#'     # The log-ratio ones.
#'     list_norms('id', kind = 'log_ratio')
#'
#'     # Find one by another name.
#'     match_norm('TSS')$id
#'
list_norms <- function (
    val  = c('data.frame', 'list', 'id', 'name'),
    nm   = c(NA, 'id', 'name'),
    kind = NULL ) {

  val <- match.arg(val)

  if (missing(nm)) { nm <- ifelse(val == 'list', 'id', NA) }
  else             { nm <- match.arg(nm)                    }

  df <- NORMS

  if (!is.null(kind)) {
    kinds <- unique(df$kind)
    if (!is.character(kind) || length(kind) != 1 || is.na(kind) || !kind %in% kinds)
      stop_input('`kind` must be NULL or one of ', paste0('"', kinds, '"', collapse = ', '), '.', arg = 'kind')
    df <- df[df$kind == kind, , drop = FALSE]
  }

  df <- df[, c('id', 'name', 'kind', 'pseudocount', 'dense'), drop = FALSE]
  if (val == 'data.frame') df <- method_info_cols(df, 'normalize')
  rownames(df) <- NULL

  if (val == 'data.frame') {
    if (!is.na(nm)) rownames(df) <- df[[nm]]
    return (df)
  }

  result <- if (val == 'list') lapply(seq_len(nrow(df)), function (i) as.list(df[i, ])) else df[[val]]
  if (!is.na(nm)) names(result) <- df[[nm]]
  result
}



#' @rdname norms
#' @export
match_norm <- function (norm) {

  if (!is.character(norm)) stop_input('`norm` must be a character vector', arg = 'norm')
  if (length(norm) != 1)   stop_input('`norm` must be length 1', arg = 'norm')
  if (is.na(norm))         stop_input('`norm` must not be NA', arg = 'norm')

  df <- NORMS
  as_info <- function (id) {
    row <- df[df$id == id, c('id', 'name', 'kind', 'pseudocount', 'dense')]
    rownames(row) <- NULL
    as.list(row)
  }

  if (norm %in% df$id) return (as_info(norm))

  needle <- gsub('[^a-z]', '', tolower(norm))
  if (nchar(needle) == 0) stop_input('`norm` must contain alphabetic characters', arg = 'norm')

  # Exact id, name or other name first; then prefixes.
  keys <- lapply(seq_len(nrow(df)), function (i) {
    alt <- if (is.na(df$alt_ids[i])) character(0) else strsplit(df$alt_ids[i], ' +')[[1]]
    unique(c(gsub('[^a-z]', '', tolower(c(df$id[i], df$name[i]))), alt))
  })
  exact <- df$id[vapply(keys, function (k) needle %in% k, logical(1))]
  if (length(exact) == 1) return (as_info(exact))

  hits <- df$id[vapply(keys, function (k) any(startsWith(k, needle)), logical(1))]
  if (length(hits) == 1) return (as_info(hits))

  if (length(hits) > 1)
    stop_input('`norm = "', norm, '"` matches multiple options: ', paste(collapse = ', ', hits), arg = 'norm')

  stop_input(
    '`norm = "', norm, '"` does not match any option: ',
    paste(collapse = ', ', df$id), arg = 'norm' )
}
