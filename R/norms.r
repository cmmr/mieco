# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# The `norm` choices, for programmatic access. The codes and the C code are
# in validate.r (NORM_NAMES) and src/core/normalize.c; this table describes them.
#
#   kind         'none', 'scaling' (divides each sample's values),
#                'presence' (0/1), 'log_ratio', or 'size_factor' (divides
#                each sample's counts by a library-size factor).
#   pseudocount  Whether `pseudocount` is used.
#   dense        Whether zeros get a value, so the result is dense.
#   negative     Whether it can give negative values (from non-negative
#                counts): the logs. The metrics for abundances refuse them
#                (METRICS$values).
#   alt_ids      Other names, space separated (lower case, letters only).
#------------------------------------------------------------------------------
NORMS <- utils::read.csv(
  quote            = "",
  strip.white      = TRUE,
  stringsAsFactors = FALSE,
  na.strings       = "",
  text             = "
    name,                               id,            kind,        pseudocount, dense, negative, alt_ids
    None,                               none,          none,        FALSE,       FALSE, FALSE,    raw counts identity
    Relative Abundance,                 percent,       scaling,     FALSE,       FALSE, FALSE,    tss totalsumscaling proportion proportions relative
    Chord,                              chord,         scaling,     FALSE,       FALSE, FALSE,
    Hellinger,                          hellinger,     scaling,     FALSE,       FALSE, FALSE,
    Presence/Absence,                   binary,        presence,    FALSE,       FALSE, FALSE,    presenceabsence pa
    Centered Log Ratio,                 clr,           log_ratio,   TRUE,        TRUE,  TRUE,     centeredlogratio
    Robust Centered Log Ratio,          rclr,          log_ratio,   FALSE,       FALSE, TRUE,     robustcenteredlogratio robustclr
    Log Relative Abundance,             log,           log_ratio,   TRUE,        TRUE,  TRUE,     logtss logrelativeabundance
    Chi-Square,                         chisq,         scaling,     FALSE,       FALSE, FALSE,    chisquare
    Cumulative Sum Scaling,             css,           size_factor, FALSE,       FALSE, FALSE,    cumulativesumscaling cumnorm
    Trimmed Mean of M-values,           tmm,           size_factor, FALSE,       FALSE, FALSE,    trimmedmeanofmvalues
    Relative Log Expression,            rle,           size_factor, FALSE,       FALSE, FALSE,    relativelogexpression medianofratios
    Relative Log Expression (poscounts), rle_poscounts, size_factor, FALSE,      FALSE, FALSE,    poscounts
    Geometric Mean of Pairwise Ratios,  gmpr,          size_factor, FALSE,       FALSE, FALSE,    geometricmeanofpairwiseratios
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
#' * `negative` : Whether it can give negative values (`'clr'`, `'rclr'`
#'   and `'log'`), which the metrics for abundances (see [list_metrics()]'s
#'   `values`) can't take
#'
#' **`list_norms()`**
#'
#' * `val = "data.frame"` : A data.frame with the columns above.
#' * `val = "list"` : A list of objects as returned by `match_norm()`.
#' * `val = "id"` : A character vector of IDs.
#' * `val = "name"` : A character vector of names.
#'
#' Not every function takes every normalization: each function's `norm`
#' argument says which it accepts, as do its choices in [mieco_schema()].
#' [normalize()] takes them all.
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

  df <- df[, c('id', 'name', 'kind', 'pseudocount', 'dense', 'negative'), drop = FALSE]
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



#' Record of Normalizations
#'
#' A count table that a mieco function transformed remembers what was done
#' to it, in `attr(x, ".mieco")$norm`: a character vector of the steps, in
#' order, such as `c("rarefy", "clr")`. mieco reads it to refuse a second
#' transformation that would silently distort the data, such as taking the
#' centered log ratio of values that are already log ratios, or the
#' Hellinger transformation of a Hellinger-transformed table.
#'
#' @section What is recorded:
#'
#' | Step | Recorded by |
#' | :--- | :---------- |
#' | `"rarefy"` | [rarefy()], and [qmp_rarefy()] (before `"qmp"`) |
#' | a `norm` id, such as `"percent"`, `"hellinger"` or `"clr"` | [normalize()] (nothing for `"none"`); results of functions with a `norm` argument record the one they applied |
#' | `"zeros"` | [replace_zeros()], [replace_zeros_mult()], [replace_zeros_gbm()], [replace_zeros_sq()], [replace_zeros_bl()], [replace_zeros_czm()] |
#' | `"qmp"` | [qmp_scale()], [qmp_rarefy()] |
#' | `"alr"`, `"ilr"`, `"philr"` | [alr()], [ilr()], [philr()]; [philr_distance()] records `"philr"` on its distances |
#' | `"batch"` | [batch_correct()], [mmuphin()], [combat()], [combat_seq()], [conqur()], [percentile_norm()] ([combat()] records its own `norm` first) |
#'
#' A transformed base `matrix` has the class `c("mieco", "matrix",
#' "array")`, and prints as a plain matrix. A \pkg{Matrix} or \pkg{slam}
#' table keeps its class, and only gets the attribute. The record follows
#' the table into what is made from it: the distance matrix of a rarefied
#' table, and the ordination of those distances, record `"rarefy"` too (see
#' [mieco]).
#'
#' The record is only kept while mieco makes the table: subsetting it with
#' `[`, or any other function, gives a plain table without a record. That
#' is the safe direction: mieco then knows nothing about the values, and
#' refuses nothing.
#'
#' @section The gate:
#' Before transforming a table, mieco reads its record, works out what its
#' values now are, and refuses a step that would distort them. Rarefying,
#' size factors (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"`, `"gmpr"`)
#' and most zero replacements need counts; logs of logs, and square roots
#' of square roots, are not what anyone meant. Steps that only rescale each
#' sample (`"percent"`, `"chord"`, the size factors, `"qmp"`, and zero
#' replacement, which returns proportions) leave values that every
#' transformation that ignores each sample's scale can take as they are.
#'
#' | The table's values, after | May be followed by |
#' | :------------------------ | :----------------- |
#' | nothing, `"rarefy"` (counts) | anything |
#' | `"percent"`, `"chord"`, `"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"`, `"gmpr"`, `"qmp"`, `"zeros"` (each sample rescaled) | anything except rarefying and size factors |
#' | `"hellinger"` | `"chord"` (which changes nothing) and `"binary"` |
#' | `"chisq"` | `"binary"` |
#' | `"binary"` | `"binary"` (which changes nothing) |
#' | `"clr"`, `"rclr"`, `"log"`, `"alr"`, `"ilr"`, `"philr"` (logs) | nothing |
#'
#' Batch correction may follow anything, and changes nothing about what the
#' values are (the methods that need counts check for them).
#' [count_rollup()] records nothing either; it sums counts or rescaled
#' values, and refuses square roots, chi-square values, presences and
#' logs, whose sums don't stand for the groups. `norm = "none"` is never
#' refused. [log_ratio()], [balance()],
#' [variation_array()] and [coda_dendrogram()], which take log ratios of
#' the table, are refused where a log-ratio transform would be.
#'
#' A refusal is an error of class `mieco_norm_error` (see
#' [mieco_conditions]). The functions that need counts also refuse values
#' that aren't whole numbers, record or not.
#'
#' @section Overriding:
#' If you know better, drop the record, and mieco refuses nothing:
#' `attr(x, ".mieco") <- NULL`. Or start from the untransformed table, or
#' give `norm = "none"` to a function that would otherwise transform the
#' table again.
#'
#' @seealso [normalize()], [rarefy()], [mieco]
#'
#' @name mieco_norm
#' @examples
#'     x <- rarefy(ex_counts)
#'     attr(x, '.mieco')$norm
#'
#'     # The record follows the table to its distances and ordination.
#'     attr(pcoa(bray(x)), '.mieco')$norm
#'
#'     y <- normalize(x, 'clr', pseudocount = 1)
#'     attr(y, '.mieco')$norm
#'
#'     # The centered log ratio of log ratios: refused.
#'     try(normalize(y, 'clr'))
#'
#'     # Relative abundances of relative abundances change nothing: allowed.
#'     p <- normalize(normalize(ex_counts, 'percent'), 'percent')
#'     attr(p, '.mieco')$norm
#'
#'     # Overriding the gate.
#'     h <- normalize(ex_counts, 'hellinger')
#'     try(normalize(h, 'chisq'))
#'     attr(h, '.mieco') <- NULL
#'     attr(normalize(h, 'chisq'), '.mieco')$norm
NULL



#------------------------------------------------------------------------------
# The gate (?mieco_norm). Each step leaves the table's values in a state;
# each state allows only some steps after it.
#
#   counts     raw counts, or rarefied counts.
#   scaled     each sample divided by its own number: proportions, chord,
#              size factors, QMP, zero replacement (proportions).
#   hellinger  square roots of proportions.
#   chisq      the chi-square transformation.
#   binary     presence/absence.
#   log        logs or log ratios.
#
# Steps that keep the state: 'rarefy' (from counts only), 'batch', and
# 'rollup' (count_rollup(), which records nothing: from counts or scaled
# values only).
#------------------------------------------------------------------------------

# The size-factor norms, which need counts.
NORM_SIZE_FACTORS <- c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')

# The state each step leaves the values in (NA: unchanged). 'log_ratio' is
# log_ratio(), balance(), variation_array() and coda_dendrogram(), which
# gate but return no table.
NORM_STATES <- c(
  rarefy = NA, batch = NA, rollup = NA,
  percent = 'scaled', chord = 'scaled', css = 'scaled', tmm = 'scaled',
  rle = 'scaled', rle_poscounts = 'scaled', gmpr = 'scaled', qmp = 'scaled',
  zeros = 'scaled', hellinger = 'hellinger', chisq = 'chisq', binary = 'binary',
  clr = 'log', rclr = 'log', log = 'log', alr = 'log', ilr = 'log',
  philr = 'log', log_ratio = 'log' )


# The state that the recorded steps `norm` leave the values in.
norm_state <- function (norm) {
  state <- 'counts'
  for (id in norm) {
    if (!id %in% names(NORM_STATES) || is.na(NORM_STATES[[id]])) next
    if (state == 'hellinger' && id == 'chord') next  # chord changes nothing
    state <- NORM_STATES[[id]]
  }
  state
}


# Whether step `id` may follow values in `state`.
norm_allowed <- function (state, id) {
  if (id %in% c('none', 'batch') || !id %in% names(NORM_STATES)) return (TRUE)
  switch(
    EXPR      = state,
    counts    = TRUE,
    scaled    = !id %in% c('rarefy', NORM_SIZE_FACTORS),
    hellinger = id %in% c('chord', 'binary'),
    chisq     = ,
    binary    = id == 'binary',
    FALSE )
}


# The record of a table that a mieco function transformed: the `norm` of its
# `.mieco`, when it is a table (kind 'table' or 'batch'); otherwise none. The
# record of another result (distances, an ordination) is of the counts
# behind it, not of its own values.
norm_record <- function (x) {
  info <- attr(x, '.mieco', exact = TRUE)
  if (!is.list(info) || !any(c('table', 'batch') %in% info$kind)) return (character(0))
  if (is.character(info$norm)) info$norm else character(0)
}


# Refuses the steps `applying` (ids, in order) on a table whose record is
# `prior`, when one would distort it: an error of class mieco_norm_error.
# `arg` names the table; `norm_arg = TRUE` when the step is the caller's
# `norm` argument, which `norm = 'none'` avoids.
norm_gate <- function (prior, applying, arg = 'counts', norm_arg = FALSE) {

  prior <- as.character(prior)
  done  <- prior

  for (id in applying) {

    state <- norm_state(done)
    if (!norm_allowed(state, id)) {

      now <- switch(
        EXPR      = state,
        scaled    = 'its samples are rescaled, no longer counts',
        hellinger = 'its values are square roots of proportions',
        chisq     = 'its values are chi-square transformed',
        binary    = 'its values are presence/absence (0 and 1)',
        log       = 'its values are logs or log ratios' )
      step <- norm_step_label(id)
      why  <- if (state == 'scaled') paste(step, 'needs counts')
              else paste(step, 'would distort them')

      stop_input(
        '`', arg, '` was already transformed by mieco (',
        paste0("'", prior, "'", collapse = ', '), '), so ', now, ': ', why,
        '. Start from the untransformed table',
        if (norm_arg) ", or use `norm = 'none'`", '. If you are sure, ',
        'remove the record first: `attr(', arg, ", '.mieco') <- NULL` ",
        '(see ?mieco_norm).',
        arg = arg, class = 'mieco_norm_error' )
    }

    done <- c(done, id)
  }

  invisible()
}


# A table that mieco transformed (mieco_table()) as the plain table: without
# `.mieco` (nor filter_features()'s attributes), and a base matrix without a
# class attribute.
table_plain <- function (x) {
  attr(x, '.mieco') <- NULL
  for (a in c('n_kept', 'n_dropped', 'rule')) attr(x, a) <- NULL
  if (!isS4(x)) {
    cls <- setdiff(oldClass(x), c('mieco', 'matrix', 'array'))
    oldClass(x) <- if (length(cls)) cls
  }
  x
}

# Printed, and as.matrix(), as the plain table.
print_mieco_table <- function (x, ...) {
  y <- table_plain(x)
  attr(y, 'tree') <- NULL   # filter_features() keeps a table's tree
  print(y, ...)
  invisible(x)
}

as_matrix_mieco_table <- function (x, ...) as.matrix(table_plain(x), ...)

# Arithmetic on a table gives the plain values.
after_math_mieco_table <- function (res) math_plain(res)


# How norm_gate() names a step.
norm_step_label <- function (id) {
  switch(
    EXPR      = id,
    rarefy    = 'rarefying',
    rollup    = 'summing features',
    zeros     = 'zero replacement',
    qmp       = 'scaling to a microbial load (QMP)',
    alr       = 'the alr transform',
    ilr       = 'the ilr transform',
    philr     = 'the PhILR transform',
    log_ratio = 'a log ratio',
    paste0("`norm = '", id, "'`") )
}
