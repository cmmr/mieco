# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# What is known of the data: the summary that mieco_check() and
# mieco_resolve() take as `data` (schema_data()), and mieco_data(), which
# makes it from the objects themselves.
#------------------------------------------------------------------------------

# The words for what a count table holds, as the registries' `input` column
# has them.
DATA_VALUES <- c('counts', 'proportions', 'abundances')

# The fields of the summary's list form.
DATA_FIELDS <- c('columns', 'features', 'tips', 'ranks', 'n_samples', 'n_features', 'tree', 'values')


# A column of sample metadata, as the summary describes it: its class, and
# for a categorical column its levels and the samples in each (`n`, in the
# order of the levels) and whether it is a factor (`factor`: its levels
# then have an order), for a numeric one its number of distinct values
# (`n_distinct`); the samples whose value is missing (`n_missing`).
# mieco_data() adds `constant` (constant_columns()).
data_column <- function (v) {
  miss <- sum(is.na(v))
  if (is.numeric(v) && !is.factor(v))
    return (list(class = 'numeric', n_distinct = length(unique(v[!is.na(v)])), n_missing = miss))
  lev <- if (is.factor(v)) levels(v) else sort(unique(as.character(v[!is.na(v)])))
  n   <- as.numeric(table(factor(as.character(v[!is.na(v)]), levels = lev)))
  list(class = 'categorical', levels = lev, n = n, n_missing = miss, factor = is.factor(v))
}


# For each column of `data`, the other columns that are the same in all the
# samples of each of its levels, but for missing values: of a subject's
# column, the treatment and the sex, not the time. NULL (nothing to say) for
# a column without repeated values, and for measurements (numbers that are not
# all whole, as subjects' numbers are). A list named by column.
#
# With n samples and p columns, reading the values takes O(n p), and each
# column that groups the samples O(n) and a look at CONSTANT_LOOK pairs of
# samples of one level, for all the other columns at once, which rules out
# nearly all of those that change; only the few left are compared in every
# sample, O(n) each. So O(n p + p^2) in all, where comparing every pair of
# columns takes O(n p^2) (0.14 s for 150 columns of 5,000 samples, not 10 s).
CONSTANT_LOOK <- 200L
constant_columns <- function (data) {

  n     <- nrow(data)
  flat  <- vapply(data, function (v) is.atomic(v) && is.null(dim(v)), logical(1))
  # Each value's number among its column's: equal numbers for equal values.
  codes <- lapply(data[flat], function (v) { u <- unique(v[!is.na(v)]); match(v, u) })
  codes <- matrix(as.integer(unlist(codes)), n, sum(flat), dimnames = list(NULL, names(data)[flat]))
  gaps  <- colSums(is.na(codes)) > 0
  k     <- vapply(seq_len(ncol(codes)), function (j) max(0L, codes[, j], na.rm = TRUE), 1L)

  of <- function (j) {
    by <- codes[, j]
    v  <- data[[which(flat)[[j]]]]
    if (k[[j]] == n - sum(is.na(by)) || (is.numeric(v) && any(v %% 1 != 0, na.rm = TRUE))) return (NULL)

    # Each sample against the first of its level. (A column with more
    # values than this one has levels must change.)
    first <- match(by, by)
    rows  <- which(!is.na(by) & first != seq_len(n))
    x     <- setdiff(seq_along(k), j)
    if (!gaps[[j]]) x <- x[k[x] <= k[[j]]]
    look  <- rows[unique(round(seq(1, length(rows), length.out = min(length(rows), CONSTANT_LOOK))))]
    x     <- x[colSums(codes[look, x, drop = FALSE] != codes[first[look], x, drop = FALSE], na.rm = TRUE) == 0]
    same  <- vapply(x, function (i) {
      if (gaps[[i]]) is.null(changed_within(codes[, i], by))
      else !any(codes[rows, i] != codes[first[rows], i])
    }, logical(1))
    colnames(codes)[x[same]]
  }
  out <- stats::setNames(vector('list', length(data)), names(data))
  out[flat] <- lapply(seq_along(k), of)
  out
}


# What mieco_check() and mieco_resolve() know of the data: list(columns,
# features, tips, ranks, n_samples, n_features, tree, values), each NULL
# when unknown; and `frame`, the data frame itself where that was given.
schema_data <- function (data) {

  if (is.null(data)) return (list())
  data <- sample_data(data)  # rbiom's `.sample` column, or an object's metadata

  if (is.data.frame(data))
    return (list(columns = lapply(data, data_column), n_samples = nrow(data), frame = data))

  if (!is.list(data) || is.null(names(data)) || !all(names(data) %in% DATA_FIELDS))
    stop_input(
      '`data` must be NULL, a data frame of sample metadata, or a list with ',
      paste0('`', DATA_FIELDS[-length(DATA_FIELDS)], '`', collapse = ', '), ' and `values`.', arg = 'data' )

  cols <- data$columns
  if (!is.null(cols) && (!is.list(cols) || (length(cols) && is.null(names(cols)))))
    stop_input('`data$columns` must be a list named by column.', arg = 'data')
  for (nm in names(cols)) {
    k <- cols[[nm]]
    if (!identical(k$class, 'numeric') && !identical(k$class, 'categorical'))
      stop_input('`data$columns$', nm, '$class` must be "numeric" or "categorical".', arg = 'data')
    if (!is.null(k$levels)) k$levels <- as.character(unlist(k$levels))
    if (!is.null(k[['n']])) {
      k[['n']] <- as.numeric(unlist(k[['n']]))
      if (length(k[['n']]) != length(k$levels) || anyNA(k[['n']]))
        stop_input('`data$columns$', nm, '$n` must give the samples of each of its `levels`.', arg = 'data')
    }
    if (!is.null(k$n_missing) && !(is.numeric(unlist(k$n_missing)) && length(unlist(k$n_missing)) == 1L))
      stop_input('`data$columns$', nm, '$n_missing` must be a number.', arg = 'data')
    if (!is.null(k$n_missing)) k$n_missing <- as.numeric(unlist(k$n_missing))
    if (!is.null(k$n_distinct) && !(is.numeric(unlist(k$n_distinct)) && length(unlist(k$n_distinct)) == 1L &&
                                     !is.na(unlist(k$n_distinct)) && unlist(k$n_distinct) >= 0))
      stop_input('`data$columns$', nm, '$n_distinct` must be a number.', arg = 'data')
    if (!is.null(k$n_distinct)) k$n_distinct <- as.numeric(unlist(k$n_distinct))
    if (!is.null(k$constant)) k$constant <- as.character(unlist(k$constant))
    if (!is.null(k$factor)) {
      k$factor <- unlist(k$factor)
      if (!isTRUE(k$factor) && !isFALSE(k$factor))
        stop_input('`data$columns$', nm, '$factor` must be TRUE or FALSE.', arg = 'data')
    }
    cols[[nm]] <- k
  }

  one_number <- function (x, nm) {
    if (is.null(x)) return (NULL)
    x <- unlist(x)
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0)
      stop_input('`data$', nm, '` must be a number.', arg = 'data')
    as.integer(x)
  }

  values <- data$values
  if (!is.null(values)) {
    values <- unlist(values)
    if (!is.character(values) || length(values) != 1L || !values %in% DATA_VALUES)
      stop_input('`data$values` must be one of: ', paste(DATA_VALUES, collapse = ', '), '.', arg = 'data')
  }
  tree <- data$tree
  if (!is.null(tree) && !(is.logical(unlist(tree)) && length(unlist(tree)) == 1L && !is.na(unlist(tree))))
    stop_input('`data$tree` must be TRUE or FALSE.', arg = 'data')

  features <- if (!is.null(data$features)) as.character(unlist(data$features))
  tips     <- if (!is.null(data$tips))     as.character(unlist(data$tips))

  list(
    columns    = cols,
    features   = features,
    tips       = tips,
    ranks      = if (!is.null(data$ranks)) as.character(unlist(data$ranks)),
    n_samples  = one_number(data$n_samples, 'n_samples'),
    n_features = one_number(data$n_features, 'n_features') %||% (if (!is.null(features)) length(features)),
    tree       = if (!is.null(tree)) unlist(tree) else if (!is.null(tips)) TRUE,
    values     = values )
}



#' Summarize Data for mieco_check() and mieco_resolve()
#'
#' Makes, from the data themselves, the summary of the data that
#' [mieco_check()] and [mieco_resolve()] take as `data`: what a program that
#' keeps its data elsewhere would send as JSON.
#'
#' @param counts  A count table (samples in rows; or a phyloseq, rbiom,
#'        SummarizedExperiment or moxi object), or `NULL`.
#' @param data  A data frame of sample metadata, or `NULL`. When its row
#'        names are the samples of `counts`, only those rows are described.
#'        rbiom's metadata (`biom$metadata`), whose samples are a column
#'        `.sample`, or an rbiom, phyloseq, SummarizedExperiment or moxi
#'        object, whose metadata it is, serve too, as for every function's
#'        `data`. Without `data`, such an object as `counts` gives its own
#'        metadata, as the functions take it when an argument names one of
#'        its columns.
#' @param tree  A `phylo` tree of the features, or `NULL`: then the tree
#'        `counts` carries, if any.
#'
#' @return A list with `columns` (named by column, each `class`,
#'   `"numeric"` or `"categorical"`, and `n_missing`, the samples without a
#'   value; for a categorical column, its `levels`, `n`, the samples of
#'   each, and `factor`, whether it is a factor, whose levels have an order;
#'   for a numeric one, `n_distinct`, its number of distinct values; and
#'   for a column of categories or whole numbers that repeat, `constant`,
#'   the other columns that are the same in all the samples of each of its
#'   values, such as the treatment for a `subject` column: found in a time
#'   that grows with the size of `data`, not with every pair of its columns),
#'   `n_samples`, `features`, `n_features`, `tips` and `tree`
#'   (whether there is a tree), `ranks` (the ranks of the taxonomy that a
#'   phyloseq, rbiom, SummarizedExperiment or moxi `counts` holds, which
#'   `feature_groups` can name), and `values`: what the table holds,
#'   `"counts"` (whole numbers), `"proportions"` (each sample's values add
#'   up to 1) or `"abundances"` (any other non-negative values). Fields that
#'   can't be known from what is given are left out.
#'
#' @seealso [mieco_resolve()], [mieco_check()]
#'
#' @export
#' @examples
#'     meta <- data.frame(
#'       row.names = rownames(ex_counts),
#'       site      = c('gut', 'gut', 'skin', NA) )
#'     str(mieco_data(ex_counts, meta, ex_tree))
#'
mieco_data <- function (counts = NULL, data = NULL, tree = NULL) {

  out  <- list()
  data <- sample_data(data)  # rbiom's `.sample` column, or an object's metadata
  # Without `data`, an object's own metadata, which the functions use when
  # an argument names one of its columns (data_from_counts()).
  if (is.null(data) && inherits(counts, c('rbiom', 'phyloseq', 'SummarizedExperiment', 'moxi'))) {
    meta <- tryCatch(sample_data(counts), error = function (e) NULL)
    if (is.data.frame(meta) && ncol(meta)) data <- meta
  }

  if (!is.null(counts)) {
    # The ranks of the taxonomy an object holds, which `feature_groups`
    # can name.
    if (inherits(counts, c('phyloseq', 'rbiom', 'SummarizedExperiment', 'moxi'))) {
      tax <- tryCatch(taxonomy_embedded(counts), mieco_input_error = function (e) NULL)
      if (!is.null(tax))
        out$ranks <- tryCatch(colnames(taxonomy_table(tax)), mieco_input_error = function (e) NULL)
    }
    env <- new.env()
    env$counts <- counts
    env$tree   <- tree
    env$margin <- 1L
    validate_counts(env)
    m <- as.matrix(env$counts)  # base t() can't transpose a sparse table
    if (env$margin == 2L) m <- t(m)
    v <- m[!is.na(m)]
    out$n_samples  <- nrow(m)
    out$features   <- colnames(m)
    out$n_features <- ncol(m)
    out$values <- if (all(v %% 1 == 0)) 'counts'
                  else if (all(abs(rowSums(m, na.rm = TRUE) - 1) < 1e-6)) 'proportions'
                  else 'abundances'
    tree <- env$tree
    if (!is.null(data) && !is.null(rownames(m)) && all(rownames(m) %in% rownames(data)))
      data <- data[rownames(m), , drop = FALSE]
  }

  if (!is.null(data)) {
    if (!is.data.frame(data)) stop_input('`data` must be a data frame.', arg = 'data')
    out$columns <- lapply(data, data_column)
    const <- constant_columns(data)
    for (j in seq_along(data)) out$columns[[j]]$constant <- const[[j]]
    if (is.null(out$n_samples)) out$n_samples <- nrow(data)
  }

  if (!is.null(tree)) {
    tree <- moxi_tree(tree)
    if (!inherits(tree, 'phylo')) stop_input('`tree` must be a phylo object.', arg = 'tree')
    out$tips <- tree$tip.label
    out$tree <- TRUE
  }
  else if (!is.null(counts)) out$tree <- FALSE

  out[intersect(DATA_FIELDS, names(out))]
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


# What is known of a samples argument's value `v`, a column name of `data`
# or the values: list(name, class, levels, n, n_missing, n_samples), each
# NULL when unknown. NULL for no value.
samples_facts <- function (v, info) {
  if (is.null(v)) return (NULL)
  if (is.list(v) && all(vapply(v, function (x) is.atomic(x) && length(x) == 1L, logical(1))))
    v <- unlist(v, use.names = FALSE)
  if (is.character(v) && length(v) == 1L && !is.na(v)) {
    col <- info$columns[[v]]
    if (is.null(col)) return (list(name = v))
    return (list(
      name = v, class = col$class, levels = if (identical(col$class, 'categorical')) col$levels,
      n = col[['n']], n_distinct = col$n_distinct, n_missing = col$n_missing, n_samples = info$n_samples,
      factor = col$factor ))
  }
  if (!is.atomic(v) || !length(v)) return (list())
  k <- data_column(v)
  c(k, list(n_samples = length(v)))
}


# Whether a condition holds for the value `v` of its `param`. `info` is the
# data summary (schema_data()); `value`, a function of an argument's name
# giving its value, for an `any` and for a condition that names another
# argument (`levels_below_samples`, `constant_within`).
rule_holds <- function (c, v, info = list(), value = NULL) {

  if (!is.null(c[['any']]))
    return (any(vapply(c[['any']], function (x)
      rule_holds(x, if (!is.null(value)) value(x[['param']]), info, value), logical(1))))

  # `complete` of the metadata: no column of it has missing values.
  if (identical(c[['param']], 'data') && isTRUE(c[['complete']]))
    return (all(vapply(info$columns, function (k) (k$n_missing %||% 0) == 0, logical(1))))

  one <- length(v) == 1L && !is.list(v)
  if (isTRUE(c[['is_null']])) return (is.null(v))

  # The number of distinct values, or NA when unknown: the levels of a
  # categorical column, and a numeric column's `n_distinct` (where the
  # function reads its numbers as groups: `n_levels`; `min_levels` and
  # `max_levels` are of an outcome that may be numbers); not one number
  # (such as alpha_power()'s number of groups) as a sample's value.
  n_lev <- function (numbers = TRUE) {
    if (is.character(v) && length(v) == 1L) {
      col <- info$columns[[v]]
      if (numbers && identical(col$class, 'numeric') && !is.null(col$n_distinct)) return (col$n_distinct)
      if (is.null(col) || !identical(col$class, 'categorical') || is.null(col$levels)) return (NA_integer_)
      return (length(col$levels))
    }
    if (is.numeric(v) && length(v) == 1L) return (NA_integer_)
    length(unique(v[!is.na(v)]))
  }

  if (!is.null(c[['n_levels']])) {
    if (is.null(v)) return (FALSE)
    n <- n_lev()
    return (is.na(n) || n == c[['n_levels']])
  }
  if (!is.null(c[['max_levels']])) {
    if (is.null(v) || (is.numeric(v) && !(is.character(v) && length(v) == 1L))) return (TRUE)
    n <- n_lev(numbers = FALSE)
    return (is.na(n) || n <= c[['max_levels']])
  }
  if (!is.null(c[['min_levels']])) {
    if (is.null(v)) return (TRUE)
    f <- samples_facts(v, info)
    if (identical(f$class, 'numeric') && !is.null(f$name)) return (TRUE)
    n <- n_lev(numbers = FALSE)
    return (is.na(n) || n >= c[['min_levels']])
  }
  if (!is.null(c[['class']])) {
    f <- samples_facts(v, info)
    return (is.null(f$class) || identical(f$class, c[['class']]))
  }
  if (!is.null(c[['min_per_level']])) {
    f <- samples_facts(v, info)
    if (is.null(f[['n']]) || !identical(f$class, 'categorical')) return (TRUE)
    n <- f[['n']][f[['n']] > 0]
    return (all(n >= c[['min_per_level']]))
  }
  if (isTRUE(c[['complete']])) {
    f <- samples_facts(v, info)
    return (is.null(f$n_missing) || f$n_missing == 0)
  }
  if (isTRUE(c[['ordered']])) {
    f <- samples_facts(v, info)
    return (!identical(f$class, 'categorical') || !isFALSE(f$factor))
  }
  if (!is.null(c[['levels_below_samples']])) {
    room <- levels_room(c, v, info, value)
    return (is.null(room) || room$levels < room$room)
  }
  if (!is.null(c[['constant_within']]))
    return (!length(changing_columns(c, v, info, value)))

  if (!is.null(c[['is']]))  return (one && isTRUE(v %in% c[['is']]))
  if (!is.null(c[['not']])) return (!(one && isTRUE(v %in% c[['not']])))
  if (isTRUE(c[['not_null']])) return (!is.null(v))
  # Of several values (from R also a list, or constraint matrices, which
  # are none of the choices).
  for (key in c('some', 'none'))
    if (!is.null(c[[key]]))
      return (any(unlist(Filter(is.character, as.list(v))) %in% c[[key]]) == (key == 'some'))
  if (!is.null(c[['above']])) {
    o   <- if (!is.null(value)) value(c[['above']])
    num <- function (x) is.numeric(x) && length(x) == 1L && !is.na(x)
    return (!num(v) || !num(o) || v > o)
  }
  if (!is.null(c[['min']]) || !is.null(c[['max']])) {
    if (!one || !is.numeric(v) || is.na(v)) return (FALSE)
    if (!is.null(c[['min']]) && (if (isTRUE(c[['exclusive_min']])) v <= c[['min']] else v < c[['min']])) return (FALSE)
    if (!is.null(c[['max']]) && (if (isTRUE(c[['exclusive_max']])) v >= c[['max']] else v > c[['max']])) return (FALSE)
  }
  TRUE
}


# For `levels_below_samples`: the number of levels of `v`, and the room
# for them, the share of the samples rounded down (`share` the number, or
# the argument that holds it). NULL when either is unknown.
levels_room <- function (c, v, info, value = NULL) {
  share <- c[['levels_below_samples']]
  arg   <- NULL
  if (is.character(share)) {
    arg   <- share
    share <- if (!is.null(value)) value(arg)
  }
  if (!is.numeric(share) || length(share) != 1L || is.na(share)) return (NULL)
  f <- samples_facts(v, info)
  # A numeric column's distinct values are read as its levels.
  lev <- if (identical(f$class, 'numeric') && !is.null(f$n_distinct)) f$n_distinct
         else if (!is.null(f$levels) && identical(f$class, 'categorical'))
           sum(if (is.null(f[['n']])) rep(1, length(f$levels)) else f[['n']] > 0)
  if (is.null(lev)) return (NULL)
  n <- info$n_samples %||% f$n_samples %||% (if (!is.null(f[['n']])) sum(f[['n']]) + (f$n_missing %||% 0))
  if (is.null(n)) return (NULL)
  list(levels = lev, room = floor(n * share), n = n, share = share, arg = arg)
}


# For `constant_within`: of the columns that `v` names, the value of an
# argument that takes columns or of `formula`, those known to change within
# the levels of the column that the other argument names (of a formula, those
# that changing_terms() gives of its tested terms). Without the data frame,
# from the summary's `constant`.
changing_columns <- function (c, v, info, value = NULL) {
  by  <- if (!is.null(value)) value(c[['constant_within']])
  one <- function (x) is.character(x) && length(x) == 1L && !is.na(x)
  if (!one(by) || is.null(info$columns[[by]])) return (NULL)
  known <- function (x) x != by && x %in% names(info$columns)
  changes <- function (x) {
    if (!known(x)) return (FALSE)
    if (!is.null(info$frame)) return (!is.null(changed_within(info$frame[[x]], info$frame[[by]])))
    const <- info$columns[[by]]$constant
    !is.null(const) && !x %in% const
  }
  if (is.list(v)) v <- unlist(v)
  if (!is.character(v)) return (NULL)
  if (c[['param']] != 'formula') return (unique(Filter(changes, v)))
  labels <- tryCatch(
    attr(stats::terms(stats::as.formula(v, env = baseenv())), 'term.labels'),
    error = function (e) NULL )
  changing_terms(labels[!grepl('^Condition\\(', labels)], changes)
}


#------------------------------------------------------------------------------
# The caller's words in messages (`labels` of mieco_resolve() and
# mieco_check()). While a call of theirs runs, MSG_LABELS$labels holds the
# labels given (NULL: none, and every message names arguments as R does,
# `norm`, and quotes choices, "clr"), and MSG_LABELS$specs the arguments'
# specs, whose registry choices give a choice's name.
#------------------------------------------------------------------------------
MSG_LABELS <- new.env(parent = emptyenv())

# `labels` as given, checked: NULL, or a list named by argument, each a
# string (its label) or a list of `label` and `choices` (a character
# vector or list named by choice).
msg_labels <- function (labels) {
  if (is.null(labels)) return (NULL)
  bad <- function () stop_input(
    '`labels` must be NULL or a list named by argument, each a label or a list of `label` and ',
    '`choices` (labels named by choice).', arg = 'labels' )
  if (!is.list(labels) || (length(labels) && (is.null(names(labels)) || !all(nzchar(names(labels))))))
    bad()
  lapply(labels, function (x) {
    if (is.list(x)) {
      if (length(x) && (is.null(names(x)) || !all(names(x) %in% c('label', 'choices')))) bad()
      lab <- unlist(x$label)
      ch  <- x$choices
      if (!is.null(lab) && !(is.character(lab) && length(lab) == 1L && !is.na(lab))) bad()
      if (!is.null(ch)) {
        if (is.null(names(ch)) || !all(nzchar(names(ch)))) bad()
        ch <- vapply(ch, function (v) paste0('', unlist(v)), '')
      }
      return (list(label = lab, choices = ch))
    }
    x <- unlist(x)
    if (!is.character(x) || length(x) != 1L || is.na(x)) bad()
    list(label = x)
  })
}

# Runs `expr` with `labels` (checked) in effect for its messages.
with_msg_labels <- function (labels, expr) {
  old <- as.list(MSG_LABELS)
  on.exit({
    MSG_LABELS$labels <- old$labels
    MSG_LABELS$specs  <- old$specs
  })
  MSG_LABELS$labels <- msg_labels(labels)
  MSG_LABELS$specs  <- NULL
  expr
}

# An argument, in a message: "`norm`", or its label.
msg_arg <- function (nm) {
  lab <- if (!is.null(MSG_LABELS$labels) && !is.null(nm)) MSG_LABELS$labels[[nm]]$label
  if (is.null(lab)) paste0('`', nm, '`') else lab
}

# One value of argument `nm`, in a message: "\"clr\"" (a string quoted), or
# with labels in effect the label given for the choice, else a registry
# choice's name.
msg_val <- function (nm, x) {
  quoted <- if (is.character(x)) paste0('"', x, '"') else as.character(x)
  labs <- MSG_LABELS$labels
  if (is.null(labs) || is.null(nm) || length(x) != 1L) return (quoted)
  key <- as.character(x)
  lab <- labs[[nm]]$choices[key]
  if (length(lab) == 1L && !is.na(lab)) return (unname(lab))
  for (ch in MSG_LABELS$specs[[nm]]$choices)
    if (is.list(ch) && identical(ch$id, key) && is.character(ch$name) && length(ch$name) == 1L) return (ch$name)
  quoted
}

# A setting chosen, in a message: "`test = \"deseq2\"`", or with labels
# "Test DESeq2".
msg_setting <- function (nm, v) {
  if (is.null(MSG_LABELS$labels)) return (paste0('`', nm, ' = "', v, '"`'))
  paste(msg_arg(nm), msg_val(nm, v))
}

rule_values <- function (v, nm = NULL) {
  v <- vapply(v, function (x) msg_val(nm, x), '')
  if (length(v) < 2L) v else paste(paste(v[-length(v)], collapse = ', '), 'or', v[[length(v)]])
}

# A share of the samples, in words: "the samples", "`boot_fraction` of the
# samples", "half the samples".
share_text <- function (share) {
  if (is.character(share)) return (paste(msg_arg(share), 'of the samples'))
  if (isTRUE(share == 1)) return ('the samples')
  paste(share, 'of the samples')
}

# What a condition on a value says of it, after "is": "\"equivalence\"",
# "not given", "at least 1"; NULL for a condition about the data.
cond_pred <- function (c) {
  nm <- c[['param']]
  if (!is.null(c[['is']]))  return (rule_values(c[['is']], nm))
  if (!is.null(c[['not']])) return (paste('not', rule_values(c[['not']], nm)))
  if (isTRUE(c[['not_null']])) return ('given')
  if (isTRUE(c[['is_null']]))  return ('not given')
  if (!is.null(c[['above']]))  return (paste('more than', msg_arg(c[['above']])))
  if (is_data_cond(c)) return (NULL)
  rng <- c(
    if (!is.null(c[['min']])) paste(if (isTRUE(c[['exclusive_min']])) 'greater than' else 'at least', c[['min']]),
    if (!is.null(c[['max']])) paste(if (isTRUE(c[['exclusive_max']])) 'less than' else 'at most', c[['max']]) )
  paste(rng, collapse = ' and ')
}

# A condition, in words: "`alternative` is \"equivalence\"".
rule_text <- function (c) {
  if (!is.null(c[['any']])) return (paste(vapply(c[['any']], rule_text, ''), collapse = ' or '))
  p <- msg_arg(c[['param']])
  if (!is.null(c[['some']])) return (paste(p, 'has', rule_values(c[['some']], c[['param']])))
  if (!is.null(c[['none']])) return (paste(p, 'has none of', rule_values(c[['none']], c[['param']])))
  pred <- cond_pred(c)
  if (!is.null(pred)) return (paste(p, 'is', pred))
  if (!is.null(c[['n_levels']])) return (paste(p, 'has exactly', c[['n_levels']], 'levels'))
  if (!is.null(c[['max_levels']])) return (paste(p, 'is numeric or has at most', c[['max_levels']], 'levels'))
  if (!is.null(c[['min_levels']])) return (paste(p, 'has at least', c[['min_levels']], 'levels'))
  if (!is.null(c[['class']])) return (paste(p, 'is', c[['class']]))
  if (!is.null(c[['min_per_level']]))
    return (paste(p, 'has at least', c[['min_per_level']], 'samples in every level'))
  if (isTRUE(c[['complete']])) return (paste(p, 'has no missing values'))
  if (isTRUE(c[['ordered']])) return (paste(p, 'is a factor (its levels in order) or numeric'))
  if (!is.null(c[['levels_below_samples']]))
    return (paste(p, 'has fewer levels than', share_text(c[['levels_below_samples']])))
  if (!is.null(c[['constant_within']]))
    return (paste(p, 'is the same in all the samples of each of', msg_arg(c[['constant_within']])))
  paste(p, 'is', '')  # nocov: every condition is one of the above
}

# The conditions of a rule that applies, in words: "`test` is \"mirkat\" and
# `pairwise` is FALSE". Those that tell the reader nothing are left out:
# that `split` is not given (it holds for everyone who doesn't split, and
# splitting is no way round a rule), and that an argument is given which
# `names`, those that the sentence itself names, already have ("`groups` must be
# the same in all the samples of each of `plots`"). '' when none is left.
rule_when <- function (when, names = character(0)) {
  when <- Filter(function (c) !(isTRUE(c[['is_null']]) && c[['param']] == 'split') &&
                   !(isTRUE(c[['not_null']]) && c[['param']] %in% names), when)
  paste(vapply(when, rule_text, ''), collapse = ' and ')
}

# What a condition asks of its argument: "`lfc_threshold` must be greater
# than 0"; negated, "`norm` can't be \"rclr\"".
rule_must <- function (c, negate = FALSE) {
  p <- paste0(msg_arg(c[['param']]), ' ')
  if (!is.null(c[['n_levels']]))
    return (paste0(p, if (negate) 'can\'t have' else 'must have', ' exactly ', c[['n_levels']], ' levels'))
  if (!is.null(c[['max_levels']]))
    return (paste0(p, 'must be numeric or have at most ', c[['max_levels']], ' levels'))
  if (!is.null(c[['min_levels']])) return (paste0(p, 'must have at least ', c[['min_levels']], ' levels'))
  if (!is.null(c[['class']]))      return (paste0(p, 'must be ', c[['class']]))
  if (!is.null(c[['min_per_level']]))
    return (paste0(p, 'must have at least ', c[['min_per_level']], ' samples in every level'))
  if (isTRUE(c[['complete']])) return (paste0(p, 'must have no missing values'))
  if (isTRUE(c[['ordered']])) return (paste0(p, 'must be a factor, its levels in order, or numeric'))
  if (!is.null(c[['levels_below_samples']]))
    return (paste0(p, 'must have fewer levels than ', share_text(c[['levels_below_samples']])))
  if (!is.null(c[['constant_within']]))
    return (paste0(p, if (c[['param']] == 'formula') 'must test what is the same' else 'must be the same',
                   ' in all the samples of each of ', msg_arg(c[['constant_within']])))
  if (!is.null(c[['any']]) || !is.null(c[['some']]) || !is.null(c[['none']]))
    return (paste0(if (negate) 'Not ' else '', rule_text(c)))
  paste0(p, if (negate) 'can\'t be ' else 'must be ', cond_pred(c))
}


# What the data hold where a data condition fails: "\"Treatment\" has 6
# levels". NULL when there is nothing to say.
cond_fact <- function (c, v, info, value = NULL) {
  f <- samples_facts(v, info)
  if (is.null(f)) return (NULL)
  who <- if (!is.null(f$name)) paste0('"', f$name, '"') else 'it'
  nlev <- if (!is.null(f$levels)) length(f$levels)
  if (!is.null(c[['n_levels']]) && is.null(nlev) && !is.null(f$n_distinct))
    return (paste(who, 'has', f$n_distinct, if (f$n_distinct == 1) 'distinct value' else 'distinct values'))
  if (!is.null(c[['n_levels']]) || !is.null(c[['max_levels']]) || !is.null(c[['min_levels']]))
    return (if (!is.null(nlev)) paste(who, 'has', nlev, if (nlev == 1L) 'level' else 'levels'))
  if (!is.null(c[['class']]))
    return (if (!is.null(f$class)) paste(who, 'is', f$class))
  if (!is.null(c[['min_per_level']]) && !is.null(f[['n']])) {
    i <- which(f[['n']] > 0 & f[['n']] < c[['min_per_level']])[1L]
    if (is.na(i)) return (NULL)
    return (paste0('level "', f$levels[[i]], '"', if (!is.null(f$name)) paste0(' of ', who), ' has ',
                   f[['n']][[i]], if (f[['n']][[i]] == 1) ' sample' else ' samples'))
  }
  if (isTRUE(c[['complete']]) && !is.null(f$n_missing))
    return (paste(who, 'has', f$n_missing, if (f$n_missing == 1) 'missing value' else 'missing values'))
  if (isTRUE(c[['ordered']])) return (paste(who, 'has categories without an order'))
  if (!is.null(c[['levels_below_samples']])) {
    r <- levels_room(c, v, info, value)
    if (is.null(r)) return (NULL)
    return (paste0(who, ' has ', r$levels, ' levels, and ',
                   if (!is.null(r$arg)) paste0(msg_arg(r$arg), ' (', r$share, ') of ') else '',
                   r[['n']], ' samples is ', r$room))
  }
  if (!is.null(c[['constant_within']]))
    return (paste0('"', changing_columns(c, v, info, value)[[1L]], '" changes within "', value(c[['constant_within']]), '"'))
  NULL
}



#------------------------------------------------------------------------------
# What a function or method needs of the data that is not about one of its
# arguments (`needs`, in its entry and in each registry choice):
#
#   values        What the count table may hold: "counts", for a method
#                 whose `input` is "counts" (a table of other values is
#                 refused, or modelled wrongly); or as FN_NEEDS says (a
#                 method that can't read proportions, whose features are
#                 collinear).
#   tree          TRUE: a phylogenetic tree of the features.
#   min_samples   At least this many samples.
#   min_features  At least this many features.
#   more_samples_than_features  TRUE: more samples than features.
#
# `values` comes from `input` (a method's) or `count_values` (another
# function's), `tree` from a registry's `tree` or `phylo` column, and the
# rest from FN_NEEDS.
#------------------------------------------------------------------------------
NEED_FIELDS <- c('values', 'tree', 'min_samples', 'min_features', 'more_samples_than_features')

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

# The words for what a count table holds.
VALUE_WORDS <- c(counts = 'whole-number counts', proportions = 'proportions',
                 abundances = 'abundances that are not whole numbers')

# The needs that the data don't meet, each a sentence.
needs_unmet <- function (needs, info) {
  out <- character(0)
  if (!length(needs)) return (out)
  ns <- info$n_samples
  nf <- info$n_features
  if (!is.null(needs$values) && !is.null(info$values) && !info$values %in% needs$values)
    out <- c(out, paste0('Needs ', paste(VALUE_WORDS[needs$values], collapse = ' or '),
                         '; the table holds ', VALUE_WORDS[[info$values]], '.'))
  if (isTRUE(needs$tree) && isFALSE(info$tree))
    out <- c(out, 'Needs a phylogenetic tree of the features, which the data don\'t have.')
  if (!is.null(needs$min_samples) && !is.null(ns) && ns < needs$min_samples)
    out <- c(out, paste0('Needs at least ', needs$min_samples, ' samples; the data have ', ns, '.'))
  if (!is.null(needs$min_features) && !is.null(nf) && nf < needs$min_features)
    out <- c(out, paste0('Needs at least ', needs$min_features, ' features; the data have ', nf, '.'))
  if (isTRUE(needs$more_samples_than_features) && !is.null(ns) && !is.null(nf) && ns <= nf)
    out <- c(out, paste0('Needs more samples than features; the data have ', ns, ' samples and ', nf, ' features.'))
  out
}



#------------------------------------------------------------------------------
# A wrapper's method: the method's own rules, with the method's names for
# the wrapper's arguments (WRAPPER_ARG_NAMES), and what the wrapper itself
# asks of the method's variable (the registry's `groups` column: the
# classes of variable the method tests).
#------------------------------------------------------------------------------

# The wrapper's arguments that a method calls by another name, by wrapper
# and method: method name = wrapper name.
WRAPPER_ARG_NAMES <- list(
  dist_test = list(mantel = c(y = 'groups'), mantel_partial = c(y = 'groups')) )

# The arguments a wrapper gives its method itself, which a caller gives the
# wrapper, not the method's `...`: the wrapper's own arguments, the method's
# input (its first argument), and those the wrapper makes from its own
# (WRAPPER_SETS: alpha_test() and da_test() pass `groups`, with a
# `formula`, as the method's `term`). A method's argument that its wrapper
# neither has nor sets, such as percentile_norm()'s `groups` under
# batch_correct(), goes through `...`.
WRAPPER_SETS <- list(alpha_test = 'term', da_test = 'term')

wrapper_own <- function (wrapper, method = NULL) {
  wspecs <- schema_entry(wrapper)$params
  mfirst <- if (!is.null(method) && !is.na(method)) {
    mp <- schema_entry(method)$params
    if (length(mp)) mp[[1L]]$name
  }
  unique(c(vapply(wspecs, `[[`, '', 'name'), WRAPPER_SETS[[wrapper]], mfirst))
}

wrapper_names <- function (wrapper, id) {
  m <- WRAPPER_ARG_NAMES[[wrapper]][[id]]
  if (is.null(m)) character(0) else m
}

# A method's rules, as conditions on the wrapper's arguments; with the
# class of variable that the wrapper refuses for it.
method_rules <- function (wrapper, row) {
  fn <- row$fn
  if (is.null(fn) || is.na(fn)) return (list())
  map <- wrapper_names(wrapper, row$id)
  ren <- function (nm) if (nm %in% names(map)) map[[nm]] else nm  # nocov: no method has a rule on an argument renamed yet
  rename <- function (x) {
    if (!is.list(x)) return (ren(x))
    if (!is.null(x$param)) x$param <- ren(x$param)
    if (!is.null(x$any)) x$any <- lapply(x$any, rename)  # nocov: no method of a wrapper has such a rule yet
    x
  }
  rules <- lapply(schema_entry(fn)$rules, function (r) {
    for (key in c('when', 'one_of', 'any_of', 'requires', 'forbids'))
      if (!is.null(r[[key]])) r[[key]] <- if (is.list(r[[key]])) lapply(r[[key]], rename) else vapply(r[[key]], ren, '', USE.NAMES = FALSE)
    r
  })
  # A rule about how the method is called (`groups` or `formula`, `term`;
  # the input) is the wrapper's to check, not the method's.
  called <- wrapper_own(wrapper, fn)
  rules <- Filter(function (r) is.null(r$one_of) && is.null(r$any_of) &&
                    !any(c(as.character(Filter(is.character, as.list(r$requires))),
                           as.character(Filter(is.character, as.list(r$forbids)))) %in% called), rules)

  # The class of variable it takes: the registry's `groups` column, which
  # the wrapper checks.
  classes <- if (!is.null(row$groups) && !is.na(row$groups)) strsplit(row$groups, '[ ,]+')[[1L]]
  if (length(classes) == 1L && row$design != 'none')
    rules <- c(rules, list(list(requires = list(when_class('groups', classes)))))
  rules
}



#------------------------------------------------------------------------------
# Rules as conditions (`when`): a rule that forbids an argument in some
# conditions, turned round, gives the conditions under which it may be
# given; a rule that, when an argument is given, requires others to have
# some values gives the conditions under which it has an effect. Only rules
# whose conditions can be negated, on arguments of the same function.
#------------------------------------------------------------------------------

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



#------------------------------------------------------------------------------
# The rules between arguments, as problems. `value(nm)` is an argument's
# value (given, else its default); `given(nm)` whether a value other than
# NULL was given; `set(nm)` whether it has one, given or by default.
# Rules that depend on an argument only an R caller gives, and that the
# caller doesn't say it supplies, are left to the function (`r_only(nm)`,
# see schema_state()), as is such an argument in what a rule asks. Of a
# set of which one is needed, `offer(nm)` says which the caller can give.
#------------------------------------------------------------------------------
rule_problems <- function (rules, value, given, set, r_only, info = list(), skip = character(0),
                           offer = function (nm) TRUE) {

  out   <- list()
  add   <- function (arg, message, type) out[[length(out) + 1L]] <<- list(arg = arg, message = message, type = type)
  name  <- function (x) if (is.list(x)) x$param else x
  says  <- function (x) if (is.list(x)) rule_text(x) else msg_arg(x)
  holds <- function (x) rule_holds(x, value(x$param), info, value)
  ok    <- function (x) if (is.list(x)) holds(x) else set(x)
  hit   <- function (x) if (is.list(x)) holds(x) else given(x)
  names_of <- function (x) if (!is.list(x)) x else if (!is.null(x$any)) vapply(x$any, `[[`, '', 'param') else c(x$param, x$above, x$constant_within)

  for (r in rules) {

    when <- r$when
    used <- unique(unlist(lapply(c(when, as.list(r$one_of), as.list(r$any_of), as.list(r$requires), as.list(r$forbids)), names_of)))
    if (any(used %in% skip)) next
    if (any(vapply(unlist(lapply(when, names_of)), r_only, logical(1)))) next
    if (!all(vapply(when, holds, logical(1)))) next
    # The rule's reason, after its conditions: "...: Bray-Curtis needs ...".
    why    <- if (is.character(r$why) && length(r$why) == 1L && nzchar(r$why)) paste0(': ', r$why)
    while_ <- function (x = NULL) {
      txt <- rule_when(when, if (is.list(x)) names_of(x) else character(0))
      paste0(if (nzchar(txt)) paste0(' when ', txt), why)
    }

    for (key in c('one_of', 'any_of')) {
      el <- as.list(r[[key]])
      if (!length(el) || any(vapply(el, function (x) r_only(name(x)), logical(1)))) next
      n  <- sum(vapply(el, ok, logical(1)))
      if (!((key == 'one_of' && n != 1L) || (key == 'any_of' && n < 1L))) next
      # None set: of those the caller can give (not `...`, nor an argument
      # only an R caller gives that it doesn't supply), one is needed.
      can <- if (n == 0L) Filter(function (x) offer(name(x)), el) else el
      if (!length(can)) can <- el
      if (length(can) == 1L && !is.list(can[[1L]]))
        add(can[[1L]], paste0(msg_arg(can[[1L]]), ' is needed', while_(), '.'), 'missing')
      else
        add(name(can[[1L]]), paste0(
          if (key == 'one_of') 'Give exactly one of: ' else 'Give at least one of: ',
          paste(vapply(can, says, ''), collapse = ', '), while_(), '.'),
          if (n == 0L) 'missing' else 'invalid' )
    }

    for (x in as.list(r$requires)) {
      of_data <- is.list(x) && identical(x$param, 'data') && is_data_cond(x)
      if ((r_only(name(x)) && !of_data) || ok(x)) next
      if (!is.list(x)) { add(x, paste0(msg_arg(x), ' is needed', while_(), '.'), 'missing'); next }
      v <- value(x$param)
      if (of_data) {
        miss <- Filter(function (k) (k$n_missing %||% 0) > 0, info$columns)
        add(x$param, paste0('The metadata must have no missing values', while_(), ': "', names(miss)[[1L]], '" has ',
                            miss[[1L]]$n_missing, if (miss[[1L]]$n_missing == 1) ' missing value.' else ' missing values.'), 'data')
      }
      else if (is_data_cond(x) && !is.null(v)) {
        fact <- cond_fact(x, v, info, value)
        add(x$param, paste0(rule_must(x), while_(x), if (!is.null(fact)) paste0(': ', fact), '.'), 'data')
      }
      else add(x$param, paste0(rule_must(x), while_(x), '.'), if (is.null(v)) 'missing' else 'invalid')
    }

    for (x in as.list(r$forbids)) {
      if (r_only(name(x)) || !hit(x)) next
      if (is.list(x)) add(x$param, paste0(rule_must(x, negate = TRUE), while_(x), '.'), 'invalid')
      else            add(x, paste0(msg_arg(x), ' can\'t be given', while_(), '.'), 'invalid')
    }
  }
  out
}


# The rules between arguments (an entry's `rules`; see FN_RULES), for
# mieco_check(): the first that is broken is an error.
schema_rules <- function (rules, args, specs, info = list()) {
  st <- schema_state(args, specs)
  p  <- rule_problems(rules, st$value, st$given, st$set, st$r_only, info, offer = st$offer)
  if (length(p)) stop_input(p[[1L]]$message, arg = p[[1L]]$arg)
  invisible()
}


# Accessors of the arguments `args` (as checked) against `specs`.
#
# `supplies` names the arguments only an R caller gives that the caller
# will give (the data, the tree, ...): each is set, with a value not known
# here (SUPPLIED); the others it names none of are not given. NULL: the
# caller doesn't say, so that whether one is given is not known
# (`r_only(nm)`), and a rule that depends on it is left to the function;
# but `...`, which a web caller can't give, is never given. An argument
# that others can give too, and that `supplies` names, has a value not
# known here, unless `args` has one. `offer(nm)`: whether the caller can
# give the argument at all.
SUPPLIED <- structure(list(), class = 'mieco_supplied')
schema_state <- function (args, specs, supplies = NULL) {
  # "auto", which the function resolves itself, is not a value given.
  auto   <- function (nm) !is.null(specs[[nm]]$auto) && (!utils::hasName(args, nm) || is_auto(args[[nm]]))
  r_arg  <- function (nm) isTRUE(specs[[nm]]$r_only)
  known  <- function (nm) !is.null(supplies) || nm == '...'
  extra  <- function (nm) !r_arg(nm) && nm %in% supplies && !utils::hasName(args, nm)
  list(
    value  = function (nm) {
      if (r_arg(nm) && known(nm)) return (if (nm %in% supplies) SUPPLIED)
      if (extra(nm)) return (SUPPLIED)
      if (utils::hasName(args, nm)) args[[nm]] else specs[[nm]][['default']]
    },
    given  = function (nm) {
      if (r_arg(nm) && known(nm)) return (nm %in% supplies)
      if (extra(nm)) return (TRUE)
      utils::hasName(args, nm) && !is.null(args[[nm]]) && !auto(nm)
    },
    set    = function (nm) {
      if (r_arg(nm) && known(nm)) return (nm %in% supplies)
      if (extra(nm)) return (TRUE)
      if (auto(nm)) return (FALSE)
      if (utils::hasName(args, nm)) return (!is.null(args[[nm]]))
      !is.null(specs[[nm]][['default']]) || !is.null(specs[[nm]]$default_expr)
    },
    r_only = function (nm) r_arg(nm) && !known(nm),
    offer  = function (nm) !r_arg(nm) || nm %in% supplies )
}



#------------------------------------------------------------------------------
# The core of mieco_check() and mieco_resolve(): every problem of a request,
# in the order mieco_check() reports them, and (with `full`) the state of
# every argument and of every registry choice.
#------------------------------------------------------------------------------
# `labels`: the caller's words for the arguments and choices in the
# messages (see msg_labels()); NULL, R's names.
schema_resolve <- function (fn, args = list(), data = NULL, kind = NULL, full = TRUE, supplies = NULL,
                            labels = NULL) {
  schema_check_fn(fn)
  with_msg_labels(labels, schema_resolve_(fn, args, data, kind, full, supplies))
}

schema_resolve_ <- function (fn, args = list(), data = NULL, kind = NULL, full = TRUE, supplies = NULL) {

  schema_check_fn(fn)

  problems <- list()
  add <- function (arg, message, type = 'invalid')
    problems[[length(problems) + 1L]] <<- list(arg = arg, message = message, type = type)
  caught <- function (expr, type = 'invalid')
    tryCatch(expr, mieco_input_error = function (e) { add(e$arg, conditionMessage(e), type); NULL })

  # The request itself.
  if (!is.list(args) || is.data.frame(args)) {
    add('args', '`args` must be a named list.')
    args <- list()
  }
  if (length(args) && (is.null(names(args)) || !all(nzchar(names(args))))) {
    add('args', 'Every element of `args` must be named.')
    args <- if (is.null(names(args))) list() else args[nzchar(names(args))]
  }
  if (anyDuplicated(names(args))) {
    add('args', paste0('`args` names ', paste0('`', unique(names(args)[duplicated(names(args))]), '`', collapse = ', '),
                       ' more than once.'))
    args <- args[!duplicated(names(args))]
  }

  entry <- schema_entry(fn)
  specs <- stats::setNames(entry$params, vapply(entry$params, `[[`, '', 'name'))
  MSG_LABELS$specs <- specs
  info  <- caught(schema_data(data))
  if (is.null(info)) info <- list()

  if (!is.null(supplies) && (!is.character(supplies) || anyNA(supplies))) {
    add('supplies', '`supplies` must name the arguments that the caller will give itself, such as "counts".')
    supplies <- NULL
  }

  # A `...` that also takes another wrapper's arguments (`via`:
  # da_sensitivity()'s base run is da_test()'s): those after its selector,
  # with that wrapper's rules and design.
  via   <- specs[['...']]$via
  wfn   <- if (!is.null(via)) via else fn
  vrules <- NULL
  if (!is.null(via)) {
    ventry <- schema_entry(via)
    vspecs <- stats::setNames(ventry$params, vapply(ventry$params, `[[`, '', 'name'))
    vsel   <- vspecs[['...']]$to
    keep   <- names(vspecs)[seq_along(vspecs) > match(vsel, names(vspecs))]
    for (nm in setdiff(keep, c(names(specs), '...'))) specs[[nm]] <- vspecs[[nm]]
    vrules <- ventry$rules
  }
  extra <- setdiff(names(args), names(specs))

  if (!is.null(kind) && is.null(entry$plot)) {
    add('kind', '`kind` is only for the functions that draw results, such as plot_scatter().')
    kind <- NULL
  }

  # A plot: the arguments of the kind of result drawn; without a kind, of
  # any kind that the plot draws.
  union <- NULL
  k     <- NULL
  if (!is.null(entry$plot)) {
    k <- caught(schema_plot_kind(entry, kind))
    if (!is.null(k)) {
      kspecs <- entry$kinds[[k]]$args
      kspecs <- stats::setNames(kspecs, vapply(kspecs, `[[`, '', 'name'))
      for (nm in setdiff(names(kspecs), c(names(specs), '...'))) specs[[nm]] <- kspecs[[nm]]
      # For a split result, the panels' arguments too.
      if ('split' %in% if (is.character(kind) && !is_mieco(kind)) kind else mieco_kind(kind))
        for (p in entry$kinds[[k]]$split$args) specs[[p$name]] <- p
    } else if (is.null(kind)) {
      union <- list()
      for (ks in entry$kinds)
        for (s in c(ks$args, ks$split$args))
          if (s$name %in% extra) union[[s$name]] <- c(union[[s$name]], list(s))
      for (nm in names(union)) specs[[nm]] <- union[[nm]][[1L]]
    }
    extra <- setdiff(names(args), names(specs))
    # With a kind that can't be drawn, its problem says it all.
    if (is.null(kind) || !is.null(k))
      for (nm in extra)
        add(nm, paste0('`', fn, '()` has no argument ', msg_arg(nm),
                       if (is.null(k)) ' for any kind of result' else paste0(' for a result of kind "', k, '"'), '.'))
    args  <- args[setdiff(names(args), extra)]
    extra <- character(0)
  }

  # The panels' arguments of a function that draws them itself.
  for (p in entry$split$args) specs[[p$name]] <- p
  extra <- setdiff(extra, names(specs))

  # A wrapper whose `...` goes to the method chosen: that method's
  # arguments, and its registry row.
  dots   <- specs[['...']]
  sel    <- if (!is.null(dots$to) && !is.null(specs[[dots$to]]$from)) dots$to
  method <- NULL
  row    <- NULL
  mspecs <- list()
  sel_bad <- FALSE
  if (!is.null(sel)) {
    given_sel <- utils::hasName(args, sel)
    v  <- if (given_sel) args[[sel]] else specs[[sel]][['default']]
    id <- NULL
    if (!is.null(v)) {
      id <- tryCatch(schema_value(sel, specs[[sel]], v, args, info), mieco_input_error = function (e) e)
      if (inherits(id, 'error')) {
        if (length(extra)) add(id$arg, conditionMessage(id))
        sel_bad <- TRUE
        id <- NULL
      }
    }
    if (length(id) == 1L) {
      row    <- registry_row(specs[[sel]], id)
      method <- registry_fn(specs[[sel]]$from, id)
    }
    if (!is.null(method)) {
      own    <- c(names(specs), wrapper_own(wfn, method), names(wrapper_names(wfn, id)))
      mspecs <- stats::setNames(schema_entry(method)$params, vapply(schema_entry(method)$params, `[[`, '', 'name'))
      mspecs <- mspecs[setdiff(names(mspecs), own)]
      # A setting that da_sensitivity() varies (its row's `settings`)
      # takes several values, or TRUE.
      if (isTRUE(dots$vary))
        for (nm in intersect(names(mspecs), row$settings)) {
          mspecs[[nm]]['max_n'] <- list(NULL)
          mspecs[[nm]]$forms <- union(c(mspecs[[nm]]$type, mspecs[[nm]]$forms), 'logical')
        }
      for (nm in intersect(extra, names(mspecs))) specs[[nm]] <- mspecs[[nm]]
      extra <- setdiff(extra, names(mspecs))
    }
    else if (sel_bad) {
      # Arguments of a method that isn't known can't be checked.
      args  <- args[setdiff(names(args), extra)]
      extra <- character(0)
    }
  }
  for (nm in extra) add(nm, paste0('`', fn, '()` has no argument ', msg_arg(nm), '.'))
  args <- args[setdiff(names(args), extra)]

  MSG_LABELS$specs <- c(specs, mspecs[setdiff(names(mspecs), names(specs))])
  r_only <- names(args)[vapply(specs[names(args)], function (s) isTRUE(s$r_only), logical(1))]
  if (length(r_only))
    add(r_only[[1L]], paste0(paste(vapply(r_only, msg_arg, ''), collapse = ', '), ' can only be given by an R caller.'))
  args <- args[setdiff(names(args), r_only)]

  for (nm in names(specs)) {
    s <- specs[[nm]]
    if (isTRUE(s$required) && !isTRUE(s$r_only) && !utils::hasName(args, nm) && !nm %in% c(names(union), supplies))
      add(nm, paste0('`', fn, '()` needs ', msg_arg(nm), '.'), 'missing')
  }
  for (nm in setdiff(names(mspecs), names(specs))) {
    s <- mspecs[[nm]]
    if (isTRUE(s$required) && !isTRUE(s$r_only) && !utils::hasName(args, nm) && !nm %in% supplies)
      add(nm, paste0('`', method, '()` needs ', msg_arg(nm), '.'), 'missing')
  }

  # Each value, as the function would read it.
  out <- list()
  bad <- character(0)
  for (nm in names(args)) {
    v <- if (nm %in% names(union)) {
      err <- NULL
      for (s in union[[nm]]) {
        v <- tryCatch(schema_value(nm, s, args[[nm]], args, info), mieco_input_error = function (e) e)
        if (!inherits(v, 'error')) { err <- NULL; break }
        if (is.null(err)) err <- v
      }
      if (!is.null(err)) err else v
    }
    else tryCatch(schema_value(nm, specs[[nm]], args[[nm]], args, info), mieco_input_error = function (e) e)
    if (inherits(v, 'error')) {
      if (!any(vapply(problems, function (p) identical(p$arg, nm) && identical(p$message, conditionMessage(v)), logical(1))))
        add(v$arg %||% nm, conditionMessage(v))
      bad <- c(bad, nm)
    }
    else out[nm] <- list(v)
  }

  # The rules, the wrapper's design, the method's rules, and the needs.
  st     <- resolve_state(out, specs, mspecs, wfn, row, supplies)
  rules  <- c(entry$rules, vrules, if (!is.null(k)) entry$kinds[[k]]$rules)
  for (p in rule_problems(rules, st$value, st$given, st$set, st$r_only, info, skip = bad, offer = st$offer))
    add(p$arg, p$message, p$type)
  for (p in design_problems(wfn, sel, row, st, info)) add(p$arg, p$message, p$type)
  if (!is.null(entry$split) && !'split' %in% bad)
    for (p in split_problems(st)) add(p$arg, p$message, p$type)
  # (Not when it is refused already, nor before a wrapper's method is known.)
  notes <- list()
  if (!is.null(entry$split) && entry$split$max_columns > 0L && !any(vapply(problems, function (p) identical(p$arg, 'split'), NA)) &&
      (is.null(sel) || !is.null(method))) {
    look  <- split_outlook(method %||% fn, st, info)
    notes <- look$notes %||% list()
    if (!is.null(look$problem)) add('split', look$problem$message, look$problem$type)
  }
  if (!is.null(row))
    for (p in rule_problems(method_rules(wfn, row), st$value, st$given, st$set, st$r_only, info, skip = bad, offer = st$offer))
      add(p$arg, p$message, p$type)
  for (p in resolve_needs(entry, specs, st, info, sel)) add(p$arg, p$message, p$type)

  res <- list(
    fn       = fn,
    method   = method,
    ok       = !length(problems),
    args     = if (!length(problems)) out,
    problems = problems,
    notes    = notes )
  if (!full) return (res)

  res$params  <- resolve_params(wfn, specs, mspecs, rules, row, st, info, k)
  # A plot's argument whose choices are in the result drawn, given the
  # result itself: nothing to choose when it holds one, or none.
  if (!is.null(k) && (is_mieco(kind) || is.list(attr(kind, '.mieco', exact = TRUE))))
    for (nm in intersect(names(res$params), names(specs))) {
      vals <- if (isTRUE(res$params[[nm]]$active)) spec_choices(specs[[nm]], kind)
      if (is.null(vals) || length(vals) > 1L) next
      what <- if (is.character(specs[[nm]]$choices_in)) specs[[nm]]$choices_in else nm
      res$params[[nm]][c('active', 'why')] <- list(FALSE, paste0(
        if (length(vals)) paste0('The result has one ', what, ', "', vals[[1L]], '"') else paste('The result has no', what),
        ': there is nothing to choose.' ))
    }
  res$choices <- resolve_choices(wfn, specs, mspecs, c(entry$rules, vrules), sel, out, st, info, bad, supplies, row)
  res
}


# The choices, in the result `x` drawn, of a plot's argument whose spec says
# where they are (`choices_in`, `choices_part`, `choices_not`, `choices_attr`);
# NULL when it doesn't.
spec_choices <- function (spec, x) {
  if (!is.null(spec$choices_attr)) return (as.character(names(attr(x, spec$choices_attr, exact = TRUE))))
  if (is.null(spec$choices_in) && is.null(spec$choices_not)) return (NULL)
  part <- spec$choices_part
  tab  <- tryCatch(if (is.null(part)) as.data.frame(x) else as.data.frame(x, part = part), error = function (e) NULL)
  if (!is.null(spec$choices_not)) return (setdiff(names(tab), spec$choices_not))
  vals <- unique(tab[[spec$choices_in]])
  if (is.factor(vals)) vals <- as.character(vals)
  vals[!is.na(vals)] %||% character(0)
}


# A registry choice's row, as the schema gives it (with `fn` and `needs`).
registry_row <- function (spec, id) {
  for (ch in spec$choices) if (identical(ch$id, id)) return (ch)
  NULL
}


# The values of the arguments: those given (as checked), else their
# defaults; under a wrapper, the method's too, with the method's names for
# the wrapper's arguments (WRAPPER_ARG_NAMES), and, for a method of one
# variable given a formula of one, that variable as `groups`.
resolve_state <- function (out, specs, mspecs, fn, row, supplies = NULL) {
  all_specs <- c(specs, mspecs[setdiff(names(mspecs), names(specs))])
  map <- if (!is.null(row)) wrapper_names(fn, row$id) else character(0)
  base <- schema_state(out, all_specs, supplies)
  value <- function (nm) {
    if (nm %in% names(map)) nm <- map[[nm]]
    v <- base$value(nm)
    if (nm == 'groups' && is.null(v) && identical(row$design, 'groups')) v <- formula_one_term(base$value('formula'))
    v
  }
  list(
    value  = value,
    given  = function (nm) base$given(if (nm %in% names(map)) map[[nm]] else nm),
    set    = function (nm) base$set(if (nm %in% names(map)) map[[nm]] else nm),
    r_only = function (nm) base$r_only(if (nm %in% names(map)) map[[nm]] else nm),
    offer  = function (nm) base$offer(if (nm %in% names(map)) map[[nm]] else nm),
    specs  = all_specs )
}

# The variable of a formula of one term (a string), else NULL: a column's
# name, written in backticks or not (`~ \`Body Site\``).
formula_one_term <- function (f) {
  if (is.null(f) || !is.character(f) || length(f) != 1L) return (NULL)
  tt <- tryCatch(stats::terms(stats::as.formula(f, env = baseenv())), error = function (e) NULL)
  lab <- if (!is.null(tt)) attr(tt, 'term.labels')
  if (length(lab) != 1L || grepl('|', f, fixed = TRUE) || length(tt) == 3L) return (NULL)
  term <- tryCatch(str2lang(lab), error = function (e) NULL)
  if (is.name(term)) as.character(term)
}


# A wrapper's arguments against the method chosen, as problems: what its
# registry row's `design` takes of `groups`, `given` and `formula`
# ("none": none of them; "groups": one variable, as `groups` or, for
# alpha_test() and da_test(), a formula of one; "model": `groups` or a
# `formula`), and the random effects its `random` allows ("none",
# "intercept" or "slopes"), as the wrapper checks them.
DESIGN_WRAPPERS <- c(dist_ord = 'method', count_ord = 'method', dist_test = 'test',
                     alpha_test = 'test', da_test = 'test')
# The model methods whose `formula`, under a wrapper, is of covariates of
# `groups` (dist_test()'s style "covariates").
MODEL_COVARIATES <- list(dist_test = 'mirkat')
design_problems <- function (fn, sel, row, st, info = list()) {

  out <- list()
  add <- function (arg, message, type = 'invalid') out[[length(out) + 1L]] <<- list(arg = arg, message = message, type = type)
  if (is.null(row) || is.na(DESIGN_WRAPPERS[fn])) return (out)

  id     <- row$id
  design <- row$design
  random <- row$random
  given  <- function (nm) st$given(nm)
  out_v  <- function (nm) st$value(nm)
  f      <- if (given('formula')) paste(out_v('formula'), collapse = ' ') else NULL
  why    <- if (is.null(MSG_LABELS$labels)) ' (see the `design` column of the methods\' list).' else '.'
  one    <- fn %in% c('alpha_test', 'da_test')
  # The method and the arguments, as messages name them.
  M  <- if (is.null(MSG_LABELS$labels)) paste0('`', id, '`') else msg_val(sel, id)
  G  <- msg_arg('groups')
  GV <- msg_arg('given')
  FM <- msg_arg('formula')

  if (design == 'none') {
    for (nm in c('groups', 'given', 'formula'))
      if (given(nm)) add(nm, paste0(M, ' takes no ', msg_arg(nm), ': it has no model of the samples', why))
    return (out)
  }

  if (design == 'groups') {
    if (given('given'))
      add('given', paste0(M, ' takes one variable, ', G, ', and no ', GV, why))
    g <- if (given('groups')) out_v('groups')
    if (!is.null(g) && length(g) > 1L && is.character(g) && all(g %in% names(info$columns)))
      add('groups', paste0(M, ' takes one variable as ', G, ', not several', why))
    if (!is.null(f)) {
      if (!one)
        add('formula', paste0(M, ' takes one variable, as ', G, ', not a ', FM, why))
      else if (given('groups'))
        add('formula', paste0(M, ' compares one grouping: give ', G, ' or a formula of one variable, not both', why))
      else if (is.null(formula_one_term(f)))
        add('formula', paste0(M, ' takes a ', FM, ' of one variable only, such as `~ status`', why))
    }
    if (!given('groups') && is.null(f))
      add('groups', paste0(M, ' needs ', G, if (one) paste0(' (or a ', FM, ' of one variable)'),
                           ': it compares the samples by one variable', why), 'missing')
    return (out)
  }

  # A model: `groups` or a formula (alpha_test() and da_test() take both,
  # `groups` the term of interest; a method whose formula is of covariates
  # needs `groups`, its outcome); its random effects.
  covariates <- id %in% MODEL_COVARIATES[[fn]]
  if (covariates && !given('groups'))
    add('groups', paste0(M, ' needs ', G, ', the variable it tests; ', FM, ' gives covariates only.'), 'missing')
  else if (!given('groups') && is.null(f))
    add('groups', paste0(M, ' needs ', G, ' or a ', FM, ': it models the samples', why), 'missing')
  if (!one && !covariates && given('groups') && !is.null(f))
    add('formula', paste0(M, ' takes ', G, ' or a ', FM, ', not both: a ', FM, ' names the variables itself.'))
  if (!is.null(f) && grepl('|', f, fixed = TRUE)) {
    if (random == 'none')
      add('formula', paste0(M, ' takes no random effects in ', FM, ' (its `random` is "none").'))
    else {
      bars <- regmatches(f, gregexpr('\\(([^()|]+)\\|', f))[[1L]]
      lhs  <- trimws(gsub('^\\(|\\|$', '', bars))
      if (random == 'intercept' && any(!lhs %in% c('1', '0 + 1')))
        add('formula', paste0(M, ' takes a random intercept, such as `(1 | subject)`, not random slopes ',
                              '(its `random` is "intercept").'))
    }
  }
  out
}


# A `split` by a column that the call uses otherwise, as split_check()
# refuses it.
SPLIT_OTHER_ARGS <- c('groups', 'given', 'term', 'strata', 'subjects', 'states', 'formula', 'y', 'space', 'sources', 'folds', 'plots', 'subgroups', 'phi_formula')
split_problems <- function (st) {
  s <- st$value('split')
  if (!is.character(s) || length(s) != 1L) return (list())
  for (nm in intersect(SPLIT_OTHER_ARGS, names(st$specs))) {
    v <- st$value(nm)
    if (nm %in% c('formula', 'phi_formula')) v <- if (is.character(v)) tryCatch(all.vars(stats::as.formula(v, env = baseenv())), error = function (e) NULL)
    if (s %in% v) return (list(list(arg = 'split', type = 'invalid', message = paste0(
      msg_arg('split'), ' and ', msg_arg(nm), ' both use "', s, '", which has one value in each level of the split.'))))
  }
  list()
}


# What a `split` will give, as far as the summary of the data says, for the
# function `fn` (a wrapper's method): list(problem, notes). A problem, when no
# level can have a result: too many levels for the samples (split_check_levels()),
# too few samples in each (SPLIT_LEAST), or one group in each. A note, when some
# can't: the levels, each with its reason, in split_why()'s words. Samples
# without a value of another variable of the call count as left out where
# the data frame itself is given.
split_outlook <- function (fn, st, info) {

  s    <- st$value('split')
  name <- if (is.character(s) && length(s) == 1L && !is.na(s)) s
  k    <- if (!is.null(name)) info$columns[[name]] else if (is.atomic(s) && length(s) > 1L) data_column(factor(s))
  if (is.null(k)) return (NULL)
  problem <- function (...) list(problem = list(arg = 'split', type = 'data', message = paste0(...)))
  what <- if (is.null(name)) msg_arg('split') else paste0('"', name, '"')

  # Each sample's level, where the values are known, and else the levels'
  # numbers of samples.
  v   <- if (is.null(name)) factor(s) else if (!is.null(info$frame)) factor(info$frame[[name]])
  lev <- if (!is.null(v)) levels(droplevels(v)) else k$levels[k[['n']] > 0]
  n   <- if (!is.null(v)) length(v) else info$n_samples %||% sum(k[['n']], k$n_missing)
  many <- if (is.null(v) && k$class == 'numeric') k$n_distinct else length(lev)
  if (fn != 'plot_abundance' && length(many) && many > 1 && length(n) && isTRUE(few_per_level(many, n)))
    return (problem(
      msg_arg('split'), ' must have at least two samples in each level, on average: ', what, ' has ', many,
      ' different values among ', n, ' samples.' ))
  if (!length(lev)) return (NULL)

  # The variables of the call, for samples without a value.
  cols <- function (nm) {
    a <- st$value(nm)
    if (grepl('formula$', nm) && is.character(a)) a <- tryCatch(all.vars(stats::as.formula(a, env = baseenv())), error = function (e) NULL)
    if (is.character(a)) a[a %in% names(info$columns)]
  }
  if (!is.null(v)) {
    args <- setdiff(intersect(SPLIT_OTHER_ARGS, names(st$specs)), SPLIT_FNS[[fn]]$na_ok)
    used <- if (!is.null(info$frame) && !is.null(name)) unique(unlist(lapply(args, cols)))
    if (length(used)) v[!stats::complete.cases(info$frame[used])] <- NA
    size <- as.vector(table(factor(v, lev)))
  }
  else size <- k[['n']][k[['n']] > 0]

  least <- SPLIT_LEAST[fn]
  if (is.na(least)) least <- 2L
  why   <- rep(NA_character_, length(lev))
  few   <- size < least
  why[few] <- sprintf('It has %s, and at least %s are needed.',
                      ifelse(size[few] == 1, 'one sample', paste(ifelse(size[few] == 0, 'no', size[few]), 'samples')),
                      if (least == 2L) 'two' else least)

  # One group in the whole level, for what compares groups.
  one <- if (!fn %in% SPLIT_ONE_GROUP) Filter(function (x) length(x) == 1L, lapply(intersect(c('groups', 'y'), names(st$specs)), cols))
  one <- setdiff(unlist(one), name)
  for (g in one) {
    val <- if (!is.null(v)) tapply(as.character(info$frame[[g]]), factor(v, lev), function (x) if (length(unique(x)) == 1L) x[[1L]] else NA_character_)
    same <- if (!is.null(v)) !is.na(val) else rep(g %in% k$constant, length(lev))
    here <- same & !few
    if (any(here)) why[here] <- if (is.null(v)) paste0("'", g, "' is the same in all of its samples, so there is nothing to compare.")
                                else sprintf("'%s' is '%s' in all of its samples, so there is nothing to compare.", g, val[here])
  }

  if (!anyNA(why)) {
    top <- which.max(size)
    return (problem(
      if (all(few)) paste0(
        msg_arg('split'), ' leaves too few samples in every level: at least ', least, ' are needed, and the largest level of ', what, ', "',
        lev[[top]], '", has ', size[[top]], '.')
      else if (!any(few)) paste0(
        msg_arg('split'), ' leaves nothing to compare: "', one[[1L]], '" has one value in each level of ', what, '.')
      else paste0(
        msg_arg('split'), ' leaves no level of ', what, ' that can be analysed: ', sum(few), ' of ', length(lev), ' have fewer than ', least,
        ' samples, and "', one[[1L]], '" has one value in each of the others.') ))
  }
  bad <- !is.na(why)
  if (!any(bad)) return (NULL)
  list(notes = list(list(
    arg     = 'split',
    message = paste0(sum(bad), ' of the ', length(lev), ' levels of ', what, ' will have no result: ',
                     paste0('"', utils::head(lev[bad], 5L), '"', collapse = ', '),
                     if (sum(bad) > 5L) paste0(', and ', sum(bad) - 5L, ' more'), '.'),
    levels  = stats::setNames(as.list(why[bad]), lev[bad]) )))
}


# The needs of the function, and of each registry choice made (the method
# of a wrapper, a metric, a normalization), that the data don't meet.
resolve_needs <- function (entry, specs, st, info, sel) {
  out <- list()
  for (msg in needs_unmet(entry$needs, info)) out[[length(out) + 1L]] <- list(arg = NULL, message = msg, type = 'data')
  for (nm in names(specs)) {
    s <- specs[[nm]]
    if (is.null(s$from) || isTRUE(s$r_only)) next
    v <- st$value(nm)
    if (!is.character(v) || length(v) != 1L) next
    row <- registry_row(s, v)
    if (is.null(row)) next
    for (msg in needs_unmet(row$needs, info))
      out[[length(out) + 1L]] <- list(arg = nm, message = paste0(msg_setting(nm, v), ': ', msg), type = 'data')
  }
  out
}


# Whether an argument has an effect, as list(active, why): its `when` holds,
# and the method chosen uses it (a method of no design takes no `groups`,
# one of one variable no `given`).
param_activity <- function (fn, p, row, st, info) {

  if (!is.null(row) && !is.na(DESIGN_WRAPPERS[fn]) && p$name %in% c('groups', 'given', 'formula')) {
    nm <- row$name
    if (identical(row$design, 'none'))
      return (list(active = FALSE, why = paste0(nm, ' has no model of the samples.')))
    if (identical(row$design, 'groups') && (p$name == 'given' || (p$name == 'formula' && !fn %in% c('alpha_test', 'da_test'))))
      return (list(active = FALSE, why = paste0(nm, ' compares the samples by one variable, with no covariates.')))
  }

  fails <- Filter(function (c) !rule_holds(c, st$value(paste0('', c$param)), info, st$value), p$when)
  if (length(fails))
    return (list(active = FALSE, why = paste0('Only used when ', paste(vapply(fails, rule_text, ''), collapse = ' and '), '.')))
  list(active = TRUE, why = NULL)
}


# Every argument a web caller can give, by name: list(active, why,
# required, default).
resolve_params <- function (fn, specs, mspecs, rules, row, st, info, k) {

  shown <- c(specs, mspecs[setdiff(names(mspecs), names(specs))])
  shown <- shown[!vapply(shown, function (s) identical(s$type, 'dots'), logical(1))]
  if (!is.null(row)) rules <- c(rules, method_rules(fn, row))

  # Required now: by the schema; by a rule that applies; one of a set
  # that a rule wants one of, when none is set (the first that has an
  # effect); `groups` for a method that needs it.
  required <- names(shown)[vapply(shown, function (s) isTRUE(s$required), logical(1))]
  act <- lapply(shown, function (p) param_activity(fn, p, row, st, info))
  for (r in rules) {
    if (!all(vapply(r$when, function (c) rule_holds(c, st$value(paste0('', c$param)), info, st$value), logical(1)))) next
    required <- c(required, unlist(Filter(is.character, as.list(r$requires))))
    for (key in c('one_of', 'any_of')) {
      el <- Filter(is.character, as.list(r[[key]]))
      if (!length(el) || any(vapply(el, st$r_only, logical(1)))) next
      if (!any(vapply(el, st$set, logical(1)))) {
        live <- Filter(function (nm) isTRUE(act[[nm]]$active) && st$offer(nm), el)
        if (length(live)) required <- c(required, live[[1L]])
      }
    }
  }
  if (!is.null(row) && !is.na(DESIGN_WRAPPERS[fn]) && row$design %in% c('groups', 'model') &&
      !st$given('groups') && (!st$given('formula') || row$id %in% MODEL_COVARIATES[[fn]]))
    required <- c(required, 'groups')

  # Forbidden by a rule that applies: no effect.
  for (r in rules) {
    if (!length(r$when) || is.null(r$forbids)) next
    if (!all(vapply(r$when, function (c) rule_holds(c, st$value(paste0('', c$param)), info, st$value), logical(1)))) next
    for (nm in intersect(as.character(Filter(is.character, as.list(r$forbids))), names(act)))
      if (isTRUE(act[[nm]]$active))
        act[[nm]] <- list(active = FALSE, why = paste0('Can\'t be given when ', rule_when(r$when), '.'))
  }

  # (`default_columns` for the arguments that have them alone.)
  cols <- lapply(shown, function (s) resolve_columns(s$default_columns, st, info))
  stats::setNames(lapply(names(shown), function (nm) c(list(
    active   = act[[nm]]$active,
    why      = act[[nm]]$why,
    required = nm %in% required,
    default  = shown[[nm]][['default']],
    r_only   = isTRUE(shown[[nm]]$r_only) ),
    if (!is.null(cols[[nm]]) && is.null(st$value(nm))) list(default_columns = cols[[nm]]) )), names(shown))
}


# The columns that a `formula` not given stands for (its spec's
# `default_columns`), as far as the summary of the data says: list(columns,
# left_out), names, and why the others are left out, named by column: those
# that columns_informing() leaves out, each on its own. NULL when the argument
# is no such formula, or the columns aren't known.
resolve_columns <- function (rule, st, info) {
  if (is.null(rule) || is.null(info$columns)) return (NULL)
  cols <- info$columns
  used <- if (!is.null(rule$except)) st$value(rule$except)
  if (is.character(used)) cols <- cols[setdiff(names(cols), used)]
  if (rule$class == 'numeric') cols <- Filter(function (k) k$class == 'numeric', cols)
  why  <- vapply(cols, function (k) {
    num <- k$class == 'numeric'
    n   <- if (!num) k[['n']] %||% rep(NA, length(k$levels))
    lev <- if (num) k$n_distinct else sum(is.na(n) | n > 0)
    if (is.null(lev)) NA_character_
    else if (lev < 2) LEFT_OUT[[lev + 1L]]
    else if (!num && isTRUE(few_per_level(lev, sum(n)))) LEFT_OUT[['names']]
    else NA_character_
  }, '')
  list(columns = names(cols)[is.na(why)], left_out = as.list(why[!is.na(why)]))
}


# For each argument whose choices are a registry's, and each other `choice`
# argument that a rule names, by choice: why the data or the other
# arguments rule the choice out, or NULL. That is the first problem the
# choice would have that is about the data, or that a rule naming the
# argument raises against it (a rule that refuses the choice, or that the
# choice sets off: `transform = "log"` with `norm = "clr"`). `row` is the
# registry row of the method chosen, for a wrapper: its rules count too.
resolve_choices <- function (fn, specs, mspecs, rules_all, sel, out, st, info, bad, supplies = NULL, row = NULL) {

  all_specs <- c(specs, mspecs[setdiff(names(mspecs), names(specs))])
  names_in <- function (els)
    unlist(lapply(els, function (x) if (!is.list(x)) x else if (!is.null(x$any)) vapply(x$any, `[[`, '', 'param') else x$param))
  mentions <- function (r, nm)
    nm %in% names_in(c(r$when, as.list(r$one_of), as.list(r$any_of), as.list(r$requires), as.list(r$forbids)))
  m_rules <- if (!is.null(row)) method_rules(fn, row) else list()
  named <- function (nm) any(vapply(c(rules_all, m_rules), mentions, logical(1), nm = nm))
  regs <- names(all_specs)[vapply(names(all_specs), function (nm) {
    s <- all_specs[[nm]]
    !isTRUE(s$r_only) && (!is.null(s$from) || (identical(s$type, 'choice') && length(s$choices) && named(nm)))
  }, logical(1))]

  res <- list()
  for (nm in regs) {
    s     <- all_specs[[nm]]
    rules <- Filter(function (r) mentions(r, nm), rules_all)
    reg   <- !is.null(s$from)
    ids   <- if (reg) vapply(s$choices, `[[`, '', 'id') else as.character(s$choices)
    res[[nm]] <- stats::setNames(lapply(seq_along(ids), function (i) {
      ch    <- if (reg) s$choices[[i]]
      args2 <- out
      args2[nm] <- list(if (reg) ch$id else s$choices[[i]])
      if (identical(nm, sel)) {
        # The candidate method, with the arguments it shares.
        m2 <- schema_entry(ch$fn)$params
        takes <- c(names(specs), vapply(m2, `[[`, '', 'name'))
        args2 <- args2[intersect(names(args2), takes)]
        ms2 <- stats::setNames(m2, vapply(m2, `[[`, '', 'name'))
        ms2 <- ms2[setdiff(names(ms2), c(names(specs), wrapper_own(fn, ch$fn), names(wrapper_names(fn, ch$id))))]
        st2 <- resolve_state(args2, specs, ms2, fn, ch, supplies)
        rr  <- c(rules, method_rules(fn, ch))
      } else {
        st2 <- resolve_state(args2, specs, mspecs, fn, row, supplies)
        rr  <- c(rules, Filter(function (r) mentions(r, nm), m_rules))
      }
      if (reg) {
        msgs <- needs_unmet(ch$needs, info)
        if (length(msgs)) return (msgs[[1L]])
      }
      # The candidate replaces a value that may have been refused.
      for (r in rr) {
        on_when <- nm %in% names_in(r$when)
        for (p in rule_problems(list(r), st2$value, st2$given, st2$set, st2$r_only, info,
                                skip = setdiff(bad, nm), offer = st2$offer))
          if (identical(p$type, 'data') || (identical(p$type, 'invalid') && (identical(p$arg, nm) || on_when)))
            return (p$message)
      }
      NULL
    }), ids)
  }
  res
}



#' Resolve a Request Against mieco's Function Descriptions
#'
#' Everything a form needs to draw itself for a function of mieco, given the
#' values chosen so far and a summary of the data: which arguments have an
#' effect and which are required now, which methods the data rule out and
#' why, and every problem that stands in the way of running the call. Where
#' [mieco_check()] stops at the first problem, `mieco_resolve()` never
#' stops on a bad request (only on a bad `fn`): it reports them all. The
#' two share one evaluator, so they can't disagree: `mieco_check()` fails
#' exactly when `mieco_resolve()`'s `ok` is `FALSE`, with its first
#' problem.
#'
#' @param fn  The name of a function described by [mieco_schema()].
#'
#' @param args  A named list of the arguments chosen so far, as they would
#'        be passed to `fn` (see [mieco_check()]).
#'
#' @param data  What is known of the data: `NULL`, a data frame of sample
#'        metadata, or a list as [mieco_data()] makes it, with any of
#'        `columns`, `features`, `tips`, `ranks`, `n_samples`, `n_features`,
#'        `tree` and `values` (see "Data").
#'
#' @param kind  For a function that draws results: the kinds of the result
#'        to draw, or the result (see [mieco_check()]). `NULL` (the
#'        default) judges each argument against every kind that the
#'        function draws.
#'
#' @param supplies  The arguments that the caller will give the function
#'        itself, not in `args`: those only an R caller gives (`r_only` in
#'        the schema), such as `c("counts", "data", "tree")`, the others of
#'        which are taken as not given; and any other whose value is not
#'        for `args`, such as a second table for [cross_assoc()]'s `y`,
#'        which is then not missing. A rule that needs one of a set (`any_of`, `one_of`) then
#'        asks for one the caller can give, and a rule on one of them is
#'        judged. `NULL` (the default): whether such an argument is given is
#'        not known, and a rule that depends on one is left to the function;
#'        but `...`, which a web caller can't give, is never given (so
#'        [mantel_regression()] needs `formula`).
#'
#' @param labels  The caller's words for the arguments, and for their
#'        choices, in the messages (see "Labels"): a list named by
#'        argument, each a label (`"Normalization"`) or a list of `label`
#'        and `choices`, labels named by choice
#'        (`list(label = "Transform", choices = c(log = "Log"))`). `NULL`
#'        (the default): messages name the arguments as R does, in
#'        backticks, and quote the choices.
#'
#' @return A list:
#'
#'   * `fn`: The function.
#'   * `method`: For a wrapper (such as [da_test()]), the function of the
#'     method chosen (given, or the default), such as `"linda"`; otherwise
#'     `NULL`.
#'   * `ok`: `TRUE` when the request has no problem.
#'   * `args`: When `ok`, the arguments as [mieco_check()] returns them;
#'     otherwise `NULL`.
#'   * `problems`: Every problem found, in the order [mieco_check()] would
#'     report them, each a list of `arg` (the argument it is about, or
#'     `NULL` for one about the data alone), `message` (a sentence) and
#'     `type`: `"missing"` (a required argument, or one that a rule
#'     requires given the others, has no value), `"invalid"` (a value is
#'     refused) or `"data"` (the data don't meet a need of the function or
#'     of the method chosen).
#'   * `notes`: What the data say of a request that can run, each a list of
#'     `arg`, `message` (a sentence) and, for `split`, `levels`: the levels
#'     that will have no result, each with the reason that the result will
#'     give (too few samples, or one group; judged on `data`, so a level can
#'     still fail when it runs). When no level can have a result, that is a
#'     problem.
#'   * `params`: Named by argument, every argument of the call but `...`:
#'     the function's own (for a plot function with `kind`, the kind's;
#'     for [da_sensitivity()], [da_test()]'s too, as its `...`'s `via`
#'     says) and, for a wrapper, the method's own arguments that `...`
#'     passes on. Each is a list of `active` (whether it has an effect: its
#'     `when` holds and no rule forbids it, for the values given and the
#'     defaults; and, for a wrapper, whether the method's `design` uses
#'     it), `why` (a sentence saying why it has no effect, or `NULL`),
#'     `required` (`TRUE` when the schema or a rule requires it now),
#'     `default`, and `r_only` (`TRUE` for an argument only an R caller
#'     gives, such as `data` or `tree`: a web caller supplies it itself,
#'     where it is `active`, and never sends it in `args`); and
#'     `default_columns`, for a `formula` that isn't given and then stands
#'     for columns of `data` (see [mieco_schema()]), a list of `columns`,
#'     those that the function will use, and `left_out`, why the others are
#'     not, named by column (`"one value"`): judged each on its own, from
#'     `data`; absent when `data` doesn't say.
#'   * `choices`: Named by argument, for every argument whose choices are a
#'     registry's (a wrapper's method, a metric, a normalization), and
#'     every other argument of fixed choices that a rule of the function
#'     names (such as [maaslin2()]'s `transform`), a list named by the
#'     choices (their ids), each `NULL` or a sentence saying why the data,
#'     or the other arguments, rule that choice out (`"Needs a
#'     phylogenetic tree of the features, which the data don't have."`,
#'     `` "`norm` can't be \"clr\" when `transform` is \"log\"." ``). A
#'     choice is judged with its own defaults and the values given of the
#'     arguments it shares. The choices a function never takes are not
#'     offered at all (see [mieco_schema()]).
#'
#'   All sentences are plain text, ready to show; code is in backticks.
#'
#' @section Data:
#'
#' `data` may say, as [mieco_data()] makes it: `columns`, named by column of
#' the sample metadata, each with `class` (`"categorical"` or
#' `"numeric"`), and for a categorical column its `levels`, `n` (the
#' samples of each level, in the order of `levels`), `n_missing` (the
#' samples without a value) and `factor` (`TRUE` for a factor, or any
#' column whose `levels` are in an order that means something, as
#' [alpha_clme()] needs; `FALSE` for other text); for a numeric column, `n_distinct` (its
#' number of distinct values: a function that reads numbers as groups has
#' as many, so `n_levels` and `levels_below_samples` count them) and
#' `n_missing`; `features` and `n_features`; `tips` (the
#' tree's tip labels) and `tree` (whether there is a tree; `TRUE` when
#' `tips` are given); `n_samples`; `ranks`; and `values`, what the count
#' table holds: `"counts"` (whole numbers), `"proportions"` or
#' `"abundances"`. A need or a condition that the summary can't settle,
#' for want of the fact it is about, is taken to be met.
#'
#' @section Needs:
#'
#' What a function or method needs of the data beyond its arguments is its
#' schema entry's `needs`, and each registry choice's: `values` (the
#' values the count table must hold: `"counts"` for a method that models
#' whole-number counts), `tree` (a phylogenetic tree), `min_samples`,
#' `min_features` and `more_samples_than_features`. What it needs of a
#' column of the metadata is a rule on the argument that names it (see
#' [mieco_schema()], "Entries"): a class, a number of levels, samples in
#' every level, no missing values.
#'
#' @section Labels:
#'
#' A form shows its controls under labels of its own, and its choices
#' under names. Given `labels`, every message that `mieco_resolve()` and
#' [mieco_check()] compose (the problems, `params`' `why`, `choices`'
#' reasons) names an argument by its label, and a choice by the label given
#' for it, else, for a registry's choice, by the registry's `name` (`"Centered
#' Log Ratio"` for `"clr"`); an argument or choice without one keeps R's
#' words (`` `norm` ``, `"clr"`). So
#' `` "`norm` can't be \"clr\" when `transform` is \"log\"." `` becomes
#' `"Normalization can't be CLR when Transform is Log."` with
#' `labels = list(norm = list(label = "Normalization", choices = c(clr = "CLR")),
#' transform = list(label = "Transform", choices = c(log = "Log")))`.
#' Without `labels` the messages are as they always were. Errors that a
#' function raises when it runs keep R's words.
#'
#' @seealso [mieco_schema()] for the descriptions; [mieco_check()] to check
#'   a request; [mieco_data()] to summarize data.
#'
#' @export
#' @examples
#'     meta <- data.frame(
#'       treatment = rep(c('a', 'b', 'c', 'd', 'e', 'f'), each = 4),
#'       age       = seq(20, 66, by = 2) )
#'
#'     # A two-group test, of six groups.
#'     x <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment'), meta)
#'     x$ok
#'     x$problems[[1]]$message
#'
#'     # The tests these data allow.
#'     Filter(Negate(is.null), x$choices$test)
#'
#'     # The method's own arguments, and which apply.
#'     x$params$contrast$active
#'     x$params$p_adjust$why
#'
#'     # A DA test needs whole-number counts.
#'     y <- mieco_resolve('da_test', list(test = 'deseq2', groups = 'treatment'),
#'                        list(values = 'proportions'))
#'     y$problems[[1]]$message
#'
#'     # In a form's words.
#'     z <- mieco_resolve('maaslin2', list(groups = 'treatment', norm = 'clr'), meta,
#'                        labels = list(
#'                          norm      = 'Normalization',
#'                          transform = list(label = 'Transform', choices = c(log = 'Log')) ))
#'     z$problems[[1]]$message
#'
mieco_resolve <- function (fn, args = list(), data = NULL, kind = NULL, supplies = NULL, labels = NULL) {
  schema_resolve(fn, args, data, kind, full = TRUE, supplies = supplies, labels = labels)
}
