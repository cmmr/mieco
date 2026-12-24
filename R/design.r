# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Helpers shared by the methods that test or constrain a distance matrix with
# sample metadata: permanova() (and dbrda()).
#
#   model_design()   metadata + formula -> centred design matrices, with the
#                    rows in the same order as the dist's samples.
#   design_basis()   orthonormal basis (or, for partial models, the kept
#                    columns) of a design, with R's qr() rank decisions.
#   condition_basis() orthonormal basis of the Condition() columns.
#   perm_matrix()    checks a `permutations` argument.
#   match_rows()     which row of a table holds each sample (also envfit()).
#   perm_ss()        per-column sums of squares, trace(Q' G Q), for the
#                    observed design and every permutation (C_permanova).



#------------------------------------------------------------------------------
# Aligns `data` with the samples of `dm` and builds the centred model matrices
# of `formula`'s terms (x) and of its Condition() terms (z).
#
#   data     A data.frame (or matrix) of sample metadata, or a single vector
#            or factor (taken as one variable named `group`).
#   formula  A one-sided formula, or NULL for every column of `data`. A
#            left-hand side is ignored.
#   labels   The dist's sample names, or NULL.
#   n        The number of samples.
#   strata   NULL, the name of a column of `data`, or a vector with one
#            value per row of `data`, in the same order. A column named
#            here is left out of the default formula (`~ .`).
#   allow_empty  Whether a formula with no terms to test (only Condition()
#            terms) is allowed: dbrda() then gives the unconstrained
#            ordination of the conditioned distances.
#   env      Where a character `formula`'s variables are looked up.
#
# Rows of `data` are matched to `labels` by row name; rows for other samples
# are left out (so their NAs don't matter). Unnamed rows (or an unlabelled
# dist) are matched by position instead, and must be one per sample.
#
# Returns a list:
#   x            n x p centred model matrix, without the intercept.
#   assign       Each column of x's term, an index into term_labels.
#   term_labels  The terms of x.
#   terms        The terms object of x (for drop.scope()).
#   z            n x pz centred matrix of the Condition() variables, or NULL.
#   strata       Integer codes 0 .. n_strata - 1, or NULL.
#   data         `data`, with rows aligned to the samples.
#   idx          The row of `data` (as given) for each sample.
#------------------------------------------------------------------------------
model_design <- function (
    data, formula = NULL, labels = NULL, n, strata = NULL,
    allow_empty = FALSE, env = parent.frame(2) ) {

  if (missing(data) || is.null(data))
    stop_input('`data` is required: a data.frame of sample metadata.', arg = 'data')


  # A vector or factor is one variable, `group`.
  if (is.null(dim(data)) && is.atomic(data)) {
    nms  <- names(data)
    data <- data.frame(group = data, stringsAsFactors = FALSE)
    if (!is.null(nms) && !anyDuplicated(nms)) rownames(data) <- nms
  }

  if (!is.data.frame(data)) {
    if (!is.matrix(data))
      stop_input('`data` must be a data.frame, matrix, vector, or factor.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }


  # `strata` as a column name, or a vector parallel to the rows of `data`.
  strata_col <- NULL
  if (!is.null(strata)) {
    if (is.character(strata) && length(strata) == 1 && strata %in% names(data)) {
      strata_col <- strata
      strata     <- data[[strata]]
    }
    else if (length(strata) != nrow(data) || !is.null(dim(strata))) {
      stop_input(
        '`strata` must be the name of a column of `data`, or have one value ',
        'per row of `data` (', nrow(data), ').', arg = 'strata' )
    }
  }


  #--------------------------------------------------------
  # Align the rows of `data` with the dist's samples.
  #--------------------------------------------------------
  # Rows for samples not in `dm` (e.g. dropped by rarefying) are left out.
  dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
  idx <- match_rows(labels, n, dn, nrow(data))

  # Factor levels with no samples left (e.g. only in rows left out) would
  # give all-zero, aliased model matrix columns.
  data <- droplevels(data[idx, , drop = FALSE])
  if (!is.null(labels) && !anyNA(labels) && !anyDuplicated(labels))
    rownames(data) <- labels

  if (!is.null(strata)) {
    strata <- strata[idx]
    if (anyNA(strata)) stop_input('`strata` must not contain NAs.', arg = 'strata', class = 'mieco_na_error')  # nocov: na_rule() has left out samples with NA in `strata`
    strata <- as.integer(factor(strata, exclude = NULL)) - 1L
  }


  #--------------------------------------------------------
  # Parse the formula; split off Condition() terms.
  #--------------------------------------------------------
  if (is.null(formula)) {
    formula <- ~ .
    # A strata column is a blocking factor, not a term to test.
    if (!is.null(strata_col))
      formula <- stats::as.formula(call('~', call('-', quote(.), as.name(strata_col))))
  }
  if (is.character(formula)) {
    # Parse without evaluating: R 3.6's as.formula('trt') evaluates `trt`.
    f <- tryCatch(str2lang(formula), error = function (e) NULL)
    if (!is.call(f) || !identical(f[[1]], as.name('~')))
      stop_input(
        '`formula` must be a formula, such as `~ treatment + ph`.',
        backtick_hint(formula, names(data)), arg = 'formula' )
    formula <- eval(f)
    environment(formula) <- env
  }
  if (!inherits(formula, 'formula'))
    stop_input('`formula` must be a formula, such as `~ treatment + ph`.', arg = 'formula')

  env <- environment(formula)
  if (length(formula) == 3) formula <- formula[-2]
  environment(formula) <- if (is.null(env)) globalenv() else env

  tt <- tryCatch(
    stats::terms(formula, data = data, specials = 'Condition'),
    error = function (e) stop_input('Invalid `formula`: ', conditionMessage(e), arg = 'formula') )

  if (attr(tt, 'response') > 0)
    tt <- stats::delete.response(tt)  # nocov: the response was dropped above

  # Every variable must be a column of `data` (or a constant), so that it
  # lines up with the samples.
  vars    <- all.vars(stats::delete.response(tt))
  missing <- vars[!vars %in% names(data)]
  missing <- missing[!vapply(missing, function (v) {
    obj <- get0(v, envir = environment(formula), inherits = TRUE)
    !is.null(obj) && !is.function(obj) && length(obj) == 1 }, logical(1))]
  if (length(missing))
    stop_input('Not found in `data`: ', name_list(missing), backtick_hint(formula, names(data), '.'), arg = 'formula')

  used <- intersect(vars, names(data))
  na   <- used[vapply(data[used], anyNA, logical(1))]
  if (length(na))
    stop_input('Missing values (NA) in `data` column', if (length(na) > 1) 's', ': ',
         name_list(na), arg = 'data', columns = na, class = 'mieco_na_error')

  inf <- used[vapply(data[used], function (v) is.numeric(v) && !all(is.finite(v)), logical(1))]
  if (length(inf))
    stop_input('Infinite values in `data` column', if (length(inf) > 1) 's', ': ',
         name_list(inf), arg = 'formula')

  term_labels <- attr(tt, 'term.labels')
  cond_vars   <- attr(tt, 'specials')$Condition  # rows of attr(tt, 'factors')
  cond_terms  <- integer(0)
  z           <- NULL

  if (length(cond_vars)) {

    fac        <- attr(tt, 'factors')
    cond_terms <- which(colSums(fac[cond_vars, , drop = FALSE] != 0) > 0)

    if (any(colSums(fac[, cond_terms, drop = FALSE] != 0) > 1))
      stop_input('Condition() terms cannot be part of an interaction.', arg = 'formula')

    # Condition(a + b, c) -> ~ a + b + c
    vlist <- as.list(attr(tt, 'variables'))[-1]
    args  <- unlist(lapply(vlist[cond_vars], function (v) as.list(v)[-1]), recursive = FALSE)
    rhs   <- Reduce(function (a, b) call('+', a, b), args)
    zf    <- stats::as.formula(call('~', rhs), env = environment(formula))
    z     <- centred_model_matrix(stats::terms(zf, data = data), data)$x

    if (ncol(z) == 0) z <- NULL
  }

  if (length(cond_terms) == length(term_labels)) {

    if (!allow_empty)
      stop_input('`formula` has no terms to test.', arg = 'formula')

    # Only conditions: nothing to constrain.
    return (list(
      x           = matrix(0, nrow(data), 0, dimnames = list(rownames(data), NULL)),
      assign      = integer(0),
      term_labels = character(0),
      terms       = NULL,
      z           = z,
      strata      = strata,
      data        = data,
      idx         = idx ))
  }

  xt <- if (length(cond_terms)) stats::drop.terms(tt, cond_terms) else tt
  attr(xt, 'specials') <- NULL

  mm <- centred_model_matrix(xt, data)

  list(
    x           = mm$x,
    assign      = mm$assign,
    term_labels = attr(xt, 'term.labels'),
    terms       = xt,
    z           = z,
    strata      = strata,
    data        = data,
    idx         = idx )
}



#------------------------------------------------------------------------------
# Which row of a table (`what`, with row names `names` or NULL, and `n_rows`
# rows) holds each of the n samples of `ref` (named `labels`, or NULL).
# Returns n indices; rows for other samples are left out.
#
# Matched by name when both have names. Names that are only numbers, as from
# subsetting a data frame without row names, count as names only when they
# match every label. Otherwise matched by position, so the counts must agree.
# `unit` is what the table's rows are called in messages.
#------------------------------------------------------------------------------
match_rows <- function (
    labels, n, names, n_rows, ref = '`dm`', what = '`data`', unit = 'row' ) {

  named <- !is.null(labels) && !is.null(names)
  if (named && all(grepl("^[0-9]+$", names)))
    named <- all(labels %in% names)

  # The argument at fault, for the error's `arg` field: `what` without its
  # backticks, when it is one name.
  arg <- if (grepl('^`[A-Za-z_.][A-Za-z0-9_.]*`$', what)) gsub('`', '', what, fixed = TRUE)

  if (named) {

    if (anyDuplicated(labels))
      stop_input(
        ref, ' has duplicate sample names, so ', what, ' cannot be matched to them.',
        arg = arg, samples = unique(labels[duplicated(labels)]), class = 'mieco_match_error' )
    if (anyDuplicated(names))
      stop_input(
        what, ' has duplicate ', unit, ' names: ', name_list(unique(names[duplicated(names)])), '.',
        arg = arg, class = 'mieco_match_error' )

    idx <- match(labels, names)

    if (anyNA(idx)) {
      miss <- labels[is.na(idx)]
      stop_input(
        sprintf('%d sample%s in %s %s no %s in %s: %s',
          length(miss), if (length(miss) == 1) '' else 's', ref,
          if (length(miss) == 1) 'has' else 'have', unit, what, name_list(miss) ),
        arg = arg, samples = miss, class = 'mieco_match_error' )
    }

    return (idx)
  }

  if (n_rows != n)
    stop_input(
      sprintf('%s has %d %s%s, but %s has %d sample%s.', what, n_rows, unit,
              if (n_rows == 1) '' else 's', ref, n, if (n == 1) '' else 's'),
      if (!is.null(labels) && unit == 'value')
        sprintf('\nName the values of %s to match them to the samples by name.', what)
      else if (!is.null(labels))
        sprintf('\nGive %s %s names to match its %ss to the samples by name.', what, unit, unit),
      arg = arg, class = 'mieco_match_error' )

  seq_len(n)
}



#------------------------------------------------------------------------------
# Sample metadata as mieco matches it to the samples: a data frame with the
# samples as row names.
#
#   * A data frame without row names but with a column `.sample` of unique
#     sample names, as rbiom keeps its metadata (`biom$metadata`, a tibble),
#     becomes a plain data frame with those row names, without `.sample`.
#   * An rbiom, phyloseq, (Tree)SummarizedExperiment or moxi object gives its
#     sample metadata, so `data = biom` serves as `data = biom$metadata`.
#
# Anything else is returned as it is, for the function's own checks.
# Called on `data` by mieco_begin() (every function that returns a result),
# plot_route() (the plots of results) and the plots of count tables.
#------------------------------------------------------------------------------
sample_data <- function (data) {

  if (inherits(data, 'rbiom')) {
    data <- data$metadata
  }
  else if (inherits(data, 'phyloseq')) {
    sd   <- data@sam_data
    data <- if (!is.null(sd) && length(sd@.Data))
      structure(stats::setNames(sd@.Data, sd@names), row.names = sd@row.names, class = 'data.frame')
  }
  else if (inherits(data, 'SummarizedExperiment')) {
    cd   <- data@colData
    data <- as.data.frame(cd@listData, stringsAsFactors = FALSE, optional = TRUE)
    if (!is.null(cd@rownames)) attr(data, 'row.names') <- cd@rownames
  }
  else if (inherits(data, 'moxi')) {
    data <- moxi_part(data, 'data', arg = 'data')
  }

  # Row names of its own are text: a tibble's are numbers, even when
  # .row_names_info() counts them as set.
  if (!is.data.frame(data) || is.character(attr(data, 'row.names', exact = TRUE))) return (data)

  s <- data[['.sample']]
  if (!(is.character(s) || is.factor(s))) return (data)
  s <- as.character(s)
  if (!length(s) || anyNA(s) || !all(nzchar(s)) || anyDuplicated(s)) return (data)

  out <- unclass(data)
  out[['.sample']] <- NULL
  structure(out, row.names = s, class = 'data.frame')
}



#------------------------------------------------------------------------------
# `data` from `counts`: when a function's `data` is not given, its `counts`
# is an rbiom, phyloseq, (Tree)SummarizedExperiment or moxi object with sample
# metadata, and another argument names a column of that metadata (a
# per-sample argument such as `groups = "Body Site"` or `y`, columns such
# as `covariates = c("Age", "Sex")`, or a formula whose variables include
# one), the object's metadata is `data` (sample_data()).
#
# Nothing else changes: vectors are matched as before; a `data` that is
# given is used as given; and the functions whose behaviour depends on
# `data` being absent (FROM_COUNTS_SKIP: "every column of `data`") still
# need it given. Arguments whose values are choices (method names) are
# not read as columns.
#
#   env  The function's environment, after its arguments are forced.
#   fn   The function's name (for the schema's types of its arguments).
#
# Sets env$data and returns TRUE when it took the object's metadata, else
# returns FALSE. Called by mieco_begin() and the plots of count tables.
#------------------------------------------------------------------------------
FROM_COUNTS_SKIP <- c('envfit', 'forward_select', 'bioenv', 'mieco_data')

data_from_counts <- function (env, fn) {

  if (fn %in% FROM_COUNTS_SKIP) return (FALSE)
  if (!exists('data', envir = env, inherits = FALSE) ||
      !exists('counts', envir = env, inherits = FALSE)) return (FALSE)
  given <- function (nm) !eval(call('missing', as.name(nm)), env)
  if (given('data') && !is.null(na_env_value(env, 'data'))) return (FALSE)
  if (!given('counts')) return (FALSE)
  counts <- na_env_value(env, 'counts')
  if (!inherits(counts, c('rbiom', 'phyloseq', 'SummarizedExperiment', 'moxi'))) return (FALSE)
  meta <- tryCatch(sample_data(counts), error = function (e) NULL)
  if (!is.data.frame(meta) || !ncol(meta)) return (FALSE)
  cols <- names(meta)

  names_col <- function (v) {
    if (is_formula_string(v)) v <- tryCatch(eval(str2lang(v)), error = function (e) NULL)
    if (inherits(v, 'formula')) return (any(all.vars(v) %in% cols))
    is.character(v) && length(v) >= 1L && !anyNA(v) && all(v %in% cols)
  }

  for (nm in setdiff(ls(env), c('counts', 'data'))) {
    if (startsWith(nm, '.') || !given_safe(env, nm)) next
    spec <- tryCatch(schema_spec(fn, nm), error = function (e) NULL)
    if (identical(spec$type, 'choice') || !is.null(spec$from)) next
    v <- na_env_value(env, nm)
    if (names_col(v)) {
      assign('data', meta, envir = env)
      return (TRUE)
    }
  }
  FALSE
}


# Whether `nm` is an argument given in `env` (or a local variable): FALSE
# for an argument left missing, which can't be evaluated.
given_safe <- function (env, nm) {
  tryCatch(!eval(call('missing', as.name(nm)), env), error = function (e) TRUE)
}



#------------------------------------------------------------------------------
# One rule for every per-sample argument (`groups`, `y`, `given`, `strata`):
#
#   * With `data`: the name of one of its columns, or a vector with one value
#     per row of `data`, in the order of its rows; but a vector whose values
#     are named by every sample is matched to the samples by name.
#   * Without `data`: a vector with one value per sample, matched to the
#     samples by name when both are named, else in the samples' order.
#
#   v       The argument's value: NULL, a column name, or an atomic vector.
#   arg     Its name, for messages.
#   data    NULL, or the metadata as a data frame, with its rows as given.
#   idx     With `data`: the row of `data` for each sample (match_rows()).
#   labels  The samples' names, or NULL.
#   n       The number of samples.
#   ref     What the samples belong to, for messages.
#
# Returns the values in the samples' order (NULL for NULL).
#------------------------------------------------------------------------------
per_sample <- function (v, arg, data, idx, labels, n, ref = '`dm`') {

  if (is.null(v)) return (NULL)

  if (!is.atomic(v) || !is.null(dim(v)))
    stop_input(
      '`', arg, '` must be a vector with one value per sample',
      if (!is.null(data)) ', or the name of a column of `data`', '.', arg = arg )

  one_name <- is.character(v) && length(v) == 1

  if (!is.null(data)) {

    if (one_name && !is.na(v) && v %in% names(data))
      return (data[[v]][idx])

    if (one_name && nrow(data) != 1)
      stop_input(
        '`', arg, '` must be the name of a column of `data`, but ',
        name_list(v), ' is not one.', arg = arg )

    # Values named by every sample are matched to them by name, whatever
    # the rows of `data`.
    nms <- names(v)
    if (!is.null(labels) && !is.null(nms) && !anyNA(nms) && !anyDuplicated(nms) &&
        all(labels %in% nms))
      return (v[match(labels, nms)])

    if (length(v) != nrow(data))
      stop_input(
        'With `data`, `', arg, '` must be the name of a column of `data`, ',
        'or have one value per row of `data` (', nrow(data), ').',
        arg = arg, class = 'mieco_match_error' )

    return (v[idx])
  }

  if (one_name && n != 1)
    stop_input(
      '`', arg, '` names a column, but `data` is not given. Give the sample ',
      'metadata as `data` (for a table made from an rbiom, phyloseq or moxi ',
      'object, such as count_rollup()\'s, the object itself: `data = biom`).', arg = arg)

  nms <- names(v)
  if (!is.null(nms) && (anyNA(nms) || anyDuplicated(nms))) nms <- NULL

  v[match_rows(labels, n, nms, length(v), ref = ref, what = paste0('`', arg, '`'), unit = 'value')]
}


#' Missing Values in Sample Metadata
#'
#' One rule for every function that takes sample metadata (`groups`,
#' `data`, `given`, `formula`, `strata`, `y`, `folds`, `treatment`,
#' `time`, `plots`, `subgroups`, `load`, ...): samples with a missing value
#' (`NA`) in any variable the call uses are left out, with one warning.
#'
#' @details
#'
#' **The rule**
#'
#' * A variable is *used* when the call names it: a column of `data` given
#'   as `groups`, `given`, `strata` and the like, every variable of
#'   `formula` that is a column of `data` (random effects such as
#'   `(1 | subject)` included), or values given directly, such as
#'   `groups = meta$site`. Other columns of `data` don't matter, and
#'   neither do rows of `data` for samples that aren't in the input.
#'   Functions that take the columns of `data` without a `formula` use
#'   every column they take: [forward_select()] and [envfit()] every
#'   column, [bioenv()] and [phylo_signal()] every numeric one; but not a
#'   column that can't say anything about the samples (see "Columns taken
#'   by default"), which they leave out first, with a message.
#' * Those samples are left out of everything: the count table or
#'   distance matrix is subset to the samples kept, as are `data` and
#'   every other per-sample argument (a distance matrix given as `y` or
#'   `given` too).
#' * One warning says how many samples were left out, which, and the
#'   columns or arguments whose missing values left them out. It has class
#'   `mieco_na_dropped` (see [mieco_conditions]), with the samples and
#'   columns as fields, so code can catch it, or muffle it with
#'   [withCallingHandlers()] and [invokeRestart()]`("muffleWarning")`.
#' * The result reports how many samples it used: the `n_samples` field
#'   of a test (and the `n_samples` column of its `as.data.frame()`); the
#'   `n_samples` attribute of a differential abundance result and of an
#'   alpha diversity test (whose per-metric `n` stays); the rows of an
#'   ordination; and the samples counted as left out (`n_left_out`) by
#'   [core_features()] and the other functions that record it.
#' * A factor's `NA` level (from [addNA()]) is a value like any other, not
#'   a missing one.
#' * When every sample has a missing value, or `permutations` is a matrix
#'   (whose permutations are of every sample), it is an error of class
#'   `mieco_na_error`.
#'
#' **Columns taken by default**
#'
#' Without a `formula`, [envfit()], [forward_select()], [bioenv()] and
#' [phylo_signal()] take the columns of `data` (the last two, the numeric
#' ones), but not those that can't say anything about the samples of the
#' input:
#'
#' * a column with no values among them, or only one;
#' * categories (a factor or text) with fewer than two samples each, on
#'   average: a sample's or a subject's name, whose every group is its own.
#'   It is the same limit as for a `split` ([mieco_split]).
#'
#' One message says which were left out, and why (of class `mieco_auto`,
#' see [mieco_conditions]); so does the result's attribute `left_out`, the
#' reasons, named by column, when there are any. A column named in `formula`
#' is always used. Numbers are never taken for names: leave a column of
#' sample numbers out of `data`, or name the others in `formula`.
#'
#' Missing values in the *data* (a count table, distances, alpha diversity
#' values) are another matter: each function's own documentation says what
#' it does with them.
#'
#' **Exceptions**
#'
#' Where leaving a sample out would be wrong, a missing value is an error
#' of class `mieco_na_error`, which names the samples. Remove them, or fill
#' in the values, first.
#'
#' | Functions | Why |
#' | :-------- | :-- |
#' | [first_differences()], [first_distances()], [nmit()] | Longitudinal: each sample is paired with its subject's other samples, so leaving one out would unbalance the pairs. |
#' | [batch_correct()] and its methods ([combat()], [combat_seq()], [conqur()], [conqur_tune()], [mmuphin()], [percentile_norm()]) | A corrected table has every sample of the input. |
#' | [qmp_scale()], [qmp_rarefy()] | Absolute abundances are returned for every sample of the input. |
#' | [procrustes_test()] | It compares two ordinations of the same samples, which were computed with every sample. |
#' | [moran_i()], [dbmem()] | Spatial: leaving out a site changes its neighbours' weights. |
#' | [decontam()], [decontam_not()] | As the decontam package: `conc` and `batch` must be given for every sample. A sample whose `neg` is `NA` is left out of the tests, as documented there. |
#'
#' And three that are not errors:
#'
#' * [envfit()] has its own `na.rm`, as vegan's: with `na.rm = TRUE` (the
#'   default) samples with a missing value in `ord`, `data` or `strata` are
#'   left out, with the same warning; with `na.rm = FALSE`, a missing value
#'   is an error of class `mieco_na_error`.
#' * In [sourcetracker()] and [feast()], `NA` in `sources` isn't missing: it marks a sink.
#' * Functions that only draw ([plot_composition()], [plot_abundance()],
#'   [plot_ternary()], [coda_dendrogram()], and `plot()` of ordinations and
#'   distances) draw the
#'   samples with a missing group as a group of their own, labelled `NA`.
#'
#' @seealso [mieco_conditions] for the classes of the warning and errors.
#'
#' @name mieco_missing
#'
#' @examples
#'
#'     dm   <- bray(ex_counts)
#'     meta <- data.frame(
#'       row.names = rownames(ex_counts),
#'       ph        = c(6.1, NA, 7.2, 6.8) )
#'
#'     # Warns that the second sample was left out; the test uses 3.
#'     res <- mantel(dm, 'ph', meta, permutations = 99, seed = 1)
#'     res$n_samples
#'
NULL



#------------------------------------------------------------------------------
# The columns of a default of "every column of `data`" (envfit(),
# forward_select(), bioenv(), phylo_signal()): those of `cols` that can say
# something about the samples of the input. A column with no value among
# them, or only one (a factor or text of one level, a constant number),
# can't, and neither can categories of fewer than two samples each on
# average (names of samples or subjects; few_per_level()): they are left out,
# and say_auto() names them. Samples with
# a missing value in the columns kept are left out afterwards (na_rule()),
# which can leave another column with one value; so this repeats until
# none has, unless no sample would be left (na_rule() then says so).
#
#   data    The metadata, as given.
#   cols    The candidate columns, names of `data`.
#   x, nm   The input and its kind, as na_rule()'s `input` ('dm', 'x').
#   margin  For a count table, the margin of its samples.
#   env     The calling function's environment, for na_input_samples().
#
# Returns the columns kept, in their order, with those left out as the
# attribute `left_out` (why, named by column; NULL for none), which the
# result gets. Anything this can't read (no matching rows, an input of the
# wrong type) leaves `cols` as they are, for the function's own checks to
# report. envfit(), which has matched the rows itself, calls
# columns_informing() and say_left_out().
#------------------------------------------------------------------------------
default_columns <- function (data, cols, x, nm, margin = NULL, env = parent.frame()) {

  if (!length(cols)) return (cols)
  skip <- function (e) NULL
  s    <- tryCatch(na_input_samples(x, nm, env, margin), error = skip)
  if (is.null(s)) return (cols)
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
  idx  <- tryCatch(match_rows(s$labels, s$n, dn, nrow(data)), error = skip)
  if (is.null(idx)) return (cols)

  say_left_out(columns_informing(data[idx, cols, drop = FALSE]))
}


# Whether `k` levels are too many for `n` samples to be groups of them: more
# than one per two samples. (`split` and the columns taken by default.)
few_per_level <- function (k, n) k > n / 2


# Of a data frame with a row per sample, the columns that can say something
# about the samples: list(keep, left_out), names, and the reasons named by
# column.
LEFT_OUT <- c(none = 'no values', one = 'one value', names = 'fewer than 2 samples per category')

columns_informing <- function (df) {

  cols <- names(df)
  flat <- vapply(df, function (v) is.null(dim(v)), logical(1))
  why  <- stats::setNames(rep(NA_character_, length(cols)), cols)

  # First each column on its own; then among the samples that have every
  # column kept.
  judge <- function (j, rows) {
    v <- df[[j]][rows]
    v <- v[!is.na(v)]
    k <- length(unique(v))
    if (k < 2L) names(LEFT_OUT)[[k + 1L]]
    else if ((is.factor(v) || is.character(v)) && few_per_level(k, length(v))) 'names'
    else NA_character_
  }
  why[flat] <- vapply(which(flat), judge, '', rows = TRUE)
  repeat {
    on   <- which(is.na(why))
    rows <- stats::complete.cases(df[on])
    if (!any(rows)) break
    now  <- on[flat[on]]
    why[now] <- vapply(now, judge, '', rows = rows)
    if (all(is.na(why[now]))) break
  }

  gone <- !is.na(why)
  list(keep = cols[!gone], left_out = if (any(gone)) stats::setNames(LEFT_OUT[why[gone]], cols[gone]))
}


# Says which columns columns_informing() left out, in one line, "Left out 2
# columns with one value: Kind, Site; and 1 column with fewer than 2 samples
# per category: Subject.", and returns those kept with `left_out`. The history
# records them, as the formula that names them.
say_left_out <- function (cols) {
  why <- cols$left_out
  if (is.null(why)) return (cols$keep)
  part <- function (gone, what) {
    shown <- if (length(gone) > 3L) paste0(paste(gone[1:3], collapse = ', '), ', and ', length(gone) - 3L, ' more')
             else paste(gone, collapse = ', ')
    sprintf('%d column%s with %s: %s', length(gone), if (length(gone) == 1L) '' else 's', what, shown)
  }
  id    <- why == LEFT_OUT[['names']]
  what  <- unique(why[!id])
  parts <- c(
    if (any(!id)) part(names(why)[!id], if (length(what) == 2L) 'one value or none' else what),
    if (any(id))  part(names(why)[id], LEFT_OUT[['names']]) )
  say_auto('formula', cols$keep, paste0('Left out ', paste(parts, collapse = '; and '), '.'), columns = names(why),
           record = if (length(cols$keep)) stats::reformulate(name_code(cols$keep)))
  structure(cols$keep, left_out = why)
}



#------------------------------------------------------------------------------
# The rule for missing metadata (?mieco_missing): samples with a missing
# value (NA) in any variable the call uses are left out, with one warning
# (class mieco_na_dropped), and the input, `data` and every per-sample
# argument are subset to the samples kept. Called from a function's own
# environment, before it reads its samples:
#
#   na_rule(environment(), 'dm', c('groups', 'formula', 'strata'))
#
#   env      The calling function's environment. Its variables named by
#            `input`, `vars` and `data` are replaced when samples are left
#            out.
#   input    The names of the inputs whose samples the metadata describes:
#            'dm' (a dist or symmetric matrix), 'counts' (a count table,
#            with env$margin), 'x' (sample values: a vector, or a matrix
#            or data frame with a row per sample), 'ord' (a matrix with a
#            row per sample). Several inputs must have the same samples.
#   vars     The per-sample arguments. Each may be NULL; a column name of
#            `data`; a formula (or formula string), whose variables that
#            are columns of `data` are used; a vector of values (one per
#            sample, or with `data` one per row of `data`); or distances
#            between the samples (subset, not checked for NA).
#   data     The name of the metadata argument.
#   margin   For a count table: the margin of its samples, or NULL for
#            env$margin (as validate_margin() sets it).
#
# Anything this can't read (a wrong type, unmatched names, a column that
# isn't there) is left as it is, for the function's own checks to report.
# Returns, invisibly, the logical vector of samples kept, or NULL when
# nothing was left out.
#------------------------------------------------------------------------------
na_rule <- function (env, input, vars, data = 'data', margin = NULL) {

  scan <- sample_scan(env, input, vars, data, margin)
  if (is.null(scan)) return (invisible(NULL))
  n        <- scan$n
  labels   <- scan$labels
  miss     <- scan$miss
  na_cols  <- scan$na_cols
  argcols  <- scan$argcols

  if (!any(miss)) return (invisible(NULL))


  #--------------------------------------------------------
  # The warning (or, with every sample missing, an error).
  #--------------------------------------------------------
  kept    <- !miss
  columns <- c(na_cols, argcols)
  where   <- c(
    if (length(na_cols))
      paste0('`', data, '` column', if (length(na_cols) > 1L) 's', ' ', name_list(na_cols)),
    if (length(argcols))
      paste0('`', argcols, '`') )
  where   <- paste(where, collapse = ' and ')
  dropped <- if (is.null(labels)) which(miss) else labels[miss]
  m       <- sum(miss)
  arg     <- if (length(na_cols)) data else argcols[[1]]

  # A permutations matrix permutes every sample, so can't follow.
  if (exists('permutations', envir = env, inherits = FALSE) &&
      is.matrix(tryCatch(env$permutations, error = function (e) NULL)))
    stop_input(
      '`permutations` is a matrix for all ', n, ' samples, but ', m, ' ',
      if (m > 1L) 'have' else 'has', ' a missing value (NA) in ', where,
      ' and must be left out. Remove ', if (m > 1L) 'those samples' else 'that sample',
      ' first, or give `permutations` as a number.',
      arg = 'permutations', samples = dropped, columns = columns, class = 'mieco_na_error' )

  if (!any(kept))
    stop_input(
      'Every sample has a missing value (NA) in ', where, ', so none are left ',
      'to analyse. Fill in the missing values, or choose another variable.',
      arg = arg, samples = dropped, columns = columns, class = 'mieco_na_error' )

  na_drop_warning(miss, labels, where, columns)

  sample_subset(env, scan, kept)
  invisible(kept)
}



#------------------------------------------------------------------------------
# What na_rule() and split_run() read of a function's samples (their
# arguments are na_rule()'s): the samples of its inputs, and its per-sample
# arguments, so that sample_subset() can take some of the samples of each.
# NULL when it can't be read (see na_rule()). Returns a list:
#
#   n, labels  The samples of the first input.
#   xs         Each input's samples (na_input_samples()).
#   df, idx    `data` as a data frame, or NULL, and each sample's row of it.
#   datacols   The columns of `data` that the call uses.
#   values     The arguments given as values: one per sample, in the
#              samples' order.
#   rows       Those given as tables: each sample's row.
#   dists      Those that are distances between the samples.
#   miss       Whether each sample has a missing value in any of these.
#   na_cols, argcols  The columns, and the arguments, that have one.
#------------------------------------------------------------------------------
sample_scan <- function (env, input, vars, data = 'data', margin = NULL) {

  skip <- function (e) NULL

  # The samples of the first input; the others must agree.
  xs <- lapply(input, function (nm) tryCatch(
    na_input_samples(env[[nm]], nm, env, margin), error = skip ))
  if (any(vapply(xs, is.null, logical(1)))) return (NULL)
  n      <- xs[[1]]$n
  labels <- xs[[1]]$labels
  if (!all(vapply(xs, function (s) identical(s$n, n), logical(1))) || n < 1L)
    return (NULL)
  ref <- paste0('`', input[[1]], '`')


  #--------------------------------------------------------
  # `data` and its rows, matched to the samples.
  #--------------------------------------------------------
  df  <- na_env_value(env, data)
  idx <- NULL
  if (!is.null(df)) {
    if (is.null(dim(df)) && is.atomic(df)) {
      nms <- names(df)
      df  <- data.frame(group = df, stringsAsFactors = FALSE)
      if (!is.null(nms) && !anyDuplicated(nms) && !anyNA(nms)) rownames(df) <- nms
    }
    else if (is.matrix(df)) {
      df <- as.data.frame(df, stringsAsFactors = FALSE)
    }
    if (!is.data.frame(df)) return (NULL)
    dn  <- if (.row_names_info(df) > 0) rownames(df) else NULL
    idx <- tryCatch(match_rows(labels, n, dn, nrow(df), ref = ref), error = skip)
    if (is.null(idx)) return (NULL)
  }


  #--------------------------------------------------------
  # Each variable: its columns of `data`, its values, its
  # rows (a table), or distances between the samples.
  #--------------------------------------------------------
  miss     <- logical(n)
  datacols <- character(0)  # columns of `data` used
  argcols  <- character(0)  # arguments given as values, with NA
  values   <- list()        # per-sample values, to subset
  rows     <- list()        # tables: each sample's row
  dists    <- character(0)

  is_dist <- function (v)
    inherits(v, 'dist') || (is.matrix(v) && is.numeric(v) && nrow(v) == n && ncol(v) == n && n > 1L)

  for (var in vars) {

    v <- na_env_value(env, var)
    if (is.null(v)) next

    if (is_formula_string(v))
      v <- tryCatch(eval(str2lang(v)), error = skip)
    if (inherits(v, 'formula')) {
      if (!is.null(df)) datacols <- c(datacols, intersect(all.vars(v), names(df)))
      next
    }

    if (is_dist(v)) {
      if (inherits(v, 'dist') && !identical(as.integer(attr(v, 'Size', exact = TRUE)), as.integer(n)))
        return (NULL)
      dists <- c(dists, var)
      next
    }

    # A table with a row per sample (coordinates).
    if ((is.data.frame(v) || is.matrix(v)) && nrow(v) == n) {
      rn <- rownames(v)
      at <- if (is.null(rn) || is.null(labels) || identical(rn, labels)) seq_len(n)
            else if (all(labels %in% rn) && !anyDuplicated(rn)) match(labels, rn)
      if (is.null(at)) return (NULL)
      rows[[var]] <- at
      na_row <- !stats::complete.cases(v)[at]
      if (any(na_row)) {
        miss    <- miss | na_row
        argcols <- c(argcols, var)
      }
      next
    }

    if (!is.atomic(v) || !is.null(dim(v))) next

    # Column names of `data` (several: coordinates, or columns to adjust for).
    if (is.character(v) && length(v) >= 1L && !anyNA(v) && !is.null(df) && all(v %in% names(df))) {
      datacols <- c(datacols, v)
      next
    }

    vals <- tryCatch(per_sample(v, var, if (!is.null(df)) df, idx, labels, n, ref = ref), error = skip)
    if (is.null(vals)) return (NULL)
    values[[var]] <- vals
    if (anyNA(vals)) {
      miss    <- miss | is.na(vals)
      argcols <- c(argcols, var)
    }
  }

  datacols <- unique(datacols)
  na_cols  <- datacols[vapply(datacols, function (col) anyNA(df[[col]][idx]), logical(1))]
  for (col in na_cols) miss <- miss | is.na(df[[col]][idx])

  list(
    n = n, labels = labels, input = input, xs = xs, data = data, df = df, idx = idx,
    datacols = datacols, values = values, rows = rows, dists = dists,
    miss = miss, na_cols = na_cols, argcols = unique(argcols) )
}



#------------------------------------------------------------------------------
# Replaces the inputs, `data` and the per-sample arguments of a function, in
# its environment `env`, with those of the samples `kept` (a logical vector)
# of `scan`, what sample_scan() read of it.
#------------------------------------------------------------------------------
sample_subset <- function (env, scan, kept) {

  labels <- scan$labels
  xs     <- scan$xs
  for (k in seq_along(xs)) {
    env[[scan$input[[k]]]] <- na_input_subset(xs[[k]], kept)
    # A count table read from another type may have its samples on the
    # other margin (a phyloseq object's taxa_are_rows).
    if (!is.null(xs[[k]]$margin) && exists('margin', envir = env, inherits = FALSE))
      env$margin <- xs[[k]]$margin
  }

  new_labels <- if (!is.null(labels) && !anyNA(labels) && !anyDuplicated(labels)) labels[kept]

  df  <- scan$df
  idx <- scan$idx
  if (!is.null(df)) {
    dfa <- env[[scan$data]]
    # (NULL is atomic before R 4.4: `data` that isn't passed on.)
    if (!is.null(dfa) && is.null(dim(dfa)) && is.atomic(dfa)) {
      out <- dfa[idx[kept]]
      names(out) <- new_labels
    }
    else {
      out <- df[idx[kept], , drop = FALSE]
      rownames(out) <- new_labels
    }
    env[[scan$data]] <- out
  }

  for (var in names(scan$values)) {
    v <- scan$values[[var]][kept]
    names(v) <- if (is.null(df)) new_labels
    env[[var]] <- v
  }

  for (var in names(scan$rows)) {
    at <- setdiff(seq_len(nrow(env[[var]])), scan$rows[[var]][!kept])
    env[[var]] <- env[[var]][at, , drop = FALSE]
  }

  # Distances are matched to the samples by name, when both have names.
  for (var in scan$dists) {
    s    <- na_input_samples(env[[var]], 'dm', env, NULL)
    keep <- if (!is.null(labels) && !is.null(s$labels)) !s$labels %in% labels[!kept] else kept
    env[[var]] <- na_input_subset(s, keep)
  }

  invisible(kept)
}




# The samples of an input of na_rule(): list(x, kind, n, labels, margin).
na_input_samples <- function (x, nm, env, margin) {

  # Several distance matrices (mirkat()), with the first one's samples.
  # Or several count tables of the same samples (diablo()'s blocks).
  blocks <- nm == 'counts' && is.list(x) && !is.data.frame(x) && !isS4(x) &&
    !inherits(x, c('simple_triplet_matrix', 'rbiom', 'moxi')) && length(x)
  if ((nm == 'dm' && is.list(x) && !is.data.frame(x) && !inherits(x, 'dist') && length(x)) || blocks) {
    m   <- if (blocks) { if (is.null(margin)) env$margin else margin }
    els <- lapply(x, na_input_samples, nm = if (blocks) 'x' else 'dm', env = env, margin = m)
    if (any(vapply(els, is.null, logical(1)))) return (NULL)
    return (list(x = x, kind = 'list', els = els, n = els[[1]]$n, labels = els[[1]]$labels))
  }

  if (inherits(x, 'dist') || (nm == 'dm' && is.matrix(x))) {

    if (inherits(x, 'dist')) {
      # A clustered matrix goes back to its input order (as dist_vector()).
      o <- attr(x, 'order', exact = TRUE)
      if (is.numeric(o) && length(o) == attr(x, 'Size', exact = TRUE) &&
          !anyDuplicated(o) && all(o %in% seq_along(o))) {
        lab <- attr(x, 'Labels', exact = TRUE)
        x   <- dist_reorder(x, order(o))
        if (identical(lab, as.character(o))) attr(x, 'Labels') <- NULL
        attr(x, 'order') <- NULL
      }
      n <- as.integer(attr(x, 'Size', exact = TRUE))
      if (length(n) != 1L || is.na(n) || length(x) != as.double(n) * (n - 1) / 2) return (NULL)
      return (list(x = x, kind = 'dist', n = n, labels = attr(x, 'Labels', exact = TRUE)))
    }

    if (nrow(x) != ncol(x)) return (NULL)
    lab <- if (is.null(rownames(x))) colnames(x) else rownames(x)
    return (list(x = x, kind = 'square', n = nrow(x), labels = lab))
  }

  if (nm == 'counts' || (nm == 'x' && !is.null(margin))) {
    # Other input types (phyloseq, ...) as validate_counts() reads them; it
    # also takes a phyloseq object's tree, as the function would.
    mclass <- c('matrix', 'dgCMatrix', 'dgTMatrix', 'dgeMatrix', 'simple_triplet_matrix')
    if (!inherits(x, mclass)) {
      if (nm == 'counts') {
        validate_counts(env)
        x <- env$counts
      }
      else {
        # validate_counts() evaluates in `e`, so it needs base's functions.
        e <- new.env(parent = baseenv())
        e$counts <- x
        e$margin <- margin
        validate_counts(e)
        x      <- e$counts
        margin <- e$margin
      }
      if (!inherits(x, mclass)) return (NULL)  # nocov: validate_counts() gives one of these classes or stops
    }
    if (is.null(margin)) margin <- env$margin
    if (!identical(margin, 1L) && !identical(margin, 2L) &&
        !(is.numeric(margin) && length(margin) == 1L && margin %in% 1:2)) return (NULL)
    margin <- as.integer(margin)
    pkg    <- get_matrix_package(x)
    dims   <- switch(pkg, base = dim(x), slam = c(x$nrow, x$ncol), Matrix = x@Dim)
    dn     <- switch(pkg, base = dimnames(x), slam = x$dimnames, Matrix = x@Dimnames)
    return (list(
      x = x, kind = pkg, n = as.integer(dims[[margin]]),
      labels = if (length(dn[[margin]])) as.character(dn[[margin]]), margin = margin ))
  }

  if (is.data.frame(x) || is.matrix(x))
    return (list(
      x = x, kind = 'rows', n = nrow(x),
      labels = if (!is.data.frame(x) || .row_names_info(x) > 0) rownames(x) ))

  if (!is.null(x) && is.atomic(x) && is.null(dim(x)))
    return (list(x = x, kind = 'vector', n = length(x), labels = names(x)))

  NULL
}


# An input of na_rule() (from na_input_samples()) with only the samples
# `kept`, its attributes kept.
na_input_subset <- function (s, kept) {

  x <- s$x

  switch(
    EXPR = s$kind,

    list = {
      gone <- s$labels[!kept]
      for (k in seq_along(x)) {
        e    <- s$els[[k]]
        keep <- if (!is.null(s$labels) && !is.null(e$labels) && k > 1L) !e$labels %in% gone
                else kept
        x[[k]] <- na_input_subset(e, keep)
      }
      x
    },

    dist = {
      n   <- s$n
      i   <- which(kept)
      att <- attributes(x)
      par <- intersect(DIST_PARALLEL, names(att))
      par <- par[vapply(att[par], function (v) length(v) == length(x), logical(1))]
      at  <- if (length(i) >= 2L) {
        ij <- utils::combn(i, 2)
        (ij[1, ] - 1) * (n - ij[1, ] / 2) + (ij[2, ] - ij[1, ])
      } else integer(0)
      out <- as.vector(unclass(x))[at]
      att$Size   <- length(i)
      if (!is.null(att$Labels)) att$Labels <- att$Labels[i]
      for (p in par) att[[p]] <- att[[p]][at]
      attributes(out) <- att
      out
    },

    square = x[kept, kept, drop = FALSE],

    rows = x[kept, , drop = FALSE],

    vector = {
      att <- attributes(x)
      out <- x[kept]
      for (a in setdiff(names(att), c('names', 'dim', 'dimnames', 'class', 'levels')))
        attr(out, a) <- att[[a]]
      out
    },

    base = if (s$margin == 1L) x[kept, , drop = FALSE] else x[, kept, drop = FALSE],

    slam = {
      keep_i <- which(kept)
      remap  <- integer(s$n)
      remap[keep_i] <- seq_along(keep_i)
      ix <- if (s$margin == 1L) x$i else x$j
      ok <- kept[ix]
      x$i <- x$i[ok]
      x$j <- x$j[ok]
      x$v <- x$v[ok]
      if (s$margin == 1L) { x$i <- remap[x$i]; x$nrow <- length(keep_i) }
      else                { x$j <- remap[x$j]; x$ncol <- length(keep_i) }
      if (!is.null(x$dimnames[[s$margin]])) x$dimnames[[s$margin]] <- x$dimnames[[s$margin]][keep_i]
      x
    },

    Matrix = if (s$margin == 1L) x[kept, , drop = FALSE] else x[, kept, drop = FALSE] )
}


# Model matrix without its intercept, with each column centred.
centred_model_matrix <- function (tt, data) {

  mf <- stats::model.frame(tt, data, na.action = stats::na.fail)
  one <- vapply(mf, function (v) is.null(dim(v)) && !is.numeric(v) && nlevels(as.factor(v)) < 2L, NA)
  if (any(one))
    stop_input(
      'The model needs categories to compare, and ', name_list(names(mf)[one]), if (sum(one) == 1L) ' has' else ' have',
      ' only one.', arg = 'data', columns = intersect(names(mf)[one], names(data)) )
  mm <- stats::model.matrix(tt, mf)

  assign <- attr(mm, 'assign')
  keep   <- assign > 0
  x      <- mm[, keep, drop = FALSE]
  assign <- assign[keep]

  x <- x - rep(colMeans(x), each = nrow(x))
  attributes(x) <- list(dim = dim(x), dimnames = list(rownames(data), colnames(x)))

  list(x = x, assign = assign)
}


# 'a', 'b', 'c', ... for error messages.
name_list <- function (x, max = 5) {
  x <- paste0("'", x, "'")
  if (length(x) > max) x <- c(x[seq_len(max)], sprintf('and %d more', length(x) - max))
  paste(x, collapse = ', ')
}



#------------------------------------------------------------------------------
# Orthonormal, centred basis of the Condition() columns z, using qr()'s rank
# decision. Returns an n x rank matrix, or NULL.
#------------------------------------------------------------------------------
condition_basis <- function (z, tol = 1e-7) {
  if (is.null(z) || ncol(z) == 0) return(NULL)
  qz   <- qr(z, tol = tol)
  rank <- qz$rank
  if (rank == 0) return(NULL)
  q <- qr.Q(qz)[, seq_len(rank), drop = FALSE]
  attr(q, 'z') <- z[, qz$pivot[seq_len(rank)], drop = FALSE]
  q
}



#------------------------------------------------------------------------------
# The columns of design x that span its model, with qr()'s rank decision and
# column order (as vegan uses).
#
# Without conditions (qz = NULL), `cols` is an orthonormal basis, in the order
# of x's kept columns. Then each column's quadratic form is that column's
# sequential sum of squares.
#
# With conditions, `cols` is x's kept columns themselves: C_permanova()
# permutes them, makes them orthogonal to qz, and orthonormalizes them.
#
# Returns list(cols, keep (indices into x's columns), rank).
#------------------------------------------------------------------------------
design_basis <- function (x, qz = NULL, tol = 1e-7) {

  n <- nrow(x)

  if (ncol(x) == 0)
    return(list(cols = matrix(0, n, 0), keep = integer(0), rank = 0L))

  if (is.null(qz)) {
    qx   <- qr(x, tol = tol)
    rank <- qx$rank
    keep <- qx$pivot[seq_len(rank)]
    cols <- qr.Q(qx)[, seq_len(rank), drop = FALSE]
  }
  else {
    zk   <- attr(qz, 'z')
    pz   <- ncol(zk)
    qx   <- qr(cbind(zk, x), tol = tol)
    rank <- qx$rank - pz
    keep <- qx$pivot[pz + seq_len(rank)] - pz
    cols <- x[, keep, drop = FALSE]
  }

  colnames(cols) <- colnames(x)[keep]
  list(cols = cols, keep = keep, rank = rank)
}



#------------------------------------------------------------------------------
# Checks `permutations`: a count, or a matrix with one permutation of
# 1 .. n per row. Returns list(n_perm, perms), where perms is NULL (random
# permutations) or an n x n_perm integer matrix of 0-based indices.
#------------------------------------------------------------------------------
perm_matrix <- function (permutations, n, unit = 'sample') {

  if (is.matrix(permutations)) {

    p <- permutations
    if (!is.numeric(p) || anyNA(p) || ncol(p) != n || any(p != round(p)) ||
        any(p < 1 | p > n))
      stop_input('A `permutations` matrix must have ', n, ' columns (one per ', unit, ') ',
           'of whole numbers, with one permutation of 1 to ', n, ' per row.')

    storage.mode(p) <- 'integer'
    ok <- apply(p, 1L, function (r) all(sort.int(r, method = 'radix') == seq_len(n)))
    if (!all(ok))
      stop_input('Row ', which(!ok)[[1]], ' of `permutations` is not a permutation of 1 to ', n, '.')

    return(list(n_perm = nrow(p), perms = t(p) - 1L))
  }

  if (!is.numeric(permutations) || length(permutations) != 1 || !is.finite(permutations) ||
      permutations < 0 || permutations %% 1 != 0)
    stop_input('`permutations` must be a whole number of at least 0, or a matrix ',
         'with one permutation per row.', arg = 'permutations')

  # Each permutation's statistics are kept, and memory for them is taken
  # before the first check for an interrupt.
  if (permutations > 1e8)
    stop_input('`permutations` must be at most 1e8 (100 million).', arg = 'permutations')

  list(n_perm = as.integer(permutations), perms = NULL)
}



#------------------------------------------------------------------------------
# A test that exchanges whole plots takes the plots as the replicates: what it
# tests must be the same in all the samples of a plot. Of a variable that
# changes within them, the permutations keep some or all of the effect, and
# its p-value means nothing.
#
# changed_within():  the first plot in which `x` has more than one value, as
#                    list(plot, values), or NULL. Missing values don't count.
# changing_terms():  of the terms of a model (labels, as terms() gives them),
#                    the variables of those made only of variables that
#                    change within plots (`changes(name)`). In an
#                    interaction with one that doesn't (treatment:time), the
#                    plots are still what is compared.
# check_whole_plots(): stops for such a variable of `vars` (a data frame, a
#                    column each) or, with `labels`, of the tested terms.
#                    `tip` says what to do about it.
#------------------------------------------------------------------------------
changed_within <- function (x, plots) {
  ok    <- !is.na(x) & !is.na(plots)
  x     <- x[ok]
  plots <- plots[ok]
  bad   <- which(x != x[match(plots, plots)])
  if (!length(bad)) return (NULL)
  at <- plots[[bad[[1]]]]
  list(plot = as.character(at), values = unique(as.character(x[plots == at])))
}

changing_terms <- function (labels, changes) {
  vars <- lapply(labels, function (l) all.vars(str2lang(l)))
  bad  <- vapply(vars, function (v) length(v) > 0L && all(vapply(v, changes, logical(1))), logical(1))
  unique(unlist(vars[bad]))
}

check_whole_plots <- function (vars, plots, arg, labels = NULL, tip = NULL) {

  # One plot, or one sample in each: other errors say what is wrong.
  if (length(unique(plots)) < 2L) return (invisible())

  bad <- lapply(vars, changed_within, plots = plots)
  bad <- bad[!vapply(bad, is.null, logical(1))]
  if (!is.null(labels)) bad <- bad[changing_terms(labels, function (v) v %in% names(bad))]
  if (!length(bad)) return (invisible())

  b    <- bad[[1]]
  vals <- paste0('"', utils::head(b$values, 3L), '"')
  stop_input(
    'With `plots`, whole plots are exchanged, so what is tested must be the same in all the ',
    'samples of a plot. ',
    if (is.null(names(bad))) paste0('`', arg, '`') else paste0('"', names(bad)[[1]], '"'),
    ' changes within plot "', b$plot, '" (',
    paste(vals, collapse = ', '), if (length(b$values) > 3L) ', ...', '). ',
    tip %||% 'To test it, permute the samples within each plot: give `strata` in place of `plots`.',
    if (!is.null(labels)) paste(
      ' If it is not what you test, only something to account for, put it in `Condition()`',
      '(with `dist_test()`, in `given`).' ),
    arg = arg )
}



#------------------------------------------------------------------------------
# Random permutations of whole plots (permute's Plots(type = "free") with
# Within(type = "none")): each plot's samples go, in their order, to the
# places of another plot's. As perm_matrix() returns them.
#
# plot_perms():  `plots`, each sample's plot (any values, none missing).
#                Plots change places with those of as many samples.
# block_perms(): `pos`, a list of matrices of sample indices, a row per plot
#                and a column per place in it: the rows of each matrix are
#                shuffled. `n` samples in all.
#------------------------------------------------------------------------------
plot_perms <- function (plots, n_perm, seed) {

  code <- as.integer(factor(plots, exclude = NULL))
  size <- tabulate(code)
  if (length(size) < 2L)
    stop_input('`plots` must have at least two plots to permute.', arg = 'plots')
  alone <- sum(tabulate(size)[size] == 1L)
  if (alone == length(size))
    stop_input(
      'No two of the ', length(size), ' `plots` have the same number of samples, so none ',
      'can change places.', arg = 'plots' )
  if (length(unique(size)) > 1L)
    warning(
      'The `plots` differ in their numbers of samples, and only those with the same number ',
      'change places', if (alone) paste0(' (', alone, ' of ', length(size), ' can\'t)'),
      ': the test has less power.', call. = FALSE )

  o   <- order(code)
  pos <- lapply(sort(unique(size)), function (m)
    matrix(o[size[code[o]] == m], ncol = m, byrow = TRUE))
  block_perms(pos, length(code), n_perm, seed)
}

block_perms <- function (pos, n, n_perm, seed) {

  if (n_perm == 0L) return (list(n_perm = 0L, perms = NULL))

  k     <- vapply(pos, nrow, 0L)
  class <- if (length(pos) > 1L) rep(seq_along(pos) - 1L, k)
  pp    <- .Call(C_perm_indices, sum(k), n_perm, class, seed)  # plots x n_perm, 1-based
  perms <- matrix(0L, n, n_perm)
  first <- cumsum(c(0L, k))
  for (i in seq_along(pos)) {
    to <- pp[first[[i]] + seq_len(k[[i]]), ] - first[[i]]
    for (j in seq_len(ncol(pos[[i]]))) perms[pos[[i]][, j], ] <- pos[[i]][to, j] - 1L
  }
  list(n_perm = as.integer(n_perm), perms = perms)
}



#------------------------------------------------------------------------------
# Sums of squares, trace(Q' G Q) column by column, for the identity (row 1)
# and each permutation (rows 2 .. n_perm + 1).
#
#   dm       Packed lower triangle (double), from dist_vector().
#   n        Samples.
#   cols     n x m design columns (see design_basis()), or NULL with `grp`.
#   sets     Each column's set: columns are orthonormalized within a set.
#   qz       Orthonormal basis of the conditions, or NULL.
#   grp      One factor instead of cols: integer group codes 0 .. g - 1.
#   pm       From perm_matrix().
#   strata   Integer codes 0 .. n_strata - 1, or NULL.
#
# Returns list(ss = (n_perm + 1) x m matrix (x 1 for grp: the model's sum
# of squares), total = trace(G)).
#------------------------------------------------------------------------------
perm_ss <- function (
    dm, n, cols = NULL, sets = NULL, qz = NULL, grp = NULL,
    pm, strata = NULL, seed = 0L, cpus = 1L ) {

  if (!is.null(cols)) {
    storage.mode(cols) <- 'double'
    if (is.null(sets)) sets <- rep(1L, ncol(cols))
    sets <- as.integer(sets)
  }
  if (!is.null(qz)) {
    qz <- unname(qz[, , drop = FALSE])
    attributes(qz) <- list(dim = dim(qz))
    storage.mode(qz) <- 'double'
  }
  if (!is.null(grp)) grp <- as.integer(grp)
  if (!is.null(strata)) strata <- as.integer(strata)

  res <- .Call(
    C_permanova, dm, as.integer(n), cols, sets, qz, grp, pm$perms, strata,
    as.integer(c(pm$n_perm, seed, cpus)) )

  list(ss = t(res$ss), total = res$total)
}



# TRUE for a formula written as a string, such as '~ a + b'.
is_formula_string <- function (x) {
  is.character(x) && length(x) == 1L && !is.na(x) && grepl('~', x, fixed = TRUE)
}



# The warning of the rule for missing metadata (?mieco_missing), class
# mieco_na_dropped: `miss` marks the samples left out, `labels` names them
# (or NULL: their positions), `where` says where the missing values are
# ("`data` column 'ph'"), and `columns` lists those columns or arguments.
na_drop_warning <- function (miss, labels, where, columns) {
  m       <- sum(miss)
  k       <- sum(!miss)
  dropped <- if (is.null(labels)) which(miss) else labels[miss]
  warn_na_dropped(
    paste0(
      m, ' sample', if (m > 1L) 's', ' with a missing value (NA) in ', where,
      if (m > 1L) ' were' else ' was', ' left out: ', name_list(dropped), '. ',
      k, ' sample', if (k != 1L) 's', ' remain', if (k == 1L) 's', '.' ),
    samples   = dropped,
    columns   = columns,
    n_dropped = m,
    n_used    = k )
}


# The value of `nm` in `env`, or NULL when it isn't there or can't be
# evaluated (an argument given no value and with no default: get() fails,
# where env[[nm]] would return the empty symbol).
na_env_value <- function (env, nm) {
  if (!exists(nm, envir = env, inherits = FALSE)) return (NULL)
  tryCatch(get(nm, envir = env, inherits = FALSE), error = function (e) NULL)
}
