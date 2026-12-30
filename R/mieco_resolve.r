# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# What is known of the data: mieco_data() makes the summary that mieco_check()
# and mieco_resolve() take as `data` from the objects themselves.
#------------------------------------------------------------------------------

# The fields of the summary's list form.
DATA_FIELDS <- c('columns', 'features', 'tips', 'ranks', 'n_samples', 'n_features', 'tree', 'values', 'keys')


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
  lev <- if (is.factor(v)) levels(v) else sort(unique(as.character(v[!is.na(v)])), method = 'radix')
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
#'   up to 1) or `"abundances"` (any other non-negative values); and, of a
#'   moxi object, `keys`: the columns that hold the `subject`, the `time` and the
#'   `batch` of each sample and the negative `controls`, as far as it says (see
#'   [mieco_key_defaults]). Fields that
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
  keys <- study_keys(data %||% counts)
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

  # (Of a list, as JSON has it.)
  if (!is.null(keys)) out$keys <- as.list(keys)

  out[intersect(DATA_FIELDS, names(out))]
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
#'        `tree`, `values` and `keys` (see "Data").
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
#'     of the method chosen); `code`, what is wrong, for a program (see
#'     "Codes"); and, where it is about any, `columns` (of the metadata),
#'     `levels` (of a column) and `features`: their names.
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
#' `"abundances"`. For a moxi object or file it also has `keys`, the columns
#' that the file's keys name: `list(subject = "patient", time = "day",
#' batch = "run", controls = "samp_category")`, or fewer. When key defaults are on
#' ([mieco_key_defaults]), an argument that isn't given and that one of these stands
#' for is then in the `args` that come back, with a note that says so. A moxi object as `data` says
#' its own. A need or a condition that the summary can't settle,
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
#' @section Codes:
#'
#' A problem's `code` doesn't change with the wording of its message, nor
#' with `labels`. More may be added.
#'
#' | Code | The problem | Fields |
#' | :--- | :---------- | :----- |
#' | `missing` | An argument is needed: always, with the others given, or one of a set | |
#' | `unknown_argument` | The function (or the method, or the plot of this kind of result) has no such argument | |
#' | `r_only` | Only an R caller can give it | |
#' | `null` | `NULL` isn't accepted | |
#' | `wrong_type` | The value is of another type | |
#' | `wrong_length`, `too_many` | Another number of values is wanted; more than the argument takes | |
#' | `out_of_range` | A number beyond the limits | |
#' | `not_a_choice` | None of the choices | |
#' | `unknown_column` | The metadata has no such column | `columns`: those it lacks |
#' | `column_type` | A column is not of the class wanted | `columns` |
#' | `unknown_level` | No level of the column | `levels`: those that aren't; `columns` |
#' | `unknown_feature`, `unknown_rank` | The data have no such feature, or rank | `features` |
#' | `formula` | A formula that can't be read, or holds what the function doesn't take | `columns` |
#' | `conflict` | A value, or an argument, that can't go with the others | |
#' | `design` | What the method chosen doesn't take of `groups`, `given` and `formula` | |
#' | `column_levels` | A column has too many levels, or too few | `columns` |
#' | `level_samples` | A level has too few samples | `columns`, `levels` |
#' | `missing_values` | A column has missing values | `columns` |
#' | `column_order` | A column's categories have no order | `columns` |
#' | `column_varies` | A column changes within the levels of another | `columns`: it, and the other |
#' | `split_column` | `split` is by a column that the call uses otherwise | `columns` |
#' | `split_levels`, `split_empty` | A split of too many levels; one that leaves no level with a result | `columns` |
#' | `data_values`, `data_tree`, `data_samples`, `data_features` | What the function or method needs of the table: its values, a tree, samples, features | |
#' | `bad_request`, `bad_data`, `bad_kind` | `args` or `supplies`, `data`, or `kind` can't be read, or the result has no such plot | |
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
mieco_resolve <- function (fn, args = list(), data = NULL, kind = NULL, supplies = NULL, labels = NULL)
  schema_request('.resolve', fn, args, data, kind, supplies, labels)
