# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



# Ordination methods that take a count table (`counts`) rather than
# distances. Methods that take distances are in ORDINATIONS (dist_ord.r).
COUNT_ORDS <- local({

  df <- read.table(
    header           = TRUE,
    sep              = ",",
    quote            = "",
    strip.white      = TRUE,
    stringsAsFactors = FALSE,
    na.strings       = "",
    text             = "
      name,                                id, design,   alt_ids
      Correspondence Analysis,             ca, none,   correspondenceanalysis
      Canonical Correspondence Analysis,   cca, model,  canonicalcorrespondenceanalysis constrainedcorrespondenceanalysis
      Detrended Correspondence Analysis,   dca, none,   decorana detrendedcorrespondenceanalysis
      Double Principal Coordinate Analysis, dpcoa, none, doubleprincipalcoordinateanalysis doubleprincipalcoordinatesanalysis
      Linear Discriminant Analysis,        lda, groups,  lineardiscriminantanalysis
      Orthogonal Partial Least Squares Discriminant Analysis, oplsda, groups, opls orthogonalplsda orthogonalpartialleastsquaresda orthogonalpartialleastsquaresdiscriminantanalysis
      Principal Component Analysis,        pca, none,  principalcomponents prcomp
      Partial Least Squares Discriminant Analysis, plsda, groups, partialleastsquaresda partialleastsquaresdiscriminantanalysis plsdiscriminantanalysis
      Redundancy Analysis,                 rda, model,  redundancyanalysis tbrda transformationbasedrda
      Robust Aitchison PCA,                rpca, none, robustpca deicode gemelli
      Phylogenetic Robust Aitchison PCA,   rpca_phylo, none, phylogeneticrpca phylorpca phylogeneticdeicode
      Sparse Partial Least Squares Discriminant Analysis, splsda, groups, sparseplsda sparsepartialleastsquaresda sparsepartialleastsquaresdiscriminantanalysis
  " )

  return (df)
})



#' Count Table Ordination
#'
#' Runs any of mieco's ordination methods that take a count table by name,
#' as [dist_ord()] does for the methods that take distances.
#'
#' @inheritParams documentation
#' @inheritParams split_ordination
#'
#' @param method   The name of an ordination method: `"ca"`, `"cca"`, `"dca"`, `"dpcoa"`,
#'        `"lda"`, `"oplsda"`, `"pca"`, `"plsda"`, `"rda"`, `"rpca"`, `"rpca_phylo"`, or
#'        `"splsda"`.
#'        Flexible matching is supported (see below). Programmatic access via
#'        `list_count_ords()`.
#'
#' @param groups   For a method with a model of the samples, the variables
#'        that constrain the ordination: one or more column names of
#'        `data`, as in `count_ord(counts, 'rda', c('ph', 'site'), meta)`, or one
#'        vector with a value per sample. Several names are an additive
#'        model. A supervised method takes one grouping. Not used by the
#'        others: see **The design** below. Default: `NULL`.
#'
#' @param data   The sample metadata that `groups` and `given` name
#'        columns of: a data frame with a row per sample, matched to the
#'        samples of `counts` by row name. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param given   Column names of `data` whose effect is removed before the
#'        ordination is constrained by `groups` (a partial analysis; in a
#'        formula, `Condition()`). For the methods whose design is
#'        `"model"`. Default: `NULL`.
#'
#' @param formula   Instead of `groups` and `given`, for a model with interactions or
#'        transformed variables: a one-sided formula over the columns of
#'        `data`, such as `~ ph * site + Condition(batch)`. See
#'        [mieco_formula] for what a formula may hold. Give it by name.
#'        Default: `NULL`.
#'
#' @param ...   Further arguments for the method's function, such as `n_axes`,
#'        `margin`, `cpus`, [pca()]'s `norm`, `pseudocount`, and `scale`,
#'        [splsda()]'s `n_features`, [rpca_phylo()]'s `tree`, or [dpcoa()]'s
#'        `tree` or `taxa_dm`. Each method keeps its own defaults; see [ca()],
#'        [cca()], [dca()], [dpcoa()], [lda()], [oplsda()], [pca()], [plsda()], [rda()],
#'        [rpca()], [rpca_phylo()], and [splsda()]. `seed` is ignored by the
#'        methods that have no random parts (all but [cca()], whose adjusted
#'        \eqn{R^2} is found by permutation), so the same further arguments
#'        can be given to every method.
#'
#' @return The method's result, as described in "Ordination result" below.
#'   `count_ord(counts, 'pca', ...)` is the same as `pca(counts, ...)`.
#'
#' @details
#'
#' **List of Ordination Methods**
#'
#' | Option / Function Name | Method Name                                |
#' | :--------------------- | :----------------------------------------- |
#' | `ca`                   | Correspondence Analysis (CA)               |
#' | `cca`                  | Canonical Correspondence Analysis (CCA), constrained |
#' | `dca`                  | Detrended Correspondence Analysis (DCA); prefer [nmds()] |
#' | `dpcoa`                | Double Principal Coordinate Analysis (DPCoA) (needs `tree` or `taxa_dm`) |
#' | `lda`                  | Linear Discriminant Analysis (LDA), supervised |
#' | `oplsda`               | Orthogonal PLS Discriminant Analysis (OPLS-DA), supervised |
#' | `pca`                  | Principal Component Analysis (PCA)         |
#' | `plsda`                | Partial Least Squares Discriminant Analysis (PLS-DA), supervised |
#' | `rda`                  | Redundancy Analysis (RDA), constrained     |
#' | `rpca`                 | Robust Aitchison PCA                       |
#' | `rpca_phylo`           | Phylogenetic Robust Aitchison PCA (needs `tree`) |
#' | `splsda`               | Sparse PLS Discriminant Analysis (sPLS-DA), supervised |
#'
#' `rda` is constrained by sample metadata, given as further arguments:
#' `count_ord(counts, 'rda', 'treatment', meta)` is
#' `rda(counts, 'treatment', meta)`. Without them, it is a PCA. `cca` is
#' constrained the same way; without constraints, it is a correspondence
#' analysis. `lda`, `plsda`, `oplsda` and `splsda` need the groups to separate, given
#' the same way: `count_ord(counts, 'plsda', 'treatment', meta)` is
#' `plsda(counts, 'treatment', meta)`. `oplsda` takes `n_orthogonal` rather
#' than `n_axes`. `rpca_phylo` needs a phylogenetic tree:
#' `count_ord(counts, 'rpca_phylo', tree = tree)`, and so does `dpcoa`
#' (or the dissimilarities among the taxa, `taxa_dm`):
#' `count_ord(counts, 'dpcoa', tree = tree)`.
#'
#' Methods that ordinate distances, such as [pcoa()] and [nmds()], are run
#' by [dist_ord()].
#'
#'
#' **The design**
#'
#' Each method's `design`, in `list_count_ords()`, says what it needs to know
#' about the samples, so that code can run any method without knowing it.
#'
#' * `"none"` : No `groups` or `given` (`pca`, `ca`, `dca`, `rpca`, `rpca_phylo`, `dpcoa`).
#' * `"groups"` : One grouping, as `groups` (`lda`, `plsda`, `oplsda`, `splsda`).
#' * `"model"` : One or more variables as `groups`, and optionally
#'   `given` (`rda`, `cca`).
#'   `count_ord(counts, 'rda', c('ph', 'site'), meta, given = 'batch')` is the
#'   model `~ ph + site + Condition(batch)`.
#'
#' Giving a method an argument its design doesn't take is an error.
#' The `tree` column of `list_count_ords()` says which methods take a
#' phylogenetic tree: `rpca_phylo`, which needs it, and `dpcoa`, which needs
#' it or `taxa_dm`.
#'
#'
#' **Flexible name matching**
#'
#' Case insensitive and partial matching, ignoring anything but letters. E.g.
#' `method = 'PCA'` or `'principal comp'` selects `pca`. Common other names
#' also work: `'prcomp'` for `pca`; `'redundancy analysis'`, `'tbRDA'`, or
#' `'transformation-based RDA'` for `rda`; `'canonical correspondence
#' analysis'` or `'constrained correspondence analysis'` for `cca`;
#' `'correspondence analysis'` for `ca`; and `'robust PCA'`, `'DEICODE'`,
#' or `'gemelli'` for `rpca`; `'phylogenetic RPCA'`, `'phylo-RPCA'`, or
#' `'phylogenetic DEICODE'` for `rpca_phylo`; `'DPCoA'` or `'double principal
#' coordinate analysis'` for `dpcoa`; and `'PLS-DA'`, `'PLS'`, or `'partial least
#' squares discriminant analysis'` for `plsda`; and `'LDA'` or `'linear
#' discriminant analysis'` for `lda`; and `'OPLS-DA'`, `'OPLS'`, or
#' `'orthogonal PLS-DA'` for `oplsda`; and `'sPLS-DA'`, `'sparse PLS-DA'`,
#' or `'sparse partial least squares discriminant analysis'` for `splsda`.
#' `'CA'` selects `ca`,
#' `'CCA'` selects `cca`, and `'DCA'` or `'decorana'` selects `dca`.
#'
#' Finished code should always use the full primary option name to avoid
#' ambiguity with future additions to the list of methods.
#'
#'
#' **Same names in other packages**
#'
#' `vegan::pca()`, `vegan::rda()`, `vegan::cca()` and `vegan::ca()` (and
#' `ca::ca()`) share their names with mieco's [pca()], [rda()], [cca()]
#' and [ca()], as `ade4::dpcoa()` does with [dpcoa()], `mixOmics::plsda()` and `caret::plsda()` do with
#' [plsda()], `mixOmics::splsda()` with [splsda()] and `MASS::lda()` with [lda()], and whichever package was attached last masks the other's. Write `mieco::pca()` and so on, or use
#' `count_ord()`, which
#' always runs mieco's, to be sure.
#'
#' @inheritSection ordination_section Ordination result
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [ca()], [cca()], [dca()], [dpcoa()], [lda()], [oplsda()], [pca()], [plsda()], [rda()], [rpca()], [rpca_phylo()], [splsda()], [list_count_ords()]; [dist_ord()] for
#'   the methods that take distances.
#'
#' @export
#' @examples
#'     ord <- count_ord(ex_counts, 'pca', norm = 'clr', pseudocount = 1)
#'     ord
#'     str(ord)
#'
#'     # The same arguments for every method (but lda, plsda, oplsda and
#'     # splsda, which need groups, and rpca_phylo and dpcoa, which need a tree).
#'     no  <- c('dpcoa', 'lda', 'oplsda', 'plsda', 'rpca_phylo', 'splsda')
#'     ids <- setdiff(list_count_ords('id'), no)
#'     lapply(ids, function (m) attr(count_ord(ex_counts, m, n_axes = 2), 'prop'))
#'
#'     ord <- count_ord(ex_counts, 'rpca_phylo', tree = ex_tree, n_axes = 2)
#'     ord <- count_ord(ex_counts, 'dpcoa', tree = ex_tree, n_axes = 2)
#'
#'     count_ord(ex_counts, 'plsda', c('a', 'a', 'b', 'b'), n_axes = 1)
#'
count_ord <- function (
    counts, method, groups = NULL, data = NULL, given = NULL, ..., formula = NULL,
    split = NULL ) {
  mieco_begin('count_ord')

  method <- match_count_ord(method)

  args <- list(...)
  if (!'seed' %in% method$params) args$seed <- NULL

  model <- wrapper_design(method$id, method$design, groups, given, data, formula)
  if (!is.null(split)) {
    args['split'] <- list(split)
    if (is.null(model$data)) model$data <- data
  }

  # quote(counts), so that a large `counts` isn't copied into the call.
  do.call(method$func, c(list(quote(counts)), model, args))
}



#' Find and Browse Count Table Ordination Methods
#'
#' Programmatic access to the list of ordination methods that [count_ord()]
#' runs, and their associated functions.
#'
#' @param method   The name of an ordination method to search for. Supports
#'        partial matching. All non-alpha characters are ignored.
#'
#' @param val   Sets the return value for this function call. See "Value"
#'        section below. Default: `"data.frame"`
#'
#' @param nm   What value to use for the names of the returned object.
#'        Default is `"id"` when `val` is `"list"` or `"func"`, otherwise the
#'        default is `NA` (no name).
#'
#' @return
#'
#' **`match_count_ord()`**
#'
#' A `list` with the following elements.
#'
#' * `name` : Method name, e.g. `"Principal Component Analysis"`
#' * `id` : Method ID - also the name of the function, e.g. `"pca"`
#' * `design` : What it takes of `groups` and `given`: `"none"`, `"groups"`
#'   or `"model"`; see [count_ord()]
#' * `func` : The function for this method, e.g. `mieco::pca`
#' * `params` : Formal args for `func`, e.g. `c("counts", "margin", ...)`
#' * `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
#' * `added` : The version of mieco that added it
#'
#'
#' **`list_count_ords()`**
#'
#' The returned object's type and values are controlled with the `val` and
#' `nm` arguments.
#'
#' * `val = "data.frame"` : The data.frame from which the below options are sourced.
#' * `val = "list"` : A list of objects as returned by `match_count_ord()` (above).
#' * `val = "func"` : A list of functions.
#' * `val = "id"` : A character vector of method IDs.
#' * `val = "name"` : A character vector of method names.
#' * `val = "design"` : A character vector of each method's design.
#'
#' If `nm` is set, then the names of the vector or list will be the method ID
#' (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names will
#' be applied to the `rownames()` property of the `data.frame`.
#'
#'
#' @rdname count_ords
#' @export
#'
#' @examples
#'
#'     # A data.frame of all available methods.
#'     list_count_ords()
#'
#'     # Find the method for 'prcomp'.
#'     m <- match_count_ord('prcomp')
#'     m$id
#'
list_count_ords <- function (
    val = c('data.frame', 'list', 'func', 'id', 'name', 'design'),
    nm  = c(NA, 'id', 'name') ) {

  val <- match.arg(val)

  if (missing(nm)) { nm <- ifelse(val %in% c('list', 'func'), 'id', NA) }
  else             { nm <- match.arg(nm)                                }

  df <- COUNT_ORDS

  if (val == 'data.frame') {
    df <- registry_table(df, wrapper = 'count_ord')
    if (!is.na(nm)) rownames(df) <- df[[nm]]
    return (df)
  }

  if (val == 'list') {
    result <- lapply(df$id, function (id) count_ord_info(df[df$id == id,]))
    if (!is.na(nm)) names(result) <- df[[nm]]
    return (result)
  }

  if (val == 'func') {
    result <- mget(df$id, ENV)
    if (!is.na(nm)) names(result) <- df[[nm]]
    return (result)
  }

  result <- df[[val]]
  if (!is.na(nm)) names(result) <- df[[nm]]
  return (result)
}


#' @rdname count_ords
#' @export
#'
match_count_ord <- function (method) {

  if (!is.character(method)) stop_input('`method` must be a character vector', arg = 'method')
  if (length(method) != 1)   stop_input('`method` must be length 1', arg = 'method')
  if (is.na(method))         stop_input('`method` must not be NA', arg = 'method')

  df <- COUNT_ORDS

  # Exact match
  if (method %in% df$id)
    return (count_ord_info(df[df$id == method,]))

  # Use partial matching
  needle <- gsub('[^a-z]', '', tolower(method))
  if (nchar(needle) == 0) stop_input('`method` must contain alphabetic characters', arg = 'method')

  # Methods of the other wrappers.
  if (needle %in% names(exact_names('ORDINATIONS'))) {
    id <- exact_names('ORDINATIONS')[[needle]]
    stop_input(
      '`method = "', method, '"`: ', id, '() takes distances, not a count table. ',
      'Use dist_ord(dm, "', id, '"), or call ', id, '() directly.', arg = 'method' )
  }
  if (needle %in% names(exact_names('DIST_TESTS')))
    stop_input('`method = "', method, '"` is a test, not an ordination: use dist_test().', arg = 'method')
  if (needle %in% names(exact_names('DA_TESTS')))
    stop_input('`method = "', method, '"` is a differential abundance test, not an ordination: use da_test().', arg = 'method')

  match <- match_name(needle, 'COUNT_ORDS', df$id)

  if (length(match) > 1) stop_input(
    '`method = "', method, '"` matches multiple options: ',
    paste(collapse = ', ', sort(match)), arg = 'method' )

  if (length(match) == 0) stop_input(
    '`method = "', method, '"` does not match any option: ',
    paste(collapse = ', ', sort(df$id)), arg = 'method' )

  count_ord_info(df[df$id == match,])
}


# One row of COUNT_ORDS as a list, with the method's function and its args.
count_ord_info <- function (row) {
  info         <- as.list(row)
  info$alt_ids <- NULL
  info$func    <- get(info$id, ENV)
  info$params  <- names(formals(info$func))
  registry_info(info)
}
