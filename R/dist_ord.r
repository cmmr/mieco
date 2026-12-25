# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



# Ordination methods that take distances (a dist object or a symmetric
# matrix of beta diversity distances). Methods that take a count table are
# in COUNT_ORDS (count_ord.r).
ORDINATIONS <- local({

  df <- read.table(
    header           = TRUE,
    sep              = ",",
    quote            = "",
    strip.white      = TRUE,
    stringsAsFactors = FALSE,
    na.strings       = "",
    text             = "
      name,                                id, design,   alt_ids
      Discriminant Canonical Analysis of Principal Coordinates, capda, groups, capdiscriminant discriminantcap
      Constrained Analysis of Principal Coordinates, capscale, model, cap constrainedanalysisofprincipalcoordinates
      Distance-based Redundancy Analysis,  dbrda, model, distancebasedrda
      Diffusion Map,                       diffusion_map, none, diffusionmap diffmap dmap
      Isometric Feature Mapping,           isomap, none, isometricmapping
      LargeVis,                            largevis, none, lvish
      Metric Multidimensional Scaling,     mds, none,  metricmds
      Non-metric Multidimensional Scaling, nmds, none, nonmetricmds metamds monomds isomds
      Pairwise Controlled Manifold Approximation, pacmap, none, pairwisecontrolledmanifoldapproximation
      Principal Coordinates Analysis,      pcoa, none, pco cmdscale classicalmds
      Potential of Heat-diffusion for Affinity-based Trajectory Embedding, phate, none, potentialofheatdiffusionforaffinitybasedtrajectoryembedding
      t-distributed Stochastic Neighbor Embedding, tsne, none, rtsne bhtsne barneshuttsne
      Uniform Manifold Approximation and Projection, umap, none, uwot
  " )

  return (df)
})



#' Distance-based Ordination
#'
#' Runs any of mieco's distance-based ordination methods by name, as
#' [beta_div()] does for beta diversity metrics and [dist_test()] does for
#' statistical tests. Compute the distances once with [beta_div()] (or a
#' metric's own function, such as [bray()]), then pass them to `dist_ord()`
#' and `dist_test()`.
#'
#' @inheritParams split_ordination
#'
#' @param dm   The distances to ordinate: a `dist` object such as from
#'        [beta_div()], or a symmetric matrix of distances. Every method
#'        listed by `list_dist_ords()` takes distances.
#'
#' @param method   The name of an ordination method: `"capda"`, `"capscale"`,
#'        `"dbrda"`, `"diffusion_map"`, `"isomap"`, `"largevis"`, `"mds"`, `"nmds"`,
#'        `"pacmap"`, `"pcoa"`, `"phate"`, `"tsne"`, or `"umap"`. Flexible
#'        matching is supported (see below).
#'        Programmatic access via `list_dist_ords()`.
#'
#' @param groups   For a method with a model of the samples, the variables
#'        that constrain the ordination: one or more column names of
#'        `data`, as in `dist_ord(dm, 'dbrda', c('ph', 'site'), meta)`, or one
#'        vector with a value per sample. Several names are an additive
#'        model. A supervised method takes one grouping. Not used by the
#'        others: see **The design** below. Default: `NULL`.
#'
#' @param data   The sample metadata that `groups` and `given` name
#'        columns of: a data frame with a row per sample, matched to the
#'        samples of `dm` by row name. Default: `NULL`.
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
#'        `seed`, `cpus`, or `pcoa`'s `correction`. Each method keeps its own
#'        defaults; see [capda()], [capscale()], [dbrda()], [diffusion_map()],
#'        [isomap()], [largevis()], [mds()], [nmds()], [pacmap()], [pcoa()], [phate()], [tsne()], and
#'        [umap()]. `seed` is ignored by the methods that have no random parts
#'        (`capscale`, `dbrda`, `diffusion_map`, `isomap` and `pcoa`), so the
#'        same further arguments can be given to every method.
#'
#' @return The method's result, as described in "Ordination result" below.
#'   `dist_ord(dm, 'pcoa', ...)` is the same as `pcoa(dm, ...)`.
#'
#' @details
#'
#' **List of Ordination Methods**
#'
#' | Option / Function Name | Method Name                                           |
#' | :--------------------- | :---------------------------------------------------- |
#' | `capda`                | Discriminant Canonical Analysis of Principal Coordinates (CAP), supervised |
#' | `capscale`             | Constrained Analysis of Principal Coordinates         |
#' | `dbrda`                | Distance-based Redundancy Analysis (db-RDA)           |
#' | `diffusion_map`        | Diffusion Map                                         |
#' | `isomap`               | Isometric Feature Mapping (Isomap)                    |
#' | `largevis`             | LargeVis (superseded by UMAP)                         |
#' | `mds`                  | Metric Multidimensional Scaling (MDS)                 |
#' | `nmds`                 | Non-metric Multidimensional Scaling (NMDS)            |
#' | `pacmap`               | Pairwise Controlled Manifold Approximation (PaCMAP)   |
#' | `pcoa`                 | Principal Coordinates Analysis (PCoA)                 |
#' | `phate`                | Potential of Heat-diffusion for Affinity-based Trajectory Embedding (PHATE) |
#' | `tsne`                 | t-distributed Stochastic Neighbor Embedding (t-SNE)   |
#' | `umap`                 | Uniform Manifold Approximation and Projection (UMAP)  |
#'
#' [pca()], [rda()], [cca()], [ca()] and [rpca()] ordinate a count table rather than
#' distances, so they are run by [count_ord()], or called directly. PCA is PCoA of Euclidean
#' distances: `dist_ord(euclidean(counts), 'pcoa')` gives the same scores as
#' `pca(counts)`, up to each axis's sign, but `pca()` also returns the
#' features' loadings and never forms the distance matrix. [permanova()] and
#' mieco's other tests are run by [dist_test()].
#'
#' Default numbers of axes differ: `n_axes = 3` for the methods whose axes
#' have eigenvalues (`capscale`, `dbrda`, `diffusion_map`, `isomap`, `pcoa`, and [pca()] and
#' [rpca()]; `capda` returns up to 3, and at most one fewer than the number
#' of groups), and `n_axes = 2` for those that fit a layout in a fixed number
#' of dimensions (`largevis`, `mds`, `nmds`, `pacmap`, `phate`, `tsne`, and `umap`).
#'
#'
#' **The design**
#'
#' Each method's `design`, in `list_dist_ords()`, says what it needs to know
#' about the samples, so that code can run any method without knowing it.
#'
#' * `"none"` : No `groups` or `given` (`pcoa`, `nmds`, `umap`, and the other unconstrained methods).
#' * `"groups"` : One grouping, as `groups` (`capda`).
#' * `"model"` : One or more variables as `groups`, and optionally
#'   `given` (`dbrda`, `capscale`).
#'   `dist_ord(dm, 'dbrda', c('ph', 'site'), meta, given = 'batch')` is the
#'   model `~ ph + site + Condition(batch)`.
#'
#' Giving a method an argument its design doesn't take is an error.
#'
#'
#' **Flexible name matching**
#'
#' Case insensitive and partial matching, ignoring anything but letters. E.g.
#' `method = 'PCoA'` or `'principal coord'` selects `pcoa`. Common other names
#' also work: `'PCO'`, `'cmdscale'`, or `'classical MDS'` for `pcoa`;
#' `'MDS'` or `'metric MDS'` for `mds`; `'non-metric MDS'`, `'metaMDS'`,
#' `'monoMDS'`, or `'isoMDS'` for `nmds`; `'isometric mapping'` for `isomap`;
#' `'Rtsne'`, `'bhtsne'`, or `'Barnes-Hut t-SNE'` for `tsne`; `'uwot'`
#' for `umap`; `'lvish'` (uwot's name) for `largevis`; `'PaCMAP'` for `pacmap`; and `'diffusion map'`, `'diffmap'` (scanpy's name) or
#' `'dmap'` for `diffusion_map`. `'dbRDA'` or `'distance-based RDA'` select `dbrda`, and `'CAP'`
#' selects `capscale` (but `'CA'` names [ca()], which takes a count table).
#' `'CAPdiscrim'` (BiodiversityR's name) or `'discriminant CAP'` select
#' `capda`, Anderson & Willis's discriminant CAP.
#'
#' Finished code should always use the full primary option name to avoid
#' ambiguity with future additions to the list of methods.
#'
#'
#' **Same names in other packages**
#'
#' `ape::pcoa()`, `vegan::pca()`, `vegan::dbrda()`, `vegan::capscale()`,
#' `vegan::isomap()` (whose `k` is the number of neighbours, not axes),
#' `uwot::umap()` and `phateR::phate()` share names with mieco's functions, and whichever package was attached last
#' masks the other's. Write `mieco::pcoa()` and so on, or use
#' `dist_ord()`, which always runs mieco's, to be sure.
#'
#' @inheritSection ordination_section Ordination result
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [capda()], [capscale()], [dbrda()], [diffusion_map()], [isomap()], [largevis()], [mds()], [nmds()],
#'   [pacmap()], [pcoa()], [phate()], [tsne()], [umap()], [list_dist_ords()]; [count_ord()] for [pca()],
#'   [rda()], [cca()], [ca()] and [rpca()], which take a count table; [dist_test()] for
#'   mieco's tests.
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- dist_ord(dm, 'pcoa')
#'     plot(ord, 'Species', iris)
#'     ord
#'     str(ord)
#'
#'     # Constrained by one variable, with another's effect removed first.
#'     meta <- transform(iris, size = Sepal.Length > 5.8)
#'     ord  <- dist_ord(dm, 'dbrda', 'Species', meta, given = 'size')
#'     attr(ord, 'prop')
#'
dist_ord <- function (
    dm, method, groups = NULL, data = NULL, given = NULL, ..., formula = NULL,
    split = NULL ) {
  mieco_begin('dist_ord')

  method <- match_dist_ord(method)

  args <- list(...)
  if (!'seed' %in% method$params) args$seed <- NULL

  model <- wrapper_design(method$id, method$design, groups, given, data, formula)
  if (!is.null(split)) {
    args['split'] <- list(split)
    if (is.null(model$data)) model$data <- data
  }

  # quote(dm), so that a large `dm` isn't copied into the call.
  do.call(method$func, c(list(quote(dm)), model, args))
}



#' Find and Browse Distance-based Ordination Methods
#'
#' Programmatic access to the list of ordination methods that [dist_ord()]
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
#' **`match_dist_ord()`**
#'
#' A `list` with the following elements.
#'
#' * `name` : Method name, e.g. `"Principal Coordinates Analysis"`
#' * `id` : Method ID - also the name of the function, e.g. `"pcoa"`
#' * `design` : What it takes of `groups` and `given`: `"none"`, `"groups"`
#'   or `"model"`; see [dist_ord()]
#' * `func` : The function for this method, e.g. `mieco::pcoa`
#' * `params` : Formal args for `func`, e.g. `c("dm", "n_axes", "cpus")`
#' * `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
#' * `added` : The version of mieco that added it
#'
#'
#' **`list_dist_ords()`**
#'
#' The returned object's type and values are controlled with the `val` and
#' `nm` arguments.
#'
#' * `val = "data.frame"` : The data.frame from which the below options are sourced.
#' * `val = "list"` : A list of objects as returned by `match_dist_ord()` (above).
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
#' @rdname dist_ords
#' @export
#'
#' @examples
#'
#'     # A data.frame of all available methods.
#'     list_dist_ords()
#'
#'     # Find the method for 'MDS'.
#'     m <- match_dist_ord('MDS')
#'     m$id
#'
list_dist_ords <- function (
    val = c('data.frame', 'list', 'func', 'id', 'name', 'design'),
    nm  = c(NA, 'id', 'name') ) {

  val <- match.arg(val)

  if (missing(nm)) { nm <- ifelse(val %in% c('list', 'func'), 'id', NA) }
  else             { nm <- match.arg(nm)                                }

  df <- ORDINATIONS

  if (val == 'data.frame') {
    df <- registry_table(df, wrapper = 'dist_ord')
    if (!is.na(nm)) rownames(df) <- df[[nm]]
    return (df)
  }

  if (val == 'list') {
    result <- lapply(df$id, function (id) ord_info(df[df$id == id,]))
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


#' @rdname dist_ords
#' @export
#'
match_dist_ord <- function (method) {

  if (!is.character(method)) stop_input('`method` must be a character vector', arg = 'method')
  if (length(method) != 1)   stop_input('`method` must be length 1', arg = 'method')
  if (is.na(method))         stop_input('`method` must not be NA', arg = 'method')

  df <- ORDINATIONS

  # Exact match
  if (method %in% df$id)
    return (ord_info(df[df$id == method,]))

  # Use partial matching
  needle <- gsub('[^a-z]', '', tolower(method))
  if (nchar(needle) == 0) stop_input('`method` must contain alphabetic characters', arg = 'method')

  # Methods of the other wrappers.
  if (needle %in% names(exact_names('COUNT_ORDS'))) {
    id <- exact_names('COUNT_ORDS')[[needle]]
    stop_input(
      '`method = "', method, '"`: ', id, '() takes a count table, not distances. ',
      'Use count_ord(counts, "', id, '"), or call ', id, '() directly.', arg = 'method' )
  }
  if (needle %in% names(exact_names('DIST_TESTS')))
    stop_input('`method = "', method, '"` is a test, not an ordination: use dist_test().', arg = 'method')
  if (needle %in% names(exact_names('DA_TESTS')))
    stop_input('`method = "', method, '"` is a differential abundance test, not an ordination: use da_test().', arg = 'method')

  match <- match_name(needle, 'ORDINATIONS', df$id)

  if (length(match) > 1) stop_input(
    '`method = "', method, '"` matches multiple options: ',
    paste(collapse = ', ', sort(match)), arg = 'method' )

  if (length(match) == 0) stop_input(
    '`method = "', method, '"` does not match any option: ',
    paste(collapse = ', ', sort(df$id)), arg = 'method' )

  ord_info(df[df$id == match,])
}


# One row of ORDINATIONS as a list, with the method's function and its args.
ord_info <- function (row) {
  info         <- as.list(row)
  info$alt_ids <- NULL
  info$func    <- get(info$id, ENV)
  info$params  <- names(formals(info$func))
  registry_info(info)
}
