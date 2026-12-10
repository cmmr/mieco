# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' The Count Table, Metadata, Tree and Taxonomy of a Dataset Object
#'
#' Takes apart a phyloseq, rbiom or (Tree)SummarizedExperiment object (or a
#' plain count table) into what mieco's functions take: the count table
#' with the samples in rows, the sample metadata, the tree and the
#' taxonomy.
#'
#' @param x  A `phyloseq`, `rbiom` (as `rbiom::read_biom()` reads a BIOM
#'        file), `SummarizedExperiment` or `TreeSummarizedExperiment`
#'        object; or a count table (a matrix, or a sparse matrix), with its
#'        samples in rows.
#'
#' @return A list:
#'
#' * `counts`: the count table, samples in rows, features in columns, of
#'   the class it is stored as (a `matrix`, or a `dgCMatrix` for rbiom).
#' * `data`: the sample metadata, a data frame with the samples as row
#'   names, or `NULL`. (rbiom's `.sample` column becomes the row names.)
#' * `tree`: the features' tree (a `phylo`), or `NULL`.
#' * `taxonomy`: the features' taxonomy, a data frame with the features as
#'   row names and a column per rank (rbiom's `.otu` column becomes the row
#'   names), or `NULL`. See [feature_rank()].
#'
#' mieco's functions match `data` to the samples of a table by row name:
#' after samples are left out of the table ([keep_samples()], [rarefy()]),
#' the same `data` still serves.
#'
#' @seealso [keep_samples()], [feature_rank()], [count_rollup()]
#'
#' @export
#' @examples
#'     # A plain table: just its parts.
#'     str(object_parts(ex_counts))
#'
#'     # An object made as rbiom::read_biom() makes one.
#'     biom <- structure(list(
#'       counts   = t(ex_counts),
#'       metadata = data.frame(.sample = rownames(ex_counts), site = c('oral', 'oral', 'skin', 'gut')),
#'       taxonomy = data.frame(.otu = colnames(ex_counts), Phylum = c('F', 'B', 'A', 'P', 'A', 'F')),
#'       tree     = NULL ), class = 'rbiom')
#'     parts <- object_parts(biom)
#'     parts$data
#'
object_parts <- function (x) {

  data <- NULL
  tax  <- NULL
  tree <- NULL

  if (inherits(x, 'rbiom')) {
    if (!is.null(x$metadata)) data <- as.data.frame(x$metadata, stringsAsFactors = FALSE)
    if (is.data.frame(data) && '.sample' %in% names(data)) {
      rownames(data) <- as.character(data[['.sample']])
      data[['.sample']] <- NULL
    }
  }
  else if (inherits(x, 'phyloseq')) {
    sd <- x@sam_data
    if (!is.null(sd) && length(sd@.Data))
      data <- structure(stats::setNames(sd@.Data, sd@names), row.names = sd@row.names, class = 'data.frame')
  }
  else if (inherits(x, 'SummarizedExperiment')) {
    cd <- x@colData
    if (!is.null(cd) && length(cd@listData)) {
      data <- as.data.frame(cd@listData, stringsAsFactors = FALSE, optional = TRUE)
      if (!is.null(cd@rownames)) rownames(data) <- cd@rownames
    }
  }

  if (inherits(x, c('rbiom', 'phyloseq', 'SummarizedExperiment'))) {
    tax <- tryCatch(taxonomy_embedded(x), mieco_input_error = function (e) NULL)
    if (!is.null(tax)) {
      tab <- taxonomy_table(tax)
      tax <- as.data.frame(tab, stringsAsFactors = FALSE)
    }
  }

  # The table, samples in rows, and the tree.
  env <- new.env()
  env$counts <- x
  env$tree   <- NULL
  env$margin <- 1L
  validate_counts(env)
  counts <- env$counts
  if (env$margin == 2L) counts <- table_t(counts)
  tree <- env$tree
  if (!is.null(tree) && !inherits(tree, 'phylo')) tree <- NULL

  list(counts = counts, data = data, tree = tree, taxonomy = tax)
}


# A table transposed, of the same class: base, Matrix or slam.
table_t <- function (counts) {
  switch(
    get_matrix_package(counts),
    base   = t(counts),
    slam   = {
      if (!requireNamespace('slam', quietly = TRUE)) stop_mieco('slam is needed to transpose this table.')
      t(counts)
    },
    Matrix = {
      if (!requireNamespace('Matrix', quietly = TRUE)) stop_mieco('Matrix is needed to transpose this table.')
      Matrix::t(counts)
    } )
}



#' Keep Some of the Samples of a Count Table
#'
#' Keeps the samples of a count table that meet conditions on their
#' metadata (or that are named), leaves out others (such as negative
#' controls), and drops the features that none of the samples kept has.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (a matrix or a sparse matrix), or an object
#'        holding one (`phyloseq`, `rbiom`, `SummarizedExperiment`), whose
#'        metadata is then `data` unless `data` is given.
#'
#' @param data  A data frame of sample metadata, matched to the samples by
#'        row name (or, without row names, in order), for conditions on its
#'        columns. Default: `NULL`.
#'
#' @param keep  The samples to keep: `NULL` (the default) for all; a
#'        logical vector with one value per sample (`NA` is not kept);
#'        sample names or positions; or conditions on the columns of
#'        `data`, a list named by column, each the values to keep
#'        (`list(site = c("gut", "oral"))`, compared as text) or, for a
#'        numeric column, `list(min = , max = )` (either may be left out).
#'        A sample must meet every condition; a missing value meets none.
#'
#' @param drop  The samples to leave out, in any form `keep` takes (a
#'        missing value is not left out by a condition): such as
#'        `list(control = "yes")`. Default: `NULL`, none.
#'
#' @param drop_features  Leave out the features with no counts in the
#'        samples kept. Default: `TRUE`.
#'
#' @return The count table with the samples kept, in their order, of the
#'   class and orientation of `counts` (an object gives its table, samples
#'   as columns for rbiom and SummarizedExperiment); a base matrix has the
#'   class `c("mieco", "matrix", "array")`, and the result records the step
#'   (see [mieco_norm]). mieco's functions match `data` to the samples by
#'   row name, so `data` needn't be subset to match.
#'
#' @seealso [object_parts()], [rarefy()], [count_rollup()]
#'
#' @export
#' @examples
#'     meta <- data.frame(
#'       row.names = rownames(ex_counts),
#'       site      = c('oral', 'oral', 'skin', 'gut'),
#'       control   = c('no', 'no', 'no', 'yes'),
#'       reads     = rowSums(ex_counts) )
#'
#'     keep_samples(ex_counts, meta, keep = list(site = c('oral', 'gut')))
#'     keep_samples(ex_counts, meta, drop = list(control = 'yes'))
#'     keep_samples(ex_counts, meta, keep = list(reads = list(min = 1000)))
#'     keep_samples(ex_counts, keep = c('Saliva', 'Stool'))
#'
keep_samples <- function (
    counts, data = NULL, keep = NULL, drop = NULL, drop_features = TRUE, margin = 1L ) {
  mieco_begin('keep_samples')

  if (is.null(data) && inherits(counts, c('rbiom', 'phyloseq', 'SummarizedExperiment')))
    data <- object_parts(counts)$data
  validate_counts()
  validate_margin()
  if (!isTRUE(drop_features) && !isFALSE(drop_features))
    stop_input('`drop_features` must be TRUE or FALSE.', arg = 'drop_features')

  pkg <- get_matrix_package(counts)
  dn  <- switch(pkg, base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames)
  dm  <- switch(pkg, base = dim(counts), slam = c(counts$nrow, counts$ncol), Matrix = counts@Dim)
  n   <- dm[[margin]]
  sn  <- dn[[margin]]

  # The metadata's rows, in the samples' order.
  if (!is.null(data)) {
    if (!is.data.frame(data)) stop_input('`data` must be a data frame.', arg = 'data')
    rn <- if (.row_names_info(data) > 0) rownames(data)
    if (!is.null(sn) && !is.null(rn)) {
      i <- match(sn, rn)
      if (anyNA(i))
        stop_input(sum(is.na(i)), ' samples of `counts` have no row in `data`: ',
                   name_list(sn[is.na(i)]), '.', arg = 'data')
      data <- data[i, , drop = FALSE]
    }
    else if (nrow(data) != n)
      stop_input('`data` has ', nrow(data), ' rows, but `counts` has ', n, ' samples; ',
                 'name them (row names) to match them.', arg = 'data')
  }

  sel <- function (v, arg, keeping) {
    if (is.null(v)) return (rep(keeping, n))
    if (is.list(v) && !is.data.frame(v)) return (samples_meeting(v, data, arg, keeping))
    if (is.logical(v)) {
      if (length(v) != n) stop_input('`', arg, '` has ', length(v), ' values, but `counts` has ', n, ' samples.', arg = arg)
      return (!is.na(v) & v)
    }
    if (is.character(v)) {
      if (is.null(sn)) stop_input('`counts` has no sample names for `', arg, '` to name.', arg = arg)
      if (length(miss <- setdiff(v, sn)))
        stop_input('`', arg, '` names samples that `counts` doesn\'t have: ', name_list(miss), '.', arg = arg)
      return (sn %in% v)
    }
    if (is.numeric(v)) {
      if (anyNA(v) || any(v %% 1 != 0) || any(v < 1 | v > n))
        stop_input('`', arg, '` as positions must be whole numbers from 1 to ', n, '.', arg = arg)
      return (seq_len(n) %in% v)
    }
    stop_input('`', arg, '` must be NULL, a logical vector, sample names or positions, or a list of ',
               'conditions on the columns of `data`.', arg = arg)
  }
  ok <- sel(keep, 'keep', TRUE) & !sel(drop, 'drop', FALSE)
  if (!any(ok)) stop_input('No sample is kept.', arg = 'keep')

  idx <- which(ok)
  out <- if (margin == 1L) counts[idx, , drop = FALSE] else counts[, idx, drop = FALSE]

  if (drop_features) {
    sums <- switch(
      pkg,
      base   = if (margin == 1L) colSums(out) else rowSums(out),
      slam   = if (margin == 1L) slam::col_sums(out) else slam::row_sums(out),
      Matrix = if (margin == 1L) Matrix::colSums(out) else Matrix::rowSums(out) )
    has <- which(is.na(sums) | sums != 0)
    if (!length(has)) stop_input('The samples kept have no counts.', arg = 'keep')
    out <- if (margin == 1L) out[, has, drop = FALSE] else out[has, , drop = FALSE]
  }

  mieco_table(out, NULL)
}


# The samples that meet every condition of `conds` (a list named by column
# of `data`: values, or list(min, max)), for `keep`; with `keeping = FALSE`,
# for `drop`, those that meet every condition (a missing value meets none).
samples_meeting <- function (conds, data, arg, keeping) {
  if (is.null(data)) stop_input('`', arg, '` as conditions needs `data`.', arg = arg)
  if (!length(conds) || is.null(names(conds)) || !all(nzchar(names(conds))))
    stop_input('`', arg, '` as conditions must be a list named by column of `data`.', arg = arg)
  if (length(miss <- setdiff(names(conds), names(data))))
    stop_input('`', arg, '`: `data` has no column ', name_list(miss), '.', arg = arg)
  ok <- rep(TRUE, nrow(data))
  for (col in names(conds)) {
    v <- data[[col]]
    c <- conds[[col]]
    hit <- if (is.list(c)) {
      if (!all(names(c) %in% c('min', 'max')) || !length(c) ||
          !all(vapply(c, function (b) is.numeric(b) && length(b) == 1L && !is.na(b), logical(1))))
        stop_input('`', arg, '$', col, '` as a range must be list(min = , max = ), numbers.', arg = arg)
      x <- if (is.numeric(v)) v else suppressWarnings(as.numeric(as.character(v)))
      (if (is.null(c$min)) TRUE else x >= c$min) & (if (is.null(c$max)) TRUE else x <= c$max)
    }
    else {
      if (!is.atomic(c)) stop_input('`', arg, '$', col, '` must be the values to match, or a range.', arg = arg)
      as.character(v) %in% as.character(c) & !is.na(v)
    }
    ok <- ok & !is.na(hit) & hit
  }
  ok
}



#' Each Feature's Name at a Rank of the Taxonomy
#'
#' The group each feature belongs to at a rank of a taxonomy table, such as
#' its phylum: for [count_rollup()]'s and the plots' `feature_groups`.
#'
#' @param taxonomy  The features' taxonomy: a data frame or matrix with a
#'        column per rank and the features as row names (or, as rbiom has
#'        it, in a first column `.otu`); or lineage strings named by
#'        feature (`"Bacteria; Firmicutes; ..."`), whose ranks are
#'        `"Rank1"`, `"Rank2"`, ...; or an object holding one (`phyloseq`,
#'        `rbiom`, `SummarizedExperiment`).
#'
#' @param rank  The rank, by name (ignoring case), such as `"Phylum"`.
#'
#' @param features  The features to name, such as `colnames(counts)`.
#'        Default: `NULL`, every feature of `taxonomy`.
#'
#' @param by  What `features` are: `NULL` (the default), the features of
#'        `taxonomy` (its row names); or the name of a rank, when the
#'        features are that rank's names, such as genera after
#'        `count_rollup(counts, feature_rank(tax, "Genus"))`. A name found
#'        more than once at `by` takes its first row's group.
#'
#' @param missing  The group of a feature with no name at `rank` (missing,
#'        or empty), or not in `taxonomy`. Default: `NA`, which
#'        [count_rollup()] sums into `"Unassigned"`.
#'
#' @return A character vector, one value per feature, named by feature.
#'
#' @seealso [count_rollup()], [object_parts()], [plot_composition()]
#'
#' @export
#' @examples
#'     tax <- data.frame(
#'       row.names = colnames(ex_counts),
#'       Phylum = c('Firmicutes', 'Bacteroidota', 'Actinobacteriota', 'Proteobacteria', 'Actinobacteriota', ''),
#'       Genus  = colnames(ex_counts) )
#'
#'     feature_rank(tax, 'Phylum')
#'     count_rollup(ex_counts, feature_rank(tax, 'phylum'))
#'
#'     # The genera's phyla, after rolling up to genera.
#'     feature_rank(tax, 'Phylum', c('Bacteroides', 'Streptococcus'), by = 'Genus')
#'
feature_rank <- function (taxonomy, rank, features = NULL, by = NULL, missing = NA) {

  if (inherits(taxonomy, c('rbiom', 'phyloseq', 'SummarizedExperiment')))
    taxonomy <- taxonomy_embedded(taxonomy)
  tab <- taxonomy_table(taxonomy)

  col <- function (nm, arg) {
    if (!is.character(nm) || length(nm) != 1L || is.na(nm))
      stop_input('`', arg, '` must be the name of a rank.', arg = arg)
    k <- match(tolower(nm), tolower(colnames(tab)))
    if (is.na(k))
      stop_input('`', arg, '` must name a rank of `taxonomy` (', paste0('"', colnames(tab), '"', collapse = ', '),
                 '), not "', nm, '".', arg = arg)
    k
  }
  k <- col(rank, 'rank')
  if (!(length(missing) == 1L && (is.na(missing) || is.character(missing))))
    stop_input('`missing` must be NA or a single string.', arg = 'missing')

  keys <- if (is.null(by)) rownames(tab) else tab[, col(by, 'by')]
  if (is.null(keys)) stop_input('`taxonomy` has no feature names (row names).', arg = 'taxonomy')
  if (is.null(features)) features <- keys[!is.na(keys)]
  if (!is.character(features) || anyNA(features))
    stop_input('`features` must be the features\' names.', arg = 'features')

  out <- tab[match(features, keys), k]
  out[is.na(out) | !nzchar(trimws(out))] <- as.character(missing)
  stats::setNames(as.character(out), features)
}
