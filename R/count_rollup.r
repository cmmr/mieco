# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Sum Features into Groups
#'
#' Rolls a count table up to a higher level, such as from genera to phyla:
#' each group's count in a sample is the sum of the counts of its features
#' there. The groups become the features of the result, named after them.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table: a numeric matrix, a sparse matrix
#'        (`dgCMatrix`, `dgTMatrix`, `dgeMatrix` or slam's
#'        `simple_triplet_matrix`), or an object holding one (`phyloseq`,
#'        `rbiom`, `SummarizedExperiment`, `moxi`). Proportions and other values
#'        that only rescale each sample (see [mieco_norm]) can be summed as
#'        well as counts.
#'
#' @param feature_groups  Each feature's group, such as its phylum: a
#'        character, numeric, factor or logical vector with one value per
#'        feature, matched to the features by name when its values are
#'        named by every feature of `counts`, else by position. `NA` is the
#'        group `"Unassigned"`. Or, when `counts` is a phyloseq, rbiom,
#'        (Tree)SummarizedExperiment or moxi object with a taxonomy, the name
#'        of one of its ranks, such as `"Phylum"` (ignoring case).
#'        Required.
#'
#' @return The summed table, with a feature for each group: the same class
#'   (`matrix`, `dgCMatrix`, ...) as `counts`, with the same samples. A
#'   table keeps its orientation (`margin`). An object (`rbiom`,
#'   `phyloseq`, `SummarizedExperiment`, `moxi`) gives its summed count
#'   table with the samples in rows, as every mieco function takes a table
#'   by default, whichever way the object stores it: `bray(count_rollup(biom,
#'   "Genus"))` needs no `margin`. The table doesn't carry the object's
#'   sample metadata: give `data = biom` to the functions that read it. A
#'   base `matrix` has the class `c("mieco", "matrix",
#'   "array")` and prints as a plain matrix; every result carries the
#'   `.mieco` record of the table it was made from (see [mieco_norm]), and
#'   no tree.
#'
#' @section The groups:
#'   The groups are named by `feature_groups`' values and come in this
#'   order:
#'
#'   * a factor: its levels, all of them, so a level without features is a
#'     feature of zeros (use [droplevels()] to leave it out). For the order
#'     in which the groups first appear, give `factor(x, levels =
#'     unique(x))`;
#'   * numbers: increasing, so `2` comes before `10`;
#'   * anything else: alphabetical, ignoring case (as rbiom's
#'     `taxa_matrix()` orders its taxa; upper case first between two names
#'     that differ only in case), by the characters' codes, so the order
#'     is the same in every locale.
#'
#'   Features whose group is `NA` are summed into `"Unassigned"`: last, or
#'   in its place if a value is `"Unassigned"` already. No counts are
#'   dropped, so each sample keeps its total.
#'
#'   Each sum adds its features' values in the order of `counts`, so the
#'   results are the same for any `cpus`. Missing values (`NA`) in
#'   `counts` make their group's sum `NA` in that sample.
#'
#' @section Compared with other packages:
#'   This is the summing step of rbiom's `taxa_matrix()` (`taxa_rollup()`
#'   in earlier rbiom), phyloseq's `tax_glom()`, mia's
#'   `agglomerateByRank()` and microbiome's `aggregate_taxa()`, which read
#'   the groups from a taxonomy table instead: give a column of that table
#'   as `feature_groups`. Some of them also rename or drop unclassified
#'   taxa (rbiom's `unc`, phyloseq's `NArm`). Here the names are used as
#'   given, and every feature is kept: clean the names first if
#'   "uncultured" and the like should be pooled, or set them to `NA`.
#'
#' @seealso [normalize()], [rarefy()], [plot_composition()], which colours
#'   features by their `feature_groups` without summing them.
#'
#' @export
#' @examples
#'     # Four body sites (rows) and six genera (columns).
#'     ex_counts
#'
#'     phylum <- c(
#'       Haemophilus       = 'Proteobacteria',
#'       Bacteroides       = 'Bacteroidota',
#'       Streptococcus     = 'Firmicutes',
#'       Staphylococcus    = 'Firmicutes',
#'       Corynebacterium   = 'Actinobacteriota',
#'       Propionibacterium = 'Actinobacteriota' )
#'
#'     # Matched to the genera by name.
#'     count_rollup(ex_counts, phylum)
#'
#'     # By position, with numbers as the groups.
#'     count_rollup(ex_counts, c(1, 2, 1, 2, 10, 10))
#'
#'     # A factor sets the order, and NA is "Unassigned".
#'     fg <- factor(c('b', NA, 'a', 'b', 'a', 'c'), levels = c('c', 'b', 'a'))
#'     count_rollup(ex_counts, fg)
#'
#'     # Samples as columns.
#'     count_rollup(t(ex_counts), phylum, margin = 2)
#'
count_rollup <- function (counts, feature_groups, margin = 1L, cpus = n_cpus()) {
  mieco_begin('count_rollup')

  if (missing(feature_groups))
    stop_input('`feature_groups` is required: the group of each feature of `counts`.', arg = 'feature_groups')

  feature_groups <- feature_groups_rank(feature_groups, counts)
  validate_counts()
  validate_margin()
  validate_cpus()

  # Sums of logs, square roots or presences aren't what they stand for.
  norm_gate(norm_record(counts), 'rollup')

  pkg <- get_matrix_package(counts)
  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  fm  <- 3L - margin
  grp <- rollup_groups(feature_groups, dn[[fm]], as.integer(dims[[fm]]))
  K   <- length(grp$labels)

  # lefse()'s clade sums with one rank: samples x groups triplets (1-based),
  # by sample, then group.
  res <- .Call(
    C_lefse_clades, counts, margin, grp$index - 1L, K, integer(0), cpus )

  res <- rollup_output(
    res, counts, pkg, margin, as.integer(dims[[margin]]), K,
    dn[[margin]], grp$labels )

  mieco_table(res, NULL)
}



#------------------------------------------------------------------------------
# `feature_groups` given as the name of a rank of the taxonomy that `counts`
# holds (a phyloseq, rbiom, (Tree)SummarizedExperiment or moxi object), such as
# "Phylum": each feature's name at that rank, named by feature. Anything
# else is returned as it is. Called before validate_counts(), which keeps
# only the table.
#------------------------------------------------------------------------------
feature_groups_rank <- function (fg, counts) {
  if (!is.character(fg) || length(fg) != 1L || is.na(fg) || !is.null(names(fg))) return (fg)
  if (!inherits(counts, c('phyloseq', 'rbiom', 'SummarizedExperiment', 'moxi'))) return (fg)
  tax <- tryCatch(taxonomy_embedded(counts), mieco_input_error = function (e)
    if (!identical(e$arg, 'taxonomy')) stop(e))   # a moxi object without a default matrix
  if (is.null(tax))
    stop_input('`feature_groups` names a rank ("', fg, '"), but `counts` holds no taxonomy.',
               arg = 'feature_groups')
  tab <- taxonomy_table(tax)
  k   <- match(tolower(fg), tolower(colnames(tab)))
  if (is.na(k))
    stop_input('`feature_groups` must name a rank of the taxonomy in `counts` (',
               paste0('"', colnames(tab), '"', collapse = ', '), '), not "', fg, '".',
               arg = 'feature_groups')
  if (is.null(rownames(tab)))
    stop_input('The taxonomy in `counts` has no feature names to match `feature_groups` by.',
               arg = 'feature_groups')
  stats::setNames(tab[, k], rownames(tab))
}



#------------------------------------------------------------------------------
# `feature_groups` with one value per feature, in the features' order:
# matched by name when its values are named by every one of `fnames` (the
# features' names, NULL if none), else by position (`p` features). Shared
# with plot_composition() and plot_abundance().
#------------------------------------------------------------------------------
match_feature_groups <- function (fg, fnames, p) {

  if (!is.atomic(fg) || !is.null(dim(fg)) || length(fg) == 0)
    stop_input('`feature_groups` must be a vector with one value per feature of `counts`.', arg = 'feature_groups')

  nm <- names(fg)
  if (!is.null(fnames) && !is.null(nm) && !anyNA(nm) && !anyDuplicated(nm) && all(fnames %in% nm))
    return (fg[match(fnames, nm)])

  if (length(fg) != p)
    stop_input(
      sprintf('`feature_groups` has %d value%s, but `counts` has %d feature%s.',
        length(fg), if (length(fg) == 1) '' else 's', p, if (p == 1) '' else 's'),
      if (!is.null(fnames) && !is.null(nm))
        '\nName its values by feature to match them to the features by name.', arg = 'feature_groups' )

  fg
}



#------------------------------------------------------------------------------
# The groups of count_rollup(): `index`, each feature's group (1-based), and
# `labels`, the groups' names in output order (see "The groups" in
# ?count_rollup).
#------------------------------------------------------------------------------
rollup_groups <- function (fg, fnames, p) {

  fg <- match_feature_groups(fg, fnames, p)

  if (is.factor(fg)) {
    labels <- levels(fg)
    index  <- as.integer(fg)
  }
  else if (is.numeric(fg)) {
    u      <- sort(unique(fg[!is.na(fg)]), method = 'radix')
    labels <- as.character(u)
    index  <- match(fg, u)
  }
  else {
    fg     <- as.character(fg)
    u      <- unique(fg[!is.na(fg)])
    u      <- u[order(tolower(u), u, method = 'radix')]
    labels <- u
    index  <- match(fg, u)
  }

  if (anyNA(index)) {
    i <- match('Unassigned', labels)
    if (is.na(i)) {
      labels <- c(labels, 'Unassigned')
      i      <- length(labels)
    }
    index[is.na(index)] <- i
  }

  list(index = as.integer(index), labels = as.character(labels))
}



#------------------------------------------------------------------------------
# The rolled-up table in the class and orientation of `counts`, from
# C_lefse_clades()'s triplets `res` (i: sample, j: group, both 1-based; by
# sample, then group): `n` samples named `snames` (or NULL), and `K` groups
# named `labels`. Sparse classes keep only non-zero sums.
#------------------------------------------------------------------------------
rollup_output <- function (res, counts, pkg, margin, n, K, snames, labels) {

  si <- res$i
  gj <- res$j
  v  <- res$v

  dn <- if (margin == 1L) list(snames, labels) else list(labels, snames)

  if (pkg == 'base' || inherits(counts, 'dgeMatrix')) {

    out <- if (margin == 1L) matrix(0, n, K) else matrix(0, K, n)
    if (length(v))
      out[if (margin == 1L) cbind(si, gj) else cbind(gj, si)] <- v
    dimnames(out) <- dn

    if (pkg == 'base') return (out)

    counts@x        <- as.vector(out)
    counts@Dim      <- dim(out)
    counts@Dimnames <- dn
    counts@factors  <- list()
    attr(counts, 'tree') <- NULL
    return (counts)
  }

  keep <- is.na(v) | v != 0
  if (!all(keep)) { si <- si[keep]; gj <- gj[keep]; v <- v[keep] }  # nocov: C_lefse_clades() gives non-zero sums only

  # Rows and columns of the result, 1-based.
  if (margin == 1L) { ri <- si; cj <- gj; nr <- n; nc <- K }
  else              { ri <- gj; cj <- si; nr <- K; nc <- n }

  if (pkg == 'slam')
    return (structure(
      list(
        i = as.integer(ri), j = as.integer(cj), v = as.double(v),
        nrow = as.integer(nr), ncol = as.integer(nc), dimnames = dn ),
      class = 'simple_triplet_matrix' ))

  # dgCMatrix and dgTMatrix: the same object, new entries. The triplets are
  # already in column-major order with groups as rows (margin = 2).
  if (inherits(counts, 'dgTMatrix')) {
    counts@i <- as.integer(ri - 1L)
    counts@j <- as.integer(cj - 1L)
  }
  else {
    if (margin == 1L) {
      o  <- order(cj, ri, method = 'radix')
      ri <- ri[o]; cj <- cj[o]; v <- v[o]
    }
    counts@i <- as.integer(ri - 1L)
    counts@p <- c(0L, cumsum(tabulate(cj, nbins = nc)))
  }
  counts@x        <- as.double(v)
  counts@Dim      <- c(as.integer(nr), as.integer(nc))
  counts@Dimnames <- dn
  counts@factors  <- list()
  attr(counts, 'tree') <- NULL
  counts
}
