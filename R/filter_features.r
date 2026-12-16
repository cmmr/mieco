# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# filter_features(): keep the features of a count table by abundance and
# prevalence (see plans/filter_features.md). The per-feature counts of
# samples above `detection`, sums and maxima come from
# C_feature_prevalence() (src/feature_prevalence.c), core_features()'s
# kernel.



#' Filter Features by Abundance and Prevalence
#'
#' Keeps the features (taxa, OTUs, ASVs, genes) of a table that are
#' abundant enough in enough samples, as papers describe their filters:
#' "OTUs with more than 25 reads in at least one sample and present in at
#' least three samples" is `filter_features(counts, peak = 25, min_samples
#' = 3)`. The conditions are all applied (AND); thresholds are counts or,
#' with `norm = "percent"`, relative abundances.
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts or other non-negative values (samples
#'        \eqn{\times}{x} features by default; see `margin`): a numeric
#'        matrix, a data frame of numbers, or any of the objects listed
#'        under **Input Types**.
#'
#' @param detection  A sample has a feature when the feature's value is
#'        **above** `detection` (strictly), in the units of `norm`. Default:
#'        `0`, any non-zero value.
#'
#' @param min_samples  Keep features **above** `detection` in **at least**
#'        this many samples: a whole number, 0 or more. Default: `1`, so
#'        that features absent from every sample are dropped.
#'
#' @param prevalence  Keep features above `detection` in **at least** this
#'        fraction of the samples: a number from 0 to 1. Applied together
#'        with `min_samples`, so `prevalence = 0.1, min_samples = 3` needs
#'        both. Default: `0`.
#'
#' @param peak  Keep features whose largest value is **above** `peak`
#'        (strictly), in the units of `norm`: "more than 25 reads in at
#'        least one sample" is `peak = 25`. Default: `NULL`, no condition.
#'
#' @param total  Keep features whose sum over the samples is **above**
#'        `total` (strictly), in the units of `norm`: with relative
#'        abundances, the sum of a feature's proportions. Default: `NULL`,
#'        no condition.
#'
#' @param norm  The units of `detection`, `peak` and `total`: `"none"` (the
#'        default) compares the table's own values, such as counts;
#'        `"percent"` compares each sample's relative abundances (its values
#'        divided by its total over every feature, from 0 to 1, so `0.01` is
#'        1%). Either way, the table returned holds the values of `counts`.
#'
#' @param groups  Optional: apply the prevalence condition (`detection`,
#'        `min_samples` and `prevalence`) within each group of samples, and
#'        keep the features that meet it in **at least one** group; `peak`
#'        and `total` still apply over every sample. One value per sample,
#'        matched to the samples by name when both are named, else in the
#'        samples' order; or, with `data`, the name of one of its columns.
#'        A missing group (`NA`) is an error: see **Missing values**.
#'        Default: `NULL`, every sample together.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be in
#'        the same order as the samples. Default: `NULL`.
#'
#' @param other  `TRUE` to add a feature named `"Other"`, last, holding each
#'        sample's sum of the features dropped, so that every sample keeps
#'        its total. Added only when a feature is dropped; an error if a
#'        kept feature is already named `"Other"`. Default: `FALSE`.
#'
#' @param value  What to return: `"table"` (the default), the filtered
#'        table; `"logical"`, one `TRUE` or `FALSE` per feature (`TRUE` for
#'        those kept), named by feature; `"names"`, the names of the
#'        features kept.
#'
#' @return With `value = "table"`, the table with the features kept, in
#'   their order, and every sample:
#'
#'   * the same class as `counts` (`matrix`, `dgCMatrix`, `dgTMatrix`,
#'     `dgeMatrix`, `simple_triplet_matrix` or `data.frame`), in the same
#'     orientation, sparse tables built from their stored values and kept
#'     sparse, with the names of `counts`. An object (`rbiom`, `phyloseq`,
#'     `SummarizedExperiment`) gives its filtered count table with the
#'     samples in rows, as every mieco function takes a table by default;
#'     to filter the object itself, give the names (`value = "names"`)
#'     to its own function, such as phyloseq's `prune_taxa()`.
#'   * the values of `counts`, unchanged (also with `norm = "percent"`),
#'     and with `other = TRUE` the feature `"Other"`.
#'   * attributes `n_kept` and `n_dropped`, the numbers of features kept
#'     and dropped, and `rule`, the conditions in one line; `print()` and
#'     [as.matrix()] leave them out.
#'   * the `tree` attribute of `counts` (`attr(counts, "tree")`), when it
#'     has one, unchanged: tips that are not features count as absent and
#'     don't move the root (see `tree` in [faith()]), so phylogenetic
#'     metrics of the result use the whole tree; prune it with
#'     [prune_tree()] for phyloseq's values. With `other = TRUE` (`"Other"`
#'     is not a tip), no tree.
#'   * the `.mieco` record of `counts` (see [mieco_norm]): filtering
#'     changes no value, so it records no transformation. A base `matrix`
#'     has the class `c("mieco", "matrix", "array")` and prints as a plain
#'     matrix.
#'
#'   When no feature passes, a table with no features (or only `"Other"`),
#'   with a warning.
#'
#'   With `value = "logical"`, a logical vector with one value per feature,
#'   named by feature when they have names; with `value = "names"`, a
#'   character vector.
#'
#' @section Thresholds:
#'   **Abundances are strict, samples are inclusive.** A feature is kept
#'   when it is **above** `detection` in **at least** `min_samples` samples
#'   and in **at least** a fraction `prevalence` of them, its largest value
#'   is **above** `peak`, and its total is **above** `total`. That is how
#'   papers word them: "more than 25 reads in at least one sample and
#'   present in at least three samples" is `peak = 25, min_samples = 3`
#'   (with the default `detection = 0`, "present" is "above 0"). With every
#'   sample rarefied to 2,500 reads, "more than 1% in at least one sample"
#'   is `peak = 0.01, norm = "percent"`, and keeps the same features: 25 of
#'   2,500 reads is exactly 0.01, which neither rule keeps.
#'
#'   The number of samples a fraction asks for is \eqn{\lceil p \, n
#'   \rceil}{ceiling(p n)}, with \eqn{p \, n}{p n} rounded to remove
#'   floating-point error, as [core_features()] counts it: `prevalence =
#'   0.1` of 30 samples asks for 3, and of 31 for 4.
#'
#'   Filters worded the other way translate in one step. For counts, which
#'   are whole numbers:
#'
#'   | The filter | Here |
#'   | :--------- | :--- |
#'   | at least 10 reads in total ("fewer than 10 reads" removed) | `total = 9` |
#'   | singletons removed | `total = 1` |
#'   | at least `m` reads in at least one sample | `peak = m - 1` |
#'   | at least `d` reads makes a sample have the feature | `detection = d - 1` |
#'   | present in more than `n` samples | `min_samples = n + 1` |
#'   | in more than a fraction `p` of `n` samples | `min_samples = floor(p * n) + 1` |
#'   | a mean relative abundance above `m` | `total = m * n, norm = "percent"` |
#'
#'   `min_samples` and `prevalence` are separate arguments, a number of
#'   samples and a fraction of them, so neither depends on whether a value
#'   is below 1.
#'
#' @section Missing values:
#'   A value `NA` in `counts` counts as absent, and adds nothing to a peak
#'   or total (as genefilter's `na.rm = TRUE`); with `norm = "percent"`, a
#'   sample's total is that of its other values. The returned table keeps
#'   it, and `"Other"` is `NA` in a sample where a dropped feature is `NA`.
#'   Every sample counts in the fraction `prevalence`, whatever its values:
#'   a sample whose values are all 0 (or `NA`) has no feature, also with
#'   `norm = "percent"`. Infinite values are an error.
#'
#'   A sample whose group is `NA` is an error (class `mieco_na_error`): an
#'   exception to [mieco_missing], since the result keeps every sample.
#'
#' @section Compared with other packages:
#'   * phyloseq's `filter_taxa()` with genefilter's `kOverA(k, A)` is
#'     `detection = A, min_samples = k`, and `pOverA(p, A)` is `detection =
#'     A, prevalence = p` (pOverA leaves `NA`s out of the fraction's
#'     denominator; here every sample counts). Several together, as
#'     `filterfun(kOverA(1, 25), kOverA(3, 0))`, are one call: `peak = 25,
#'     min_samples = 3`. `filter_taxa(prune = FALSE)` is `value =
#'     "logical"`.
#'   * microbiome's `core()` and `core_members()` keep features **more**
#'     prevalent than `prevalence`: `min_samples = floor(p * n) + 1`.
#'   * microViz's `tax_filter()` is inclusive throughout, and reads a value
#'     below 1 as a fraction: its `min_prevalence = k` (k at least 1) is
#'     `min_samples = k`, below 1 `prevalence`; `prev_detection_threshold =
#'     d` is `detection = d - 1`, `min_sample_abundance = m` is `peak = m -
#'     1` and `min_total_abundance = t` is `total = t - 1` (for counts).
#'     `names_only = TRUE` is `value = "names"`.
#'   * QIIME 2's `feature-table filter-features --p-min-samples n
#'     --p-min-frequency f` is `min_samples = n, total = f - 1`.
#'   * ANCOM-BC's `prv_cut = p` is `prevalence = p`; its `lib_cut`, which
#'     drops samples, is `x[rowSums(x) >= lib_cut, ]` after the filter.
#'   * Filtering samples by depth is left to base R, or [rarefy()].
#'
#' @section Same names in other packages:
#' QIIME 2 has `qiime feature-table filter-features`; phyloseq has
#' `filter_taxa()`, microViz `tax_filter()`, mia `subsetByPrevalent()`:
#' none is masked.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('mcmurdie2013', 'microbiome_package', 'bolyen2019')`
#'
#' @seealso [core_features()], for the prevalence and abundance of every
#'   feature; [count_rollup()], [prune_tree()], [rarefy()].
#'
#' @export
#' @examples
#'     # Four body sites (rows) and six genera (columns).
#'     ex_counts
#'
#'     # Features with more than 200 reads in at least one sample, and
#'     # present in at least three samples.
#'     filter_features(ex_counts, peak = 200, min_samples = 3)
#'
#'     # Above 1% relative abundance in at least half of the samples.
#'     x <- filter_features(ex_counts, detection = 0.01, prevalence = 0.5,
#'                          norm = 'percent')
#'     attr(x, 'rule')
#'
#'     # The same features, with the rest pooled: totals are kept.
#'     x <- filter_features(ex_counts, detection = 0.01, prevalence = 0.5,
#'                          norm = 'percent', other = TRUE)
#'     all.equal(rowSums(x), rowSums(ex_counts))
#'
#'     # Which features have more than 500 reads in total.
#'     filter_features(ex_counts, total = 500, value = 'logical')
#'
#'     # Above 1% in every sample of at least one group.
#'     filter_features(ex_counts, detection = 0.01, prevalence = 1, norm = 'percent',
#'                     groups = c('mouth', 'mouth', 'other', 'other'), value = 'names')
#'
#'     # Samples as columns.
#'     filter_features(t(ex_counts), peak = 200, margin = 2)
#'
filter_features <- function (
    counts, detection = 0, min_samples = 1L, prevalence = 0, peak = NULL,
    total = NULL, norm = 'none', groups = NULL, data = NULL, other = FALSE,
    value = 'table', margin = 1L, cpus = n_cpus() ) {
  mieco_begin('filter_features')

  orig    <- counts
  in_tree <- attr(counts, 'tree', exact = TRUE)
  env     <- environment()
  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  value <- ff_choice(value, c('table', 'logical', 'names'), 'value')
  norm  <- ff_choice(norm,  c('none', 'percent'), 'norm')
  pct   <- norm == 'percent'
  if (pct) norm_gate(norm_record(counts), 'percent', norm_arg = TRUE)
  if (!(isTRUE(other) || isFALSE(other)))
    stop_input('`other` must be TRUE or FALSE.', arg = 'other')

  # Thresholds: in the units of `norm`; relative abundances are below 1.
  thr <- function (x, nm, null_ok) {
    if (null_ok && is.null(x)) return (NULL)
    ok <- is.numeric(x) && length(x) == 1L && is.null(dim(x)) && is.finite(x) && x >= 0 &&
      (!pct || nm == 'total' || x < 1)
    if (!ok)
      stop_input(
        '`', nm, '` must be ', if (null_ok) 'NULL or ', 'a single number ',
        if (pct && nm != 'total') 'from 0 to below 1 (a relative abundance, as norm = "percent")'
        else 'of at least 0', '.', arg = nm )
    as.double(x)
  }
  detection <- thr(detection, 'detection', FALSE)
  peak      <- thr(peak,      'peak',      TRUE)
  total     <- thr(total,     'total',     TRUE)

  if (!is.numeric(min_samples) || length(min_samples) != 1L || !is.finite(min_samples) ||
      min_samples < 0 || min_samples %% 1 != 0)
    stop_input('`min_samples` must be a whole number of at least 0.', arg = 'min_samples')
  if (!is.numeric(prevalence) || length(prevalence) != 1L || !is.finite(prevalence) ||
      prevalence < 0 || prevalence > 1)
    stop_input('`prevalence` must be a single number from 0 to 1.', arg = 'prevalence')
  min_samples <- as.double(min_samples)
  prevalence  <- as.double(prevalence)


  #--------------------------------------------------------
  # The table's values: numbers; NA counts as absent.
  #--------------------------------------------------------
  pkg <- get_matrix_package(counts)
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- stored_values(counts)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (any(is.infinite(vals)))
    stop_input('`counts` must not contain infinite values.', arg = 'counts')
  if (pct && any(vals < 0, na.rm = TRUE))
    stop_input(
      '`counts` must not contain negative values with norm = "percent".', arg = 'counts' )
  work <- if (anyNA(vals)) ff_zero_na(counts, pkg) else counts

  smp  <- count_samples(counts, margin)
  n    <- smp$n
  dims <- switch(pkg, base = dim(counts), slam = c(counts$nrow, counts$ncol), Matrix = counts@Dim)
  dn   <- switch(pkg, base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames)
  D    <- as.integer(dims[[3L - margin]])
  fnames <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])


  #--------------------------------------------------------
  # Groups (optional): the prevalence condition per group.
  #--------------------------------------------------------
  code <- NULL
  if (!is.null(groups)) {
    idx <- NULL
    if (!is.null(data)) {
      if (!is.data.frame(data) && !is.matrix(data))
        stop_input('`data` must be a data.frame.', arg = 'data')
      data <- as.data.frame(data, stringsAsFactors = FALSE)
      rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
      idx  <- match_rows(smp$labels, n, rn, nrow(data), ref = '`counts`')
    }
    g <- per_sample(groups, 'groups', data, idx, smp$labels, n, ref = '`counts`')
    if (anyNA(g)) {
      bad <- if (is.null(smp$labels)) which(is.na(g)) else smp$labels[is.na(g)]
      stop_input(
        '`groups` has missing values (NA) for ', length(bad), ' sample',
        if (length(bad) > 1) 's', ': ', name_list(bad), '. filter_features() ',
        'returns every sample of `counts`, so it doesn\'t leave samples out: ',
        'give each sample a group, or remove those samples first.',
        arg = 'groups', samples = bad,
        columns = if (is.character(groups) && length(groups) == 1L && !is.null(data)) groups,
        class = 'mieco_na_error' )
    }
    f    <- if (is.factor(g)) droplevels(g) else factor(g)
    code <- as.integer(f) - 1L
    G    <- nlevels(f)
  }


  #--------------------------------------------------------
  # Each feature's samples above `detection`, sum and
  # maximum (in sample order: the same for any `cpus`).
  #--------------------------------------------------------
  ncode <- if (pct) NORM_PERCENT else NORM_NONE
  st <- .Call(
    C_feature_prevalence, work, margin, ncode, integer(n), 1L, detection,
    numeric(0), cpus )

  need <- function (nn) pmax(min_samples, ceiling(prevalence * nn - 1e-9 * pmax(1, nn)))

  if (is.null(code)) {
    keep <- st$n_present[1L, , 1L] >= need(n)
  }
  else {
    sg <- .Call(
      C_feature_prevalence, work, margin, ncode, code, G, detection,
      numeric(0), cpus )
    np   <- matrix(sg$n_present[, , 1L], G)
    keep <- colSums(np >= need(sg$n_samples)) > 0   # need() recycled by row
  }
  if (!is.null(peak))  keep <- keep & st$max[1L, ] > peak
  if (!is.null(total)) keep <- keep & st$sum[1L, ] > total
  keep <- as.vector(keep)

  rule <- ff_rule(detection, min_samples, prevalence, peak, total, pct, !is.null(code))

  if (!any(keep))
    warning('No feature of `counts` passes the filter (', rule, ').', call. = FALSE)

  if (value == 'logical') {
    names(keep) <- fnames
    return (keep)
  }
  if (value == 'names') {
    if (is.null(fnames))
      stop_input(
        'The features of `counts` have no names: use value = "logical".', arg = 'value' )
    return (fnames[keep])
  }


  #--------------------------------------------------------
  # The table: the same class, the kept features, and
  # "Other" when asked for and something was dropped.
  #--------------------------------------------------------
  add_other <- isTRUE(other) && !all(keep)
  if (add_other && !is.null(fnames) && 'Other' %in% fnames[keep])
    stop_input(
      'A feature kept is already named "Other": rename it, or use other = FALSE.',
      arg = 'other' )

  out <- if (is.data.frame(orig)) ff_data_frame(orig, margin, keep, add_other)
         else ff_table(counts, pkg, margin, keep, add_other)

  attr(out, 'tree') <- NULL
  if (!is.null(in_tree) && !add_other) attr(out, 'tree') <- in_tree

  out <- mieco_table(out, NULL)
  attr(out, 'n_kept')    <- sum(keep)
  attr(out, 'n_dropped') <- sum(!keep)
  attr(out, 'rule')      <- rule
  out
}



#------------------------------------------------------------------------------
# A single choice among `choices`, by unique prefix (ignoring case).
#------------------------------------------------------------------------------
ff_choice <- function (x, choices, arg) {
  k <- if (is.character(x) && length(x) == 1L && !is.na(x)) pmatch(tolower(x), choices)
  if (is.null(k) || is.na(k))
    stop_input(
      '`', arg, '` must be one of ', paste0('"', choices, '"', collapse = ', '), '.',
      arg = arg )
  choices[[k]]
}



#------------------------------------------------------------------------------
# The table with its NAs set to 0, for counting and summing.
#------------------------------------------------------------------------------
ff_zero_na <- function (x, pkg) {
  switch(
    pkg,
    base   = { x[is.na(x)] <- 0; x },
    slam   = { x$v[is.na(x$v)] <- 0; x },
    Matrix = { x@x[is.na(x@x)] <- 0; x } )
}



#------------------------------------------------------------------------------
# The filter in one line, e.g. "> 0 in >= 3 samples; peak > 25".
#------------------------------------------------------------------------------
ff_rule <- function (detection, min_samples, prevalence, peak, total, pct, grouped) {
  num <- function (x) format(x, digits = 15)
  parts <- character(0)
  if (min_samples > 0 || prevalence > 0) {
    where <- c(
      if (min_samples > 0)
        paste(num(min_samples), if (min_samples == 1) 'sample' else 'samples'),
      if (prevalence > 0)
        paste0(num(100 * prevalence), '% of samples') )
    parts <- paste0(
      '> ', num(detection), ' in >= ', paste(where, collapse = ' and >= '),
      if (grouped) ' of a group' )
  }
  if (!is.null(peak))  parts <- c(parts, paste('peak >', num(peak)))
  if (!is.null(total)) parts <- c(parts, paste('total >', num(total)))
  if (!length(parts)) parts <- 'none'
  paste0(paste(parts, collapse = '; '), if (pct) ' (relative abundances)')
}



#------------------------------------------------------------------------------
# A data frame `x` (samples on `margin`) with the features `keep`, and
# "Other" (each sample's sum of the others) when `other`.
#------------------------------------------------------------------------------
ff_data_frame <- function (x, margin, keep, other) {
  if (margin == 1L) {
    out <- x[, keep, drop = FALSE]
    if (other) out[['Other']] <- rowSums(as.matrix(x[, !keep, drop = FALSE]))
  }
  else {
    out <- x[keep, , drop = FALSE]
    if (other) {
      row <- as.data.frame(as.list(colSums(as.matrix(x[!keep, , drop = FALSE]))))
      names(row) <- names(x)
      rownames(row) <- 'Other'
      out <- rbind(out, row)
    }
  }
  out
}



#------------------------------------------------------------------------------
# The table `x` (a base matrix, Matrix or slam table; samples on `margin`)
# with the features `keep`, in its own class, built from its stored values,
# and "Other" (each sample's sum of the features dropped) last when
# `other`. Attributes other than the table's own are kept on S4 tables and
# dropped from base matrices.
#------------------------------------------------------------------------------
ff_table <- function (x, pkg, margin, keep, other) {

  if (pkg == 'base' || inherits(x, 'dgeMatrix')) {

    m <- if (pkg == 'base') table_plain(x)
         else matrix(x@x, x@Dim[[1]], x@Dim[[2]], dimnames = x@Dimnames)
    if (margin == 1L) {
      out <- m[, keep, drop = FALSE]
      if (other) {
        o   <- rowSums(m[, !keep, drop = FALSE])
        out <- cbind(out, Other = o)
      }
    }
    else {
      out <- m[keep, , drop = FALSE]
      if (other) {
        o   <- colSums(m[!keep, , drop = FALSE])
        out <- rbind(out, Other = o)
      }
    }
    out <- unclass(out)
    attributes(out) <- attributes(out)[c('dim', 'dimnames')]
    if (pkg == 'base') return (out)

    x@x        <- as.vector(out)
    x@Dim      <- dim(out)
    x@Dimnames <- if (is.null(dimnames(out))) list(NULL, NULL) else dimnames(out)
    x@factors  <- list()
    return (x)
  }

  # Sparse: the stored entries as 1-based triplets (row, column, value).
  if (pkg == 'slam') {
    ri <- x$i; cj <- x$j; v <- x$v
    nr <- x$nrow; nc <- x$ncol; dn <- x$dimnames
  }
  else {
    ri <- x@i + 1L
    cj <- if (inherits(x, 'dgTMatrix')) x@j + 1L else rep.int(seq_len(x@Dim[[2]]), diff(x@p))
    v  <- x@x
    nr <- x@Dim[[1]]; nc <- x@Dim[[2]]; dn <- x@Dimnames
  }

  f <- if (margin == 1L) cj else ri               # each entry's feature
  s <- if (margin == 1L) ri else cj               # and sample
  n <- if (margin == 1L) nr else nc
  newf <- cumsum(keep)                            # kept features' new index
  K    <- sum(keep)
  in_k <- keep[f]

  of <- os <- ov <- NULL
  if (other && any(!in_k)) {
    sums <- rowsum(v[!in_k], s[!in_k], reorder = TRUE)
    nz   <- is.na(sums[, 1]) | sums[, 1] != 0
    os   <- as.integer(rownames(sums))[nz]
    ov   <- as.vector(sums[nz, 1])
    of   <- rep.int(K + 1L, length(os))
  }

  f <- c(newf[f[in_k]], of)
  s <- c(s[in_k], os)
  v <- c(v[in_k], ov)
  K <- K + other

  # The names of the kept features (and "Other").
  fn <- dn[[3L - margin]]
  if (!is.null(fn) || other) {
    fn <- if (is.null(fn)) c(rep('', sum(keep)), 'Other')[seq_len(K)]
          else c(as.character(fn)[keep], if (other) 'Other')
  }
  dn[3L - margin] <- list(fn)

  if (margin == 1L) { ri <- s; cj <- f; nr <- n; nc <- K }
  else              { ri <- f; cj <- s; nr <- K; nc <- n }

  if (pkg == 'slam') {
    x$i <- as.integer(ri); x$j <- as.integer(cj); x$v <- v
    x$nrow <- as.integer(nr); x$ncol <- as.integer(nc)
    if (!is.null(x$dimnames)) x$dimnames <- dn
    else if (other) x$dimnames <- dn
    return (x)
  }

  if (inherits(x, 'dgTMatrix')) {
    x@i <- as.integer(ri - 1L)
    x@j <- as.integer(cj - 1L)
  }
  else {
    o  <- order(cj, ri, method = 'radix')
    ri <- ri[o]; cj <- cj[o]; v <- v[o]
    x@i <- as.integer(ri - 1L)
    x@p <- c(0L, cumsum(tabulate(cj, nbins = nc)))
  }
  x@x        <- as.double(v)
  x@Dim      <- c(as.integer(nr), as.integer(nc))
  x@Dimnames <- dn
  x@factors  <- list()
  x
}
