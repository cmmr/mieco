# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# filter_features(): keep the features of a count table by abundance and
# prevalence (see plans/filter_features.md), by the rule of
# R/feature_rule.r, which core_features() shares. The number of samples in
# which each feature reaches `detection` comes from C_feature_prevalence()
# (src/core/feature_prevalence.c), core_features()'s kernel.



#' Filter Features by Abundance and Prevalence
#'
#' Keeps the features (taxa, OTUs, ASVs, genes) of a table that reach an
#' abundance, `detection`, in enough samples, `prevalence`, and optionally a
#' `total` over all the samples. Each is a fraction when it is above 0 and
#' below 1, and a count when it is 1 or more: `detection = 0.1` keeps the
#' features that are at least 10% of the community in some sample,
#' `prevalence = 0.1` those that are non-zero in at least 10% of the
#' samples, `detection = 0.1, prevalence = 4` those that are at least 10% of
#' the community in at least 4 samples, and `total = 10` those with at least
#' 10 reads in all.
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts or other non-negative values (samples
#'        \eqn{\times}{x} features by default; see `margin`): a numeric
#'        matrix, a data frame of numbers, or any of the objects listed
#'        under **Input Types**.
#'
#' @param detection  How abundant a feature must be in a sample to be
#'        detected there, **at least** (`>=`):
#'        * a fraction, above 0 and below 1: a share of the sample's total
#'          over every feature of `counts` (its relative abundance), so
#'          `0.001` is at least 0.1%;
#'        * 1 or more: in the table's own units, such as reads, so `5` is
#'          at least 5 reads (need not be a whole number). Exactly `1` is
#'          one read, never 100%;
#'        * `0`: any non-zero value (`> 0`, the one strict threshold). For
#'          counts, the same as `1`.
#'
#'        Default: `0`.
#'
#' @param prevalence  In how many samples a feature must be detected,
#'        **at least** (`>=`):
#'        * a fraction, above 0 and below 1: a share of the samples, at
#'          least `prevalence * n` of the `n` samples;
#'        * a whole number, 1 or more: a number of samples. Exactly `1` is
#'          one sample, never 100%;
#'        * `Inf`: every sample;
#'        * `0`: no condition, so every feature is kept.
#'
#'        Default: `1`, at least one sample ([core_features()]' is `0.5`).
#'
#' @param total  How abundant a feature must be over all the samples
#'        together, **at least** (`>=`):
#'        * a fraction, above 0 and below 1: a share of the table's total,
#'          the feature's sum over the sum of every value of `counts` (of
#'          all the reads), so `0.00005` is at least 0.005% of the reads;
#'        * 1 or more: the feature's sum over the samples, in the table's
#'          own units, so `2` drops the singletons (need not be a whole
#'          number). Exactly `1` is one read;
#'        * `0`: no condition.
#'
#'        A feature is kept when it meets `detection` and `prevalence`
#'        **and** `total`. Default: `0`.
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
#'     `SummarizedExperiment`, `moxi`) gives its filtered count table with
#'     the samples in rows, as every mieco function takes a table by default;
#'     to filter the object itself, give the names (`value = "names"`)
#'     to its own function, such as phyloseq's `prune_taxa()`.
#'   * the values of `counts`, unchanged (also with a fractional
#'     `detection`), and with `other = TRUE` the feature `"Other"`.
#'   * attributes `n_kept` and `n_dropped`, the numbers of features kept
#'     and dropped, and `rule`, the filter in words, such as
#'     `">= 10% of the sample in >= 4 samples"` or `"> 0 in >= 3 samples,
#'     total >= 0.005% of the table"`; `print()` and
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
#'   **All three thresholds are inclusive**: a feature exactly at one is
#'   kept. The one exception is `detection = 0`, which means non-zero, so
#'   that "present" needs no threshold. A feature is kept when it meets
#'   all three.
#'
#'   | The filter | Here |
#'   | :--------- | :--- |
#'   | at least 10% of the community in some sample | `detection = 0.1` |
#'   | non-zero in at least 10% of the samples | `prevalence = 0.1` |
#'   | at least 10% of the community in at least 4 samples | `detection = 0.1, prevalence = 4` |
#'   | at least 5 reads in at least 3 samples | `detection = 5, prevalence = 3` |
#'   | at least 0.1% in at least 5% of the samples | `detection = 0.001, prevalence = 0.05` |
#'   | present in at least one sample (the features that are 0 everywhere dropped) | `filter_features(counts)` |
#'   | singletons removed (a single read in the whole table) | `total = 2` |
#'   | at least 10 reads in total and in at least 3 samples | `total = 10, prevalence = 3` |
#'   | at least 0.005% of all the reads (Bokulich et al. 2013) | `total = 0.00005` |
#'
#'   For counts, which are whole numbers, "more than `x` reads" is
#'   `detection = x + 1` (or `total = x + 1`), and "in more than `k`
#'   samples" is `prevalence = k + 1`. For fractions, "more than" and "at
#'   least" differ only for a value exactly at the threshold.
#'
#'   **Fractions of the table.** A fractional `total` is a share of the
#'   sum of every value of `counts` (every feature, before any is dropped;
#'   `NA` adds nothing): of all the reads, for counts. For a table of
#'   relative abundances, whose total is the number of samples \eqn{n}, it
#'   is the feature's mean relative abundance, so "proportions summing to
#'   more than 0.05 over the samples" is `total = 0.05 / n` there. For
#'   counts of unequal depths, deep samples weigh more than they would in a
#'   mean of shares, as in microViz and QIIME. For whole counts, a feature
#'   exactly at a share (75 of 75,000 reads, at `total = 0.001`) is kept.
#'
#'   **Fractions of the samples.** `prevalence = p` asks for at least
#'   \eqn{p \, n}{p n} of the \eqn{n} samples, that is \eqn{\lceil p \, n
#'   \rceil}{ceiling(p n)}, with \eqn{p \, n}{p n} rounded to remove
#'   floating-point error, as [core_features()] counts it: `prevalence =
#'   0.1` of 30 samples asks for 3 (in floating point, `0.1 * 30` is a
#'   little more than 3), and of 31 samples for 4. Every sample counts in
#'   \eqn{n}, whatever its values. 100% of the samples can't be given as a
#'   fraction (`1` is one sample): give the number of samples.
#'
#'   **Fractions of the community.** A fractional `detection` is a share
#'   of each sample's total over every feature of `counts`, before any is
#'   dropped; a sample whose values are all 0 has no feature. A table of
#'   relative abundances (each sample summing to 1) gives the same shares,
#'   so a fraction works on it unchanged; a count (1 or more) can't be
#'   applied to it.
#'
#'   **Two abundance thresholds.** One call has one `detection`. A filter
#'   with two, as "more than 25 reads in at least one sample and present
#'   in at least three samples", is two calls, each keeping the features
#'   that meet its condition:
#'   `filter_features(filter_features(counts, detection = 26), prevalence
#'   = 3)`. A fractional `detection` or `total` depends on the features in
#'   the table, so the call with one goes first.
#'
#'   **Within groups.** The filter treats the samples as one set. edgeR's
#'   `filterByExpr(group = )` and DESeq2's vignette ask for as many samples
#'   as the smallest group has: `prevalence = min(table(groups))`, a count.
#'   "Present in at least 20% of the samples of at least one group" is
#'   [shared_features()]' presence, which reads `detection` and
#'   `prevalence` by the same rule, within each group:
#'   `present <- attr(shared_features(counts, groups, prevalence = 0.2),
#'   "presence")`, then `counts[, rowSums(present) > 0]` (samples in rows).
#'
#' @section Missing values:
#'   A value `NA` in `counts` counts as not detected, and adds nothing to
#'   its sample's total. The returned table keeps it, and `"Other"` is `NA`
#'   in a sample where a dropped feature is `NA`. Every sample counts in
#'   the fraction `prevalence`, whatever its values. Infinite values are an
#'   error.
#'
#' @section Compared with other packages:
#'   * microViz's `tax_filter()` reads its thresholds as here (a value
#'     below 1 a fraction, inclusive): `min_prevalence = p,
#'     prev_detection_threshold = d, min_total_abundance = t` is
#'     `prevalence = p, detection = d, total = t`, on counts and (but
#'     `total`) with `use_counts = FALSE` on relative abundances;
#'     `min_sample_abundance = m` alone is `detection = m`. Its default,
#'     `prev_detection_threshold = 1` on counts, is the default here.
#'     `names_only = TRUE` is `value = "names"`.
#'   * phyloseq's `filter_taxa()` with genefilter's `kOverA(k, A)` and
#'     `pOverA(p, A)` counts the values **above** `A`: for counts, they
#'     are `detection = A + 1` with `prevalence = k` or `p` (`pOverA()`
#'     leaves `NA`s out of the fraction's denominator; here every sample
#'     counts). `filter_taxa(prune = FALSE)` is `value = "logical"`.
#'   * microbiome's `core_members(x, detection = d, prevalence = p)` is
#'     strict in both: for counts, `detection = d + 1, prevalence =
#'     floor(p * n) + 1` (samples). With `include.lowest = TRUE`, both are
#'     inclusive: `detection = d, prevalence = p` (for `d` above 0).
#'   * QIIME 2's `feature-table filter-features --p-min-samples k
#'     --p-min-frequency f` is `prevalence = k, total = f`, and
#'     `filter-features-conditionally --p-abundance a --p-prevalence p` is
#'     `detection = a, prevalence = p` (for `p` below 1). QIIME 1's
#'     `filter_otus_from_otu_table.py --min_count_fraction f` (Bokulich et
#'     al.'s 0.00005) is `total = f`.
#'   * edgeR's `filterByExpr(min.count, min.total.count = t)` asks for a
#'     total count of `t` (`total = t`) beside a CPM in the smallest group's
#'     number of samples (see `edger(filter = TRUE)`).
#'   * phyloseq's `filter_taxa(x, function (x) sum(x) > t)` is `total = t +
#'     1` on counts; its tutorial's `filter_taxa(x, function (x) mean(x) >
#'     1e-5)` on relative abundances is `total = 1e-5` on them.
#'   * ANCOM-BC's `prv_cut = p` is `prevalence = p`; its `lib_cut`, which
#'     drops samples, is `x[rowSums(x) >= lib_cut, ]` after the filter.
#'   * [core_features()] and [core_abundance()] read `detection` and
#'     `prevalence` by the same rule; only `prevalence`'s default differs
#'     (`0.5` there, at least half of the samples: a core needs a majority,
#'     where a filter keeps anything observed). The features
#'     `filter_features()` keeps are those `core_features()` calls core
#'     with the same arguments, unless a sample's values are all 0
#'     (`core_features()` leaves such samples out of the count).
#'
#' @section Same names in other packages:
#' QIIME 2 has `qiime feature-table filter-features`; phyloseq has
#' `filter_taxa()`, microViz `tax_filter()`, mia `subsetByPrevalent()`:
#' none is masked.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('mcmurdie2013', 'microbiome_package', 'bolyen2019', 'bokulich2013')`
#'
#' @seealso [core_features()], for the prevalence and abundance of every
#'   feature; [count_rollup()], [prune_tree()], [rarefy()].
#'
#' @export
#' @examples
#'     # Four body sites (rows) and six genera (columns).
#'     ex_counts
#'
#'     # At least 30% of the community in some sample.
#'     filter_features(ex_counts, detection = 0.3)
#'
#'     # Non-zero in at least 75% of the samples.
#'     filter_features(ex_counts, prevalence = 0.75)
#'
#'     # At least 5% of the community in at least 2 samples.
#'     x <- filter_features(ex_counts, detection = 0.05, prevalence = 2)
#'     attr(x, 'rule')
#'
#'     # The same features, with the rest pooled: totals are kept.
#'     x <- filter_features(ex_counts, detection = 0.05, prevalence = 2, other = TRUE)
#'     all.equal(rowSums(x), rowSums(ex_counts))
#'
#'     # Which features have at least 50 reads in at least 2 samples.
#'     filter_features(ex_counts, detection = 50, prevalence = 2, value = 'logical')
#'
#'     # More than 200 reads in some sample, and present in all four:
#'     # two abundance thresholds, two calls.
#'     filter_features(filter_features(ex_counts, detection = 201), prevalence = 4)
#'
#'     # At least 250 reads in all (QIIME 2's --p-min-frequency 250).
#'     # total = 2 drops the singletons.
#'     filter_features(ex_counts, total = 250)
#'
#'     # At least 10% of all the reads, and present in at least 3 samples
#'     # (Bokulich et al. 2013 used total = 0.00005, 0.005%).
#'     filter_features(ex_counts, total = 0.1, prevalence = 3)
#'
#'     # Proportions summing to more than 0.3 over the samples, in at least
#'     # 2 samples: on relative abundances, a share of the n samples' total.
#'     p <- ex_counts / rowSums(ex_counts)
#'     filter_features(p, total = 0.3 / nrow(p), prevalence = 2)
#'
#'     # At least 30% of the community in at least half of the samples of
#'     # at least one group.
#'     groups  <- c('oral', 'oral', 'skin', 'gut')
#'     res     <- shared_features(ex_counts, groups, detection = 0.3, prevalence = 0.5)
#'     ex_counts[, rowSums(attr(res, 'presence')) > 0]
#'
#'     # Samples as columns.
#'     filter_features(t(ex_counts), detection = 0.3, margin = 2)
#'
filter_features <- function (
    counts, detection = 0, prevalence = 1, total = 0, other = FALSE,
    value = 'table', margin = 1L, cpus = n_cpus() ) {
  mieco_begin('filter_features')

  orig    <- counts
  in_tree <- attr(counts, 'tree', exact = TRUE)
  env     <- environment()
  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  value <- ff_choice(value, c('table', 'logical', 'names'), 'value')
  if (!(isTRUE(other) || isFALSE(other)))
    stop_input('`other` must be TRUE or FALSE.', arg = 'other')

  # One rule for `detection`, `prevalence` and `total` (R/feature_rule.r).
  detection  <- fr_detection(detection)
  prevalence <- fr_prevalence(prevalence)
  total      <- fr_total(total)
  frac  <- fr_frac(detection)
  tfrac <- fr_frac(total)
  if (frac || tfrac) norm_gate(norm_record(counts), 'percent')


  #--------------------------------------------------------
  # The table's values: numbers; NA is not detected.
  #--------------------------------------------------------
  pkg <- get_matrix_package(counts)
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- stored_values(counts)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (any(is.infinite(vals)))
    stop_input('`counts` must not contain infinite values.', arg = 'counts')
  if ((frac || tfrac) && any(vals < 0, na.rm = TRUE))
    stop_input(
      '`counts` must not contain negative values with a fractional ',
      if (frac) '`detection` (a share of each sample\'s total).'
      else '`total` (a share of the table\'s total).', arg = 'counts' )
  work <- if (anyNA(vals)) ff_zero_na(counts, pkg) else counts

  n    <- count_samples(counts, margin)$n
  dn   <- switch(pkg, base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames)
  fnames <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])


  #--------------------------------------------------------
  # Each feature's samples at or above `detection` (above
  # 0 for 0), the same for any `cpus`.
  #--------------------------------------------------------
  need <- fr_need(prevalence, n)
  st <- .Call(
    C_feature_prevalence, work, margin, if (frac) NORM_PERCENT else NORM_NONE,
    integer(n), 1L, fr_cut(detection), numeric(0), cpus )
  keep <- as.vector(st$n_present[1L, , 1L] >= need)

  # Each feature's sum, in the table's units (a second pass only when the
  # first was in shares).
  if (total > 0) {
    sums <- if (!frac) st$sum else .Call(
      C_feature_prevalence, work, margin, NORM_NONE, integer(n), 1L, 0,
      numeric(0), cpus )$sum
    keep <- keep & fr_total_keep(as.vector(sums), total)
  }

  rule <- fr_text(detection, prevalence, n, total)

  if (!any(keep))
    fr_empty_warning(
      'No feature of `counts` passes the filter', rule, vals,
      detection >= 1 || total >= 1 )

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
# A data frame `x` (samples on `margin`) with the features `keep`, and
# "Other" (each sample's sum of the others) when `other`.
#------------------------------------------------------------------------------
ff_data_frame <- function (x, margin, keep, other) {
  if (margin == 1L) {
    out <- x[, keep, drop = FALSE]
    if (other) out[['Other']] <- ff_other(as.matrix(x[, !keep, drop = FALSE]), 1L)
  }
  else {
    out <- x[keep, , drop = FALSE]
    if (other) {
      row <- as.data.frame(as.list(ff_other(as.matrix(x[!keep, , drop = FALSE]), 2L)))
      names(row) <- names(x)
      rownames(row) <- 'Other'
      out <- rbind(out, row)
    }
  }
  out
}



# Each sample's sum of the features dropped, `m`, by name. (The core's sums, the
# same on every platform.)
ff_other <- function (m, margin) {
  if (margin == 2L) m <- t(m)
  stats::setNames(core_row_sums(m), rownames(m))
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
        o   <- ff_other(m[, !keep, drop = FALSE], 1L)
        out <- cbind(out, Other = o)
      }
    }
    else {
      out <- m[keep, , drop = FALSE]
      if (other) {
        o   <- ff_other(m[!keep, , drop = FALSE], 2L)
        out <- rbind(out, Other = o)
      }
    }
    out <- unclass(out)
    attributes(out) <- attributes(out)[c('dim', 'dimnames')]
    if (pkg == 'base') return (out)

    x@x        <- as.vector(out)
    x@Dim      <- dim(out)
    x@Dimnames <- dimnames(out) %||% list(NULL, NULL)
    x@factors  <- list()
    return (x)
  }

  # Sparse: the stored entries as 1-based triplets (row, column, value).
  if (pkg == 'slam') {
    ri <- x$i; cj <- x$j; v <- x$v
    nr <- x$nrow; nc <- x$ncol; dn <- x$dimnames %||% list(NULL, NULL)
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
    sums <- vapply(split(v[!in_k], s[!in_k]), core_sum, 0)
    nz   <- is.na(sums) | sums != 0
    os   <- as.integer(names(sums))[nz]
    ov   <- unname(sums[nz])
    storage.mode(ov) <- typeof(v)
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
