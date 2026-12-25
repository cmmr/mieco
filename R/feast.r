# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# feast() is written from the FEAST paper (Shenhav et al. 2019, Methods and
# the Supplementary Note on the EM derivation) and FEAST's README and Rd
# files only. FEAST's code is CC BY-NC-SA 4.0 and was not read. The EM is in
# src/core/feast.c; see plans/source_tracking.md.



#' Microbial source tracking (FEAST)
#'
#' Estimates what share of each **sink** sample's community came from each
#' **source**, and from an **unknown** source, by FEAST's
#' expectation-maximization (Shenhav et al. 2019): a maximum-likelihood fit
#' of the sink as a mixture of the sources, re-estimating the sources'
#' distributions together with the mixing proportions.
#'
#' @inheritParams sourcetracker
#'
#' @param sources  Each sample's source environment: a vector with one
#'        value per sample (matched by name when both are named), or the
#'        name of a column of `data`. **`NA` marks a sink.** Every other
#'        sample is a source; with `environments = TRUE`, samples with the
#'        same label are pooled into one source. To leave a sample out
#'        altogether, remove it from `counts`.
#'
#' @param environments  Pool the source samples of each environment (the
#'        values of `sources`) into one source, by summing their counts.
#'        Default: `FALSE`: each source sample is a source of its own, as in
#'        FEAST.
#'
#' @param depth  Rarefy every sample (sources and sinks) to this many reads
#'        first, or `NULL` (the default) not to rarefy. A source sample with
#'        fewer reads is an error; sinks with fewer are left out, with a
#'        warning.
#'
#' @param max_iters  The most EM iterations for each sink. Default: `1000`,
#'        as FEAST's `EM_iterations`.
#'
#' @param tol  The EM stops when the log-likelihood rises by less than this
#'        per iteration (checked every 10 iterations). Default: `1e-6`,
#'        FEAST's convergence threshold.
#'
#' @param seed  Random seed for the rarefaction (used only with `depth`):
#'        any integer. Default: `0`.
#'
#' @param split  To track the sources separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Each level's sinks are then traced to
#'        the sources of the same level (as with FEAST's
#'        `different_sources_flag`), which must have both; sources without a
#'        level are left out. The plot has a panel per level. See "Splitting
#'        other analyses" below, and [mieco_split]. `NULL` (the default) for
#'        one analysis of all the samples.
#'
#' @return A numeric matrix, a mieco result of kind `source` (class
#'   `c("mieco", "matrix", "array")`; see [mieco]), as [sourcetracker()]'s:
#'   one row per sink, and one column per source, then `"Unknown"`. Each
#'   row holds the sink's estimated mixing proportions, and sums to 1. The
#'   sources are the source samples, in the order of `counts`, named by
#'   sample; with `environments = TRUE`, the environments (in the order of
#'   `levels(sources)` for a factor, otherwise sorted by name in the C
#'   locale).
#'
#'   Attributes:
#'   \describe{
#'     \item{`n_iters`}{The EM iterations run for each sink.}
#'     \item{`converged`}{For each sink, whether the EM stopped by `tol`
#'       (`FALSE`: it reached `max_iters`).}
#'     \item{`log_lik`}{Each sink's log-likelihood at the estimates: of the
#'       sink and the sources together, multinomial coefficients included.}
#'     \item{`method`}{`"feast"`.}
#'   }
#'
#'   It is still a matrix: `x[, "Unknown"]`, `rowSums(x)` and
#'   `barplot(t(x))` work as for any other. `plot()` draws the usual stacked
#'   bar chart, with [plot_bar()] (see [source_plots]); `as.data.frame(x,
#'   part = "fit")` gives the attributes as a table.
#'
#' @details
#' **The model** (Shenhav et al. 2019). A sink \eqn{x} (counts \eqn{x_j} of
#' features \eqn{j}, \eqn{C} reads) is a draw from a mixture of \eqn{K}
#' known sources and one unknown source: \eqn{x \sim
#' \mathrm{Multinomial}(C, \beta)}, \eqn{\beta_j = \sum_i \alpha_i
#' \gamma_{ij}}, with mixing proportions \eqn{\alpha} (summing to 1) and
#' each source's true distribution \eqn{\gamma_i}. Each known source was
#' itself observed as a sample, \eqn{y_i \sim \mathrm{Multinomial}(C_i,
#' \gamma_i)}, so its distribution is estimated from both its own reads and
#' the sink's. The EM alternates
#' \deqn{p(i \mid j) = \alpha_i\gamma_{ij} / \textstyle\sum_k
#'   \alpha_k\gamma_{kj},}
#' \deqn{\alpha_i \leftarrow \textstyle\sum_j x_j\,p(i \mid j) / C, \quad
#'   \gamma_{ij} \leftarrow (x_j\,p(i \mid j) + y_{ij}) /
#'   \textstyle\sum_j (x_j\,p(i \mid j) + y_{ij}),}
#' the unknown source having no \eqn{y} term. It stops when the
#' log-likelihood rises by less than `tol` per iteration (the paper's
#' threshold doesn't say of what), or after `max_iters` iterations. The
#' likelihood, whose logarithms cost far more than the EM's steps, is checked
#' every 10 iterations (and at `max_iters`), so `n_iters` is a multiple of
#' 10 unless it reached `max_iters`. Each sink is fitted on its own.
#'
#' **The start.** The paper doesn't give one. mieco starts from equal
#' proportions (\eqn{1/(K+1)} each) and the sources' observed distributions
#' \eqn{y_i/C_i}. The unknown source starts as the sink's reads that the
#' known sources can't account for: the mixture of the sources' observed
#' distributions that best fits the sink (with the distributions held fixed)
#' gives each feature an expected count, and the unknown source starts as
#' the reads above that by more than three standard deviations (of the
#' sink's sampling and of the sources' estimates), normalised; every read of
#' a feature no source has counts. Without such reads the unknown source
#' starts, and stays, at 0 (and the known sources at \eqn{1/K} each). EM
#' keeps a distribution at 0 wherever it starts at 0, so the unknown source
#' can only take the features where it starts. (The model's likelihood is
#' highest with everything from the unknown source, whose distribution is
#' free; the start keeps it to what the sources can't explain. In simulated
#' mixtures this start recovered the known proportions far better than an
#' unknown source started from the sink's excess over an equal mixture of
#' the sources, which credits the unknown source with sampling noise.)
#'
#' **The unknown source is a lower bound where it resembles the known
#' ones.** Reads that the known sources could have given are credited to
#' them. In simulated mixtures the unknown source's share was recovered to
#' about 0.02 when it was distinct, and was underestimated by about 0.09 to
#' 0.14 on average when it shared 30% to 60% of its composition with the
#' known sources.
#'
#' **Sinks, sources and the unknown source.** A *sink* is a community whose
#' origins are in question; the *sources* are samples of where it may have
#' come from. The model assumes that a sink is a mixture of its sources (and
#' the unknown); it is not when communities change after they arrive, which
#' Shenhav et al. discuss. In their simulations, FEAST estimated the
#' unknown source better than SourceTracker, which tended to underestimate
#' it.
#'
#' **Sources as samples or as environments.** As in FEAST, each source
#' sample is a source of its own: a source's proportion is that sample's
#' share, and the share of an environment is the sum over its samples
#' (`rowsum(t(x), env)`). With `environments = TRUE` the samples of each
#' environment are pooled first, which treats them as draws from one
#' distribution.
#'
#' **Rarefaction.** FEAST rarefies each sink and its sources to the smallest
#' depth among them by default (its `COVERAGE`); mieco doesn't rarefy unless
#' `depth` is given, so that results are deterministic. With `depth`, each
#' sample is rarefied as [rarefy()] would rarefy it (`rarefy(counts, depth,
#' seed = seed)`), and the result is the same for any `cpus`.
#'
#' **The stacked bar chart.** `plot(x)` draws one bar per sink, divided by
#' source, with the unknown in grey.
#'
#' @inheritSection documentation Input Types
#'
#' @section Differences from FEAST:
#' * One `sources` vector, with `NA` for sinks, replaces FEAST's `Env`,
#'   `SourceSink` and `id` metadata columns. Every sink is tracked against
#'   the same sources; FEAST's `different_sources_flag` (each sink with its
#'   own sources) is `split`: a column with one value for the sinks and the
#'   sources that belong together.
#' * No rarefaction unless `depth` is given (FEAST rarefies to the smallest
#'   depth by default), and the result is deterministic.
#' * The EM stops at `tol` as well as at `max_iters` (FEAST's
#'   `EM_iterations`).
#' * mieco's own start (above). Results therefore differ from FEAST's,
#'   which also vary from run to run; in simulated mixtures both recovered
#'   the true proportions about equally well.
#' * Counts must be whole numbers.
#'
#' @section Same names in other packages:
#' FEAST's package (cozygene/FEAST on GitHub, not on CRAN) exports
#' `FEAST()`, the same method. See [sourcetracker()] for SourceTracker.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('shenhav2019')`
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Two source environments, three samples of each, and three sinks:
#'     # a mix of soil and water, mostly soil, and mostly something else.
#'     soil  <- c(300, 200, 100, 50, 0, 0, 0, 0)
#'     water <- c(0, 0, 50, 100, 200, 300, 0, 0)
#'     other <- c(0, 0, 0, 0, 0, 0, 300, 350)
#'     counts <- rbind(
#'       soil1  = soil + c(10, 0, 5, 0, 0, 0, 0, 0),
#'       soil2  = soil + c(0, 20, 0, 5, 0, 0, 0, 0),
#'       soil3  = soil,
#'       water1 = water + c(0, 0, 0, 0, 10, 0, 0, 0),
#'       water2 = water + c(0, 0, 0, 10, 0, 20, 0, 0),
#'       water3 = water,
#'       mix    = soil + water,
#'       soily  = 3 * soil + water,
#'       novel  = soil + 5 * other )
#'     sources <- c(rep('soil', 3), rep('water', 3), NA, NA, NA)
#'
#'     # Each source sample a source of its own, as in FEAST.
#'     fe <- feast(counts, sources)
#'     fe
#'
#'     # The share of each environment: the sums over its samples.
#'     rowsum(t(fe), c(sources[1:6], 'Unknown'))
#'
#'     # Or the environments pooled first.
#'     fe <- feast(counts, sources, environments = TRUE)
#'     plot(fe)
feast <- function (
    counts, sources, data = NULL, margin = 1L, environments = FALSE,
    depth = NULL, max_iters = 1000L, tol = 1e-6, seed = 0L,
    split = NULL, cpus = n_cpus() ) {
  mieco_begin('feast')
  if (!is.null(split)) return (split_run(environment()))

  if (missing(sources)) sources <- NULL
  feast_fit(environment())$result
}



# feast() for the tests: returns list(result, trace, counts): each sink's
# log-likelihood at the start and at every check (NA after the iterations
# between checks), and the table the EM used (rarefied with `depth`).
feast_details <- function (
    counts, sources, data = NULL, margin = 1L, environments = FALSE,
    depth = NULL, max_iters = 1000L, tol = 1e-6, seed = 0L, cpus = n_cpus() ) {

  if (missing(sources)) sources <- NULL
  feast_fit(environment(), details = TRUE)
}



feast_fit <- function (env, details = FALSE) {

  inp     <- source_counts(env)
  counts  <- inp$counts
  margin  <- inp$margin
  n       <- inp$n
  samples <- inp$samples


  #--------------------------------------------------------
  # Settings.
  #--------------------------------------------------------
  environments <- env$environments
  if (!is.logical(environments) || length(environments) != 1L || is.na(environments))
    stop_input('`environments` must be TRUE or FALSE.', arg = 'environments')

  depth <- env$depth
  if (!is.null(depth)) {
    if (!is.numeric(depth) || length(depth) != 1L || is.na(depth) || depth %% 1 != 0 ||
        depth < 1 || depth > .Machine$integer.max)
      stop_input('`depth` must be a single positive integer, or NULL for no rarefaction.', arg = 'depth')
    depth <- as.integer(depth)
  }

  max_iters <- env$max_iters
  if (!is.numeric(max_iters) || length(max_iters) != 1L || is.na(max_iters) ||
      max_iters %% 1 != 0 || max_iters < 1 || max_iters > 1e8)
    stop_input('`max_iters` must be a single integer from 1 to 1e8.', arg = 'max_iters')
  max_iters <- as.integer(max_iters)

  tol <- env$tol
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || !is.finite(tol) || tol <= 0)
    stop_input('`tol` must be a single positive number.', arg = 'tol')
  tol <- as.double(tol)


  #--------------------------------------------------------
  # Sources and sinks.
  #--------------------------------------------------------
  lab  <- source_labels(env, samples, n)
  envs <- attr(lab, 'envs')
  sample_names <- if (is.null(samples)) as.character(seq_len(n)) else samples

  src_rows  <- which(!is.na(lab))
  sink_rows <- which(is.na(lab))
  if (length(sink_rows) == 0L)
    stop_input('`sources` has no sinks (NA values): give each sink NA.', arg = 'sources')

  if (environments) {
    cols    <- envs
    src_idx <- match(lab, envs) - 1L
  }
  else {
    cols    <- sample_names[src_rows]
    src_idx <- rep(NA_integer_, n)
    src_idx[src_rows] <- seq_along(src_rows) - 1L
  }
  src_idx[is.na(src_idx)] <- -1L
  K <- length(cols)
  if ('Unknown' %in% cols)
    if (environments) unknown_source_error() else unknown_source_error('the sample')


  #--------------------------------------------------------
  # Depths, and rarefaction.
  #--------------------------------------------------------
  sums <- sample_sums(counts, margin)
  if (any(sums > .Machine$integer.max))
    stop_input('A sample has more than 2^31 - 1 reads.', arg = 'counts')

  if (!is.null(depth)) {
    low <- src_rows[sums[src_rows] < depth]
    if (length(low))
      stop_input(
        sprintf(
          '%d source sample%s %s fewer than `depth` (%d) reads (the shallowest has %s): %s',
          length(low), if (length(low) == 1) '' else 's', if (length(low) == 1) 'has' else 'have',
          depth, format(min(sums[low])), name_list(sample_names[low]) ),
        arg = 'depth', samples = sample_names[low] )

    if (is.matrix(counts)) {
      if (!is.double(counts)) counts[] <- as.double(counts)
    }
    else if (inherits(counts, 'simple_triplet_matrix')) {
      if (!is.double(counts$v)) counts$v <- as.double(counts$v)
    }
    counts <- .Call(C_rarefy, counts, depth, env$seed, margin, env$cpus)
    sums   <- pmin(sums, depth)
  }

  src_sums <- vapply(seq_len(K), function (i) sum(sums[src_idx == i - 1L]), 0)
  if (any(src_sums == 0)) {
    bad <- cols[src_sums == 0]
    stop_input(
      'Source', if (length(bad) == 1) ' ' else 's ', name_list(bad),
      if (length(bad) == 1) ' has' else ' have', ' no reads.', arg = 'sources' )
  }

  low <- if (is.null(depth)) sums[sink_rows] == 0 else sums[sink_rows] < depth
  if (any(low)) {
    why <- if (is.null(depth)) 'no reads' else sprintf('fewer than `depth` (%d) reads', depth)
    if (all(low))
      stop_input(
        sprintf('Every sink has %s.', why),
        arg = if (is.null(depth)) 'counts' else 'depth', samples = sample_names[sink_rows] )
    warn_sinks_dropped(sample_names[sink_rows][low], why)
    sink_rows <- sink_rows[!low]
  }


  #--------------------------------------------------------
  # Fit.
  #--------------------------------------------------------
  res <- .Call(
    C_feast, counts, margin, src_idx, K, sink_rows - 1L, max_iters, tol,
    details, env$cpus )

  rows <- sample_names[sink_rows]
  out  <- res$alpha
  dimnames(out) <- list(rows, c(cols, 'Unknown'))
  attr(out, 'n_iters')   <- stats::setNames(res$n_iters, rows)
  attr(out, 'converged') <- stats::setNames(res$converged, rows)
  attr(out, 'log_lik')   <- stats::setNames(res$log_lik, rows)
  attr(out, 'method')    <- 'feast'
  out <- new_mieco(out, 'source', base = c('matrix', 'array'))

  if (!details) return (list(result = out))

  trace <- lapply(seq_along(rows), function (k) res$trace[seq_len(res$n_iters[[k]] + 1L), k])
  names(trace) <- rows
  list(result = out, trace = trace, counts = counts)
}
