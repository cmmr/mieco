# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Interpolated and extrapolated Hill numbers (iNEXT-style), of abundance and
# incidence data, written from the papers in a clean room: Chao et al. (2014,
# 2023), Colwell et al. (2012), Chao & Jost (2012), Chao, Wang & Jost (2013)
# and Hsieh, Ma & Chao (2016). iNEXT (GPL) was run only for its outputs. The
# computations are in src/core/hill_extrapolation.c; the bootstrap's binomial and
# multinomial draws in src/rng_binomial.c (ported from NumPy). See
# plans/hill_extrapolation.md and plans/hill_incidence.md.


#' Interpolated and extrapolated Hill numbers
#'
#' Diversity grows with sequencing depth, so samples of unequal depth can't
#' be compared directly. `hill_extrapolation()` gives each sample's Hill
#' numbers of order \eqn{q = 0, 1, 2} (richness, Shannon diversity and
#' Simpson diversity) at a range of depths, by **rarefaction**
#' (interpolation) below the sample's size and **extrapolation** above it,
#' with the **sample coverage** at each depth and the **asymptotic**
#' estimates (Chao et al. 2014), as `iNEXT::iNEXT()` does.
#' `hill_standardize()` gives the Hill numbers of every sample at one
#' common depth or, by default, one common coverage (as
#' `iNEXT::estimateD()`): values that can be compared, and tested with
#' `alpha_test()`.
#'
#' With `incidence = TRUE`, the same is done for **incidence data**: each
#' group of samples (`groups`) is one assemblage, its samples are the
#' sampling units, and only which features each sample holds matters (see
#' "Incidence data").
#'
#' @param split  To estimate the curves separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The plot has a panel per level.
#'        (`data` is then needed without `incidence` too.) See "Splitting
#'        other analyses" below, and [mieco_split]. `NULL` (the default) for
#'        one analysis of all the samples.
#'
#' @section Rarefaction, extrapolation and coverage:
#' For a sample of \eqn{n} observations with \eqn{f_k} features seen
#' \eqn{k} times:
#'
#' * **Rarefaction** to \eqn{m < n}: the expected Hill number of a random
#'   subsample of \eqn{m} of the observations (Chao et al. 2014, Table 1):
#'   richness \eqn{S_{obs} - \sum_i \binom{n - X_i}{m} / \binom{n}{m}} (as
#'   [rarefaction_curve()]), Shannon diversity from the expected frequency
#'   counts of the subsample, and Simpson diversity \eqn{1 / [1/m + (m-1)/m
#'   \sum_i X_i (X_i - 1) / (n (n - 1))]}.
#' * **Extrapolation** to \eqn{n + m^*}: richness \eqn{S_{obs} + \hat f_0
#'   [1 - (1 - f_1 / (n \hat f_0 + f_1))^{m^*}]}, with Chao1's \eqn{\hat
#'   f_0}; Shannon diversity \eqn{D_{obs} + (\hat D - D_{obs}) [1 - (1 -
#'   \hat\beta)^{m^*}]} (Chao et al. 2023, Table 2), from the observed and
#'   asymptotic \eqn{\hat D}, with \eqn{\hat\beta = (D_{obs} - D(n - 1))
#'   / (\hat D - D(n - 1))}, so that the curve passes through the rarefied
#'   value at \eqn{n - 1} (for richness, this \eqn{\hat\beta} is
#'   \eqn{f_1 / (n \hat f_0 + f_1)}); Simpson diversity as for rarefaction,
#'   with \eqn{n + m^*} for \eqn{m}.
#' * **Sample coverage**, the share of the community's individuals that
#'   belong to features seen in a sample of that depth (Chao & Jost 2012),
#'   by its rarefied and extrapolated estimates, with Chao et al.'s (2014,
#'   Eq. 12) estimate at \eqn{n}.
#' * **Asymptotes**, the estimates for a complete sample: Chao1 (bias
#'   corrected), \eqn{\exp(\hat H)}, and \eqn{n (n - 1) / \sum_i X_i (X_i -
#'   1)}.
#'
#' Between two whole depths (when a coverage level falls between them),
#' every value is the straight line between its values at those depths, as
#' in iNEXT.
#'
#' **Reliability:** richness can be extrapolated reliably to about twice the
#' sample's size; Shannon and Simpson diversity, if the data aren't too
#' sparse, to their asymptotes (Chao et al. 2014). `max_depth` beyond twice
#' a sample's size is allowed, but read richness there with care.
#'
#' @section Incidence data:
#' With `incidence = TRUE`, each group of samples is one assemblage, and its
#' samples are **sampling units**, scored only for which features they hold
#' (iNEXT's `datatype = "incidence_raw"`; Chao et al. 2014, Colwell et al.
#' 2012). This estimates the **gamma diversity** of a body site, treatment
#' arm or habitat, and asks whether enough subjects were sampled: how many
#' features the group's population holds, compared between groups at an
#' equal number of samples or an equal coverage. Read depth enters only
#' through detection.
#'
#' For a group of \eqn{T} samples in which feature \eqn{i} is found in
#' \eqn{Y_i} (its incidence frequency), with \eqn{U = \sum_i Y_i}
#' incidences and \eqn{Q_k} features found in \eqn{k} samples, every
#' estimate above holds with \eqn{T} for the number of observations
#' \eqn{n} and the \eqn{Y_i} for the counts, except that diversity is of the
#' **relative incidences** \eqn{Y_i / U}:
#'
#' * Rarefaction to \eqn{t < T} samples: richness \eqn{S_{obs} - \sum_i
#'   \binom{T - Y_i}{t} / \binom{T}{t}} (as [species_accumulation()]'s exact
#'   curve), and Shannon and Simpson diversity of the expected incidence
#'   counts of \eqn{t} samples, whose total is \eqn{tU/T}.
#' * Extrapolation to \eqn{T + t^*} samples: as above, with Chao2's
#'   \eqn{\hat Q_0 = \frac{T - 1}{T} Q_1^2 / (2 Q_2)} for Chao1's
#'   \eqn{\hat f_0}.
#' * **Sample coverage** is the share of the assemblage's incidences that
#'   belong to features found in \eqn{t} samples: \eqn{1 - \frac{Q_1}{U}
#'   \frac{(T - 1) Q_1}{(T - 1) Q_1 + 2 Q_2}} at \eqn{T}.
#' * Asymptotes: Chao2 (as [species_pool()]'s), the entropy estimator of
#'   Chao et al. (2014, Appendix H) and \eqn{(1 - 1/T) U^2 / \sum_i Y_i (Y_i -
#'   1)}.
#'
#' The bootstrap draws each feature's incidence frequency independently,
#' \eqn{Y_i^* \sim \text{Binomial}(T, \hat\pi_i)}, from the observed
#' features' incidence probabilities, adjusted for coverage, and Chao2's
#' undetected ones (a replicate with no incidences at all counts as no
#' diversity and no coverage).
#'
#' The depth arguments (`depths`, `max_depth`, `n_depths`, `depth`) count
#' samples here, and richness can be extrapolated reliably to about twice
#' the group's number of samples. An empty sample in a group is a sampling
#' unit with no incidences; a group of one sample gives only its observed
#' values, and a group with no incidences none (each with a warning).
#' Samples whose group is `NA` are left out.
#'
#' @section Equal depth or equal coverage:
#' Comparing samples at an equal **depth** says how diverse equally large
#' samples would be; comparing them at an equal **coverage** compares
#' equally *complete* samples, which Chao & Jost (2012) recommend: a more
#' diverse community needs more observations to reach the same coverage,
#' and comparing at equal depth understates its difference from a less
#' diverse one. `hill_standardize()` uses coverage unless you give
#' `depth`; its default coverage, the smallest among the samples
#' extrapolated to twice their size, is as far as every sample can be
#' extrapolated reliably.
#'
#' @section Confidence intervals:
#' With `n_bootstraps > 0`, each estimate gets a bootstrap standard error and the
#' interval estimate \eqn{\pm z_{(1 + \text{conf\_level})/2}} SE (Chao et
#' al. 2014, Appendix G): `n_bootstraps` times, a sample of the same size is drawn
#' from the estimated community (the observed features, with their
#' relative abundances adjusted for coverage, plus Chao1's undetected
#' ones), and every estimate is recomputed from it. At a fixed coverage,
#' each bootstrap sample's own depth for that coverage is used. Lower
#' limits stop at 0 (and the asymptotic richness's at the observed
#' richness), and coverage limits at 0 and 1, as in iNEXT.
#'
#' Replicate \eqn{b} of sample \eqn{i} has its own random stream, from
#' `seed`, so the results are the same for any `cpus`. The cost grows with
#' `n_bootstraps + 1` and with the number of depths (`n_depths`): set `n_bootstraps = 0`
#' for estimates alone.
#'
#' @section Differences from iNEXT:
#' * **The estimates** equal iNEXT 3.0.2's to rounding, including Shannon
#'   diversity beyond the sample's size, which iNEXT 3 (and mieco) take
#'   from Chao et al. (2023) rather than Chao et al.'s (2014) Eq. 10c.
#' * **The bootstrap** draws from mieco's own random streams, so standard
#'   errors and intervals agree with iNEXT's only within Monte Carlo error.
#'   The asymptotes' intervals use the same `n_bootstraps` replicates as the
#'   curves; iNEXT's always use 100 (whatever `nboot`).
#' * **Coverage-based depths** are found exactly; iNEXT finds them by a
#'   numerical search, which leaves its depths (and its estimates there)
#'   off by about \eqn{10^{-5}}. Where coverage is flat over a range of
#'   depths, mieco takes the smallest, and gives one row; iNEXT's search
#'   lands anywhere in the range, and repeats the row.
#' * With `depths`, each sample's own size is added (iNEXT also adds
#'   \eqn{n - 1} and \eqn{n + 1}). With `n_depths` below 4, iNEXT's grid
#'   differs.
#' * \eqn{q \in \{0, 1, 2\}}, and the results' shapes (below).
#'   `hill_standardize()` holds coverage equal by default; `estimateD()`
#'   holds depth equal (`base = "size"`).
#' * **Incidence data** come as the samples \eqn{\times} features table and
#'   `groups`, not as iNEXT's `incidence_freq` vectors or `incidence_raw`
#'   matrices; the tables' columns are named `group` and `units`, where
#'   iNEXT has `Assemblage` and `t`. iNEXT's Simpson asymptote for incidence
#'   data comes from a numerical evaluation, up to about \eqn{2 \times
#'   10^{-7}} off the closed form mieco uses, and is a large finite number
#'   where mieco's is `Inf` (every feature in one sample). iNEXT stops
#'   with an error for groups of one or two samples; mieco gives the
#'   observed values of one sample, and every estimate for two.
#'
#' @section Same names in other packages:
#' None. The same estimates: `iNEXT::iNEXT()`, `iNEXT::estimateD()`,
#' `iNEXT::DataInfo()`, `iNEXT::ChaoRichness()`, `iNEXT::ChaoShannon()` and
#' `iNEXT::ChaoSimpson()`.
#'
#' @inheritParams documentation
#' @inheritParams rarefaction_curve
#'
#' @param counts  A count table (samples \eqn{\times} features) of whole
#'        numbers; see **Input Types**. Each sample is one assemblage. With
#'        `incidence = TRUE`, any non-negative numbers: only whether a value
#'        is above 0 matters.
#'
#' @param incidence  `FALSE` (the default) for abundance data, each
#'        sample's observations; `TRUE` for incidence data, each group of
#'        samples one assemblage and its samples the sampling units (see
#'        "Incidence data").
#'
#' @param groups  With `incidence = TRUE`: each sample's group, the
#'        assemblages. The name of a column of `data`, or a vector with one
#'        value per sample (matched by name when both are named). Samples
#'        whose group is `NA` are left out. Default: `NULL`, all samples in
#'        one group (`"all"`).
#'
#' @param data  A data frame of sample metadata (matched to the samples by
#'        row name, else in order), when `groups` names one of its columns.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param q  The orders of the Hill numbers: any of `0` (richness), `1`
#'        (Shannon diversity) and `2` (Simpson diversity). Default:
#'        `c(0, 1, 2)`. Shannon diversity costs the most.
#'
#' @param depths  The depths to compute the curves at, for every sample:
#'        whole numbers of at least 1 (numbers of samples, with `incidence =
#'        TRUE`). Each sample's own size is added.
#'        Default: `NULL`, `n_depths` depths from 1 to `max_depth` (see
#'        "The depths").
#'
#' @param max_depth  The largest depth: `NULL` (the default) for twice each
#'        sample's size, or a whole number for the same for all samples.
#'        With `depths`, larger depths are dropped.
#'
#' @param n_depths  The number of depths in the default grid, a whole number
#'        of at least 2. Default: `40`.
#'
#' @param n_bootstraps  The number of bootstrap replicates for the standard errors
#'        and intervals, a whole number; `0` for none. Default: `50`.
#'
#' @param conf_level  The confidence level of the intervals, between 0 and 1.
#'        Default: `0.95`.
#'
#' @param seed  An integer seed for the bootstrap. Default: `0`.
#'
#' @return
#' `hill_extrapolation()`: a list, a mieco result (see [mieco]) of kind
#' `hill_extrapolation` that [plot_curve()] draws
#' ([hill_extrapolation_plots]), of four data frames, with attributes `conf_level`, `n_bootstraps` and `incidence`
#' (`TRUE` or `FALSE`):
#' * `size`: the curves by depth (iNEXT's `size_based`), with columns
#'   `sample`, `q`, `depth`, `method` (`"rarefaction"`, `"observed"` or
#'   `"extrapolation"`), `estimate`, `lower`, `upper`, `coverage`,
#'   `coverage_lower` and `coverage_upper`. Ordered by sample, `q` and
#'   depth.
#' * `coverage`: the same curves by coverage (iNEXT's `coverage_based`):
#'   columns `sample`, `q`, `coverage`, `depth`, `method`, `estimate`,
#'   `lower` and `upper`. Each row has a `size` row's coverage, at the
#'   smallest depth that reaches it (coverage can be flat over a range of
#'   depths, which then gives one row); its interval is at that fixed
#'   coverage.
#' * `asymptotic`: columns `sample`, `q`, `observed`, `estimate`, `se`,
#'   `lower` and `upper` (iNEXT's `AsyEst`).
#' * `info`: columns `sample`, `n` (the size), `s_obs` (the richness),
#'   `coverage` (at the sample's size), and `f1` to `f10`, the numbers of
#'   features seen once to ten times (iNEXT's `DataInfo`).
#'
#' Without bootstrap (`n_bootstraps` of 0 or 1), the interval and `se` columns are
#' `NA`. An empty sample has no rows in `size` and `coverage`, and `NA`s in
#' `asymptotic` and `info` (with a warning).
#'
#' With `incidence = TRUE`, the rows are by group: column `sample` is
#' `group` and `depth` is `units` (the number of samples), and `info` has
#' columns `group`, `units` (\eqn{T}), `incidences` (\eqn{U}), `s_obs`,
#' `coverage` and `Q1` to `Q10`, the numbers of features found in one to
#' ten samples (iNEXT's `DataInfo` for incidence data).
#'
#' @section The depths:
#' With `depths = NULL`, each sample of size \eqn{n} with endpoint \eqn{M}
#' (`max_depth`, else \eqn{2n}) gets iNEXT's grid of \eqn{K} = `n_depths`
#' knots: if \eqn{M > n}, \eqn{\lfloor K/2 \rfloor - 1} depths evenly from 1
#' to \eqn{n - 1}, then \eqn{n}, then \eqn{\lfloor K/2 \rfloor} from \eqn{n +
#' 1} to \eqn{M}; else \eqn{K} from 1 to \eqn{M}. Each is rounded down, and
#' duplicates dropped.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('chao2014b', 'chao2012', 'chao2013', 'hsieh2016', 'chao2023', 'chao1984', 'chao1987', 'colwell2012')`
#'
#' @seealso [hill_extrapolation_plots], [rarefaction_curve()],
#'   [species_accumulation()], [species_pool()], [hill()], [rarefy()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Richness, Shannon and Simpson diversity of each sample, by depth.
#'     he <- hill_extrapolation(ex_counts, n_bootstraps = 10)
#'     he
#'     head(he$asymptotic)
#'     plot(he, q = 1)
#'     plot(he, by = 'coverage')
#'
#'     # Every sample at an equal coverage, then at an equal depth.
#'     hill_standardize(ex_counts, n_bootstraps = 10)
#'     hill_standardize(ex_counts, depth = 1000, n_bootstraps = 0)
#'
#'     # Incidence data: the gamma diversity of two groups of samples.
#'     set.seed(1)
#'     x   <- matrix(rpois(30 * 40, rep(rexp(40, 2), each = 30)), 30, 40)
#'     grp <- rep(c('A', 'B'), each = 15)
#'     hi  <- hill_extrapolation(x, incidence = TRUE, groups = grp, n_bootstraps = 10)
#'     hi$info
#'     plot(hi)
#'     hill_standardize(x, incidence = TRUE, groups = grp, n_bootstraps = 10)
#'
hill_extrapolation <- function (
    counts,
    q          = c(0, 1, 2),
    incidence  = FALSE,
    groups     = NULL,
    data       = NULL,
    depths     = NULL,
    max_depth  = NULL,
    n_depths   = 40L,
    n_bootstraps     = 50L,
    conf_level = 0.95,
    margin     = 1L,
    seed       = 0L,
    split      = NULL,
    cpus       = n_cpus() ) {
  native_fn('hill_extrapolation')
}


#' @rdname hill_extrapolation
#'
#' @param coverage  The sample coverage to compare the samples at, a number
#'        in (0, 1]. At most one of `coverage` and `depth`; with neither,
#'        the smallest coverage among the samples extrapolated to twice
#'        their size (iNEXT's default for `base = "coverage"`). A coverage of
#'        1 gives the asymptotes.
#'
#' @param depth  The depth (number of observations; with `incidence = TRUE`,
#'        of samples) to compare the samples at instead, a whole number of at
#'        least 1.
#'
#' @return
#' `hill_standardize()`: a numeric matrix with one row per sample and one
#' column per order (`q0`, `q1`, `q2`), a mieco result of kind
#' `hill_standardize` (it prints a preview; `unclass()` gives the plain
#' matrix), with
#' attributes:
#' * `lower`, `upper`: matrices of the interval limits (only with
#'   `n_bootstraps > 1`).
#' * With `incidence = TRUE`, the rows are groups, and the attribute
#'   `units` (each group's number of samples there) replaces `depth`, and
#'   `base` is `"units"` instead of `"depth"`.
#' * `depth`, `coverage`: each sample's depth and coverage there (one of
#'   them is the common level; the depth can be fractional at a fixed
#'   coverage, and `Inf` at coverage 1).
#' * `method`: each sample's `"rarefaction"`, `"observed"` or
#'   `"extrapolation"`.
#' * `level` and `base` (`"coverage"` or `"depth"`): what was held equal.
#' * `conf_level`, and `incidence` (`TRUE` or `FALSE`).
#'
#' @export
hill_standardize <- function (
    counts,
    q          = c(0, 1, 2),
    incidence  = FALSE,
    groups     = NULL,
    data       = NULL,
    coverage   = NULL,
    depth      = NULL,
    n_bootstraps     = 50L,
    conf_level = 0.95,
    margin     = 1L,
    seed       = 0L,
    cpus       = n_cpus() ) {
  native_fn('hill_standardize')
}


#------------------------------------------------------------------------------
# Internals.
#------------------------------------------------------------------------------


#------------------------------------------------------------------------------
# Printing.
#------------------------------------------------------------------------------

print_mieco_hill_extrapolation <- function (x, ...) {
  inc  <- isTRUE(attr(x, 'incidence', exact = TRUE))
  info <- x$info
  ns   <- nrow(info)
  q    <- unique(x$asymptotic$q)
  nb   <- attr(x, 'n_bootstraps', exact = TRUE)
  cl   <- attr(x, 'conf_level', exact = TRUE)
  cat(if (inc) 'Interpolated and extrapolated Hill numbers (incidence data)\n'
      else 'Interpolated and extrapolated Hill numbers\n')
  cat(sprintf(
    '%d %s%s; q = %s; %d %s%s by size; %s\n\n',
    ns, if (inc) 'group' else 'sample', if (ns == 1) '' else 's', paste(q, collapse = ', '),
    nrow(x$size), if (inc) 'row' else 'depth', if (nrow(x$size) == 1) '' else 's',
    if (isTRUE(nb > 1)) sprintf('%g%% intervals from %d bootstrap replicates', 100 * cl, nb)
    else 'no intervals' ))
  a <- x$asymptotic
  k <- min(nrow(a), 3L * length(q))
  if (k) {
    cat('Asymptotic estimates:\n')
    df <- a[seq_len(k), c(if (inc) 'group' else 'sample', 'q', 'observed', 'estimate', 'lower', 'upper')]
    print(format(df, digits = 4), row.names = FALSE)
    if (nrow(a) > k) cat(sprintf('# ... %d more rows\n', nrow(a) - k))
  }
  cat('\nTables: $size, $coverage, $asymptotic, $info\n')
  invisible(x)
}


print_mieco_hill_standardize <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  att <- attributes(x)
  sym <- print_sym()
  lv  <- att$level
  head <- c(
    sprintf('A matrix: %d %s%s %s %d order%s', nrow(x),
            if (isTRUE(att$incidence)) 'group' else 'sample', if (nrow(x) == 1) '' else 's',
            sym$times, ncol(x), if (ncol(x) == 1) '' else 's'),
    if (identical(att$base, 'coverage'))
      sprintf('Hill numbers at coverage %s', format(signif(lv, 4)))
    else if (identical(att$base, 'units'))
      sprintf('Hill numbers at %s sampling unit%s', format(lv, scientific = FALSE), if (lv == 1) '' else 's')
    else sprintf('Hill numbers at depth %s', format(lv, scientific = FALSE)) )
  rows <- if (isTRUE(att$incidence)) 'groups' else 'samples'
  m <- unclass(x)
  attributes(m) <- att[c('dim', 'dimnames')]
  df <- as.data.frame(m, stringsAsFactors = FALSE, optional = TRUE)
  cat(
    print_table_lines(
      df, head, n = n, width = width, digits = digits, types = FALSE,
      rows = rows, attrs = print_attrs(x, c('dim', 'dimnames', 'class')) ),
    sep = '\n' )
  invisible(x)
}


#------------------------------------------------------------------------------
# Plotting.
#------------------------------------------------------------------------------

#' Plots of Interpolated and Extrapolated Hill Numbers
#'
#' `plot()` of a [hill_extrapolation()] result draws [plot_curve()]: one
#' curve per sample (or group, for incidence data), rarefaction as a solid
#' line, extrapolation dashed, each sample's own size as a point, with
#' interval bands when `x` has them.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_curve()], after `x`:
#'
#' * `by`: what to draw: `"depth"` (the default; `"size"` too), the Hill
#'   number against depth (iNEXT's type 1); `"completeness"`, sample
#'   coverage against depth (type 2); or `"coverage"`, the Hill number
#'   against coverage (type 3). A prefix is enough.
#' * `q`: which order to draw, one of `x`'s. Default: the first.
#' * `samples`: which samples (or groups) to draw, by name or position.
#'   Default: all.
#' * `legend`: where to put the legend of samples (drawn for up to 10),
#'   outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `col`: the samples' colours, one per sample drawn. Default:
#'   the Okabe-Ito palette (see [mieco_plots]).
#' * `x_max`: the x axis's upper limit, in its own units (depth; coverage
#'   for `by = "coverage"`), so that the shallower samples' curves can be
#'   seen, not only the deepest sample's. Curves that go past it are cut
#'   at the plot's edge, and the y axis fits what is shown. Default:
#'   `NULL`, the largest x.
#' * `x_scale`: the x axis: `"linear"` (the default), `"log"` or `"sqrt"`
#'   (a square-root axis, labelled in x's units). Both spread out the low
#'   depths; on a log axis, x values of 0 are left out.
#' * `...`: passed on to [graphics::plot.default()], such as `main`,
#'   `xlab`, `ylab`, `xlim`, `ylim` or `log`.
#'
#' @details
#' The titles are "Sample-size-based Rarefaction and Extrapolation", "Sample
#' Completeness Curves" and "Coverage-based Rarefaction and Extrapolation";
#' the y axis is "Species richness" (\eqn{q = 0}), "Shannon diversity"
#' (\eqn{q = 1}) or "Simpson diversity" (\eqn{q = 2}), as in Chao et al.
#' (2014). The x axis is "Depth", or for incidence data "Number of sampling
#' units". The caption names the bands' confidence level.
#'
#' @return `x`, invisibly.
#'
#' @references
#' `r mieco_refs('chao2014b')`
#'
#' @seealso [hill_extrapolation()], [mieco_plots]
#'
#' @name hill_extrapolation_plots
#' @examples
#'     he <- hill_extrapolation(ex_counts, n_bootstraps = 10)
#'     plot(he)
#'     plot(he, q = 2, by = 'coverage')
#'     plot_curve(he, by = 'completeness', samples = c('Saliva', 'Stool'))
NULL


# Draws a hill_extrapolation() result (see ?hill_extrapolation_plots).
plot_mieco_hill_extrapolation <- function (
    x, by = 'depth', q = NULL, samples = NULL, legend = 'right',
    col = NULL, x_max = NULL, x_scale = 'linear', ... ) drawn_by_core()
