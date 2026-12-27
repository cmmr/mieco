# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Follows bioenv() from scikit-bio, copyright (c) 2013--, scikit-bio
# development team, under the BSD 3-Clause License; see src/core/bioenv.c and
# inst/COPYRIGHTS for its terms.



#' Best Subset of Environmental Variables (BIOENV)
#'
#' Finds the subset of environmental variables whose distances among the
#' samples best match the community distances: for each subset size, the
#' subset with the highest (rank) correlation between its distances and
#' `dm`. This is BIOENV (Clarke & Ainsworth 1993), as `vegan::bioenv()` and
#' scikit-bio's `bioenv()` (QIIME 2's `diversity bioenv`) compute it, with
#' the same results. Every subset is searched, in parallel C.
#'
#' @inheritParams documentation
#'
#' @param dm  The community distances: a `dist` object, such as from
#'        [beta_div()] or [bray()], or a symmetric numeric matrix of
#'        distances.
#'
#' @param formula  Which variables to search: a one-sided formula over the columns of
#'        `data`, such as `~ N + P + K + pH` or `~ log(N) + P`, each of whose
#'        terms is one variable. They must be numeric. See [mieco_formula] for
#'        what a formula may hold. `NULL` searches every numeric column of
#'        `data`, skipping any others (and the column `given` names, if any),
#'        and those with only one value among the samples, or none, which are
#'        left out and named in a message (see [mieco_conditions]). Default:
#'        `NULL`.
#'        The metadata may also be given second, as `bioenv(dm, data)` or
#'        `bioenv(dm, data, formula)`.
#'
#' @param data  The environmental variables: a data frame (or matrix) with
#'        one row per sample. Rows are matched to the samples in `dm` by row
#'        name, and rows for other samples are ignored; without row names,
#'        they must be in the same order as `dm`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param method  The correlation coefficient: `'spearman'`, `'pearson'`,
#'        or `'kendall'` (tau-b), as in [stats::cor()]. Default:
#'        `'spearman'`.
#'
#' @param metric  The distances among the samples on a subset of variables:
#'   * `'euclidean'`: Euclidean distances on the variables scaled to unit
#'     variance (and centred).
#'   * `'mahalanobis'`: Mahalanobis distances: Euclidean distances on the
#'     scaled variables, after also making them uncorrelated.
#'   * `'manhattan'`: Manhattan distances on the variables scaled to unit
#'     range (from 0 to 1).
#'   * `'gower'`: Gower distances: the Manhattan distances divided by the
#'     number of variables. Their correlations equal `'manhattan'`'s.
#'
#'   Default: `'euclidean'`, as in scikit-bio and vegan.
#'
#' @param max_vars  The largest subset size to search, as `vegan::bioenv()`'s
#'        `upto`. Default: `NULL`, every size up to the number of
#'        variables.
#'
#' @param given  Distances whose effect is removed from each correlation,
#'        as `vegan::bioenv()`'s `partial`: the partial correlation of `dm`
#'        and each subset's distances, given these. A `dist` object or a
#'        symmetric matrix, matched to `dm`'s samples by name when both
#'        have names; numeric values, one per row of `data`, whose absolute
#'        differences are the distances; or the name of a numeric column of
#'        `data`. Default: `NULL`.
#'
#' @return A mieco result (see [mieco]) of kind `bioenv`: a data frame with
#'   one row per subset size, as `summary()` of `vegan::bioenv()` and
#'   scikit-bio's `bioenv()`:
#'
#'   * `size`: The number of variables.
#'   * `variables`: The best subset of that size: the variables' names,
#'     joined by `", "`.
#'   * `correlation`: Its correlation with `dm`.
#'
#'   Attributes:
#'
#'   * `best`: The best subset overall (the smallest, of equally good
#'     ones): a character vector of the variables' names.
#'   * `method`, `metric`: As given.
#'   * `partial`: Whether `given` was given.
#'   * `n_subsets`: The number of subsets searched.
#'
#'   `plot()` draws it with [plot_curve()] (see [bioenv_plots]).
#'
#' @details
#'
#' **Method**
#'
#' Each variable is standardized as `metric` says. For each subset of the
#' variables, the distances among the samples on just those variables are
#' correlated with the community distances `dm`, over the \eqn{n(n-1)/2}
#' pairs of samples, as in [mantel()]. For each subset size, the subset
#' with the highest correlation is kept. Subsets of a size are compared in
#' the order of `utils::combn()` (the order of the variables), and the first
#' of equally good ones is kept, as in scikit-bio and vegan.
#'
#' For the rank correlations (`'spearman'` and `'kendall'`), distances
#' within \eqn{10^{-10}} of each other are tied (the variables are
#' standardized, so distances are of order 1): those between evenly spaced
#' values, say, are equal but for rounding, which would otherwise break the
#' ties, differently on different platforms.
#'
#' With `given`, each correlation is the partial correlation of `dm` (\eqn{x})
#' and the subset's distances (\eqn{y}) given those distances (\eqn{z}),
#' \deqn{r_{xy.z} = \frac{r_{xy} - r_{xz} r_{yz}}{\sqrt{1 - r_{xz}^2}
#'   \sqrt{1 - r_{yz}^2}}}
#' as in [mantel_partial()]. As vegan says, this is strictly correct only
#' for Pearson.
#'
#' A subset's correlation is undefined (and never best) when its distances
#' are all equal, or, for `'mahalanobis'`, when its variables are linearly
#' dependent. A size with no defined correlation has `NA` values.
#'
#' The best subset is chosen to fit `dm`, so its correlation is biased
#' upwards: a Mantel test of it against `dm` doesn't give a valid p-value.
#'
#'
#' **Speed**
#'
#' There are \eqn{2^p - 1} subsets of \eqn{p} variables (with `max_vars =
#' NULL`), so the search doubles in time with each variable: about a million
#' subsets for 20 variables. `max_vars` limits it. Each subset takes one pass
#' over the pairs of samples (and a sort, for Spearman and Kendall), with no
#' \eqn{n \times n} matrix, and subsets run in parallel. Results are identical
#' for any number of `cpus`.
#'
#'
#' **Differences from vegan::bioenv()**
#'
#' * `dm` must be distances: there's no community table and `index`.
#'   Compute them first, as with [bray()] (which equals `vegdist()`'s
#'   default).
#' * Variables come from `data` through `formula`, or are its numeric
#'   columns, rather than being a separate `env` table. Factors aren't
#'   searched, even with `'gower'`.
#' * `given` may also be one value per sample, or a column name of `data`.
#' * Samples are matched by name between `dm`, `data`, and `given`.
#' * Distances that are equal but for rounding are tied, for the rank
#'   correlations. vegan ranks them as they come, so its correlations can
#'   differ slightly for variables with many equal differences, such as
#'   evenly spaced or rounded values (by up to \eqn{6 \times 10^{-5}} for
#'   `varechem`'s; more in small data on a regular design).
#' * The result is the table that `summary()` of vegan's result gives.
#'
#'
#' **Same names in other packages**
#'
#' `vegan::bioenv()` has the same name. When both packages are attached,
#' the one attached last masks the other; call `mieco::bioenv()` to be
#' sure.
#'
#' @references
#' `r mieco_refs('clarke1993b')`
#'
#' @seealso [mantel()], [mantel_partial()], [envfit()]
#'
#' @export
#' @examples
#'     # 30 samples, with five environmental variables; pH and N shift
#'     # the first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20)
#'     rownames(counts) <- paste0('S', 1:30)
#'     env <- data.frame(
#'       row.names = rownames(counts),
#'       ph    = runif(30, 6, 8),
#'       n     = runif(30, 0, 10),
#'       p     = runif(30, 0, 10),
#'       k     = runif(30, 0, 10),
#'       depth = runif(30, 0, 5) )
#'     counts[, 1:5] <- counts[, 1:5] + round(4 * (env$ph - 6) + env$n / 2)
#'
#'     dm <- bray(counts)
#'
#'     # The best subset of each size.
#'     res <- bioenv(dm, env)
#'     res
#'     plot(res)
#'
#'     # Only some variables, transformed, with subsets of up to two.
#'     bioenv(dm, env, ~ ph + log(n) + p, max_vars = 2)
#'
#'     # Removing the effect of depth.
#'     bioenv(dm, env, ~ ph + n + p + k, given = 'depth')
#'
bioenv <- function (
    dm, formula = NULL, data = NULL, method = 'spearman', metric = 'euclidean',
    max_vars = NULL, given = NULL, cpus = n_cpus() ) {
  native_fn('bioenv')
}
