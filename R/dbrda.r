# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Distance-based Redundancy Analysis (db-RDA)
#'
#' Constrained ordination of samples from their distances: the axes of beta
#' diversity that sample metadata explain. Gives the same results as
#' `vegan::dbrda()`, without ever forming an \eqn{n \times n}{n x n} matrix,
#' so it takes far less time and memory for large datasets. [capscale()] is
#' the same analysis of the distances' positive eigenvalues only, as in
#' `vegan::capscale()`.
#'
#' @inheritParams documentation
#' @inheritParams split_ordination
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s or
#'        negative values. Alternatively, as in `vegan::dbrda()`, a formula
#'        with the distances on its left-hand side and the constraints on its
#'        right, such as `dm ~ treatment`, in place of `dm` and `formula`;
#'        the metadata may then be given second, as in
#'        `dbrda(dm ~ treatment, meta)`.
#'
#' @param formula  Instead of `groups`, for models of several variables: a one-sided
#'        formula naming the variables in `data` that constrain the
#'        ordination, such as `~ treatment + ph`. Factors, numeric covariates,
#'        and interactions are all allowed. Wrap variables in `Condition()` to
#'        remove their effect first (a partial analysis), as in
#'        `vegan::dbrda()`: `~ treatment + Condition(site)`. With only
#'        `Condition()` terms, the result is the unconstrained ordination
#'        after removing their effect. A left-hand side, if given, is ignored.
#'        Give `groups` or `formula`: there is no default model. See
#'        [mieco_formula] for what a formula may hold. Default: `NULL`.
#'        As the second argument, one variable is also accepted (a column name
#'        of `data`, or one value per sample): the same as `groups`.
#'
#' @param data  Sample metadata: a data frame with one row per sample,
#'        holding the columns named in `groups` or `formula`. Rows are
#'        matched to the samples in `dm` by row name, and rows for other
#'        samples are ignored; without row names, they must be in the same
#'        order as `dm`. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param groups  The one variable that constrains the ordination: a vector
#'        or factor with one value per sample, matched to the samples in `dm`
#'        by name when both are named, else in the same order as `dm`. Or,
#'        when `data` is given, the name of one of its columns (or a vector
#'        with one value per row of `data`). Categories (factor, character,
#'        or logical) or a numeric covariate. The same as
#'        `formula = ~ groups`. Give `groups` or `formula`, not both.
#'
#' @param n_axes   The number of axes to return. Default: `3`. Reduced, with a
#'        warning, to the number of axes with positive eigenvalues, which is
#'        at most \eqn{n - 1} for \eqn{n} samples.
#'
#' @return A numeric matrix with one row per sample and one column per axis,
#'   as described in "Ordination result" below. Constrained axes come first,
#'   named `"dbRDA1"`, `"dbRDA2"`, etc. If the constraints give fewer than `n_axes`
#'   of them, unconstrained axes follow, named `"MDS1"`, `"MDS2"`, etc. The
#'   values are `vegan`'s site scores ("wa" scores, scaling 2): what
#'   `vegan::scores(x, display = "sites")` returns and what
#'   `phyloseq::plot_ordination()` plots. Its attributes are:
#'
#'   * `method`: `"dbrda"`.
#'   * `eig`: The eigenvalue of each axis.
#'   * `prop`: The proportion of the inertia that each axis explains, not
#'     counting the conditional inertia:
#'     `eig / (trace - inertia[["conditional"]])`. `vegan`'s "Proportion
#'     Explained".
#'   * `trace`: The total inertia: the sum of all eigenvalues of the
#'     unconstrained ordination, including negative ones. On the same scale
#'     as `eig`; see "Scale" below for how it relates to [pcoa()]'s.
#'   * `inertia`: The total inertia split into three parts, which add up to
#'     `trace`: a named vector of
#'     - `conditional`: explained by the `Condition()` variables (`0` if
#'       there are none);
#'     - `constrained`: explained by the constraints, after the conditions
#'       (the sum of all constrained eigenvalues);
#'     - `unconstrained`: the rest.
#'   * `constrained_eig`: Every non-zero constrained eigenvalue, including
#'     negative ones.
#'   * `r_squared`: The proportion of the total inertia that the
#'     constraints explain, `inertia[["constrained"]] / trace`: PERMANOVA's
#'     \eqn{R^2} for the same model ([permanova()]), and
#'     `vegan::RsquareAdj(x)$r.squared`.
#'   * `adj_r_squared`: `r_squared` adjusted for the number of constraint
#'     columns \eqn{p} (after dropping redundant ones), as
#'     `vegan::RsquareAdj(x)$adj.r.squared`: \eqn{1 - (1 - R^2)(n - 1) /
#'     (n - p - 1)}. With conditions, of \eqn{q} columns explaining a
#'     proportion \eqn{R^2_c} of `trace`, it is the adjusted \eqn{R^2} of
#'     constraints and conditions together less that of the conditions
#'     alone (Peres-Neto et al. 2006). `NA` when the model leaves no
#'     residual degrees of freedom (\eqn{n - p - q - 1 = 0}).
#'   * `biplot`: Biplot scores of the constraints: one row per column of the
#'     model matrix and one column per axis (`0` for unconstrained axes).
#'     `vegan::scores(x, display = "bp")`.
#'   * `centroids`: The centroid of each factor level on each axis, as
#'     `vegan::scores(x, display = "cn")`, or `NULL` if no variable is a
#'     factor.
#'   * `vif`: The variance inflation factor of each column of the model
#'     matrix, conditions first, `NA` for the columns dropped as linear
#'     combinations of earlier ones, as `vegan::vif.cca(x)`; absent
#'     without constraints. [vif()] returns them as a result.
#'
#' @details
#'
#' **Method**
#'
#' With \eqn{A} the matrix of squared distances and \eqn{J} the centering
#' matrix, db-RDA (McArdle & Anderson 2001) analyzes Gower's centered matrix
#' \eqn{G = -\frac{1}{2}JAJ}. With \eqn{H} the projection onto the (centered)
#' constraints, after removing any conditions, the constrained axes are the
#' eigenvectors of \eqn{HGH}, and the unconstrained axes are those of
#' \eqn{(I-H)G(I-H)}. Non-Euclidean distances, such as Bray-Curtis, can give
#' negative eigenvalues. They are kept in the inertia, as `vegan::dbrda()`
#' does, but have no axes.
#'
#' `vegan::dbrda()` forms \eqn{G} and \eqn{HGH} in full and computes all
#' \eqn{n} of their eigenvalues, which takes time proportional to \eqn{n^3}.
#' `dbrda()` instead projects \eqn{G} onto an orthonormal basis of the
#' constraints, which only needs a few products of \eqn{G} with vectors,
#' computed in parallel straight from `dm`, and a small eigenproblem with one
#' row per constraint column. Unconstrained axes are only computed when
#' needed, by block Lanczos iteration as in [pcoa()].
#'
#'
#' **dbrda() or capscale()?**
#'
#' [capscale()] analyzes \eqn{G_+}, the part of \eqn{G} with positive
#' eigenvalues, where `dbrda()` analyzes all of \eqn{G}. For Euclidean
#' distances (such as Euclidean, Hellinger, or Aitchison distances) \eqn{G}
#' has no negative eigenvalues, and the two give the same results, apart
#' from the axis names. For others, such as Bray-Curtis:
#'
#' * `dbrda()` analyzes the distances as they are. Its `r_squared` is
#'   PERMANOVA's, and it is fast for any number of samples. But some
#'   constrained eigenvalues can be negative, and these have no axes.
#' * `capscale()` analyzes the closest Euclidean configuration, the principal
#'   coordinates with positive eigenvalues, so every eigenvalue is a
#'   variance. But it ignores the negative eigenvalues' part of the
#'   distances, and it needs all of the eigenvalues of \eqn{G}, which takes
#'   time proportional to \eqn{n^3}.
#'
#' `phyloseq::ordinate(method = "CAP")` calls `vegan::capscale()`, so its
#' results match [capscale()]'s, not `dbrda()`'s.
#'
#'
#' **Matching vegan**
#'
#' `dbrda()` gives the same scores, eigenvalues, inertia, \eqn{R^2}, biplot
#' scores and centroids as `vegan::dbrda()`, up to the signs of the axes.
#' Columns of the model matrix that are linear combinations of earlier ones
#' are dropped, with a message, as in `vegan`.
#'
#'
#' **Scale**
#'
#' Like `vegan::dbrda()`, `dbrda()` divides the distances by
#' \eqn{\sqrt{n-1}} when any of them is 4 or more ("mean squared
#' distances"). That divides `trace`, `eig`, `inertia` and `constrained_eig`
#' by \eqn{n-1}, but leaves `prop` and \eqn{R^2} unchanged. So for the same
#' `dm`, `attr(dbrda(dm, ...), 'trace')` equals `attr(pcoa(dm), 'trace')`
#' when every distance is below 4 (e.g. Bray-Curtis or Jaccard), and equals
#' it divided by \eqn{n-1} otherwise (e.g. Euclidean distances between
#' counts).
#'
#'
#' **Axis signs and reproducibility**
#'
#' An eigenvector's sign is arbitrary, so different software can return
#' mirror images of the same axis. `dbrda()` flips each axis so that its
#' largest score in absolute value is positive, and flips the biplot scores
#' and centroids with it. Results are identical from run to run and for any
#' number of `cpus`.
#'
#' @references
#' `r mieco_refs('mcardle2001', 'legendre1999', 'peresneto2006')`
#'
#' @inheritSection ordination_section Ordination result
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [capscale()], [rda()], [pcoa()], [pca()], [permanova()],
#'   [dist_ord()], [beta_div()]
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- dbrda(dm, 'Species', iris)
#'     plot(ord, 'Species', iris)
#'     ord
#'     str(ord)
#'
dbrda <- function (
    dm, formula = NULL, data = NULL, groups = NULL, n_axes = 3L, split = NULL,
    cpus = n_cpus() ) {
  native_fn('dbrda')
}



# A formula given in place of `data` or `groups` is an error.
ord_formula_check <- function (fn, first, groups, data) {
  if (inherits(data, 'formula') || inherits(groups, 'formula'))
    stop_input(
      'The formula comes before the data: ', fn, '(', first, ', ~ a + b, data = meta), ',
      'or one variable: ', fn, '(', first, ', groups = "a", data = meta).' )
}
