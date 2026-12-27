# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Sparse Partial Least Squares Discriminant Analysis (sPLS-DA)
#'
#' Supervised ordination that selects features: the components of a
#' (normalized) count table that best separate known groups, each built
#' from a chosen number of features only. Sparse PLS-DA (Lê Cao et al.
#' 2011) is [plsda()] with an L1 penalty on each component's feature
#' weights, so the features it keeps are the ones that discriminate the
#' groups. Gives the same results as `mixOmics::splsda()`, computed
#' straight from sparse input without forming any dense table.
#'
#' @inherit pseudocount_section
#' @inheritParams plsda
#' @inheritParams split_ordination
#'
#' @param n_features  The number of features each component keeps
#'        (`mixOmics`' `keepX`): one whole number for every component, or
#'        one per component. Values above the number of features keep them
#'        all (and then the component is [plsda()]'s). Default: `10`.
#'
#' @param n_axes   The number of components to return. Default: `2`, or
#'        the length of `n_features` when it gives one value per component.
#'        Reduced to \eqn{n - 1} for \eqn{n} samples, or to the number of
#'        features, if fewer; and, with a warning, to the number of
#'        components that the table can fit (see [plsda()]).
#'
#' @param max_iters  The most iterations to run for each component
#'        (`mixOmics`' `max.iter`, which allows one more). Default: `500`.
#'
#' @param tol   The iterations for a component stop once the squared change
#'        in its (unit-length) weights is below `tol` (`mixOmics`' `tol`).
#'        Default: `1e-6`.
#'
#' @return A numeric matrix with one row per sample and one column per
#'   component, named `"sPLSDA1"`, `"sPLSDA2"`, etc.: a mieco result of
#'   kinds `splsda`, `model` (for `predict()`; see **Predictions**) and
#'   `ord` (see "Ordination result" below, and [mieco_kinds]). The values
#'   are the X scores (`mixOmics`' `variates$X`). Attributes, as
#'   [plsda()]'s:
#'
#'   * `method`: `"splsda"`.
#'   * `eig`, `prop`, `trace`: the variance of the table each component
#'     explains, its proportion of the total (`mixOmics`' `prop_expl_var$X`),
#'     and the total, as for [plsda()].
#'   * `loadings`: the X loadings (one row per feature, one column per
#'     component). They are not sparse.
#'   * `weights`: the X weights, unit-length columns that are zero except
#'     for the features each component keeps (`mixOmics`' `loadings$X`).
#'   * `y_loadings`, `vip`, `groups`, `centroids`: as for [plsda()].
#'
#'   Then:
#'
#'   * `selected`: a list with one element per component: the features it
#'     keeps (names, or positions when the features have no names), ordered
#'     by decreasing absolute weight (`mixOmics::selectVar()`).
#'   * `n_iters`: the iterations run for each component.
#'   * `center`, `scale`: each feature's mean and standard deviation in the
#'     normalized table (`scale` only with `scale = TRUE`; 0 for constant
#'     features), and `norm` and `pseudocount`: the normalization. These
#'     are what `predict()` needs to place new samples.
#'
#' @details
#'
#' **Method**
#'
#' As for [plsda()], let \eqn{X_a} and \eqn{Y_a} be what is left of the
#' centred (and scaled) table and dummy matrix of the groups before
#' component \eqn{a}, and \eqn{M = X_a^T Y_a}. Sparse PLS (Lê Cao et al.
#' 2008) starts from the top singular vectors \eqn{u} and \eqn{v} of
#' \eqn{M} (PLS-DA's weights) and alternates
#'
#' * \eqn{u \leftarrow S(M v) / |S(M v)|}{u <- S(Mv) / |S(Mv)|}, where
#'   \eqn{S} soft-thresholds each element, \eqn{S(z)_j =
#'   \mathrm{sign}(z_j) \max(|z_j| - \lambda, 0)}{S(z)_j = sign(z_j)
#'   max(|z_j| - lambda, 0)}, with \eqn{\lambda} chosen so that
#'   `n_features` features stay non-zero;
#' * \eqn{v \leftarrow M^T u / |M^T u|}{v <- M'u / |M'u|} (the groups are
#'   not penalized);
#'
#' until the squared change in \eqn{u} is below `tol`, at most `max_iters`
#' times (with a warning if it doesn't settle). The weights are
#' \eqn{w = u}; scores, loadings and the deflation of both tables are then
#' [plsda()]'s (regression mode, as `mixOmics::splsda()`; Lê Cao et al.
#' 2011). \eqn{\lambda} is the largest \eqn{|(Mv)_j|} of the features
#' dropped: the features kept are those whose \eqn{|(Mv)_j|} is at least the
#' `n_features`-th largest, so features tied at that value are all kept
#' (as by `mixOmics::splsda()`), and a component can keep more than
#' `n_features` when features are tied (such as identical columns).
#'
#' With `n_features` at least the number of features, nothing is
#' thresholded and the result is [plsda()]'s.
#'
#' **Choosing `n_features` and `n_axes`**
#'
#' [splsda_tune()] chooses both by cross-validation, and estimates how
#' well the model classifies new samples. As for any supervised ordination,
#' the plot separates the groups whether or not they differ; see
#' [plsda()]'s "Validate the separation".
#'
#' **Matching mixOmics**
#'
#' `splsda()` gives the same scores, weights (`loadings$X`), selected
#' features (`selectVar()`) and explained variance (`prop_expl_var$X`) as
#' `mixOmics::splsda(X, Y, ncomp, keepX)` with the same `scale`, `tol` and
#' `max.iter`, fitted to the normalized table, up to the signs of the
#' components: the same iterations from the same start. Its loadings and
#' Y loadings are those of the PLS model, as for [plsda()].
#'
#' **Same names in other packages**
#'
#' `mixOmics::splsda()` shares its name with mieco's `splsda()`, and
#' whichever package was attached last masks the other's. Write
#' `mieco::splsda()`, or use [count_ord()], which always runs mieco's,
#' to be sure.
#'
#' **Component signs and reproducibility**
#'
#' As for [plsda()]: each component is flipped so that its largest score in
#' absolute value is positive. Results are identical from run to run and
#' for any number of `cpus`.
#'
#' @references
#' `r mieco_refs('cao2011', 'cao2008', 'rohart2017')`
#'
#' @section Predictions:
#' `predict(object, counts, margin = 1L, n_axes = NULL, prediction =
#' 'max', type = 'class', cpus = n_cpus())` places new samples on the
#' components of the fit and assigns each to a group, by one of
#' `mixOmics`' prediction distances (see [predict.mieco()]):
#'
#' * `counts`: the new samples' table, with the same features as the
#'   fit's, in any of the types `splsda()` takes. Features are matched by
#'   name (in any order) when both have names, else by position. Features
#'   of the fit that are missing count as 0 (with a warning), and others
#'   are ignored. Normalized as the fit's table was.
#' * `margin`: the margin containing samples in `counts`: `1` if samples
#'   are rows, `2` if they are columns. Default: `1`.
#' * `n_axes`: how many of the fit's components to use. Default: all.
#' * `prediction`: how to assign a group (`mixOmics`' `dist`; see below):
#'   `"max"` (`max.dist`), `"centroids"` (`centroids.dist`) or
#'   `"mahalanobis"` (`mahalanobis.dist`). Default: `"max"`.
#' * `type`: what to return: `"class"` (the predicted group), `"scores"`
#'   (the new samples' scores) or `"dummy"` (the predicted dummy matrix).
#'   Default: `"class"`.
#' * `cpus`: how many threads to use for normalizing `counts`.
#'
#' For `type = "class"`, it returns a factor with the fit's groups as
#' levels, one value per new sample (named by sample); `NA` where two
#' groups tie exactly under `"mahalanobis"`. For `"scores"`, a matrix with
#' one row per new sample and one column per component. For `"dummy"`, a
#' matrix with one row per new sample and one column per group.
#'
#' The new samples are normalized as the fit's table, then centred and
#' scaled by the fit's feature means and standard deviations (attributes
#' `center` and `scale`). Their scores are \eqn{T = X W (P^T W)^{-1}}, for
#' the fit's weights \eqn{W} and loadings \eqn{P}, so that the fit's own
#' samples get their own scores back. Then (Rohart et al. 2017, S1 Text):
#'
#' * `"max"`: the predicted dummy matrix is \eqn{T Q^T}, for Y loadings
#'   \eqn{Q}, unscaled and uncentred back to the dummy matrix's scale; each
#'   sample's group is its largest column.
#' * `"centroids"`: the group whose centroid (the mean score of its samples
#'   in the fit) is nearest, in Euclidean distance.
#' * `"mahalanobis"`: `mixOmics`' Mahalanobis rule. With \eqn{S} the
#'   pooled within-group covariance of the fit's scores (each sample centred
#'   on its group's centroid, divided by the number of samples) and
#'   \eqn{\delta_k = t - G_k} for centroids \eqn{G_k}: with one component,
#'   the group with the smallest \eqn{\delta_k^2 / S}; with more, the group
#'   with the smallest \eqn{\sum_j (\delta_k^T S^{-1} \delta_j)^2}{sum_j
#'   (delta_k' S^-1 delta_j)^2}, which is not the usual Mahalanobis
#'   distance \eqn{\delta_k^T S^{-1} \delta_k} (though with two groups it
#'   picks the same group). An exact tie gives no group (`NA`), and a
#'   singular \eqn{S} is an error, as in `mixOmics`.
#'
#' All three give the same groups (and `"max"` the same predicted values) as
#' `mixOmics`' `predict()` with `max.dist`, `centroids.dist` and
#' `mahalanobis.dist`.
#'
#' `norm` must be one that treats each sample on its own (`"none"`,
#' `"percent"`, `"chord"`, `"hellinger"`, `"binary"`, `"clr"`, `"rclr"` or
#' `"log"`), so that new samples are normalized as the fit's were.
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [splsda_tune()], [predict.mieco()], [plsda()],
#'   [oplsda()], [permanova()], [count_ord()]
#'
#' @export
#' @examples
#'     # Sparse PLS-DA of iris, as if its measurements were counts.
#'     counts <- round(iris[, 1:4] * 10)
#'     ord    <- splsda(counts, 'Species', iris, n_features = c(2, 1))
#'     ord
#'     plot(ord)
#'     attr(ord, 'selected')
#'
#'     # Predict held-out samples.
#'     train <- seq(1, 150, by = 2)
#'     fit   <- splsda(counts[train, ], iris$Species[train], n_features = 2)
#'     pred  <- predict(fit, counts[-train, ])
#'     table(pred, iris$Species[-train])
#'
#'     # CLR-transformed microbiome counts, 5 features per component.
#'     grp <- rep(c('a', 'b'), length.out = nrow(ex_counts))
#'     ord <- splsda(ex_counts, grp, n_features = 5, norm = 'clr', pseudocount = 1)
#'     attr(ord, 'selected')
#'     plot(ord, type = 'rank')
#'
splsda <- function (
    counts, groups, data = NULL, n_features = 10L, margin = 1L,
    norm = 'none', pseudocount = 'auto', scale = TRUE, n_axes = 2L,
    max_iters = 500L, tol = 1e-6, split = NULL, cpus = n_cpus() ) {
  native_fn('splsda')
}


# predict() of an splsda() result (see ?splsda, "Predictions").
predict_mieco_splsda <- function (
    object, counts, margin = 1L, n_axes = NULL, prediction = 'max',
    type = 'class', cpus = n_cpus(), ... ) {
  native_predict()
}


#' Choose sPLS-DA's Number of Features and Components by Cross-Validation
#'
#' Estimates by repeated, stratified cross-validation how well an
#' [splsda()] model classifies new samples, for each number of features
#' in a grid, one component at a time, and chooses the number of features
#' for each component and the number of components (as
#' `mixOmics::tune.splsda()`; Rohart et al. 2017).
#'
#' @inheritParams splsda
#'
#' @param n_features  The numbers of features to try (`mixOmics`'
#'        `test.keepX`): a vector of whole numbers, tried for every
#'        component, or a list with one such vector per component (a
#'        single number fixes that component, as `mixOmics`'
#'        `already.tested.X`). Values above the number of features become
#'        it. Default: `c(5, 10, 15, 20, 30, 50)`.
#'
#' @param n_axes  The number of components to tune. Default: the number of
#'        groups (Rohart et al. found one fewer usually enough), or the
#'        length of `n_features` when it is a list.
#'
#' @param prediction  How to assign each held-out sample to a group:
#'        `"max"`, `"centroids"` or `"mahalanobis"` (see [splsda()]'s
#'        **Predictions**). Default: `"max"`.
#'
#' @param norm  As for [splsda()], a normalization that treats each sample
#'        on its own, so that held-out samples are normalized as the
#'        training ones: `"none"` (the default), `"percent"`, `"chord"`,
#'        `"hellinger"`, `"binary"`, `"clr"`, `"rclr"` or `"log"`.
#'
#' @param measure  The error to minimize: `"ber"`, the balanced error rate
#'        (the mean over the groups of the share of each group's samples
#'        misclassified), or `"overall"`, the share of all samples
#'        misclassified. Default: `"ber"`.
#'
#' @param n_folds  The number of folds. Each repeat splits the samples into
#'        `n_folds` folds with about the same share of each group (stratified;
#'        drawn with `seed`). `n_folds` equal to the number of samples is
#'        leave-one-out cross-validation, which is run once whatever
#'        `n_repeats`. `"auto"` uses 5, or fewer where the data have
#'        fewer: as many as the smallest group has samples, but at least 2.
#'        A message says which (see [mieco_conditions]); `NULL` is the
#'        same. Default: `"auto"`.
#'
#' @param folds  The folds instead: a vector with each sample's fold (any
#'        labels), or a column name of `data`, for one repeat; or a matrix
#'        with one row per sample and one column per repeat. Overrides
#'        `n_folds`, `n_repeats` and `seed`. Default: `NULL`.
#'
#' @param n_repeats  How many times to repeat the cross-validation with new
#'        folds (`mixOmics`' `nrepeat`). At least 3 are needed to choose the
#'        number of components. Default: `10`.
#'
#' @param alpha  The significance level of the t-tests that choose the
#'        number of components. Default: `0.01`.
#'
#' @param seed  An integer seed for the folds. Default: `0`.
#'
#' @return A list, a mieco result of kind `splsda_tune` (see [mieco]):
#'
#'   \item{`error`}{A data frame with one row per component and number of
#'     features tried: `component`, `n_features`, `error` (the mean over
#'     repeats of the cross-validated error) and `error_sd` (its standard
#'     deviation over repeats; `NA` for one repeat).}
#'   \item{`n_features`}{The chosen number of features for each component:
#'     the one with the smallest mean error (the fewest features, on ties),
#'     given those chosen for the components before it.}
#'   \item{`n_axes`}{The chosen number of components (see "Details"), or
#'     `NA` with fewer than 3 repeats.}
#'   \item{`error_repeats`}{The error of each repeat (rows) with the chosen
#'     numbers of features, for 1, 2, ... components (columns).}
#'   \item{`error_class`}{The error rate of each group (rows) with the
#'     chosen numbers of features, for 1, 2, ... components (columns), the
#'     mean over repeats.}
#'   \item{`folds`}{Each sample's fold (rows) in each repeat (columns).}
#'
#'   Attributes `method` (`"splsda_tune"`), `prediction`, `measure` and
#'   `alpha`.
#'
#' @section Plots:
#' `plot()` of the result draws [plot_curve()]: the mean cross-validated
#' error against the number of features, one line per component, with
#' bars of one standard deviation over repeats, and the chosen number of
#' features marked. Arguments after `x` (`...`) go to
#' [graphics::plot.default()], such as `main`, `xlab` or `log`.
#'
#' @details
#'
#' **Cross-validation**
#'
#' For component \eqn{h}, each number of features in its grid is tried
#' with the numbers already chosen for components \eqn{1, \ldots, h - 1}:
#' for each repeat and fold, [splsda()] with \eqn{h} components is fitted to
#' the other folds (normalized, centred and scaled on their own), the
#' held-out samples are assigned to groups with
#' `predict()` (`prediction`; see [splsda()]), and the error
#' (`measure`) of the repeat is measured over all samples' predictions. The
#' number of features with the smallest mean error over repeats is chosen.
#' This is `mixOmics::tune.splsda()`'s procedure: given the same folds, the
#' errors are the same, for every `prediction` and `measure`. A sample
#' predicted as no group (a `"mahalanobis"` tie) counts as misclassified.
#'
#' **The number of components**
#'
#' As `mixOmics::tune.splsda()` (Rohart et al. 2017): starting from one
#' component, each further component \eqn{h} is compared with the best so
#' far, \eqn{b}, by a one-sided paired t-test of the repeats' errors (is
#' \eqn{b}'s error greater than \eqn{h}'s?); if its p-value is below `alpha`,
#' \eqn{h} becomes the best. (When the differences are all equal, so that
#' the t-test is undefined, \eqn{h} is better if they are positive.)
#' `mixOmics` 6.26 uses 0.01 whatever its `signif.threshold`.
#'
#' **Cost and reproducibility**
#'
#' Each component costs one fit per number of features, fold and repeat.
#' Each fit's products are threaded; results are identical for any number
#' of `cpus`, and for a given `seed`.
#'
#' @references
#' `r mieco_refs('rohart2017')`
#'
#' @seealso [splsda()], [predict.mieco()], [mieco_plots]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     counts <- round(iris[, 1:4] * 10)
#'     tune   <- splsda_tune(
#'       counts, 'Species', iris, n_features = 1:4, n_folds = 5,
#'       n_repeats = 3, cpus = 1 )
#'     tune
#'     plot(tune)
#'
#'     # Then fit with the choices.
#'     splsda(counts, 'Species', iris, n_features = tune$n_features)
#'
splsda_tune <- function (
    counts, groups, data = NULL, n_features = c(5, 10, 15, 20, 30, 50),
    margin = 1L, norm = 'none', pseudocount = 'auto', scale = TRUE,
    n_axes = NULL, prediction = 'max', measure = 'ber', n_folds = 'auto',
    folds = NULL, n_repeats = 10L, alpha = 0.01, max_iters = 500L,
    tol = 1e-6, seed = 0L, cpus = n_cpus() ) {
  native_fn('splsda_tune')
}


#------------------------------------------------------------------------------
# print() and plot() of splsda_tune()
#------------------------------------------------------------------------------

# print() of a splsda_tune() result.
print_mieco_splsda_tune <- function (x, ...) {

  R    <- nrow(x$error_repeats)
  H    <- length(x$n_features)
  meas <- if (attr(x, 'measure') == 'ber') 'balanced error rate' else 'overall error rate'

  cat(sprintf(
    'sPLS-DA tuning: %d component%s, %d folds, %d repeat%s; %s, "%s" prediction\n',
    H, if (H == 1) '' else 's', max(x$folds[, 1]),
    R, if (R == 1) '' else 's', meas, attr(x, 'prediction') ))

  err <- x$error
  best <- err[err$n_features == x$n_features[err$component], , drop = FALSE]
  best <- best[!duplicated(best$component), , drop = FALSE]
  tab <- data.frame(
    component  = names(x$n_features),
    n_features = unname(x$n_features),
    error      = sprintf('%.3f', best$error),
    error_sd   = ifelse(is.na(best$error_sd), '', sprintf('%.3f', best$error_sd)) )
  print(tab, row.names = FALSE, right = FALSE)
  if (is.na(x$n_axes)) cat('Number of components: not chosen (fewer than 3 repeats)\n')
  else cat(sprintf('Number of components: %d\n', x$n_axes))
  invisible(x)
}


# Draws a splsda_tune() result (see ?splsda_tune, "Plots").
plot_mieco_splsda_tune <- function (x, ...) drawn_by_core()


#------------------------------------------------------------------------------
# Internals (also for block_splsda())
#------------------------------------------------------------------------------

splsda_match <- function (x, arg, choices) {
  if (!is.character(x) || length(x) != 1 || is.na(x))
    stop_input(sprintf('`%s` must be one of %s.', arg, name_list(choices)), arg = arg)
  i <- pmatch(tolower(x), choices)
  if (is.na(i))
    stop_input(sprintf('`%s` must be one of %s.', arg, name_list(choices)), arg = arg)
  choices[[i]]
}
