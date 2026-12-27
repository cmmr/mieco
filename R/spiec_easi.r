# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# SPIEC-EASI (Kurtz et al. 2015): the pipeline and StARS written from the
# papers alone; the solvers are ported from scikit-learn (src/core/spiec_easi.c).
# See plans/spiec_easi.md.



#' SPIEC-EASI Networks
#'
#' Estimates which features are **conditionally** associated, given all the
#' others, with SPIEC-EASI (Kurtz et al. 2015): a sparse network whose
#' edges are the non-zero entries of the inverse covariance matrix of the
#' clr-transformed counts. `spiec_easi_mb()` finds each feature's
#' neighbours by a lasso regression on all the others (Meinshausen &
#' Bühlmann 2006), and `spiec_easi_glasso()` estimates the whole sparse
#' inverse covariance matrix at once (the graphical lasso, Friedman et al.
#' 2008). The amount of sparsity is chosen by StARS stability selection
#' (Liu et al. 2010).
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        The network is over the **features** (the columns when `margin =
#'        1`), and needs at least 3 features and 4 samples.
#'
#' @param pseudocount  Added to every count before the clr transform.
#'        Default `1`, as SPIEC-EASI adds "a unit pseudo count" (this is part
#'        of the method, so it is not mieco's usual `NULL`). `NULL` adds
#'        half the smallest non-zero value when there are zeros, with a
#'        warning, as mieco's other log-ratio functions do.
#'
#' @param rule  `spiec_easi_mb()` only. How to combine the two
#'        neighbourhood regressions into an edge: `'or'` (the default, as in
#'        SpiecEasi) links \eqn{i} and \eqn{j} when either selects the other;
#'        `'and'` when both do.
#'
#' @param n_lambdas  How many values of the penalty \eqn{\lambda} to try,
#'        log-spaced from \eqn{\lambda_{\max}} (the largest absolute
#'        correlation, at which the network is empty) down to
#'        `lambda_min_ratio` times it. Default `20L`.
#'
#' @param lambda_min_ratio  The smallest \eqn{\lambda} of the path, as a
#'        fraction of \eqn{\lambda_{\max}}. Default `1e-3`.
#'
#' @param lambda  A decreasing vector of penalties to use instead of the
#'        path that `n_lambdas` and `lambda_min_ratio` make. Default `NULL`.
#'
#' @param n_subsamples  How many subsamples StARS draws. Default `20L`.
#'
#' @param subsample_size  How many samples each subsample has, fewer than
#'        the whole. `NULL` (the default) takes \eqn{\lfloor 0.8 n
#'        \rfloor}{floor(0.8 n)} when \eqn{n \le 144} and \eqn{\lfloor 10
#'        \sqrt{n} \rfloor}{floor(10 sqrt(n))} above, as SpiecEasi does.
#'
#' @param max_instability  StARS's cap \eqn{\beta} on the instability: the
#'        selected network is the densest one along the path whose
#'        instability stays at or below this. Default `0.05`. See
#'        **StARS**.
#'
#' @param max_iters  The most iterations of the solver: of the graphical
#'        lasso's sweeps over the columns (each column's lasso may take as
#'        many, and at least 20), or of each regression's coordinate descent
#'        for `spiec_easi_mb()`. Default `100L`.
#'
#' @param tol  The solver's convergence tolerance. For
#'        `spiec_easi_glasso()`, on the graphical lasso's duality gap (each
#'        column's lasso stops at a hundredth of it, relative to the
#'        column's squared norm); for `spiec_easi_mb()`, on each
#'        regression's duality gap (the features are standardized). Default
#'        `1e-6` (scikit-learn's is `1e-4`; the smaller value follows
#'        SpiecEasi's estimates more closely, for little more time).
#'
#' @param seed  An integer seed for drawing the subsamples. The same `seed`
#'        gives the same results, for any number of `cpus`.
#'
#' @param clust  Whether and how to cluster the features (rows and columns)
#'        of the result, as for [vlr()] (see [beta_div()]'s `clust`). The
#'        weights are clustered as the dissimilarities \eqn{1 - w}.
#'
#' @return A `dist` object **over the features** (the packed lower
#'   triangle, as [sparcc()] returns), labelled with the feature names, a
#'   mieco result of kind `dist` (see [mieco]), titled by the method (such
#'   as `"SPIEC-EASI (neighbourhood selection)"`). It holds the edge weights of the
#'   selected network, and 0 for pairs with no edge: for
#'   `spiec_easi_glasso()`, the partial correlations
#'   \eqn{-\Theta_{ij} / \sqrt{\Theta_{ii} \Theta_{jj}}} of the estimated
#'   inverse covariance \eqn{\Theta}; for `spiec_easi_mb()`, the mean of
#'   the two regression coefficients \eqn{(\beta_{ij} + \beta_{ji}) / 2},
#'   as SpiecEasi's `symBeta()` gives them (so an edge that only one of the
#'   two regressions selects has half of that one's coefficient). Besides
#'   `dist`'s `Size`, `Labels`, `Diag` and `Upper`, its attributes are:
#'
#'   * `method`: `"spiec_easi_mb"` or `"spiec_easi_glasso"`.
#'   * `n_samples`: the number of samples.
#'   * `lambda_selected`: the \eqn{\lambda} that StARS selected.
#'   * `max_instability`: the cap it was selected with.
#'   * `lambda`: the whole path of \eqn{\lambda}, decreasing.
#'   * `instability`: StARS's (monotonized) instability at each
#'     \eqn{\lambda} of the path, down to the first one above
#'     `max_instability`, and `NA` after it, where StARS stops (see
#'     **StARS**).
#'   * `stability`: each pair's edge frequency over the subsamples at the
#'     selected \eqn{\lambda}, **parallel to the triangle** (same length and
#'     order: `stability[k]` belongs to `x[k]`), from 0 to 1. Kurtz et al.
#'     use it to rank the edges.
#'   * `order`: with `clust`, each feature's position in the input.
#'
#'   The weights are a **similarity** in a `dist` container whose zeros mean
#'   "no edge": [assoc_network()] makes a network of the non-zero entries
#'   by default, and [assoc_pairs()] lists them. `plot(x)` draws them as a
#'   heatmap ([plot_heatmap()]), and [plot_curve()] the StARS path (see
#'   [dist_plots]). They must not be given as `dm` to an
#'   ordination or test.
#'
#' @details
#' **Conditional dependence.** A correlation network links two features
#' whenever they vary together, also when they only both follow a third
#' one. In a Gaussian graphical model, features \eqn{i} and \eqn{j} are
#' independent **given all the others** exactly when entry \eqn{(i, j)} of
#' the inverse covariance matrix \eqn{\Theta = \Sigma^{-1}} is 0. SPIEC-EASI
#' estimates where those zeros are, which removes such indirect links.
#'
#' **The pipeline.** The counts are transformed to
#' \eqn{z = \mathrm{clr}(x + \text{pseudocount})} per sample. The clr
#' removes the samples' totals, and with many features its covariance is
#' close to that of the log absolute abundances (Kurtz et al. 2015). The
#' estimators work on the \eqn{D \times D} correlation matrix \eqn{S} of
#' \eqn{z} (each feature is standardized over the samples), and \eqn{\lambda_{\max} =
#' \max_{i \ne j} |S_{ij}|}.
#'
#' * `spiec_easi_mb()`, S-E(MB): for each feature \eqn{i}, the lasso
#'   \eqn{\min_\beta \frac{1}{2n} \|z_i - Z_{-i}\beta\|^2 + \lambda
#'   \|\beta\|_1} on the standardized \eqn{z}. Its non-zero coefficients
#'   are \eqn{i}'s neighbourhood, and `rule` combines the two
#'   neighbourhoods of each pair.
#' * `spiec_easi_glasso()`, S-E(glasso): \eqn{\min_{\Theta \succ 0}
#'   \mathrm{tr}(S\Theta) - \log\det\Theta + \lambda \|\Theta\|_1}, with the
#'   penalty on every entry, the diagonal included (as SpiecEasi, through
#'   huge, and Friedman et al. 2008).
#'
#' MB is the faster of the two, and was the more accurate in Kurtz et al.'s
#' simulations; the graphical lasso gives a positive definite estimate of
#' \eqn{\Theta}, and so partial correlations as weights. Each path is fitted
#' with warm starts, from the largest \eqn{\lambda} down.
#'
#' **StARS.** The penalty is chosen by stability (Liu et al. 2010): the
#' whole path is fitted again on each of `n_subsamples` subsamples of
#' `subsample_size` samples (drawn without replacement, with the clr
#' standardized on each subsample), and \eqn{\hat\theta_{ij}(\lambda)} is the
#' fraction of them in which \eqn{i} and \eqn{j} are linked. The
#' instability is \eqn{D(\lambda) = \sum_{i \ne j} 2\hat\theta_{ij}(1 -
#' \hat\theta_{ij}) / \binom{D}{2}} (the sum over both triangles, as
#' SpiecEasi's StARS computes it: twice Liu et al.'s average over pairs),
#' made monotone from the largest \eqn{\lambda} down, \eqn{\bar D(\lambda_k)
#' = \max_{l \le k} D(\lambda_l)}. The smallest \eqn{\lambda} with
#' \eqn{\bar D \le} `max_instability` is selected, and the network is the
#' fit to all the samples at that \eqn{\lambda}. If even the first
#' \eqn{\lambda} is above the cap, the first is taken, with a warning; if
#' the last is selected, a warning says that the path may be too short
#' (lower `lambda_min_ratio`).
#'
#' Since \eqn{\bar D} never decreases, no \eqn{\lambda} after the first one
#' above the cap can be selected: the subsamples are fitted one
#' \eqn{\lambda} at a time, all together, and StARS stops there. The
#' selection is the same as along the whole path, and the badly conditioned
#' end of the path, which takes most of the time (see **The end of the
#' path**), is usually never fitted.
#'
#' **Which to use.** In Kurtz et al.'s (2015) simulations S-E(MB) beat
#' SparCC and CCREPE in almost all benchmark scenarios, but a 2025 preprint
#' finds [sparcc()] more robust on realistic data.
#'
#' **Zero variance.** A feature whose clr values are all equal has no
#' correlations; it is kept in the result as an isolated feature (no edges),
#' with a warning. In a subsample, such a feature is isolated silently.
#'
#' **The end of the path.** The clr values of the \eqn{D} features sum to 0
#' in every sample, so their correlation matrix is singular: near
#' \eqn{\lambda = 0}, the problems are badly conditioned. The solvers may
#' then not converge within `max_iters` (a warning is given only for fits
#' at or above the selected \eqn{\lambda}, which are the ones that shape
#' the result), and MB's coefficients can exceed 1 in absolute value. The
#' graphical lasso can fail outright there, when its working covariance
#' stops being positive definite (scikit-learn raises an error in that
#' case): a subsample's path then stops at that \eqn{\lambda}, and StARS
#' chooses among the \eqn{\lambda} before the first failure in any
#' subsample, with a warning if it would have gone further. The selected
#' \eqn{\lambda} is usually far above that point.
#'
#' @section Cost:
#'   StARS fits the path down to the first \eqn{\lambda} above the cap on
#'   each of `n_subsamples` subsamples, and the full data once more down to
#'   the selected \eqn{\lambda}. At each \eqn{\lambda}, the subsamples are
#'   fitted in parallel on `cpus` threads. Each subsample keeps its fit (and
#'   its correlation matrix) between \eqn{\lambda}s: \eqn{2 D^2} doubles
#'   for \eqn{D} features (16 MB for 1,000), or \eqn{D^2} when the
#'   subsamples would need more than 2 GB together. Beyond that, each
#'   subsample's whole path is fitted on its own thread instead, with the
#'   same results, but more slowly. Each thread also needs about \eqn{3 D^2}
#'   doubles, and the threads are limited to 2 GB. The graphical lasso's
#'   cost per sweep grows as \eqn{D^3} in the worst case, MB's as \eqn{D^2}
#'   per regression; filter out rare features first for large tables.
#'
#' @section Differences from SpiecEasi:
#'   With the same settings, the \eqn{\lambda} path, the subsample
#'   frequencies given the same subsamples, and the selected network agree
#'   with `SpiecEasi::spiec.easi(method = "mb" / "glasso")`, and the weights
#'   agree to the solvers' tolerances. Otherwise:
#'
#'   * The subsamples are drawn with mieco's own generator (PCG), one
#'     stream per subsample, so results are the same on every platform and
#'     for any number of `cpus`, but differ from SpiecEasi's, which uses R's
#'     random numbers. With few subsamples, StARS may then select a
#'     neighbouring \eqn{\lambda}.
#'   * The solvers are scikit-learn's coordinate descent (graphical lasso
#'     and lasso), with the diagonal penalized as in huge, where SpiecEasi
#'     calls huge's. They solve the same problems, to different tolerances.
#'     The graphical lasso's inner lasso stops at a hundredth of `tol`
#'     (scikit-learn stops both at the same tolerance, and can then fail to
#'     converge). With fewer samples than features, the lasso's solution
#'     is not unique at small \eqn{\lambda}, and MB's networks there can
#'     differ from huge's; the selected network is usually far above.
#'   * `spiec_easi_glasso()` returns partial correlations; SpiecEasi's
#'     `getOptiCov()` gives the inverse covariance itself.
#'   * StARS stops at the first \eqn{\lambda} above the cap, which gives
#'     the same selection as SpiecEasi's StARS (unlike its approximate
#'     `sel.criterion = "bstars"`), in a fraction of the time; the
#'     `instability` after it is `NA`.
#'   * The defaults are SpiecEasi's (`nlambda = 20`, `lambda.min.ratio =
#'     1e-3`, `rep.num = 20`, `thresh = 0.05`, `sym = "or"`, and pulsar's
#'     subsample size), with SpiecEasi's argument names in mieco's
#'     style; but `tol`, and the graphical lasso's tighter inner tolerance,
#'     are mieco's.
#'
#' @section Same names in other packages:
#'   None: SpiecEasi's function is `spiec.easi()`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('kurtz2015', 'meinshausen2006', 'friedman2008', 'liu2010', 'pedregosa2011')`
#'
#' @seealso [assoc_network()], the network of the selected edges;
#'   [assoc_pairs()]; [sparcc()], correlations rather than conditional
#'   dependence; [feature_assoc()]; [dist_plots].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 80 samples of 15 taxa: 2 depends on 1, and 4 on 3.
#'     set.seed(1)
#'     basis <- matrix(rnorm(80 * 15), 80, 15)
#'     basis[, 2] <- basis[, 1] + rnorm(80, sd = 0.5)
#'     basis[, 4] <- basis[, 3] - rnorm(80, sd = 0.5)
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 80, 15,
#'       dimnames = list(NULL, paste0('OTU', 1:15)) )
#'
#'     net <- spiec_easi_mb(counts, cpus = 1)
#'     net
#'
#'     # The selected edges, with their stability over the subsamples
#'     assoc_pairs(net)
#'
#'     # The network
#'     assoc_network(net)
#'
#'     # The StARS path
#'     plot(net, type = 'curve')
#'
#'     net <- spiec_easi_glasso(counts, cpus = 1)
#'     plot(net)
#'
spiec_easi_mb <- function (
    counts, margin = 1L, pseudocount = 1, rule = 'or',
    n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
    n_subsamples = 20L, subsample_size = NULL,
    max_instability = 0.05, max_iters = 100L, tol = 1e-6,
    clust = NULL, seed = 0L, cpus = n_cpus() ) {
  native_fn('spiec_easi_mb')
}


#' @rdname spiec_easi_mb
#' @export
spiec_easi_glasso <- function (
    counts, margin = 1L, pseudocount = 1,
    n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
    n_subsamples = 20L, subsample_size = NULL,
    max_instability = 0.05, max_iters = 100L, tol = 1e-6,
    clust = NULL, seed = 0L, cpus = n_cpus() ) {
  native_fn('spiec_easi_glasso')
}



#------------------------------------------------------------------------------
# plot(type = 'curve'): the StARS path
#------------------------------------------------------------------------------

# The StARS path of a spiec_easi_*() result: instability against lambda,
# with the cap and the selected lambda.
spiec_easi_plot_stability <- function (x, args) {

  lam  <- attr(x, 'lambda',          exact = TRUE)
  inst <- attr(x, 'instability',     exact = TRUE)
  sel  <- attr(x, 'lambda_selected', exact = TRUE)
  cap  <- attr(x, 'max_instability', exact = TRUE)
  if (is.null(lam) || is.null(inst) || is.null(sel) || is.null(cap))
    stop_input(
      'plot_curve() needs the StARS path of a spiec_easi_mb() or ',
      'spiec_easi_glasso() result.', arg = 'x' )
  if (any(lam <= 0))
    stop_input('plot_curve() needs positive lambdas (a log scale).', arg = 'x')

  main <- mieco_title(x)
  if (is.null(main)) main <- 'SPIEC-EASI'
  ll <- log(lam)

  plot_do(
    graphics::plot.default, c(list(ll, inst), args),
    list(type = 'b', pch = 20, col = PLOT_MUTED, las = 1, main = main,
         sub = sprintf('lambda = %s selected', format(sel, digits = 3)),
         xlab = 'log(lambda)', ylab = 'Instability',
         ylim = range(c(0, inst, cap), na.rm = TRUE),
         xlim = if (length(ll) > 1L) rev(range(ll)) else ll + c(0.5, -0.5)) )
  graphics::abline(h = cap, lty = 2, col = 'grey40')
  graphics::abline(v = log(sel), lty = 2, col = PLOT_HIGHLIGHT)
  graphics::points(log(sel), inst[match(sel, lam)], pch = 19, col = PLOT_HIGHLIGHT)
}
