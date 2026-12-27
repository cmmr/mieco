# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' DIABLO: Multi-Block Sparse PLS Discriminant Analysis
#'
#' Supervised integration of several tables measured on the same samples
#' (a microbiome, a metabolome, a host transcriptome, ...): for each table
#' ("block"), sparse components that both separate known groups and agree
#' with the other blocks' components, each built from a chosen number of
#' features. DIABLO (Singh et al. 2019) is a multi-block [splsda()]: sparse
#' generalized canonical correlation analysis (SGCCA; Tenenhaus et al. 2014)
#' with the groups' dummy matrix as one more block. Gives the same results
#' as `mixOmics::block.splsda()`, computed straight from sparse input
#' without forming any dense table.
#'
#' @inherit pseudocount_section
#'
#' @param counts  A named list of two or more tables (one is allowed) over
#'        the same samples: count tables of any type mieco reads, or
#'        numeric matrices or data frames of other measurements (such as
#'        log intensities, which may be negative, with `norm = "none"`).
#'        When every table has sample names, the samples are matched by
#'        name (the first table's order is kept); otherwise they must be in
#'        the same order. Unnamed lists are named `"block1"`, `"block2"`,
#'        etc.
#'
#' @param groups  The group of each sample: a vector with one value per
#'        sample, or the name of a column of `data`. As for [plsda()].
#'
#' @param data  A data frame with a column named by `groups`, its rows
#'        matched to the samples by name (or in order).
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param n_features  The number of features each block's components keep
#'        (`mixOmics`' `keepX`): a list with one element per block (matched
#'        by name, or in order), each one whole number for every component
#'        or one per component, or `NULL` for all of that block's features.
#'        A single vector applies to every block. Values above a block's
#'        number of features keep them all. Default: `NULL`, every feature.
#'
#' @param design  How strongly the blocks' components are linked to each
#'        other (each block's link to the groups is always 1): one number
#'        between 0 and 1 for every pair of blocks, `"full"` (1) or `"null"`
#'        (0), or a symmetric matrix with one row and column per block
#'        (matched by name when it has names). Default: `0.1` (Singh et al.
#'        2019's recommendation: mostly discrimination; see Details).
#'
#' @param margin,norm,pseudocount,scale  As for [plsda()]: one value for
#'        every block, or a list (or vector) with one per block. `scale`
#'        scales each block's features to unit variance. A `pseudocount` of
#'        `"auto"` (the default) adds nothing to a block without zeros, else
#'        half its smallest value above zero, to two significant digits, and
#'        one message gives the blocks' values (see [mieco_conditions]);
#'        `NULL` is the same.
#'
#' @param n_axes  The number of components of every block (`mixOmics`'
#'        `ncomp`). Default: `2`, or the length of `n_features`' vectors
#'        when they give one value per component. Reduced to \eqn{n - 1}
#'        for \eqn{n} samples, or to the smallest block's number of
#'        features; and, with a warning, to the number of components that
#'        the blocks can fit.
#'
#' @param max_iters  The most iterations to run for each component
#'        (`mixOmics`' `max.iter`, which allows one more). Default: `500`.
#'
#' @param tol   The iterations for a component stop once the largest squared
#'        change in any block's (unit-length) weights is below `tol`
#'        (`mixOmics`' `tol`). Default: `1e-6`.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @section Predictions:
#' `predict(object, counts, margin = 1L, n_axes = NULL, prediction =
#' 'max', vote = 'weighted', type = 'class', cpus = n_cpus())` places new
#' samples on each block's components of the fit, assigns them to a group
#' in each block by one of `mixOmics`' prediction distances, and combines
#' the blocks' groups by a (weighted) vote (see [predict.mieco()]):
#'
#' * `counts`: the new samples: a named list of tables, a subset of the
#'   fit's blocks (matched by name), each with the fit's features (matched
#'   by name; extra features are ignored, missing ones taken as 0 with a
#'   warning). Blocks of the fit that are missing are left out of the vote,
#'   with a warning.
#' * `margin`: the margin containing samples in each table: one value, or
#'   one per block. Default: `1`.
#' * `n_axes`: how many of the fit's components to use. Default: all.
#' * `prediction`: how each block assigns a group (`mixOmics`' `dist`):
#'   `"max"` (the largest predicted dummy variable), `"centroids"` (the
#'   nearest group centroid of the block's components) or `"mahalanobis"`
#'   (the nearest in Mahalanobis distance), as for [splsda()] (see its
#'   **Predictions**). Default: `"max"`.
#' * `vote`: how the blocks' groups are combined: `"weighted"` (each
#'   block's vote weighted by its `block_weights`, averaged over all the
#'   fit's components; `mixOmics`' `WeightedVote`) or `"majority"`
#'   (`MajorityVote`). Default: `"weighted"`.
#' * `type`: what to return: `"class"` (the voted group), `"blocks"` (each
#'   block's group: a data frame with one factor column per block),
#'   `"scores"` (a list of each block's components) or `"dummy"` (a list of
#'   each block's predicted dummy matrix). Default: `"class"`.
#' * `cpus`: how many threads to use for normalizing `counts`.
#'
#' For `type = "class"`, it returns a factor with the fit's groups as
#' levels, named by sample; `NA` where the majority vote is tied (or a
#' block's Mahalanobis distances tie). Otherwise as `type` describes.
#'
#' Each block predicts on its own, exactly as an [splsda()] fit of that
#' block would (its own components, Y loadings and centroids). The majority
#' vote takes the group that most blocks predict, or `NA` when two or more
#' groups tie for most. The weighted vote sums each group's block weights
#' and takes the largest; a tie goes to the group whose label sorts last
#' (as `mixOmics`'s does; sorted by bytes, as in the C locale), so it is
#' never `NA` unless every block is. A block whose Mahalanobis distances tie
#' exactly gives `NA` and doesn't vote (`mixOmics` labels it `"a/b"`, a label
#' of its own in the majority vote).
#'
#' New samples are normalized as the fit's were (`norm`, `pseudocount`),
#' then centred and scaled by the fit's feature means and standard
#' deviations. Only normalizations that treat each sample on its own can be
#' used (see [splsda()]).
#'
#' @return A list, a mieco result of kinds `diablo` and `model` (see
#'   [mieco] and [mieco_kinds]):
#'
#'   * `scores`: a named list with one ordination per block (see
#'     "Ordination result" below), columns `"DIABLO1"`, `"DIABLO2"`, etc.:
#'     the block's components (`mixOmics`' `variates`), so that
#'     `plot(res$scores$metabolome)` plots one block. Each has [splsda()]'s
#'     attributes: `method` (`"diablo"`), `eig`, `prop`, `trace`,
#'     `loadings`, `weights` (`mixOmics`' `loadings`), `y_loadings` (the
#'     block's regression of the groups' dummy matrix on its scores, for
#'     prediction), `groups`, `centroids`, `selected`, `center`, `scale`,
#'     `norm`, `pseudocount`; and `feature_cor` (the correlation of each
#'     selected feature with the block's components: `mixOmics::plotVar()`'s
#'     coordinates) and `group_means` (each selected feature's mean in each
#'     group, in the normalized table).
#'   * `design`: the design matrix used, with a row and column for the
#'     groups (`"Y"`).
#'   * `y_weights`, `y_scores`: the weights and components of the groups'
#'     dummy matrix (`mixOmics`' `loadings$Y`, `variates$Y`).
#'   * `block_weights`: a matrix with one row per block and one column per
#'     component: the correlation of each block's component with the
#'     groups' (`mixOmics`' `weights`). Their means over the components
#'     weight the blocks' votes in `predict()` (see **Predictions**).
#'   * `correlation`: an array, blocks \eqn{\times} blocks \eqn{\times}
#'     components, of the correlations between the blocks' components.
#'   * `n_iters`: the iterations run for each component.
#'
#'   The list's attribute `method` is `"diablo"`, and its title is "DIABLO
#'   (Block Sparse PLS-DA)". `plot()` draws each block's samples
#'   ([plot_scatter()]); [plot_diablo()], [plot_variables()],
#'   [plot_bar()] (the weights) and [plot_circos()] are also available (see
#'   [diablo_plots]). `as.data.frame()` gives the selected features: a data
#'   frame with `block`, `component`, `feature` and `weight`.
#'
#' @details
#'
#' **Method**
#'
#' Each block \eqn{X_q} (\eqn{q = 1 \dots Q}) is centred and, with `scale`,
#' scaled, and the groups' dummy matrix \eqn{Y} likewise (scaled unless
#' every block has `scale = FALSE`). Component \eqn{h} finds a unit weight
#' vector \eqn{a_j} for every block (\eqn{Y} included) that maximizes
#' \deqn{\sum_{j \ne k} c_{jk} \mathrm{cov}(X_j a_j, X_k a_k)}{sum_{j != k}
#' c_jk cov(X_j a_j, X_k a_k)}
#' with `n_features` non-zero weights in each \eqn{a_q}, \eqn{c_{jk}} being
#' the design (1 between each block and \eqn{Y}). It is found by SGCCA's
#' block relaxation with the Horst scheme (Tenenhaus et al. 2014): start
#' each \eqn{a_q} from the top singular vectors of \eqn{X_q^T Y}, then
#' update the blocks in turn, \eqn{a_j \leftarrow S(X_j^T z_j) /
#' |S(X_j^T z_j)|}{a_j <- S(X_j' z_j) / |S(X_j' z_j)|} with
#' \eqn{z_j = \sum_{k \ne j} c_{jk} X_k a_k}{z_j = sum_{k != j} c_jk X_k
#' a_k} and \eqn{S} [splsda()]'s soft-thresholding (no thresholding for
#' \eqn{Y}), until the largest squared change in a weight vector is below
#' `tol`. Each block is then deflated on its own component, and \eqn{Y} on
#' the average of the blocks' regression deflations (as
#' `mixOmics::block.splsda()`'s regression mode).
#'
#' **The design**
#'
#' The links between blocks trade discrimination against agreement:
#' `design = 0` fits each block's sparse PLS-DA separately (they share only
#' the groups), and `design = 1` makes the blocks' components as correlated
#' as they can be. Singh et al. (2019) found 0.1 a good compromise, with
#' clearly better prediction than 1 and much of its agreement.
#'
#' **Normalization per block**
#'
#' Give each block the normalization that suits it: `norm = list(microbiome
#' = "clr", metabolome = "none")`, for instance, with `pseudocount` as a
#' list too. Blocks that aren't counts (log intensities, already
#' transformed values) are used as they are with `norm = "none"`.
#'
#' **Validate the separation**
#'
#' Supervised components separate the groups whether or not the groups
#' differ, so judge the model by cross-validation: [diablo_tune()] chooses
#' `n_features` and `n_axes` and estimates how well the model classifies
#' new samples, and `predict()` classifies new ones (see
#' **Predictions**).
#'
#' **Matching mixOmics**
#'
#' `diablo()` gives the same components, weights, selected features,
#' explained variance (`prop_expl_var`) and block weights (`weights`) as
#' `mixOmics::block.splsda(X, Y, ncomp, keepX, design)` with the same
#' `scale`, `tol` and `max.iter` (and its default `init = "svd"`,
#' `scheme = "horst"`), fitted to the normalized tables, up to each
#' component's sign: the same iterations from the same start.
#'
#' Differences:
#' * `design` defaults to 0.1; `mixOmics` uses 1 when `design` is missing.
#' * Features tied at a block's `n_features`-th largest weight are all
#'   kept, as by `mixOmics` and [splsda()].
#' * The starting vectors' signs are aligned (each block's singular vector
#'   with \eqn{Y} pointing the same way as the first block's); `mixOmics`
#'   takes LAPACK's signs, which can start the iterations elsewhere (the
#'   same fit when they converge to the same point).
#' * Each component's signs are set by the first block (its largest
#'   score is positive), for every block and \eqn{Y} together.
#' * `mixOmics::block.splsda()`'s `near.zero.var`, missing values and the
#'   centroid and factorial schemes are not supported: tables must have no
#'   `NA`s.
#'
#' **Relation to other methods**
#'
#' With one block, `diablo()` is [splsda()] (at convergence). Unsupervised
#' methods for several tables give different answers: co-inertia analysis
#' finds the shared structure of exactly two tables with no groups, and
#' joint robust PCA gives all tables one set of sample scores. Use DIABLO
#' to discriminate known groups and select the features of each table that
#' do so together.
#'
#' **Component signs and reproducibility**
#'
#' Results are identical from run to run and for any number of `cpus`.
#'
#' @references
#' `r mieco_refs('singh2019', 'tenenhaus2014', 'tenenhaus2011', 'cao2011', 'rohart2017')`
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @seealso [diablo_tune()], [predict.mieco()], [diablo_plots],
#'   [splsda()], [plsda()]
#'
#' @export
#' @examples
#'     # Two blocks measured on the same 40 samples.
#'     set.seed(1)
#'     grp   <- rep(c('a', 'b'), each = 20)
#'     micro <- matrix(rpois(40 * 30, 5), 40, 30,
#'                     dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
#'     micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
#'     metab <- matrix(rnorm(40 * 20), 40, 20,
#'                     dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
#'     metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2
#'
#'     res <- diablo(list(micro = micro, metab = metab), grp,
#'                   n_features = list(micro = 5, metab = 3),
#'                   norm = list(micro = 'clr', metab = 'none'),
#'                   pseudocount = list(micro = 1, metab = NULL))
#'     res
#'     res$scores$micro
#'     plot(res)
#'     plot(res, type = 'diablo')
#'     as.data.frame(res)
#'
#'     # Classify new samples.
#'     train <- c(1:15, 21:35)
#'     fit   <- diablo(list(micro = micro[train, ], metab = metab[train, ]),
#'                     grp[train], n_features = 5)
#'     predict(fit, list(micro = micro[-train, ], metab = metab[-train, ]))
#'     predict(fit, list(micro = micro[-train, ], metab = metab[-train, ]),
#'             type = 'blocks', prediction = 'centroids')
diablo <- function (
    counts, groups, data = NULL, n_features = NULL, design = 0.1,
    margin = 1L, norm = 'none', pseudocount = 'auto', scale = TRUE,
    n_axes = 2L, max_iters = 500L, tol = 1e-6, cpus = n_cpus() ) {
  native_fn('diablo')
}


#------------------------------------------------------------------------------
# Internals of diablo()
#------------------------------------------------------------------------------


# predict() of a diablo() result (see ?diablo, "Predictions").
predict_mieco_diablo <- function (
    object, counts, margin = 1L, n_axes = NULL, prediction = 'max',
    vote = 'weighted', type = 'class', cpus = n_cpus(), ... ) {
  native_predict()
}


#' Choose DIABLO's Numbers of Features and Components by Cross-Validation
#'
#' Estimates by repeated, stratified cross-validation how well a
#' [diablo()] model classifies new samples, for every combination of the
#' blocks' candidate numbers of features, one component at a time, and
#' chooses each block's number of features for each component and the
#' number of components (as `mixOmics::tune.block.splsda()`).
#'
#' @inheritParams diablo
#' @inheritParams splsda_tune
#'
#' @param n_features  The numbers of features to try (`mixOmics`'
#'        `test.keepX`): one vector of candidates for every block, or a
#'        list with one element per block (matched by name, or in order):
#'        a vector of candidates for every component, or a list of one
#'        vector per component (a single value fixes that component's
#'        number, as `mixOmics`' `already.tested.X`). Every combination of
#'        the blocks' candidates is tried for each component. Values above
#'        a block's number of features become that number. Default:
#'        `c(5, 10, 20)` for every block.
#'
#' @param n_axes  The number of components to tune. Default: `2`, or the
#'        length of `n_features`' per-component lists.
#'
#' @param prediction  How each block assigns a held-out sample to a group:
#'        `"max"`, `"centroids"` or `"mahalanobis"`, as for `predict()`
#'        of a [diablo()] result. Default: `"max"` (`mixOmics`'
#'        default).
#'
#' @param vote  How the blocks' groups are combined: `"weighted"` (the
#'        default, as `mixOmics`' `weighted = TRUE`) or `"majority"`.
#'
#' @param measure  The error to minimize: `"ber"`, the balanced error rate
#'        (the mean of the groups' error rates; the default), or
#'        `"overall"`, the proportion of samples misclassified.
#'
#' @return A list, a mieco result of kind `diablo_tune` (see [mieco]):
#'
#'   * `error`: a data frame with one row per component and combination
#'     tried: `component`, one column per block (its number of features),
#'     `error` (the mean over repeats) and `error_sd` (the standard
#'     deviation over repeats; `NA` with one repeat).
#'   * `n_features`: the chosen numbers of features, a list with one
#'     vector per block (one value per component), ready for [diablo()]'s
#'     `n_features`.
#'   * `n_axes`: the chosen number of components (see Details), or `NA`
#'     with fewer than 3 repeats.
#'   * `error_repeats`: each repeat's error at each component's chosen
#'     numbers of features (repeats \eqn{\times} components).
#'   * `error_class`: each group's error rate at each component's chosen
#'     numbers of features, averaged over repeats.
#'   * `performance`: the cross-validated errors of the chosen model with
#'     1, 2, ... components, for every `prediction`, by each block alone
#'     and by both votes (as `mixOmics::perf()`): a data frame with
#'     `component`, `prediction`, `vote` (`"majority"`, `"weighted"`, or
#'     the block whose own predictions they are), `error` and `error_sd`.
#'   * `folds`: each sample's fold in each repeat (samples \eqn{\times}
#'     repeats).
#'
#'   Attributes `method` (`"diablo_tune"`), `prediction`, `vote`, `measure`
#'   and `alpha`.
#'
#' @section Plots:
#' `plot()` of the result draws [plot_curve()]: the mean cross-validated
#' error of each combination of the blocks' numbers of features, one line
#' per component, with bars of one standard deviation over repeats, and
#' the chosen combination marked. Arguments after `x` (`...`) go to
#' [graphics::plot.default()], such as `main`.
#'
#' @details
#' For component \eqn{h}, with the numbers of features already chosen for
#' components \eqn{1 \dots h - 1}, every combination of the blocks'
#' candidates is fitted to each fold's training samples, the held-out
#' samples are classified by each block (`prediction`) and the blocks'
#' votes combined (`vote`), and the error (`measure`) is computed over all
#' samples for each repeat. The combination with the smallest mean error
#' over repeats is chosen (the first in the order of `error`, where the
#' first block's candidates vary fastest, on ties). Each fold is normalized,
#' centred and scaled on its own training samples, so only normalizations
#' that treat each sample on its own can be used (`norm` of `"none"`,
#' `"percent"`, `"chord"`, `"hellinger"`, `"binary"`, `"clr"`, `"rclr"` or
#' `"log"`; see [splsda()]). Held-out samples that
#' can't be classified (a tied majority vote, or a fold that can't fit the
#' components) count as errors.
#'
#' The number of components is chosen as by [splsda_tune()]: from
#' component 1, component \eqn{h} replaces the best so far when a one-sided
#' paired t-test of the repeats' errors says it is better at level
#' `alpha`.
#'
#' **Folds** are stratified by group, as `mixOmics`' are (each fold has
#' about the same share of each group), and drawn from `seed`, so results
#' are the same on every run and for any `cpus`; `n_folds` equal to the
#' number of samples is leave-one-out, run once. Pass `folds` to use your
#' own.
#'
#' **Cost**: each component fits (number of combinations) \eqn{\times}
#' `n_folds` \eqn{\times} `n_repeats` models, so a grid of 3 values for
#' each of 3 blocks fits 27 models per fold and component. The fits of one
#' fold run in parallel on `cpus` threads.
#'
#' **Matching mixOmics**: with the same folds, the errors, chosen numbers of
#' features and per-group errors equal `mixOmics::tune.block.splsda()`'s
#' (leave-one-out, or M-fold with the folds `mixOmics` drew), and the
#' `performance` errors equal `mixOmics::perf()`'s for the same model,
#' except the weighted vote of models with fewer components than fitted:
#' `perf()` weights each block by its correlations averaged over all the
#' model's components, and `performance` by those of the components used.
#'
#' @references
#' `r mieco_refs('rohart2017', 'singh2019')`
#'
#' @seealso [diablo()], [predict.mieco()], [splsda_tune()], [mieco_plots]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     grp   <- rep(c('a', 'b'), each = 20)
#'     micro <- matrix(rpois(40 * 30, 5), 40, 30,
#'                     dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
#'     micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
#'     metab <- matrix(rnorm(40 * 20), 40, 20,
#'                     dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
#'     metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2
#'
#'     tn <- diablo_tune(list(micro = micro, metab = metab), grp,
#'                       n_features = c(2, 5, 10), n_repeats = 3, cpus = 2)
#'     tn
#'     plot(tn)
#'     res <- diablo(list(micro = micro, metab = metab), grp,
#'                   n_features = tn$n_features)
diablo_tune <- function (
    counts, groups, data = NULL, n_features = c(5, 10, 20), design = 0.1,
    margin = 1L, norm = 'none', pseudocount = 'auto', scale = TRUE,
    n_axes = 2L, prediction = 'max', vote = 'weighted', measure = 'ber',
    n_folds = 'auto', folds = NULL, n_repeats = 10L, alpha = 0.01,
    max_iters = 500L, tol = 1e-6, seed = 0L, cpus = n_cpus() ) {
  native_fn('diablo_tune')
}


#------------------------------------------------------------------------------
# print(), as.data.frame() and plot() of diablo()
#------------------------------------------------------------------------------


# print() of a diablo() result.
print_mieco_diablo <- function (x, ...) {

  sc <- x$scores
  Q  <- length(sc)
  k  <- ncol(sc[[1]])
  n  <- nrow(sc[[1]])
  g  <- attr(sc[[1]], 'groups')

  cat(sprintf(
    '%s: %d block%s, %d samples, %d groups, %d component%s\n',
    mieco_title(x), Q, if (Q == 1) '' else 's', n, nlevels(g), k,
    if (k == 1) '' else 's' ))

  tab <- data.frame(
    block    = names(sc),
    features = vapply(sc, function (s) nrow(attr(s, 'weights')), integer(1)),
    check.names = FALSE )
  for (h in seq_len(k)) {
    nm <- colnames(sc[[1]])[[h]]
    tab[[paste('kept', nm)]] <- vapply(sc, function (s) length(attr(s, 'selected')[[h]]), integer(1))
    tab[[paste('cor Y', nm)]] <- sprintf('%.3f', x$block_weights[, h])
  }
  print(tab, row.names = FALSE, right = FALSE)

  if (Q > 1) {
    d  <- x$design[seq_len(Q), seq_len(Q), drop = FALSE]
    od <- d[upper.tri(d)]
    if (length(unique(od)) == 1) cat(sprintf('Design: %s between blocks, 1 with the groups\n', format(od[[1]])))
    else { cat('Design (1 with the groups):\n'); print(d) }
  }
  invisible(x)
}


# as.data.frame() of a diablo() result: its selected features, a row per
# block, component and feature.
as_data_frame_mieco_diablo <- function (x, row.names = NULL, optional = FALSE, ...) {
  rows <- lapply(names(x$scores), function (b) {
    s <- x$scores[[b]]
    w <- attr(s, 'weights')
    do.call(rbind, lapply(seq_len(ncol(w)), function (h) {
      sel <- attr(s, 'selected')[[h]]
      data.frame(
        block = b, component = colnames(w)[[h]], feature = as.character(sel),
        weight = unname(w[sel, h]),
        stringsAsFactors = FALSE )
    }))
  })
  out <- do.call(rbind, rows)
  if (is.null(out))
    out <- data.frame(block = character(0), component = character(0),
                      feature = character(0), weight = numeric(0), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}


#' Plots of a DIABLO Model
#'
#' `plot()` of a [diablo()] result draws [plot_scatter()], each block's
#' samples; [plot_diablo()] (with two or more blocks), [plot_variables()]
#' (with two or more components), [plot_bar()] (the weights) and
#' [plot_circos()] are also available:
#'
#' * [plot_scatter()]: each block's samples on two components, coloured by
#'   group, one panel per block (each block's ordination drawn as in
#'   [ord_plots]; `mixOmics::plotIndiv()`).
#' * [plot_diablo()]: the blocks' components on component `axis` against
#'   each other, coloured by group, with their correlations
#'   (`mixOmics::plotDiablo()`).
#' * [plot_variables()]: the correlation circle of every block's selected
#'   features on two components, coloured by block
#'   (`mixOmics::plotVar()`).
#' * [plot_bar()]: each block's non-zero weights on component `axis`,
#'   coloured by the group in which the feature's mean is largest
#'   (`mixOmics::plotLoadings(contrib = "max")`).
#' * [plot_circos()]: the blocks as arcs of a circle and their selected
#'   features as ticks, with a link between features of different blocks
#'   whose similarity is at least `cutoff` in absolute value, red when
#'   positive and blue when negative (`mixOmics::circosPlot()`). The
#'   similarity of two features is \eqn{\sum_h r_{1h} r_{2h}}, where
#'   \eqn{r_{ih}} is feature \eqn{i}'s correlation with its own block's
#'   component \eqn{h} (González et al. 2012, as generalized by
#'   `mixOmics`), over the components `axis` (default: all).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `axes`: for [plot_scatter()] and [plot_variables()], which two
#'   components to plot. Default: `c(1, 2)` (or `1` twice with one
#'   component).
#' * `axis`: for [plot_diablo()] and [plot_bar()], the component. For
#'   [plot_circos()], the components, default all.
#' * `blocks`: which blocks to plot (names or numbers). Default: all.
#' * `cutoff`: for [plot_circos()], the smallest absolute similarity to
#'   link. Default: `0.7`.
#' * `legend`: where to put the legend, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none. On
#'   [plot_scatter()], it is on the first block's panel; on
#'   [plot_diablo()] and [plot_bar()], beside all the panels.
#' * `col`: colours of the groups (or, for [plot_variables()] and
#'   [plot_circos()], of the blocks).
#' * `...`: graphical parameters such as `main`.
#'
#' @return `x`, invisibly.
#'
#' @references
#' `r mieco_refs('gonzalez2012')`
#'
#' @seealso [diablo()], [mieco_plots]
#'
#' @name diablo_plots
#' @examples
#'     set.seed(1)
#'     grp   <- rep(c('a', 'b', 'c'), each = 15)
#'     micro <- matrix(rpois(45 * 30, 5), 45, 30,
#'                     dimnames = list(paste0('s', 1:45), paste0('taxon', 1:30)))
#'     micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 8
#'     metab <- matrix(rnorm(45 * 20), 45, 20,
#'                     dimnames = list(paste0('s', 1:45), paste0('m', 1:20)))
#'     metab[grp == 'c', 1:2] <- metab[grp == 'c', 1:2] + 2
#'     metab[, 3] <- micro[, 1] / 4 + rnorm(45)
#'
#'     res <- diablo(list(micro = micro, metab = metab), grp,
#'                   n_features = list(micro = 6, metab = 4))
#'     plot(res)
#'     plot(res, type = 'diablo')
#'     plot_variables(res)
#'     plot(res, type = 'bar')
#'     plot_circos(res, cutoff = 0.5)
NULL


# Draws a diablo() result (see ?diablo_plots).
plot_mieco_diablo <- function (
    x, type = c('scatter', 'diablo', 'variables', 'bar', 'circos'),
    axes = c(1, 2), axis = NULL, blocks = NULL,
    cutoff = 0.7, legend = 'right', col = NULL, ... ) {

  if (missing(type)) type <- type[[1]]
  type <- splsda_match(type, 'type', c('scatter', 'diablo', 'variables', 'bar', 'circos'))
  pos  <- plot_legend_pos(legend)
  sc   <- x$scores
  bn   <- names(sc)
  k    <- ncol(sc[[1]])
  if (k == 0) stop_input('`x` has no components to plot.', arg = 'x')

  if (is.null(blocks)) use <- bn
  else {
    use <- if (is.numeric(blocks)) bn[blocks] else blocks
    if (!length(use) || anyNA(use) || !all(use %in% bn))
      stop_input(sprintf('`blocks` must name blocks of `x` (%s).', name_list(bn)), arg = 'blocks')
    use <- unique(use)
  }

  args  <- list(...)
  title <- if (is.null(args$main)) mieco_title(x) else args$main
  args$main <- NULL
  grp   <- attr(sc[[1]], 'groups')
  lev   <- levels(grp)
  gcol  <- if (!is.null(col) && type %in% c('scatter', 'diablo', 'bar')) rep_len(col, length(lev))
           else plot_palette(length(lev))
  bcol  <- if (!is.null(col) && type %in% c('variables', 'circos')) rep_len(col, length(bn))
           else plot_palette(length(lev) + length(bn))[length(lev) + seq_along(bn)]
  names(bcol) <- bn

  ax1 <- function (a, what) {
    if (is.null(a)) a <- 1L
    if (!is.numeric(a) || length(a) != 1 || !is.finite(a) || a %% 1 != 0 || a < 1 || a > k)
      stop_input(sprintf('`axis` must be a component number from 1 to %d.', k), arg = 'axis')
    as.integer(a)
  }

  if (type == 'bar') {
    a  <- ax1(axis)
    op <- graphics::par(mfrow = grDevices::n2mfrow(length(use)), oma = c(0, 0, 2, 0),
                        mar = c(3, 7, 2, 1))
    on.exit(graphics::par(op))
    leg <- plot_legend_spec(pos, lev, col = gcol, pch = 15)
    plot_legend_outer_reserve(leg, environment())
    for (b in use) {
      s   <- sc[[b]]
      w   <- attr(s, 'weights')[, a]
      sel <- attr(s, 'selected')[[a]]
      ii  <- if (is.character(sel)) match(sel, rownames(attr(s, 'weights'))) else sel
      gm  <- attr(s, 'group_means')
      gmi <- gm[match(as.character(sel), rownames(gm)), , drop = FALSE]
      top <- max.col(gmi, ties.method = 'first')
      ord <- rev(seq_along(sel))
      mp <- graphics::barplot(
        w[ii][ord], names.arg = as.character(sel)[ord], horiz = TRUE, las = 1,
        col = gcol[top][ord], border = NA, cex.names = 0.7, main = b, axisnames = FALSE )
      plot_axis(2, at = mp, labels = as.character(sel)[ord], las = 1, tick = FALSE, cex.axis = 0.7)
    }
    graphics::mtext(sprintf('%s: component %d', title, a), outer = TRUE, font = 2, cex = 1.1)
    plot_legend_outer_draw(leg)
    return (invisible(x))
  }

  # Circos.
  comps <- if (is.null(axis)) seq_len(k) else {
    if (!is.numeric(axis) || any(!axis %in% seq_len(k)))
      stop_input(sprintf('`axis` must be component numbers from 1 to %d.', k), arg = 'axis')
    unique(as.integer(axis)) }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || !is.finite(cutoff) || cutoff < 0 || cutoff > 1)
    stop_input('`cutoff` must be a number between 0 and 1.', arg = 'cutoff')
  S <- diablo_similarity(x, use, comps)
  ff <- attr(S, 'block')
  nf <- length(ff)

  leg <- plot_legend_spec(pos, c('positive', 'negative'), col = network_sign_col(c(1, -1)), lty = 1)
  plot_legend_reserve(leg, environment())
  graphics::plot.new()
  do.call(graphics::plot.window, list(xlim = c(-1.3, 1.3), ylim = c(-1.3, 1.3), asp = 1))
  graphics::title(main = title, adj = 0)

  # Feature angles: blocks in order, with a gap between blocks.
  gap  <- 0.15
  nb   <- length(use)
  step <- (2 * pi - nb * gap) / nf
  ang  <- numeric(nf); a0 <- pi / 2; i0 <- 0
  for (b in use) {
    ib <- which(ff == b)
    ang[ib] <- a0 - (seq_along(ib) - 0.5) * step
    th <- seq(a0, a0 - length(ib) * step, length.out = 50)
    graphics::lines(cos(th), sin(th), col = bcol[[b]], lwd = 8, lend = 1)
    mid <- a0 - length(ib) * step / 2
    graphics::text(1.22 * cos(mid), 1.22 * sin(mid), b, font = 2, col = bcol[[b]])
    a0 <- a0 - length(ib) * step - gap
  }
  for (i in seq_len(nf))
    graphics::text(1.06 * cos(ang[[i]]), 1.06 * sin(ang[[i]]), rownames(S)[[i]], cex = 0.5,
                   srt = if (cos(ang[[i]]) >= 0) ang[[i]] * 180 / pi else ang[[i]] * 180 / pi + 180,
                   adj = c(if (cos(ang[[i]]) >= 0) 0 else 1, 0.5))

  li <- which(abs(S) >= cutoff & upper.tri(S) & outer(ff, ff, '!='), arr.ind = TRUE)
  for (e in seq_len(nrow(li))) {
    i <- li[e, 1]; j <- li[e, 2]
    graphics::xspline(
      c(0.95 * cos(ang[[i]]), 0, 0.95 * cos(ang[[j]])),
      c(0.95 * sin(ang[[i]]), 0, 0.95 * sin(ang[[j]])),
      shape = c(0, 1, 0), open = TRUE, border = network_sign_col(S[i, j]),
      lwd = 1 + 2 * (abs(S[i, j]) - cutoff) / max(1 - cutoff, 1e-9) )
  }
  plot_legend_outside(leg)
  invisible(x)
}


# The circos similarity of the features selected on components `comps` of
# blocks `use`: sum over comps of the products of their correlations with
# their own blocks' components (stored at fit time). Attribute `block`.
diablo_similarity <- function (x, use, comps) {
  rows <- lapply(use, function (b) {
    s   <- x$scores[[b]]
    fc  <- attr(s, 'feature_cor')
    sel <- unique(unlist(lapply(comps, function (h) as.character(attr(s, 'selected')[[h]]))))
    fc[match(sel, rownames(fc)), comps, drop = FALSE]
  })
  blk <- rep(use, vapply(rows, nrow, integer(1)))
  F   <- do.call(rbind, rows)
  S   <- F %*% t(F)
  attr(S, 'block') <- blk
  S
}


#------------------------------------------------------------------------------
# print() and plot() of diablo_tune()
#------------------------------------------------------------------------------

# print() of a diablo_tune() result.
print_mieco_diablo_tune <- function (x, ...) {

  R    <- nrow(x$error_repeats)
  H    <- ncol(x$error_repeats)
  meas <- if (attr(x, 'measure') == 'ber') 'balanced error rate' else 'overall error rate'
  nf   <- max(x$folds[, 1])

  cat(sprintf(
    'DIABLO tuning: %d component%s, %d folds, %d repeat%s; %s, "%s" prediction, %s vote\n',
    H, if (H == 1) '' else 's', nf, R, if (R == 1) '' else 's',
    meas, attr(x, 'prediction'), attr(x, 'vote') ))

  bn  <- names(x$n_features)
  err <- x$error
  tab <- data.frame(component = colnames(x$error_repeats), check.names = FALSE)
  for (b in bn) tab[[b]] <- unname(x$n_features[[b]])
  best <- vapply(seq_len(H), function (h) {
    e  <- err[err$component == h, , drop = FALSE]
    ok <- Reduce(`&`, lapply(bn, function (b) e[[b]] == x$n_features[[b]][[h]]))
    which(err$component == h)[which(ok)[[1]]]
  }, integer(1))
  tab$error    <- sprintf('%.3f', err$error[best])
  tab$error_sd <- ifelse(is.na(err$error_sd[best]), '', sprintf('%.3f', err$error_sd[best]))
  print(tab, row.names = FALSE, right = FALSE)
  if (is.na(x$n_axes)) cat('Number of components: not chosen (fewer than 3 repeats)\n')
  else cat(sprintf('Number of components: %d\n', x$n_axes))
  invisible(x)
}


# Draws a diablo_tune() result (see ?diablo_tune, "Plots").
plot_mieco_diablo_tune <- function (x, ...) drawn_by_core()
