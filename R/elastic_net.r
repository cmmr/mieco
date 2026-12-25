# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# elastic_net(): lasso / elastic-net regression on normalized features, by
# coda_lasso()'s port of zeroSum 2.0.7's solver, lambda path and CV driver
# (MIT: Copyright (c) 2019 Thorsten Rehberg; see src/core/coda_lasso.c and
# inst/COPYRIGHTS) without the zero-sum constraint. glmnet and SIAMCAT
# (GPL) were used for outputs only.


#' Elastic net: lasso and ridge regression on normalized features
#'
#' Predicts an outcome (a measurement, or one of two classes) from a
#' feature table, and picks out the features that matter, by penalized
#' linear or logistic regression on the normalized features: the lasso by
#' default, the elastic net (Zou & Hastie 2005) or ridge regression with
#' `l1_ratio`, with the penalty chosen by cross-validation. On log
#' relative abundances (the default) it is the default classifier of
#' SIAMCAT (Wirbel et al. 2021), and the L1-regularized logistic
#' regression that Topçuoğlu et al. (2020) found as accurate as random
#' forests and far easier to interpret; on CLR values (`norm = 'clr'`) it
#' is the clr-lasso of Susin et al. (2020).
#'
#' @inherit pseudocount_section
#' @inheritParams documentation
#' @inheritParams coda_lasso
#' @inheritSection ml_section Machine learning
#' @inheritSection pr_section Precision and recall
#' @inheritSection documentation Input Types
#'
#' @param counts  A numeric matrix of feature values (samples
#'        \eqn{\times} features), or any of the table types listed under
#'        "Input Types". Typically counts or proportions; with `norm =
#'        'none'`, any numeric table (already transformed, or not counts).
#'
#' @param given   Covariates to adjust for (age, sex, BMI): a one-sided
#'   formula over the columns of `data` (such as `~ age + sex`), the names
#'   of columns of `data`, or a data frame with one row per sample. They
#'   are fitted alongside the features, unpenalized (glmnet's
#'   `penalty.factor = 0`). Samples with `NA` in `given` are left out, with
#'   a warning; covariates that are linear combinations of others are
#'   dropped, with a warning. Default: `NULL`
#'
#' @param norm   How to normalize each sample before the fit: `'log'` (log
#'   relative abundance: \eqn{\log} of each sample's proportions after
#'   adding `pseudocount`), `'clr'` (the clr-lasso), `'none'` (the values
#'   as given), or one of [normalize()]'s other choices except `'chisq'`
#'   and the size-factor normalizations (`'css'`, `'tmm'`, `'rle'`,
#'   `'rle_poscounts'`, `'gmpr'`), which depend on the whole table.
#'   Default: `'log'`
#'
#' @param l1_ratio   The elastic-net mixing parameter, between 0 (ridge)
#'   and 1 (lasso): the penalty is \eqn{\lambda[(1 - r)/2 \|\beta\|_2^2 +
#'   r \|\beta\|_1]}. glmnet calls it `alpha`. Default: `1`
#'
#' @param standardize   Penalize each coefficient in proportion to the
#'   standard deviation of its column (in each training set), as if the
#'   columns were scaled to unit variance; the reported coefficients stay
#'   on the scale of the normalized table (glmnet's `standardize`).
#'   Without it, features with more variance are favoured. Default: `TRUE`
#'
#' @param select   Which \eqn{\lambda} the result reports: `'min'`, the one
#'   with the best cross-validated error, or `'1se'`, a larger (sparser)
#'   one within a standard error of it (see Details). Default: `'min'`
#'
#' @param tol   The convergence tolerance, as glmnet's `thresh`: sweeps over
#'   the coefficients stop when none of them moves the fit by more than
#'   `tol` times the null deviance (\eqn{\max_j a_j (\Delta\beta_j)^2}, with
#'   \eqn{a_j} the column's weighted sum of squares). Default: `1e-8`
#'
#' @param max_iters   The most sweeps over the coefficients for each
#'   training set (each cross-validation fold, and all the samples), along
#'   the whole path, as glmnet's `maxit`. When it is reached, the path stops
#'   there, with a warning. Default: `1e5`
#'
#' @details
#'
#' ## The model
#'
#' For samples \eqn{i} and the normalized features \eqn{x_{ij}}, with
#' \eqn{g} the identity (gaussian) or the logit (binomial),
#' \deqn{g(E[y_i]) = \beta_0 + \sum_j \beta_j x_{ij},}
#' fitted by minimizing
#' \deqn{-\frac{1}{n}\ell(\beta_0, \beta) + \lambda \sum_j \left[\frac{1 -
#'   r}{2} v_j^2 \beta_j^2 + r v_j |\beta_j|\right]}
#' (\eqn{\ell} the log-likelihood, \eqn{r} = `l1_ratio`, \eqn{v_j} the
#' column's standard deviation with `standardize`, else 1), glmnet's
#' objective (Friedman et al. 2010). For gaussian `y` the ridge term is
#' divided by the standard deviation of `y`, as glmnet and zeroSum do. The
#' solver is [coda_lasso()]'s coordinate descent (zeroSum's;
#' Altenbuchinger et al. 2017) without its zero-sum constraint, with the
#' same strong rules, warm starts and threads.
#'
#' Unlike [coda_lasso()]'s, this model depends on each sample's total,
#' which is why the features are normalized first. With `norm = 'log'`
#' or `'clr'`, the coefficients of a sample's features need not sum to
#' zero, so the fit is not a log contrast (Susin et al. 2020 compare the
#' two); the two norms differ by one number per sample, so they give
#' different fits unless the coefficients happen to sum to zero.
#'
#' ## Choosing lambda
#'
#' As in [coda_lasso()] (zeroSum's rules): each fold's samples are
#' predicted from a fit to the others along the whole path; the error is
#' the mean squared error (gaussian) or the binomial deviance per sample,
#' averaged over folds, with standard error \eqn{\mathrm{sd}/\sqrt{K}}
#' over the \eqn{K} folds; `'1se'` is the \eqn{\lambda} (no smaller than
#' the best) whose error is closest to the best error plus its standard
#' error. Folds are drawn at random with `seed` (for binomial `y`, within
#' each class, so that each fold has both). The default path runs from the
#' smallest \eqn{\lambda} that makes every coefficient zero, as glmnet's
#' does. Penalized fits come with no p-values: a feature's selection is
#' not a test of it.
#'
#' ## SIAMCAT
#'
#' SIAMCAT's default pipeline, `normalize.features(norm.method =
#' 'log.std')` then `train.model(method = 'lasso')`, fits glmnet's lasso
#' (`cv.glmnet()`, with its default `standardize = TRUE`) on
#' \eqn{\log_{10}(p + 10^{-6})} of the relative abundances \eqn{p}, each
#' feature centred and divided by its standard deviation plus the 10%
#' quantile of all the standard deviations. Standardization undoes that
#' scaling and the log base, so `elastic_net(proportions, y, norm = 'log',
#' pseudocount = 1e-6)` fits the same model (with `proportions` summing to
#' 1 in each sample). SIAMCAT then chooses \eqn{\lambda} by its own rule
#' (accuracy, with at least 5 features), and its folds come from R's
#' random numbers, so its chosen model differs.
#'
#' @section Differences from glmnet:
#'
#' * \eqn{\lambda} is chosen by zeroSum's rules (see "Choosing lambda"),
#'   not `cv.glmnet()`'s (folds weighted by size, standard error from
#'   their weighted variance, and the largest \eqn{\lambda} within a
#'   standard error for `'1se'`).
#' * The default path is fitted to its end; glmnet stops it early once the
#'   fit explains 99.9% of the deviance or stops improving.
#' * With `given`, glmnet rescales its penalty factors to sum to the
#'   number of columns, so its \eqn{\lambda} for the same fit is \eqn{p /
#'   (p + q)} times mieco's (\eqn{p} features, \eqn{q} covariate columns).
#' * For ridge regression (`l1_ratio = 0`), the largest \eqn{\lambda} of
#'   the default path is computed as for `l1_ratio = 0.01` (zeroSum's
#'   rule; glmnet's uses 0.001).
#' * Convergence is zeroSum's (the change in the cost between sweeps, `tol`),
#'   not glmnet's `thresh`; coefficients agree with glmnet's to its
#'   tolerance. glmnet also keeps binomial fitted probabilities within
#'   \eqn{10^{-5}} of 0 and 1, which matters only for (nearly) separable
#'   classes.
#' * Folds are drawn with mieco's random numbers (stratified by class).
#'
#' @section Same names in other packages:
#' None known (glmnet's is `glmnet()`; elasticnet's is `enet()`).
#'
#' @section Predictions:
#' `predict(object, counts, data = NULL, given = NULL, margin = 1L, type =
#' 'link')` gives the fitted model's linear predictor or probabilities for
#' new samples (see [predict.mieco()]), a numeric vector with one value per
#' new sample:
#'
#' * `counts`: a feature table of the new samples, with the fit's
#'   features, matched by name (by position when the table has no feature
#'   names and as many features as the fit). Features the fit doesn't know
#'   are dropped, and the table is then normalized as the fit's was (same
#'   `norm` and `pseudocount`), over the fit's features; any of them
#'   missing from `counts` are taken as 0, with a warning.
#' * `data`: metadata of the new samples, for a fit with a `given` formula
#'   or column names. Default: `NULL`.
#' * `given`: for a fit whose `given` was a data frame, the new samples'
#'   covariates, as a data frame with the same columns. Default: `NULL`.
#' * `margin`: `1` if the new samples are rows, `2` if columns. Default:
#'   `1`.
#' * `type`: `'link'`, the linear predictor (the log odds for a binomial
#'   fit), or `'response'` (the probability of the second class for a
#'   binomial fit; the same as `'link'` for gaussian). Default: `'link'`.
#'
#' @return A data frame, a mieco result of kinds `elastic_net`, `model` and
#' `features` (see [mieco] and [mieco_kinds]), one row per feature in
#' table order: `feature`, `coefficient` (\eqn{\beta_j} at the chosen
#' \eqn{\lambda}, on the scale of the normalized table) and `selected`
#' (`coefficient != 0`). Its attributes are [coda_lasso()]'s:
#'
#' \describe{
#'   \item{`method`}{`'elastic_net'`.}
#'   \item{`intercept`, `lambda`, `select`, `family`, `l1_ratio`, `norm`,
#'     `pseudocount`, `standardize`}{The fit's intercept, the chosen
#'     \eqn{\lambda} and the rule that chose it, and the settings that
#'     qualify the coefficients.}
#'   \item{`covariates`}{With `given`: the covariates' coefficients.}
#'   \item{`folds`}{Each sample's fold.}
#'   \item{`path`}{A data frame: `lambda`, `cv_error`, `cv_se` and
#'     `n_selected`, one row per \eqn{\lambda}; `cv_measure` names the
#'     error (`'mse'` or `'deviance'`).}
#'   \item{`coef_path`}{The features' coefficients along the path
#'     (features \eqn{\times} \eqn{\lambda}).}
#'   \item{`fitted`}{A data frame: `sample`, `link` (the linear predictor)
#'     and, for binomial `y`, `probability`; `cv_link` holds each sample's
#'     cross-validated linear predictor.}
#'   \item{`performance`}{Gaussian: `r_squared` (the squared correlation of
#'     the fitted and observed values), `cv_mse` and `cv_mse_se`. Binomial:
#'     `auc` (apparent), `cv_auc` and `cv_auc_se` (the folds' AUCs averaged
#'     as glmnet does, at the chosen \eqn{\lambda}), and `auprc`,
#'     `cv_auprc` and `cv_auprc_se`, the same for the average precision
#'     (see "Precision and recall").}
#'   \item{`pr`}{Binomial, cross-validated: the precision-recall curve of
#'     the second class from the cross-validated linear predictors of all
#'     the folds together (`cv_link`), a data frame `class`, `recall`,
#'     `precision`, `threshold`, as [random_forest()]'s `pr`, with
#'     attribute `prevalence`.}
#'   \item{`y`}{The outcome as fitted (a factor for binomial `y`).}
#' }
#'
#' `plot()` draws the selected features' coefficients and the linear
#' predictor by outcome ([plot_signature()]); [plot_path()] (with more
#' than one \eqn{\lambda}), [plot_cv()] (when cross-validated) and
#' [plot_pr()] (binomial, cross-validated) are also available: see
#' [coda_lasso_plots].
#'
#' @references
#' `r mieco_refs('zou2005', 'friedman2010', 'tibshirani2012', 'altenbuchinger2017', 'wirbel2021', 'topcuoglu2020', 'susin2020', 'davis2006', 'saito2015', 'keilwagen2014')`
#'
#' @seealso [predict.mieco()], [coda_lasso_plots], [coda_lasso()],
#'   [random_forest()]
#'
#' @export
#' @examples
#'     # Which features tell two groups apart? 40 samples, 10 features.
#'     set.seed(1)
#'     counts <- matrix(rpois(400, 50), 40, 10, dimnames = list(NULL, LETTERS[1:10]))
#'     group  <- rep(c('control', 'case'), each = 20)
#'     counts[group == 'case', 'A'] <- rpois(20, 65)
#'     fit    <- elastic_net(counts, group, n_folds = 5, cpus = 1)
#'     fit
#'
#'     # The clr-lasso, and an elastic net.
#'     elastic_net(counts, group, norm = 'clr', l1_ratio = 0.5, n_folds = 5, cpus = 1)
#'
#'     # Probabilities of 'control' (the second class) for new samples.
#'     predict(fit, counts[1:3, ], type = 'response')
elastic_net <- function (
    counts, y, data = NULL, given = NULL, family = 'auto', margin = 1L,
    norm = 'log', pseudocount = 'auto', l1_ratio = 1, lambda = NULL,
    n_lambdas = 100L, lambda_min_ratio = 'auto', standardize = TRUE,
    n_folds = 'auto', folds = NULL, select = c('min', '1se'), tol = 1e-8,
    max_iters = 1e5L, seed = 0L, cpus = n_cpus() ) {
  mieco_begin('elastic_net')

  if (missing(y)) y <- NULL
  cl_run(environment(), pairwise = FALSE, zero_sum = FALSE)
}



# predict() of an elastic_net() result (see ?elastic_net, "Predictions").
predict_mieco_elastic_net <- function (
    object, counts, data = NULL, given = NULL, margin = 1L,
    type = c('link', 'response'), ... ) {

  type <- match.arg(type)
  if (missing(counts)) stop_input('`counts` (the new samples) is required.', arg = 'counts')
  with(environment(), { validate_counts(); validate_margin() })

  feats <- object$feature
  beta  <- object$coefficient
  p     <- length(feats)
  sel   <- which(beta != 0)
  pc    <- attr(object, 'pseudocount', exact = TRUE)
  norm  <- match(attr(object, 'norm', exact = TRUE), NORM_NAMES) - 1L

  dn <- switch(get_matrix_package(counts),
               base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames)
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) dn <- rev(dn)
  x <- .Call(C_normalize, counts, margin, NORM_NONE, 0, TRUE, 1L)
  if (margin == 2L) x <- t(x)
  storage.mode(x) <- 'double'
  dimnames(x) <- NULL
  nn <- nrow(x)

  # The fit's features, in its order; those missing are 0.
  cn <- dn[[2]]
  if (is.null(cn)) {
    if (ncol(x) != p)
      stop_input('`counts` has no feature names and ', ncol(x), ' features; the fit has ',
           p, '.', arg = 'counts')
  }
  else {
    col <- match(feats, cn)
    if (all(is.na(col))) stop_input('`counts` has none of the fit\'s features.', arg = 'counts')
    if (anyNA(col))
      warning(sprintf('%d of the fit\'s %d features %s not in `counts`; taken as 0.',
                      sum(is.na(col)), p, if (sum(is.na(col)) == 1) 'is' else 'are'),
              call. = FALSE)
    xx <- matrix(0, nn, p)
    xx[, !is.na(col)] <- x[, col[!is.na(col)], drop = FALSE]
    x <- xx
  }

  eta <- rep(attr(object, 'intercept', exact = TRUE), nn)
  if (length(sel)) {
    if (norm != NORM_NONE) {
      if (norm %in% c(NORM_LOG, NORM_CLR) && pc == 0 && any(x <= 0))
        stop_input('`counts` has zeros, and the fit used no pseudocount.', arg = 'counts')
      x <- .Call(C_normalize, x, 1L, norm, as.double(pc), TRUE, 1L)
      storage.mode(x) <- 'double'
    }
    xs <- x[, sel, drop = FALSE]
    if (!all(is.finite(xs)))
      stop_input('The normalized `counts` contain NA, NaN, or infinite values.', arg = 'counts')
    eta <- eta + drop(xs %*% beta[sel])
  }

  eta <- cl_predict_given(object, eta, data, given)
  if (type == 'response' && attr(object, 'family', exact = TRUE) == 'binomial')
    eta <- stats::plogis(eta)
  names(eta) <- dn[[1]]
  eta
}
