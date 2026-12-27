# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# coda_lasso() and coda_lasso_pairwise(): penalized log-contrast regression.
# coda_lasso() ports zeroSum 2.0.7's solver, lambda path and CV driver (MIT:
# Copyright (c) 2019 Thorsten Rehberg; see src/core/coda_lasso.c and
# inst/COPYRIGHTS). coda_lasso_pairwise() follows coda4microbiome 0.2.4's
# coda_glmnet() (MIT: Copyright (c) 2022 coda4microbiome authors): its zero
# handling (here mieco's shared rule instead), covariate offset and
# performance summary, on mieco's own coordinate descent
# (src/core/coda_lasso_pairwise.c) in place of glmnet's.


#' Compositional lasso: penalized log-contrast regression
#'
#' Predicts an outcome (a measurement, or one of two classes) from a
#' feature table and picks out the features that matter, in a way that
#' respects compositionality: the **log-contrast model** (Aitchison &
#' Bacon-Shone 1984; Lin et al. 2014), fitted with an elastic-net penalty
#' and the penalty chosen by cross-validation. `coda_lasso()` constrains the
#' features' coefficients to sum to zero, as zeroSum does
#' (Altenbuchinger et al. 2017); `coda_lasso_pairwise()` puts the penalty on
#' all pairwise log ratios, as coda4microbiome's `coda_glmnet()` does (Calle
#' et al. 2023).
#'
#' @inherit pseudocount_section
#' @inheritParams documentation
#' @inheritSection ml_section Machine learning
#' @inheritSection pr_section Precision and recall
#' @inheritSection documentation Input Types
#'
#' @param counts  A numeric matrix of feature values (samples
#'        \eqn{\times} features), or any of the table types listed under
#'        "Input Types". Typically counts; any positive scale (counts,
#'        proportions, the output of [replace_zeros()]) gives the same fit.
#'
#' @param y   What to predict: a vector with one value per sample, or the
#'   name of a column of `data`. Numeric `y` is a measurement (`family =
#'   'gaussian'`); a factor, logical or character `y` with two values is a
#'   class (`'binomial'`; the second level, or `TRUE`, is the "event" whose
#'   log odds are modelled). Samples whose `y` is `NA` are left out, with a
#'   warning.
#'
#' @param data   A data frame of sample metadata, with one row per sample
#'   (matched to `counts` by row names when both have them), when `y`,
#'   `given` or `folds` name its columns. Default: `NULL`
#'   Samples with a missing value (`NA`) in a variable the call uses are left
#'   out, with a warning: see [mieco_missing].
#'
#' @param given   Covariates to adjust for (age, sex, BMI): a one-sided
#'   formula over the columns of `data` (such as `~ age + sex`), the names
#'   of columns of `data`, or a data frame with one row per sample.
#'   `coda_lasso()` fits them alongside the features, unpenalized and
#'   outside the zero-sum constraint (zeroSum's `penalty.factor = 0` and
#'   `zeroSum.weights = 0`); `coda_lasso_pairwise()` first regresses `y` on
#'   them alone and passes that fit as an offset (coda4microbiome's
#'   `covar`). Samples with `NA` in `given` are left out, with a warning;
#'   covariates that are linear combinations of others are dropped, with a
#'   warning. Default: `NULL`
#'
#' @param family   `'gaussian'` (least squares) or `'binomial'` (logistic
#'   regression). `"auto"` chooses from `y`: `'binomial'` for two classes,
#'   `'gaussian'` for numbers (see `y`), and says which (see
#'   [mieco_conditions]); `NULL` is the same. Default: `"auto"`
#'
#' @param l1_ratio   The elastic-net mixing parameter, between 0 (ridge)
#'   and 1 (lasso): the penalty is \eqn{\lambda[(1 - r)/2 \|\beta\|_2^2 +
#'   r \|\beta\|_1]}. glmnet and zeroSum call it `alpha`. Default: `1` for
#'   `coda_lasso()` (zeroSum's), `0.9` for `coda_lasso_pairwise()`
#'   (coda4microbiome's).
#'
#' @param lambda   The penalties to fit, or `NULL` for a path of
#'   `n_lambdas` values from the smallest that makes every coefficient zero
#'   down to `lambda_min_ratio` times it, evenly spaced on the log scale.
#'   Default: `NULL`
#'
#' @param n_lambdas   The length of the default path. Default: `100`
#'
#' @param lambda_min_ratio   The smallest penalty of the default path, as a
#'   fraction of the largest. `"auto"` uses 0.01 when there are fewer
#'   samples than coefficients, else 1e-4 (zeroSum's and glmnet's rule),
#'   and says which (see [mieco_conditions]); `NULL` is the same. Default:
#'   `"auto"`
#'
#' @param standardize   Penalize each coefficient in proportion to the
#'   standard deviation of its column (log abundance, or log ratio), as if
#'   the columns were scaled to unit variance; the constraint and the
#'   reported coefficients stay on the original scale. Default: `FALSE` for
#'   `coda_lasso()` (zeroSum's), `TRUE` for `coda_lasso_pairwise()`
#'   (coda4microbiome's, through glmnet's default).
#'
#' @param n_folds   The number of cross-validation folds, which choose
#'   \eqn{\lambda}; `0` or `1` for none (then `lambda` must be a single
#'   value). `"auto"` uses 10, or fewer where the data have fewer: as many
#'   as the smallest class of `y` has samples (for numbers, as there are
#'   samples), but at least 2. A message says which (see
#'   [mieco_conditions]); `NULL` is the same. Default: `"auto"`
#'
#' @param folds   A fold for each sample instead (any labels; each label is
#'   a fold, as glmnet's and zeroSum's `foldid`), matched to the samples
#'   like `y`. Overrides `n_folds` and `seed`. Default: `NULL`
#'
#' @param select   Which \eqn{\lambda} the result reports: `'min'`, the one
#'   with the best cross-validated error, or `'1se'`, a larger (sparser)
#'   one within a standard error of it (see Details). Default: `'min'` for
#'   `coda_lasso()` (zeroSum's), `'1se'` for `coda_lasso_pairwise()`
#'   (coda4microbiome's).
#'
#' @param tol   The convergence tolerance: zeroSum's `precision` (the
#'   change in the cost function between sweeps) for `coda_lasso()`;
#'   glmnet's `thresh` (the largest change of any coefficient's
#'   contribution, relative to the null deviance) for
#'   `coda_lasso_pairwise()`. Default: `1e-8` and `1e-7`.
#'
#' @param max_iters   The most iterations: zeroSum's outer (active-set)
#'   steps for each \eqn{\lambda} in `coda_lasso()`; glmnet's `maxit`, the
#'   most passes over the coefficients in all, for `coda_lasso_pairwise()`.
#'   Default: `100` and `1e5`.
#'
#' @param seed   An integer seed for the folds. Default: `0`
#'
#' @details
#'
#' ## The log-contrast model
#'
#' For samples \eqn{i} and features \eqn{j}, with \eqn{g} the identity
#' (gaussian) or the logit (binomial),
#' \deqn{g(E[y_i]) = \beta_0 + \sum_j \beta_j \log x_{ij},
#'   \quad \sum_j \beta_j = 0.}
#' Because the coefficients sum to zero, multiplying a sample by any
#' constant changes nothing: the fit is the same on counts, proportions or
#' rarefied counts, and \eqn{\sum_j \beta_j \log x_{ij} = \sum_j \beta_j
#' \mathrm{clr}(x_i)_j}. The features with positive coefficients form the
#' numerator, and those with negative ones the denominator, of a single
#' weighted log ratio (the "signature"; Calle et al. 2023).
#'
#' `coda_lasso()` minimizes
#' \deqn{-\frac{1}{n}\ell(\beta_0, \beta) + \lambda \sum_j \left[\frac{1 -
#'   r}{2} v_j^2 \beta_j^2 + r v_j |\beta_j|\right]}
#' (\eqn{\ell} the log-likelihood, \eqn{r} = `l1_ratio`, \eqn{v_j} the
#' column's standard deviation with `standardize`, else 1) subject to the
#' constraint, by zeroSum's coordinate descent over pairs of coefficients
#' (raising one while lowering another keeps the sum at zero). For
#' gaussian `y` the ridge term is divided by the standard deviation of
#' `y`, as zeroSum and glmnet do.
#'
#' `coda_lasso_pairwise()` fits the same model through the log ratios of
#' every pair of features, \eqn{\log(x_j / x_k)}, \eqn{j < k}, as
#' coda4microbiome does: \eqn{\beta_j = \sum_k \theta_{jk} - \sum_k
#' \theta_{kj}} sums to zero by construction, and the penalty falls on the
#' \eqn{\theta}. It never forms the \eqn{n \times p(p-1)/2} table of log
#' ratios. With a pure lasso (`l1_ratio = 1`), no standardization and no
#' covariates, its fit at \eqn{2\lambda} is `coda_lasso()`'s at
#' \eqn{\lambda}, since the cheapest \eqn{\theta} giving a \eqn{\beta} has
#' \eqn{\|\theta\|_1 = \|\beta\|_1 / 2}. With the defaults (standardized,
#' `l1_ratio = 0.9`) they differ.
#'
#' ## Choosing lambda
#'
#' Each fold's samples are predicted from a fit to the others along the
#' whole path. `coda_lasso()` follows zeroSum: the error is the mean
#' squared error (gaussian) or the binomial deviance per sample, averaged
#' over folds, with standard error \eqn{\mathrm{sd}/\sqrt{K}} over the
#' \eqn{K} folds; `'1se'` is the \eqn{\lambda} (no smaller than the best)
#' whose error is closest to the best error plus its standard error.
#' `coda_lasso_pairwise()` follows `cv.glmnet()` as coda4microbiome calls
#' it: the mean squared error (gaussian) or the AUC (binomial; the
#' binomial deviance, with a warning, when there are fewer than 10 samples
#' per fold, as glmnet does), averaged over folds weighted by their size;
#' `'1se'` is the largest \eqn{\lambda} whose error is within a standard
#' error of the best. The default path stops early, as glmnet's does, once
#' the fit explains 99.9% of the deviance or stops improving.
#'
#' Folds are drawn at random with `seed` (for binomial `y`, within each
#' class, so that each fold has both). Penalized fits come with no
#' p-values: a feature's selection is not a test of it.
#'
#' ## Zeros and covariates
#'
#' Zeros have no logarithm: replace them first (see [replace_zeros()]),
#' or a `pseudocount` is added (see "Pseudocount" below).
#'
#' @section Differences from zeroSum and coda4microbiome:
#'
#' * **zeroSum:** the largest penalty of the default path includes every
#'   pair of features (zeroSum's `lambdaMax` skips the first feature), and
#'   with `given` it is computed from the residuals of `y` on the
#'   covariates; the path is always fitted to its end (zeroSum's `cvStop =
#'   0.1` stops it once the CV error rises); folds are drawn with mieco's
#'   random numbers (and stratified by class); `max_iters` caps zeroSum's
#'   fixed 100 outer steps. Coefficients agree with zeroSum's to its
#'   convergence tolerance; both reach the same cost to about 1e-10.
#' * **coda4microbiome:** zeros get mieco's shared pseudocount rule
#'   (coda4microbiome adds 1, or half the smallest value below 1, to every
#'   value); `coefficient` is \eqn{\beta} as fitted, not rescaled to
#'   \eqn{\sum|\beta| = 2}; the apparent \eqn{R^2} and AUC are computed
#'   whether or not features are selected (coda4microbiome reports 0 and
#'   0.5 when none are); the reported CV AUC is the AUC even when the
#'   deviance chose \eqn{\lambda}. glmnet's solution is matched to its
#'   tolerance, not its iterations.
#'
#' @section Same names in other packages:
#' None known.
#'
#' @section Predictions:
#' `predict(object, counts, data = NULL, given = NULL, margin = 1L, type =
#' 'link')` gives the fitted model's linear predictor (the signature
#' score) or probabilities for new samples (see [predict.mieco()]), a
#' numeric vector with one value per new sample:
#'
#' * `counts`: a feature table of the new samples, with (at least) the
#'   fit's selected features, matched by name (by position when the table
#'   has no feature names and as many features as the fit).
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
#' The fit's `pseudocount` is added before taking logs (with none, zeros in
#' the selected features are an error). Only the selected features enter,
#' so the others needn't be in `counts`; because the coefficients sum to
#' zero, each sample's total doesn't matter.
#'
#' @return A data frame, a mieco result of kinds `coda_lasso` (or
#' `coda_lasso_pairwise`), `model` and `features` (see [mieco] and
#' [mieco_kinds]), one row per feature in table order:
#' `feature`, `coefficient` (\eqn{\beta_j} at the chosen \eqn{\lambda}) and
#' `selected` (`coefficient != 0`). Its attributes:
#'
#' \describe{
#'   \item{`method`}{`'coda_lasso'` or `'coda_lasso_pairwise'`.}
#'   \item{`intercept`, `lambda`, `select`, `family`, `l1_ratio`,
#'     `pseudocount`}{The fit's intercept, the chosen \eqn{\lambda} and the
#'     rule that chose it, and the settings that qualify the
#'     coefficients.}
#'   \item{`covariates`}{With `given`: the covariates' coefficients
#'     (`coda_lasso()`), or those of the offset model
#'     (`coda_lasso_pairwise()`, with its intercept).}
#'   \item{`folds`}{Each sample's fold.}
#'   \item{`path`}{A data frame: `lambda`, `cv_error`, `cv_se` and
#'     `n_selected`, one row per \eqn{\lambda}; `cv_measure` names the
#'     error (`'mse'`, `'deviance'` or `'auc'`).}
#'   \item{`coef_path`}{The features' coefficients along the path
#'     (features \eqn{\times} \eqn{\lambda}).}
#'   \item{`fitted`}{A data frame: `sample`, `link` (the linear predictor,
#'     the "signature score") and, for binomial `y`, `probability`;
#'     `cv_link` holds each sample's cross-validated linear predictor.}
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
#'   \item{`pairs`}{`coda_lasso_pairwise()` only: the non-zero
#'     \eqn{\theta_{jk}}, a data frame of `numerator`, `denominator` and
#'     `coefficient`.}
#' }
#'
#' `plot()` draws the signature ([plot_signature()]); [plot_path()] (with
#' more than one \eqn{\lambda}), [plot_cv()] (when cross-validated) and
#' [plot_pr()] (binomial, cross-validated) are also available: see
#' [coda_lasso_plots].
#'
#' @references
#' `r mieco_refs('aitchison1984', 'lin2014', 'altenbuchinger2017', 'calle2023', 'susin2020', 'friedman2010', 'tibshirani2012', 'davis2006', 'saito2015', 'wirbel2021', 'keilwagen2014')`
#'
#' @seealso [predict.mieco()], [coda_lasso_plots], [log_ratio()],
#'   [random_forest()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Which features predict a measurement? 30 samples, 8 features.
#'     set.seed(1)
#'     counts <- matrix(rpois(240, 50), 30, 8, dimnames = list(NULL, LETTERS[1:8]))
#'     y      <- log(counts[, 'A'] / counts[, 'B']) + rnorm(30, sd = 0.1)
#'     fit    <- coda_lasso(counts, y, n_folds = 5, cpus = 1)
#'     fit
#'
#'     # The same with all pairwise log ratios.
#'     coda_lasso_pairwise(counts, y, n_folds = 5, cpus = 1)
#'
#'     # Signature scores of new samples.
#'     predict(fit, counts[1:3, ])
coda_lasso <- function (
    counts, y, data = NULL, given = NULL, family = 'auto', margin = 1L,
    pseudocount = 'auto', l1_ratio = 1, lambda = NULL, n_lambdas = 100L,
    lambda_min_ratio = 'auto', standardize = FALSE, n_folds = 'auto', folds = NULL,
    select = c('min', '1se'), tol = 1e-8, max_iters = 100L, seed = 0L,
    cpus = n_cpus() ) {
  native_fn('coda_lasso')
}


#' @rdname coda_lasso
#' @export
coda_lasso_pairwise <- function (
    counts, y, data = NULL, given = NULL, family = 'auto', margin = 1L,
    pseudocount = 'auto', l1_ratio = 0.9, lambda = NULL, n_lambdas = 100L,
    lambda_min_ratio = 'auto', standardize = TRUE, n_folds = 'auto', folds = NULL,
    select = c('1se', 'min'), tol = 1e-7, max_iters = 1e5L, seed = 0L,
    cpus = n_cpus() ) {
  native_fn('coda_lasso_pairwise')
}


#------------------------------------------------------------------------------
# predict()
#------------------------------------------------------------------------------

# predict() of a coda_lasso() or coda_lasso_pairwise() result (see
# ?coda_lasso, "Predictions").
predict_mieco_coda_lasso <- function (
    object, counts, data = NULL, given = NULL, margin = 1L,
    type = c('link', 'response'), ... ) {
  native_predict()
}

predict_mieco_coda_lasso_pairwise <- predict_mieco_coda_lasso



#------------------------------------------------------------------------------
# print()
#------------------------------------------------------------------------------

# The registry's display names (README: facts about a method by `method`).
CODA_LASSO_NAMES <- c(
  coda_lasso          = 'Compositional Lasso',
  coda_lasso_pairwise = 'Compositional Lasso (pairwise log ratios)',
  elastic_net         = 'Elastic Net' )

cl_name <- function (x) {
  m <- attr(x, 'method', exact = TRUE)
  if (is.null(m) || !m %in% names(CODA_LASSO_NAMES)) return (NULL)
  CODA_LASSO_NAMES[[m]]
}


print_mieco_coda_lasso <- function (x, n = 10L, ...) {
  nm <- cl_name(x)
  if (is.null(nm)) return (print_table_result(x, ...))  # rows subset with `[`
  sym <- print_sym()
  df  <- as.data.frame(unclass(x)[c('feature', 'coefficient', 'selected')],
                       stringsAsFactors = FALSE)
  fam  <- attr(x, 'family', exact = TRUE)
  perf <- attr(x, 'performance', exact = TRUE)
  cat(sprintf('%s, %s y: a data.frame %d %s %d\n', nm, fam, nrow(df), sym$times, 3L))
  cat(sprintf('lambda = %s (%s), l1_ratio = %s: %d of %d features selected\n',
              format(attr(x, 'lambda', exact = TRUE), digits = 3),
              attr(x, 'select', exact = TRUE),
              format(attr(x, 'l1_ratio', exact = TRUE), digits = 3),
              sum(df$selected), nrow(df)))
  cat(cl_perf_text(perf, fam), '\n', sep = '')

  side <- function (i, label) {
    if (!length(i)) return (cat(label, ': none\n', sep = ''))
    i <- i[order(-abs(df$coefficient[i]))]
    more <- length(i) - n
    i <- utils::head(i, n)
    s <- paste0(df$feature[i], ' (', trimws(formatC(df$coefficient[i], digits = 3, format = 'g')), ')')
    cat(strwrap(paste0(label, ': ', paste(s, collapse = ', '),
                       if (more > 0) sprintf(', and %d more', more)),
                exdent = 2), sep = '\n')
  }
  # Only a log contrast has a numerator and a denominator.
  lc <- !identical(attr(x, 'method', exact = TRUE), 'elastic_net')
  side(which(df$coefficient > 0), if (lc) 'Numerator (coefficient > 0)' else 'Positive')
  side(which(df$coefficient < 0), if (lc) 'Denominator (coefficient < 0)' else 'Negative')
  cat(print_wrap(paste('Attributes:', paste(print_attrs(x, c('names', 'row.names', 'class')),
                                           collapse = ', ')),
                 getOption('width', 80L)), sep = '\n')
  invisible(x)
}

print_mieco_coda_lasso_pairwise <- print_mieco_coda_lasso
print_mieco_elastic_net         <- print_mieco_coda_lasso


cl_perf_text <- function (perf, fam) {
  f <- function (v) formatC(v, digits = 3, format = 'f')
  if (fam == 'binomial')
    sprintf('Apparent AUC %s; cross-validated AUC %s +/- %s, AUPRC %s +/- %s', f(perf[['auc']]),
            f(perf[['cv_auc']]), f(perf[['cv_auc_se']]), f(perf[['cv_auprc']]),
            f(perf[['cv_auprc_se']]))
  else
    sprintf('Apparent R^2 %s; cross-validated MSE %s +/- %s', f(perf[['r_squared']]),
            formatC(perf[['cv_mse']], digits = 3, format = 'g'),
            formatC(perf[['cv_mse_se']], digits = 3, format = 'g'))
}


#------------------------------------------------------------------------------
# plot()
#------------------------------------------------------------------------------

#' Plots of a Compositional Lasso or Elastic Net
#'
#' `plot()` of a [coda_lasso()], [coda_lasso_pairwise()] or [elastic_net()]
#' result draws [plot_signature()]: coda4microbiome's two standard figures
#' side by side, the selected features' coefficients as bars (positive, the
#' numerator of a log contrast, in red; negative, its denominator, in
#' blue), and the signature score (the
#' linear predictor) by outcome: a box per class for binomial `y`, against
#' the observed value for gaussian `y`. [plot_path()] draws the
#' coefficients along the \eqn{\lambda} path (for a fit with more than one
#' \eqn{\lambda}), and [plot_cv()] the cross-validated error with its
#' standard errors (for a cross-validated fit); both mark the chosen
#' \eqn{\lambda}. [plot_pr()] draws the precision-recall curve of the
#' cross-validated linear predictors (binomial, cross-validated), as steps
#' (the average precision is the area under them), with the prevalence of
#' the second class (a random classifier's precision) dashed; the
#' subtitle gives the average precision of the pooled predictions and the
#' folds' mean and standard error (`cv_auprc`).
#'
#' coda4microbiome rescales the coefficients to \eqn{\sum|\beta| = 2}
#' before drawing them; that changes neither their signs nor their order.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `n_features`: the most features to show in the signature's bars (the
#'   largest \eqn{|\beta|}). Default: `30`.
#' * `...`: passed to the plotting functions (`main`, `xlab`, `col`, ...).
#'
#' @return `x`, invisibly.
#'
#' @seealso [coda_lasso()], [elastic_net()], [mieco_plots]
#'
#' @name coda_lasso_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(240, 50), 30, 8, dimnames = list(NULL, LETTERS[1:8]))
#'     y      <- log(counts[, 'A'] / counts[, 'B']) + rnorm(30, sd = 0.1)
#'     fit    <- coda_lasso(counts, y, n_folds = 5, cpus = 1)
#'     plot(fit)
#'     plot(fit, type = 'path')
#'     plot_cv(fit)
#'
#'     # Two classes: the precision-recall curve.
#'     group <- ifelse(counts[, 'A'] > counts[, 'B'], 'high', 'low')
#'     plot_pr(coda_lasso(counts, group, n_folds = 5, cpus = 1))
NULL


# Draws a coda_lasso(), coda_lasso_pairwise() or elastic_net() result (see
# ?coda_lasso_plots).
plot_mieco_coda_lasso <- function (x, type = c('signature', 'path', 'cv', 'pr'),
                                     n_features = 30, ...) {
  type <- match.arg(type)
  args <- list(...)
  if (!is.numeric(n_features) || length(n_features) != 1 || is.na(n_features) ||
      n_features < 1)
    stop_input('`n_features` must be a positive number.', arg = 'n_features')
  main <- cl_name(x)
  if (is.null(main)) stop_input('`x` is not a whole coda_lasso() result.', arg = 'x')
  cl_plot_signature(x, as.integer(n_features), main, args)
  invisible(x)
}

plot_mieco_coda_lasso_pairwise <- plot_mieco_coda_lasso
plot_mieco_elastic_net         <- plot_mieco_coda_lasso


cl_plot_signature <- function (x, n_features, main, args) {

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))
  graphics::layout(matrix(1:2, 1), widths = c(1, 1.2))

  b   <- x$coefficient
  nms <- x$feature
  sel <- which(b != 0)
  fam <- attr(x, 'family', exact = TRUE)
  fit <- attr(x, 'fitted', exact = TRUE)
  y   <- attr(x, 'y', exact = TRUE)

  if (!length(sel)) {
    graphics::plot.new()
    graphics::title(main = main, adj = 0)
    graphics::text(0.5, 0.5, 'No features are selected\nat the chosen lambda.')
    graphics::plot.new()
    return (invisible())
  }

  shown <- sel[order(-abs(b[sel]))]
  cap   <- NULL
  if (length(shown) > n_features) {
    cap   <- sprintf('%d of %d selected features shown', n_features, length(sel))
    shown <- shown[seq_len(n_features)]
  }
  shown <- shown[order(b[shown])]      # most negative at the bottom
  cols  <- ifelse(b[shown] > 0, PLOT_HIGHLIGHT, 'royalblue3')
  lab_w <- max(graphics::strwidth(nms[shown], units = 'inches'))
  graphics::par(mai = c(graphics::par('mai')[1], min(lab_w + 0.2, 2.5),
                        graphics::par('mai')[3], 0.2))
  rng <- range(c(0, b[shown]))
  rng <- rng + c(-0.15, 0.15) * diff(rng)
  mp <- plot_do(
    graphics::barplot, c(list(b[shown]), args[setdiff(names(args), c('xlab', 'ylab'))]),
    list(horiz = TRUE, names.arg = nms[shown], las = 1, col = cols, border = NA,
         xlim = rng, main = main, caption = cap, xlab = 'Coefficient', axisnames = FALSE) )
  plot_axis(2, at = mp, labels = nms[shown], las = 1, tick = FALSE)
  graphics::abline(v = 0, col = 'grey40')
  graphics::text(b[shown], mp, formatC(b[shown], digits = 2, format = 'f'),
                 pos = ifelse(b[shown] > 0, 4, 2), cex = 0.75, xpd = TRUE)

  # The signature score by outcome; its fit in the subtitle.
  graphics::par(mai = op$mai)
  perf <- attr(x, 'performance', exact = TRUE)
  ok   <- !is.na(fit$link)
  if (fam == 'binomial') {
    f  <- sorted_factor(y)
    bx <- as.integer(f)
    xy <- log_ratio_spread(bx[ok], fit$link[ok])
    plot_do(graphics::plot.default, list(), list(
      x = NA_real_, y = NA_real_, xlim = c(0.5, nlevels(f) + 0.5), ylim = range(fit$link[ok]),
      xaxt = 'n', las = 1, xlab = '', ylab = 'Signature score (log odds)',
      sub = cl_perf_text(perf, fam), main = 'Signature score by class' ))
    graphics::boxplot(split(fit$link[ok], f[ok]), add = TRUE, at = seq_len(nlevels(f)),
                      outline = FALSE, border = 'grey60', col = NA, axes = FALSE, boxwex = 0.6)
    plot_axis(1, at = seq_len(nlevels(f)), labels = levels(f))
    graphics::points(xy$x, xy$y, col = PLOT_MUTED)
  }
  else {
    plot_do(graphics::plot.default, list(), list(
      x = fit$link[ok], y = y[ok], las = 1, xlab = 'Signature score', ylab = 'Observed y',
      col = PLOT_MUTED, sub = cl_perf_text(perf, fam), main = 'Observed by signature score' ))
  }
}
