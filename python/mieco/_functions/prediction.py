# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Prediction."""

from __future__ import annotations

from typing import Literal, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Metadata, Samples, Table, Values

__all__ = [
    "coda_lasso",
    "coda_lasso_pairwise",
    "elastic_net",
    "random_forest",
]


@native
def coda_lasso(
    counts: Counts,
    y: Samples,
    data: Union[Metadata, None] = None,
    given: Union[Columns, str, Table, None] = None,
    family: Union[Literal["gaussian", "binomial"], Literal["auto"]] = "auto",
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    l1_ratio: float = 1,
    lambda_: Union[float, Sequence[float], None] = None,
    n_lambdas: int = 100,
    lambda_min_ratio: Union[float, Literal["auto"]] = "auto",
    standardize: bool = False,
    n_folds: Union[int, Literal["auto"]] = "auto",
    folds: Union[Samples, Values, str, None] = None,
    select: Literal["min", "1se"] = "min",
    tol: float = 1e-08,
    max_iters: int = 100,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Compositional lasso: penalized log-contrast regression.

    Predicts an outcome (a measurement, or one of two classes) from a feature table and picks out the
    features that matter, in a way that respects compositionality: the **log-contrast model** (Aitchison
    & Bacon-Shone 1984; Lin et al. 2014), fitted with an elastic-net penalty and the penalty chosen by
    cross-validation. `coda_lasso()` constrains the features' coefficients to sum to zero, as zeroSum
    does (Altenbuchinger et al. 2017); `coda_lasso_pairwise()` puts the penalty on all pairwise log
    ratios, as coda4microbiome's `coda_glmnet()` does (Calle et al. 2023).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature values (samples × features), or any of the table types listed under
        "Input Types".
    y : name of a column of the metadata, or one value per sample
        What to predict: a vector with one value per sample, or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample (matched to `counts` by row names when
        both have them), when `y`, `given` or `folds` name its columns. `None`: Default: `None` Samples
        with a missing value (`NA`) in a variable the call uses are left out, with a warning: see
        mieco_missing.
    given : str or list of str or str or DataFrame or array, default None
        Covariates to adjust for (age, sex, BMI): a one-sided formula over the columns of `data` (such
        as `~ age + sex`), the names of columns of `data`, or a data frame with one row per sample.
        `None`: Nothing adjusted for.
    family : {"gaussian", "binomial"} or "auto", default "auto"
        `"gaussian"` (least squares) or `"binomial"` (logistic regression). `"auto"` chooses from `y`:
        `"binomial"` for two classes, `"gaussian"` for numbers (see `y`), and says which (see
        mieco_conditions); `None` is the same.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    l1_ratio : float, default 1
        The elastic-net mixing parameter, between 0 (ridge) and 1 (lasso): the penalty is λ[(1 - r)/2
        ‖β‖_2^2 + r ‖β‖_1]. At least 0 and at most 1.
    lambda_ : float, or several, default None
        The penalties to fit, or `None` for a path of `n_lambdas` values from the smallest that makes
        every coefficient zero down to `lambda_min_ratio` times it, evenly spaced on the log scale. At
        least 0.
    n_lambdas : int, default 100
        The length of the default path. At least 1 and at most 10000.
    lambda_min_ratio : float or "auto", default "auto"
        The smallest penalty of the default path, as a fraction of the largest. `"auto"` uses 0.01 when
        there are fewer samples than coefficients, else 1e-4 (zeroSum's and glmnet's rule), and says
        which (see mieco_conditions); `None` is the same. Above 0 and below 1.
    standardize : bool, default False
        Penalize each coefficient in proportion to the standard deviation of its column (log abundance,
        or log ratio), as if the columns were scaled to unit variance; the constraint and the reported
        coefficients stay on the original scale.
    n_folds : int or "auto", default "auto"
        The number of cross-validation folds, which choose λ; `0` or `1` for none (then `lambda` must be
        a single value). `"auto"` uses 10, or fewer where the data have fewer: as many as the smallest
        class of `y` has samples (for numbers, as there are samples), but at least 2. At least 0 and at
        most 1e+06.
    folds : name of a column of the metadata, or one value per sample or array or str, default None
        A fold for each sample instead (any labels; each label is a fold, as glmnet's and zeroSum's
        `foldid`), matched to the samples like `y`. `None`: Random folds, from `n_folds` and `seed`.
    select : {"min", "1se"}, default "min"
        Which λ the result reports: `"min"`, the one with the best cross-validated error, or `"1se"`, a
        larger (sparser) one within a standard error of it (see Details).
    tol : float, default 1e-08
        The convergence tolerance: zeroSum's `precision` (the change in the cost function between
        sweeps) for `coda_lasso()`; glmnet's `thresh` (the largest change of any coefficient's
        contribution, relative to the null deviance) for `coda_lasso_pairwise()`. Above 0.
    max_iters : int, default 100
        The most iterations: zeroSum's outer (active-set) steps for each λ in `coda_lasso()`; glmnet's
        `maxit`, the most passes over the coefficients in all, for `coda_lasso_pairwise()`. At least 1
        and at most 1e+09.
    seed : int, default 0
        An integer seed for the folds.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `coda_lasso`, `model`, `features`.

        A data frame, a mieco result of kinds `coda_lasso` (or `coda_lasso_pairwise`), `model` and
        `features` (see mieco and mieco_kinds), one row per feature in table order: `feature`,
        `coefficient` (β_j at the chosen λ) and `selected` (`coefficient != 0`). Its attributes:

        - `method`: `"coda_lasso"` or `"coda_lasso_pairwise"`.
        - `intercept`, `lambda`, `select`, `family`, `l1_ratio`, `pseudocount`: The fit's intercept, the
          chosen λ and the rule that chose it, and the settings that qualify the coefficients.
        - `covariates`: With `given`: the covariates' coefficients (`coda_lasso()`), or those of the
          offset model (`coda_lasso_pairwise()`, with its intercept).
        - `folds`: Each sample's fold.
        - `path`: A data frame: `lambda`, `cv_error`, `cv_se` and `n_selected`, one row per λ;
          `cv_measure` names the error (`"mse"`, `"deviance"` or `"auc"`).
        - `coef_path`: The features' coefficients along the path (features × λ).
        - `fitted`: A data frame: `sample`, `link` (the linear predictor, the "signature score") and,
          for binomial `y`, `probability`; `cv_link` holds each sample's cross-validated linear
          predictor.
        - `performance`: Gaussian: `r_squared` (the squared correlation of the fitted and observed
          values), `cv_mse` and `cv_mse_se`. Binomial: `auc` (apparent), `cv_auc` and `cv_auc_se` (the
          folds' AUCs averaged as glmnet does, at the chosen λ), and `auprc`, `cv_auprc` and
          `cv_auprc_se`, the same for the average precision (see "Precision and recall").
        - `pr`: Binomial, cross-validated: the precision-recall curve of the second class from the
          cross-validated linear predictors of all the folds together (`cv_link`), a data frame `class`,
          `recall`, `precision`, `threshold`, as `random_forest()`'s `pr`, with attribute `prevalence`.
        - `y`: The outcome as fitted (a factor for binomial `y`).
        - `pairs`: `coda_lasso_pairwise()` only: the non-zero θ_(jk), a data frame of `numerator`,
          `denominator` and `coefficient`.

        `plot()` draws the signature (`plot_signature()`); `plot_path()` (with more than one λ),
        `plot_cv()` (when cross-validated) and `plot_pr()` (binomial, cross-validated) are also
        available: see coda_lasso_plots.

    References
    ----------
    Aitchison, J., & Bacon-Shone, J. (1984). Log contrast models for experiments with mixtures.
    *Biometrika*, 71, 323-330. https://doi.org/10.1093/biomet/71.2.323

    Lin, W., Shi, P., Feng, R., & Li, H. (2014). Variable selection in regression with compositional
    covariates. *Biometrika*, 101, 785-797. https://doi.org/10.1093/biomet/asu031

    Altenbuchinger, M., Rehberg, T., Zacharias, H. U., et al. (2017). Reference point insensitive
    molecular data analysis. *Bioinformatics*, 33, 219-226.
    https://doi.org/10.1093/bioinformatics/btw598

    Calle, M. L., Pujolassos, M., & Susin, A. (2023). coda4microbiome: compositional data analysis for
    microbiome cross-sectional and longitudinal studies. *BMC Bioinformatics*, 24, 82.
    https://doi.org/10.1186/s12859-023-05205-3

    Susin, A., Wang, Y., Lê Cao, K.-A., & Calle, M. L. (2020). Variable selection in microbiome
    compositional data analysis. *NAR Genomics and Bioinformatics*, 2, lqaa029.
    https://doi.org/10.1093/nargab/lqaa029

    Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths for generalized linear
    models via coordinate descent. *Journal of Statistical Software*, 33(1), 1-22.
    https://doi.org/10.18637/jss.v033.i01

    Tibshirani, R., Bien, J., Friedman, J., et al. (2012). Strong rules for discarding predictors in
    lasso-type problems. *Journal of the Royal Statistical Society B*, 74, 245-266.
    https://doi.org/10.1111/j.1467-9868.2011.01004.x

    Davis, J., & Goadrich, M. (2006). The relationship between precision-recall and ROC curves.
    *Proceedings of the 23rd International Conference on Machine Learning*, 233-240.
    https://doi.org/10.1145/1143844.1143874

    Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more informative than the ROC plot
    when evaluating binary classifiers on imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
    https://doi.org/10.1371/journal.pone.0118432

    Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology*, 22, 93.
    https://doi.org/10.1186/s13059-021-02306-1

    Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under precision-recall curves for weighted and
    unweighted data. *PLoS ONE*, 9(3), e92209. https://doi.org/10.1371/journal.pone.0092209

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.coda_lasso(study, y="diet", n_folds=3)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/coda_lasso.html
    """


@native
def coda_lasso_pairwise(
    counts: Counts,
    y: Samples,
    data: Union[Metadata, None] = None,
    given: Union[Columns, str, Table, None] = None,
    family: Union[Literal["gaussian", "binomial"], Literal["auto"]] = "auto",
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    l1_ratio: float = 0.9,
    lambda_: Union[float, Sequence[float], None] = None,
    n_lambdas: int = 100,
    lambda_min_ratio: Union[float, Literal["auto"]] = "auto",
    standardize: bool = True,
    n_folds: Union[int, Literal["auto"]] = "auto",
    folds: Union[Samples, Values, str, None] = None,
    select: Literal["1se", "min"] = "1se",
    tol: float = 1e-07,
    max_iters: int = 100000,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Compositional lasso: penalized log-contrast regression.

    Predicts an outcome (a measurement, or one of two classes) from a feature table and picks out the
    features that matter, in a way that respects compositionality: the **log-contrast model** (Aitchison
    & Bacon-Shone 1984; Lin et al. 2014), fitted with an elastic-net penalty and the penalty chosen by
    cross-validation. `coda_lasso()` constrains the features' coefficients to sum to zero, as zeroSum
    does (Altenbuchinger et al. 2017); `coda_lasso_pairwise()` puts the penalty on all pairwise log
    ratios, as coda4microbiome's `coda_glmnet()` does (Calle et al. 2023).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature values (samples × features), or any of the table types listed under
        "Input Types".
    y : name of a column of the metadata, or one value per sample
        What to predict: a vector with one value per sample, or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample (matched to `counts` by row names when
        both have them), when `y`, `given` or `folds` name its columns. `None`: Default: `None` Samples
        with a missing value (`NA`) in a variable the call uses are left out, with a warning: see
        mieco_missing.
    given : str or list of str or str or DataFrame or array, default None
        Covariates to adjust for (age, sex, BMI): a one-sided formula over the columns of `data` (such
        as `~ age + sex`), the names of columns of `data`, or a data frame with one row per sample.
        `None`: Nothing adjusted for.
    family : {"gaussian", "binomial"} or "auto", default "auto"
        `"gaussian"` (least squares) or `"binomial"` (logistic regression). `"auto"` chooses from `y`:
        `"binomial"` for two classes, `"gaussian"` for numbers (see `y`), and says which (see
        mieco_conditions); `None` is the same.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    l1_ratio : float, default 0.9
        The elastic-net mixing parameter, between 0 (ridge) and 1 (lasso): the penalty is λ[(1 - r)/2
        ‖β‖_2^2 + r ‖β‖_1]. At least 0 and at most 1.
    lambda_ : float, or several, default None
        The penalties to fit, or `None` for a path of `n_lambdas` values from the smallest that makes
        every coefficient zero down to `lambda_min_ratio` times it, evenly spaced on the log scale. At
        least 0.
    n_lambdas : int, default 100
        The length of the default path. At least 1 and at most 10000.
    lambda_min_ratio : float or "auto", default "auto"
        The smallest penalty of the default path, as a fraction of the largest. `"auto"` uses 0.01 when
        there are fewer samples than coefficients, else 1e-4 (zeroSum's and glmnet's rule), and says
        which (see mieco_conditions); `None` is the same. Above 0 and below 1.
    standardize : bool, default True
        Penalize each coefficient in proportion to the standard deviation of its column (log abundance,
        or log ratio), as if the columns were scaled to unit variance; the constraint and the reported
        coefficients stay on the original scale.
    n_folds : int or "auto", default "auto"
        The number of cross-validation folds, which choose λ; `0` or `1` for none (then `lambda` must be
        a single value). `"auto"` uses 10, or fewer where the data have fewer: as many as the smallest
        class of `y` has samples (for numbers, as there are samples), but at least 2. At least 0 and at
        most 1e+06.
    folds : name of a column of the metadata, or one value per sample or array or str, default None
        A fold for each sample instead (any labels; each label is a fold, as glmnet's and zeroSum's
        `foldid`), matched to the samples like `y`. `None`: Random folds, from `n_folds` and `seed`.
    select : {"1se", "min"}, default "1se"
        Which λ the result reports: `"min"`, the one with the best cross-validated error, or `"1se"`, a
        larger (sparser) one within a standard error of it (see Details).
    tol : float, default 1e-07
        The convergence tolerance: zeroSum's `precision` (the change in the cost function between
        sweeps) for `coda_lasso()`; glmnet's `thresh` (the largest change of any coefficient's
        contribution, relative to the null deviance) for `coda_lasso_pairwise()`. Above 0.
    max_iters : int, default 100000
        The most iterations: zeroSum's outer (active-set) steps for each λ in `coda_lasso()`; glmnet's
        `maxit`, the most passes over the coefficients in all, for `coda_lasso_pairwise()`. At least 1
        and at most 1e+09.
    seed : int, default 0
        An integer seed for the folds.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `coda_lasso_pairwise`, `model`, `features`.

        A data frame, a mieco result of kinds `coda_lasso` (or `coda_lasso_pairwise`), `model` and
        `features` (see mieco and mieco_kinds), one row per feature in table order: `feature`,
        `coefficient` (β_j at the chosen λ) and `selected` (`coefficient != 0`). Its attributes:

        - `method`: `"coda_lasso"` or `"coda_lasso_pairwise"`.
        - `intercept`, `lambda`, `select`, `family`, `l1_ratio`, `pseudocount`: The fit's intercept, the
          chosen λ and the rule that chose it, and the settings that qualify the coefficients.
        - `covariates`: With `given`: the covariates' coefficients (`coda_lasso()`), or those of the
          offset model (`coda_lasso_pairwise()`, with its intercept).
        - `folds`: Each sample's fold.
        - `path`: A data frame: `lambda`, `cv_error`, `cv_se` and `n_selected`, one row per λ;
          `cv_measure` names the error (`"mse"`, `"deviance"` or `"auc"`).
        - `coef_path`: The features' coefficients along the path (features × λ).
        - `fitted`: A data frame: `sample`, `link` (the linear predictor, the "signature score") and,
          for binomial `y`, `probability`; `cv_link` holds each sample's cross-validated linear
          predictor.
        - `performance`: Gaussian: `r_squared` (the squared correlation of the fitted and observed
          values), `cv_mse` and `cv_mse_se`. Binomial: `auc` (apparent), `cv_auc` and `cv_auc_se` (the
          folds' AUCs averaged as glmnet does, at the chosen λ), and `auprc`, `cv_auprc` and
          `cv_auprc_se`, the same for the average precision (see "Precision and recall").
        - `pr`: Binomial, cross-validated: the precision-recall curve of the second class from the
          cross-validated linear predictors of all the folds together (`cv_link`), a data frame `class`,
          `recall`, `precision`, `threshold`, as `random_forest()`'s `pr`, with attribute `prevalence`.
        - `y`: The outcome as fitted (a factor for binomial `y`).
        - `pairs`: `coda_lasso_pairwise()` only: the non-zero θ_(jk), a data frame of `numerator`,
          `denominator` and `coefficient`.

        `plot()` draws the signature (`plot_signature()`); `plot_path()` (with more than one λ),
        `plot_cv()` (when cross-validated) and `plot_pr()` (binomial, cross-validated) are also
        available: see coda_lasso_plots.

    References
    ----------
    Aitchison, J., & Bacon-Shone, J. (1984). Log contrast models for experiments with mixtures.
    *Biometrika*, 71, 323-330. https://doi.org/10.1093/biomet/71.2.323

    Lin, W., Shi, P., Feng, R., & Li, H. (2014). Variable selection in regression with compositional
    covariates. *Biometrika*, 101, 785-797. https://doi.org/10.1093/biomet/asu031

    Altenbuchinger, M., Rehberg, T., Zacharias, H. U., et al. (2017). Reference point insensitive
    molecular data analysis. *Bioinformatics*, 33, 219-226.
    https://doi.org/10.1093/bioinformatics/btw598

    Calle, M. L., Pujolassos, M., & Susin, A. (2023). coda4microbiome: compositional data analysis for
    microbiome cross-sectional and longitudinal studies. *BMC Bioinformatics*, 24, 82.
    https://doi.org/10.1186/s12859-023-05205-3

    Susin, A., Wang, Y., Lê Cao, K.-A., & Calle, M. L. (2020). Variable selection in microbiome
    compositional data analysis. *NAR Genomics and Bioinformatics*, 2, lqaa029.
    https://doi.org/10.1093/nargab/lqaa029

    Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths for generalized linear
    models via coordinate descent. *Journal of Statistical Software*, 33(1), 1-22.
    https://doi.org/10.18637/jss.v033.i01

    Tibshirani, R., Bien, J., Friedman, J., et al. (2012). Strong rules for discarding predictors in
    lasso-type problems. *Journal of the Royal Statistical Society B*, 74, 245-266.
    https://doi.org/10.1111/j.1467-9868.2011.01004.x

    Davis, J., & Goadrich, M. (2006). The relationship between precision-recall and ROC curves.
    *Proceedings of the 23rd International Conference on Machine Learning*, 233-240.
    https://doi.org/10.1145/1143844.1143874

    Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more informative than the ROC plot
    when evaluating binary classifiers on imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
    https://doi.org/10.1371/journal.pone.0118432

    Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology*, 22, 93.
    https://doi.org/10.1186/s13059-021-02306-1

    Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under precision-recall curves for weighted and
    unweighted data. *PLoS ONE*, 9(3), e92209. https://doi.org/10.1371/journal.pone.0092209

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.coda_lasso_pairwise(study, y="diet", n_folds=3)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/coda_lasso.html
    """


@native
def elastic_net(
    counts: Counts,
    y: Samples,
    data: Union[Metadata, None] = None,
    given: Union[Columns, str, Table, None] = None,
    family: Union[Literal["gaussian", "binomial"], Literal["auto"]] = "auto",
    margin: Literal[1, 2] = 1,
    norm: str = "log",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    l1_ratio: float = 1,
    lambda_: Union[float, Sequence[float], None] = None,
    n_lambdas: int = 100,
    lambda_min_ratio: Union[float, Literal["auto"]] = "auto",
    standardize: bool = True,
    n_folds: Union[int, Literal["auto"]] = "auto",
    folds: Union[Samples, Values, str, None] = None,
    select: Literal["min", "1se"] = "min",
    tol: float = 1e-08,
    max_iters: int = 100000,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Elastic net: lasso and ridge regression on normalized features.

    Predicts an outcome (a measurement, or one of two classes) from a feature table, and picks out the
    features that matter, by penalized linear or logistic regression on the normalized features: the
    lasso by default, the elastic net (Zou & Hastie 2005) or ridge regression with `l1_ratio`, with the
    penalty chosen by cross-validation. On log relative abundances (the default) it is the default
    classifier of SIAMCAT (Wirbel et al. 2021), and the L1-regularized logistic regression that
    Topçuoğlu et al. (2020) found as accurate as random forests and far easier to interpret; on CLR
    values (`norm="clr"`) it is the clr-lasso of Susin et al. (2020).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature values (samples × features), or any of the table types listed under
        "Input Types".
    y : name of a column of the metadata, or one value per sample
        What to predict: a vector with one value per sample, or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample (matched to `counts` by row names when
        both have them), when `y`, `given` or `folds` name its columns. `None`: Default: `None` Samples
        with a missing value (`NA`) in a variable the call uses are left out, with a warning: see
        mieco_missing.
    given : str or list of str or str or DataFrame or array, default None
        Covariates to adjust for (age, sex, BMI): a one-sided formula over the columns of `data` (such
        as `~ age + sex`), the names of columns of `data`, or a data frame with one row per sample.
        `None`: Nothing adjusted for.
    family : {"gaussian", "binomial"} or "auto", default "auto"
        `"gaussian"` (least squares) or `"binomial"` (logistic regression). `"auto"` chooses from `y`:
        `"binomial"` for two classes, `"gaussian"` for numbers (see `y`), and says which (see
        mieco_conditions); `None` is the same.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log"}, default "log"
        How to normalize each sample before the fit: `"log"` (log relative abundance: log of each
        sample's proportions after adding `pseudocount`), `"clr"` (the clr-lasso), `"none"` (the values
        as given), or one of `normalize()`'s other choices except `"chisq"` and the size-factor
        normalizations (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"`, `"gmpr"`), which depend on the
        whole table.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    l1_ratio : float, default 1
        The elastic-net mixing parameter, between 0 (ridge) and 1 (lasso): the penalty is λ[(1 - r)/2
        ‖β‖_2^2 + r ‖β‖_1]. At least 0 and at most 1.
    lambda_ : float, or several, default None
        The penalties to fit, or `None` for a path of `n_lambdas` values from the smallest that makes
        every coefficient zero down to `lambda_min_ratio` times it, evenly spaced on the log scale. At
        least 0.
    n_lambdas : int, default 100
        The length of the default path. At least 1 and at most 10000.
    lambda_min_ratio : float or "auto", default "auto"
        The smallest penalty of the default path, as a fraction of the largest. `"auto"` uses 0.01 when
        there are fewer samples than coefficients, else 1e-4 (zeroSum's and glmnet's rule), and says
        which (see mieco_conditions); `None` is the same. Above 0 and below 1.
    standardize : bool, default True
        Penalize each coefficient in proportion to the standard deviation of its column (in each
        training set), as if the columns were scaled to unit variance; the reported coefficients stay on
        the scale of the normalized table (glmnet's `standardize`).
    n_folds : int or "auto", default "auto"
        The number of cross-validation folds, which choose λ; `0` or `1` for none (then `lambda` must be
        a single value). `"auto"` uses 10, or fewer where the data have fewer: as many as the smallest
        class of `y` has samples (for numbers, as there are samples), but at least 2. At least 0 and at
        most 1e+06.
    folds : name of a column of the metadata, or one value per sample or array or str, default None
        A fold for each sample instead (any labels; each label is a fold, as glmnet's and zeroSum's
        `foldid`), matched to the samples like `y`. `None`: Random folds, from `n_folds` and `seed`.
    select : {"min", "1se"}, default "min"
        Which λ the result reports: `"min"`, the one with the best cross-validated error, or `"1se"`, a
        larger (sparser) one within a standard error of it (see Details).
    tol : float, default 1e-08
        The convergence tolerance, as glmnet's `thresh`: sweeps over the coefficients stop when none of
        them moves the fit by more than `tol` times the null deviance (max_j a_j (Δβ_j)^2, with a_j the
        column's weighted sum of squares). Above 0.
    max_iters : int, default 100000
        The most sweeps over the coefficients for each training set (each cross-validation fold, and all
        the samples), along the whole path, as glmnet's `maxit`. At least 1 and at most 1e+09.
    seed : int, default 0
        An integer seed for the folds.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `elastic_net`, `model`, `features`.

        A data frame, a mieco result of kinds `elastic_net`, `model` and `features` (see mieco and
        mieco_kinds), one row per feature in table order: `feature`, `coefficient` (β_j at the chosen λ,
        on the scale of the normalized table) and `selected` (`coefficient != 0`). Its attributes are
        `coda_lasso()`'s:

        - `method`: `"elastic_net"`.
        - `intercept`, `lambda`, `select`, `family`, `l1_ratio`, `norm`, `pseudocount`, `standardize`:
          The fit's intercept, the chosen λ and the rule that chose it, and the settings that qualify
          the coefficients.
        - `covariates`: With `given`: the covariates' coefficients.
        - `folds`: Each sample's fold.
        - `path`: A data frame: `lambda`, `cv_error`, `cv_se` and `n_selected`, one row per λ;
          `cv_measure` names the error (`"mse"` or `"deviance"`).
        - `coef_path`: The features' coefficients along the path (features × λ).
        - `fitted`: A data frame: `sample`, `link` (the linear predictor) and, for binomial `y`,
          `probability`; `cv_link` holds each sample's cross-validated linear predictor.
        - `performance`: Gaussian: `r_squared` (the squared correlation of the fitted and observed
          values), `cv_mse` and `cv_mse_se`. Binomial: `auc` (apparent), `cv_auc` and `cv_auc_se` (the
          folds' AUCs averaged as glmnet does, at the chosen λ), and `auprc`, `cv_auprc` and
          `cv_auprc_se`, the same for the average precision (see "Precision and recall").
        - `pr`: Binomial, cross-validated: the precision-recall curve of the second class from the
          cross-validated linear predictors of all the folds together (`cv_link`), a data frame `class`,
          `recall`, `precision`, `threshold`, as `random_forest()`'s `pr`, with attribute `prevalence`.
        - `y`: The outcome as fitted (a factor for binomial `y`).

        `plot()` draws the selected features' coefficients and the linear predictor by outcome
        (`plot_signature()`); `plot_path()` (with more than one λ), `plot_cv()` (when cross-validated)
        and `plot_pr()` (binomial, cross-validated) are also available: see coda_lasso_plots.

    References
    ----------
    Zou, H., & Hastie, T. (2005). Regularization and variable selection via the elastic net. *Journal of
    the Royal Statistical Society B*, 67, 301-320. https://doi.org/10.1111/j.1467-9868.2005.00503.x

    Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths for generalized linear
    models via coordinate descent. *Journal of Statistical Software*, 33(1), 1-22.
    https://doi.org/10.18637/jss.v033.i01

    Tibshirani, R., Bien, J., Friedman, J., et al. (2012). Strong rules for discarding predictors in
    lasso-type problems. *Journal of the Royal Statistical Society B*, 74, 245-266.
    https://doi.org/10.1111/j.1467-9868.2011.01004.x

    Altenbuchinger, M., Rehberg, T., Zacharias, H. U., et al. (2017). Reference point insensitive
    molecular data analysis. *Bioinformatics*, 33, 219-226.
    https://doi.org/10.1093/bioinformatics/btw598

    Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology*, 22, 93.
    https://doi.org/10.1186/s13059-021-02306-1

    Topçuoğlu, B. D., Lesniak, N. A., Ruffin, M. T., Wiens, J., & Schloss, P. D. (2020). A framework for
    effective application of machine learning to microbiome-based classification problems. *mBio*,
    11(3), e00434-20. https://doi.org/10.1128/mBio.00434-20

    Susin, A., Wang, Y., Lê Cao, K.-A., & Calle, M. L. (2020). Variable selection in microbiome
    compositional data analysis. *NAR Genomics and Bioinformatics*, 2, lqaa029.
    https://doi.org/10.1093/nargab/lqaa029

    Davis, J., & Goadrich, M. (2006). The relationship between precision-recall and ROC curves.
    *Proceedings of the 23rd International Conference on Machine Learning*, 233-240.
    https://doi.org/10.1145/1143844.1143874

    Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more informative than the ROC plot
    when evaluating binary classifiers on imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
    https://doi.org/10.1371/journal.pone.0118432

    Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under precision-recall curves for weighted and
    unweighted data. *PLoS ONE*, 9(3), e92209. https://doi.org/10.1371/journal.pone.0092209

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.elastic_net(study, y="diet", n_folds=3)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/elastic_net.html
    """


@native
def random_forest(
    counts: Counts,
    y: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    n_trees: int = 500,
    max_features: Union[Literal["sqrt", "log2", "all"], float, Literal["auto"], Sequence[Literal["sqrt", "log2", "all"]], Sequence[float]] = "auto",
    min_samples_leaf: Union[int, Sequence[int]] = 1,
    min_samples_split: int = 2,
    max_depth: Union[int, None] = None,
    criterion: Union[Literal["gini", "entropy", "squared_error"], Literal["auto"]] = "auto",
    class_weight: Union[Literal["balanced", "balanced_subsample"], Values, None] = None,
    max_samples: Union[float, None] = None,
    importance: Literal["impurity", "permutation", "both"] = "impurity",
    n_folds: Union[int, Literal["auto"]] = "auto",
    folds: Union[Samples, Values, str, None] = None,
    keep_forest: bool = True,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Random forests.

    Grows a random forest (Breiman 2001) of classification or regression trees on a feature table: to
    predict each sample's class (disease or health, body site) or a number (age, a clinical score), to
    rank the features by importance, and to estimate how well that works, by cross-validation and out of
    bag. The trees are an exact port of scikit-learn's, and the workflow is q2-sample-classifier's.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature values (samples × features), or any of the table types listed under
        "Input Types" (sparse tables stay sparse).
    y : name of a column of the metadata, or one value per sample
        What to predict: a vector with one value per sample, or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample (matched to `counts` by row names when
        both have them), when `y` names one of its columns. `None`: Default: `None` Samples with a
        missing value (`NA`) in a variable the call uses are left out, with a warning: see
        mieco_missing.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log"}, default "percent"
        How to normalize each sample before growing the trees: `"percent"` (relative abundances, the
        default), `"none"` (the values as given, for any numeric table), or one of `normalize()`'s other
        choices except `"chisq"` and the size-factor normalizations (`"css"`, `"tmm"`, `"rle"`,
        `"rle_poscounts"`, `"gmpr"`), which depend on the whole table.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    n_trees : int, default 500
        The number of trees in each forest. At least 1 and at most 1e+06.
    max_features : {"sqrt", "log2", "all"} or float or "auto", or several, default "auto"
        How many features each split chooses among: a count, a fraction of the features (below 1),
        `"sqrt"`, `"log2"`, or `"all"`. `"auto"` uses scikit-learn's defaults (`"sqrt"` for
        classification, `"all"` for regression) and says which (see mieco_conditions); `None` is the
        same. Above 0.
    min_samples_leaf : int, or several, default 1
        The fewest (distinct) samples a leaf may hold. At least 1.
    min_samples_split : int, default 2
        The fewest (distinct) samples a node needs to be split; at least twice `min_samples_leaf` is
        used. At least 2.
    max_depth : int, default None
        The deepest a tree may grow, or `None` for no limit. At least 1.
    criterion : {"gini", "entropy", "squared_error"} or "auto", default "auto"
        The impurity to split on: `"gini"` or `"entropy"` for classification; `"squared_error"` for
        regression. `"auto"` (the default) chooses by `y`, `"gini"` for classes and `"squared_error"`
        for numbers, and says which (see mieco_conditions); `None` is the same.
    class_weight : {"balanced", "balanced_subsample"} or array, default None
        Weights for the classes (classification only): `None` (equal), `"balanced"` (n / (k n_c) for a
        class of n_c of the n training samples, k classes), `"balanced_subsample"` (the same, computed
        on each tree's bootstrap sample), or a named numeric vector of weights (classes not named get
        1).
    max_samples : float, default None
        The size of each tree's bootstrap sample: `None` (as many draws as training samples), a count,
        or a fraction (below 1) of the training samples (of their total class weight, with
        `class_weight`). Above 0 and at most 1e+07.
    importance : {"impurity", "permutation", "both"}, default "impurity"
        Which feature importances to compute: `"impurity"` (mean decrease in impurity, free),
        `"permutation"` (out-of-bag permutation importance), or `"both"`.
    n_folds : int or "auto", default "auto"
        The number of cross-validation folds; `0` or `1` for none (out-of-bag estimates only). `"auto"`
        uses 5, or fewer where the data have fewer: as many as the smallest class of `y` has samples
        (for numbers, as there are samples), but at least 2. At least 0 and at most 1e+06.
    folds : name of a column of the metadata, or one value per sample or array or str, default None
        A fold for each sample instead (any labels; each label is a fold), which overrides `n_folds` and
        `seed` for the folds. `None`: Random folds, from `n_folds` and `seed`.
    keep_forest : bool, default True
        Keep the full-data forest in the result, for predict().
    seed : int, default 0
        An integer seed for the bootstraps, the trees' feature draws, the folds and the permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To train a forest separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `random_forest`, `model`. Its tables, for `to_frame()`: `"importance"`, `"predictions"`,
        `"performance"`, `"confusion"`, `"roc"`, `"pr"`, `"levels"`.

        A list, a mieco result of kinds `random_forest` and `model` (see mieco and mieco_kinds):

        - `importance`: A data frame, one row per feature, sorted by the requested importance (largest
          first): `feature`, `impurity` (the full-data forest's), `impurity_cv_mean` and
          `impurity_cv_sd` (over the cross-validation folds' forests; q2 reports the mean), and, with
          `importance="permutation"` or `"both"`, `permutation` and `permutation_sd`.
        - `predictions`: A data frame, one row per sample: `sample`, `observed`, `predicted`
          (cross-validated: by the forest of the fold that held the sample out), `fold`,
          `oob_predicted`, and for classification one cross-validated probability per class
          (`prob_<class>`).
        - `performance`: A named numeric vector. Classification: `accuracy` (cross-validated),
          `accuracy_fold_mean`, `accuracy_fold_sd` (over folds, `sd` with divisor n, as q2),
          `balanced_accuracy`, `baseline_accuracy` (the largest class's share), `accuracy_ratio`, `auc`
          and `auprc` (two classes; the second class's) or `auc_macro`, `auc_micro`, `auprc_macro` and
          `auprc_micro`, and `oob_accuracy`. `auprc` is scikit-learn's `average_precision_score()`: see
          "Precision and recall". Regression: `mse`, `r_squared`, `mse_fold_mean`, `mse_fold_sd`,
          `slope`, `intercept` and `r` (of the predicted on the observed values, as q2), and
          `oob_r_squared`. Without cross-validation, only the OOB values are not `NA`.
        - `confusion`: Classification: the observed (rows) by predicted (columns) counts,
          cross-validated (out of bag without cross-validation).
        - `roc`: Classification: a data frame `class`, `fpr`, `tpr`, `threshold`: scikit-learn's
          `roc_curve()` of each class against the rest (only the second class with two classes), and for
          more than two classes q2's `"micro"` and `"macro"` averages; from the cross-validated
          probabilities (out of bag without cross-validation).
        - `pr`: Classification: a data frame `class`, `recall`, `precision`, `threshold`: scikit-learn's
          `precision_recall_curve()` of the same classes, from threshold `Inf` (recall 0, precision 1)
          down to the lowest probability, one row per distinct probability, and for more than two
          classes the `"micro"` average; from the same probabilities as `roc`. Its attribute
          `prevalence` is each curve's share of positives, a random classifier's precision.
        - `tuning`: With a grid: a data frame of `training_set` (`"full"` or `"fold <k>"`),
          `max_features`, `min_samples_leaf`, `oob_error` and `chosen`.
        - `forest`: With `keep_forest`: the full-data forest, for predict().

        Attributes: `method` (`"random_forest"`), `type` (`"classification"` or `"regression"`),
        `n_trees`, `max_features` and `min_samples_leaf` (of the full-data forest: as chosen, with a
        grid), `criterion`, `class_weight` and `n_folds`.

        `plot()` draws the importances (`plot_bar()`); `plot_roc()`, `plot_pr()` and `plot_heatmap()` of
        the confusion matrix (classification), `plot_scatter()` of the predictions (regression) and
        `plot_curve()` of the tuning (with a grid) are also available: see random_forest_plots.

    References
    ----------
    Breiman, L. (2001). Random forests. *Machine Learning*, 45, 5-32.
    https://doi.org/10.1023/A:1010933404324

    Breiman, L., Friedman, J. H., Olshen, R. A., & Stone, C. J. (1984). *Classification and Regression
    Trees*. Wadsworth.

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    Bokulich, N. A., Dillon, M. R., Bolyen, E., Kaehler, B. D., Huttley, G. A., & Caporaso, J. G.
    (2018). q2-sample-classifier: machine-learning tools for microbiome classification and regression.
    *Journal of Open Source Software*, 3, 934. https://doi.org/10.21105/joss.00934

    Strobl, C., Boulesteix, A.-L., Zeileis, A., & Hothorn, T. (2007). Bias in random forest variable
    importance measures. *BMC Bioinformatics*, 8, 25. https://doi.org/10.1186/1471-2105-8-25

    Subramanian, S., et al. (2014). Persistent gut microbiota immaturity in malnourished Bangladeshi
    children. *Nature*, 510, 417-421. https://doi.org/10.1038/nature13421

    Yerke, A., Fry Brumit, D., & Fodor, A. A. (2024). Proportion-based normalizations outperform
    compositional data transformations in machine learning applications. *Microbiome*, 12, 45.
    https://doi.org/10.1186/s40168-023-01747-z

    Fawcett, T. (2006). An introduction to ROC analysis. *Pattern Recognition Letters*, 27, 861-874.
    https://doi.org/10.1016/j.patrec.2005.10.010

    Davis, J., & Goadrich, M. (2006). The relationship between precision-recall and ROC curves.
    *Proceedings of the 23rd International Conference on Machine Learning*, 233-240.
    https://doi.org/10.1145/1143844.1143874

    Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more informative than the ROC plot
    when evaluating binary classifiers on imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
    https://doi.org/10.1371/journal.pone.0118432

    Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology*, 22, 93.
    https://doi.org/10.1186/s13059-021-02306-1

    Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under precision-recall curves for weighted and
    unweighted data. *PLoS ONE*, 9(3), e92209. https://doi.org/10.1371/journal.pone.0092209

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.random_forest(study, y="diet", n_trees=50, n_folds=3)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/random_forest.html
    """
