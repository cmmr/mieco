# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Data Preparation."""

from __future__ import annotations

from typing import Any, Literal, Sequence, Union

from .._call import native
from .._plot import Figure
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Features, Matrix, Metadata, Samples, Table, Tree, Values

__all__ = [
    "alr",
    "batch_correct",
    "combat",
    "combat_seq",
    "conqur",
    "conqur_tune",
    "count_rollup",
    "decontam",
    "decontam_not",
    "filter_features",
    "ilr",
    "list_batch_corrections",
    "list_zero_replacements",
    "match_batch_correction",
    "match_zero_replacement",
    "mmuphin",
    "normalize",
    "percentile_norm",
    "philr",
    "plot_frequency",
    "prune_tree",
    "qmp_rarefy",
    "qmp_scale",
    "rarefy",
    "read_tree",
    "replace_zeros",
    "replace_zeros_bl",
    "replace_zeros_czm",
    "replace_zeros_gbm",
    "replace_zeros_mult",
    "replace_zeros_sq",
    "root_midpoint",
    "size_factors",
]


@native
def alr(
    counts: Counts,
    denominator: Features,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    cpus: int = DEFAULT,
) -> Result:
    """Additive Log-Ratio Transform.

    The log of every feature's abundance relative to one chosen feature, the `denominator`: Aitchison's
    additive log ratio (alr).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    denominator : names or positions of features
        The feature to divide by: its name, or its (1-based) index among the features, or a logical
        vector with one `True`.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. Above 0.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of the D - 1 coordinates, in the orientation of `counts` (an object's:
        samples in rows): samples × coordinates for `margin=1`, coordinates × samples for `margin=2`
        (and for a single sample given as a vector). Sample names are kept. Each coordinate is named
        after its numerator feature, in the order of `counts`; features without names give `alr1`,
        `alr2`, ..., numbered by their position in `counts` (so `denominator=2` of 4 gives `alr1`,
        `alr3`, `alr4`). Attributes:

        - `method`: `"alr"`.
        - `denominator`: the denominator feature's name, or its index when the features have no names.
        - `pseudocount`: the pseudocount used (`0` for none).

        Its class is `["mieco", "matrix", "array"]` (it prints as a plain matrix), and
        `x.attrs[".mieco"]$norm` records `"alr"` after what `counts` recorded: see mieco_norm.

    References
    ----------
    Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*. Chapman & Hall, London.

    Yerke, A., Fry Brumit, D., & Fodor, A. A. (2024). Proportion-based normalizations outperform
    compositional data transformations in machine learning applications. *Microbiome*, 12, 45.
    https://doi.org/10.1186/s40168-023-01747-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.alr(study, denominator="Bacteroides")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alr.html
    """


@native
def batch_correct(
    counts: Counts,
    method: str,
    batch: Union[Samples, None] = DEFAULT,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    **kwargs: Any,
) -> Result:
    """Batch Correction.

    Removes batch effects (study, sequencing run, extraction kit) from a table, while keeping the
    effects of named covariates. Runs any of mieco's batch correction methods by name, as
    `replace_zeros()` does for zero replacements.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        The table to correct (samples × features): counts for `mmuphin`, `combat_seq` and `conqur`;
        continuous values (or counts with `norm`) for `combat`; any non-negative abundances for
        `percentile_norm`.
    method : {"mmuphin", "combat", "combat_seq", "conqur", "percentile_norm"}
        The name of a batch correction method: `"mmuphin"`, `"combat"`, `"combat_seq"`, `"conqur"` or
        `"percentile_norm"`.
    batch : name of a column of the metadata, or one value per sample, default None
        The batch of each sample: one value per sample (matched to the samples by name when both are
        named), or the name of a column of `data`. `None` is an error, except for `percentile_norm`,
        whose samples are then one batch. With `mieco.options.key_defaults` on, a Dataset's
        `keys["batch"]` when left out.
    formula : str, default None
        A one-sided formula over the columns of `data` naming the covariates whose effects are kept,
        such as `~ disease + age`. `None`: Default `None`: none.
    data : DataFrame, dict of columns or Dataset, default None
        A data.frame of sample metadata, with the columns that `batch` and `formula` name. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    **kwargs
        Further arguments for the method's function, such as `margin`, `cpus`, `combat()`'s `norm`,
        `conqur()`'s `ref_batch`, or `percentile_norm()`'s `groups` and `control` (required).

    Returns
    -------
    Result
        Of kind `batch`.

        The method's result: the corrected table, a mieco result of kind `batch`, with the method's
        attributes. `batch_correct(counts, "conqur", batch, ...)` is the same as `conqur(counts, batch,
        ...)`.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.batch_correct(study, method="mmuphin", batch="run", formula="~ diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/batch_correct.html
    """


@native
def combat(
    counts: Counts,
    batch: Samples = DEFAULT,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    parametric: bool = True,
    mean_only: bool = False,
    ref_batch: Union[Columns, None] = None,
    tol: float = 0.0001,
    max_iters: int = 1000,
    cpus: int = DEFAULT,
) -> Result:
    """ComBat Batch Correction.

    Removes batch effects from a table of continuous values (log-scale metabolite intensities, clr
    values, log relative abundances), while keeping the effects of named covariates: the empirical Bayes
    location and scale adjustment of Johnson et al. (2007), a port of `sva::ComBat()`, with parametric
    or non-parametric priors.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric table (samples × features).
    batch : name of a column of the metadata, or one value per sample
        The batch of each sample: one value per sample (matched to the samples by name when both are
        named), or the name of a column of `data`. Required, but with `mieco.options.key_defaults` on, a
        Dataset's `keys["batch"]` when left out.
    formula : str, default None
        A one-sided formula over the columns of `data` naming the covariates whose effects are kept,
        such as `~ disease + age`. `None`: Default `None`: none.
    data : DataFrame, dict of columns or Dataset, default None
        A data.frame of sample metadata, with the columns that `batch` and `formula` name. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "clr", "log"}, default "none"
        `"none"` (the default): correct the values as given.
    pseudocount : float or "auto", default "auto"
        For `norm="clr"` or `"log"`: added to every value before the log. `"auto"` (the default) adds
        nothing when `counts` has no zeros, else half the smallest value above zero, to two significant
        digits (0.5 for counts), and says so (see mieco_conditions); `None` is the same. Above 0.
    parametric : bool, default True
        Shrink the batch effects with parametric priors (normal locations, inverse-gamma scales; `True`,
        the default) or non-parametric ones (each feature's effects are averaged over the other
        features' estimates, weighted by how well they fit the feature; `False`).
    mean_only : bool, default False
        Adjust only the batches' means, not their variances.
    ref_batch : str or list of str, default None
        `None` (the default), or one of the batches: its values are left unchanged, and the other
        batches are adjusted to it (sva's `ref.batch`).
    tol : float, default 0.0001
        The convergence tolerance of the parametric shrinkage iteration. Above 0.
    max_iters : int, default 1000
        The most iterations of the parametric shrinkage; more is an error. At least 1 and at most 1e+09.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `batch`.

        The corrected table: a dense numeric `matrix`, a mieco result of kind `batch`, in the
        orientation of `counts` (an object's: samples in rows), with its names, on the scale of the
        values corrected (after `norm`). Attributes:

        - `method`: `"combat"`.
        - `batch_effects`: A data frame with a row per feature and batch: `feature`, `batch`,
          `gamma_hat` and `delta_hat` (the feature's location effect and variance in the batch, on the
          standardised scale), `gamma_star` and `delta_star` (after shrinkage; 0 and 1 for `ref_batch`).
          `NA` for features not adjusted.
        - `adjusted`: A logical per feature: `False` for features constant within a batch (of two or
          more samples), which are returned unchanged.
        - `mean_only`: Whether only the means were adjusted (`True` also when a batch has one sample).
        - `pseudocount`: The pseudocount chosen, when `norm` is `"clr"` or `"log"` with
          `pseudocount="auto"` and the table has zeros.
        - `n_iters`: With parametric priors and `mean_only=False`, the shrinkage iterations run in each
          batch.
        - `batch_means`, `batch_means_adjusted`: Feature × batch matrices of the mean values (after
          `norm`), before and after.
        - `overall_means`: Each feature's mean value over all samples, before.

        See `mmuphin()` for how the class behaves. Its record (see mieco_norm) adds `norm` (unless
        `"none"`), then `"batch"`, to what `counts` recorded.

    References
    ----------
    Johnson, W. E., Li, C., & Rabinovic, A. (2007). Adjusting batch effects in microarray expression
    data using empirical Bayes methods. *Biostatistics*, 8, 118–127.
    https://doi.org/10.1093/biostatistics/kxj037

    Leek, J. T., Johnson, W. E., Parker, H. S., Jaffe, A. E., & Storey, J. D. (2012). The sva package
    for removing batch effects and other unwanted variation in high-throughput experiments.
    *Bioinformatics*, 28, 882–883. https://doi.org/10.1093/bioinformatics/bts034

    Wang, Y., & Lê Cao, K.-A. (2020). Managing batch effects in microbiome data. *Briefings in
    Bioinformatics*, 21, 1954–1970. https://doi.org/10.1093/bib/bbz105

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.combat(study, batch="run", formula="~ diet", norm="clr")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/combat.html
    """


@native
def combat_seq(
    counts: Counts,
    batch: Samples = DEFAULT,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    shrink: bool = False,
    shrink_disp: bool = False,
    n_shrink_features: Union[int, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """ComBat-seq Batch Correction.

    Removes batch effects from a count table, while keeping the effects of named covariates: the
    negative binomial model of Zhang et al. (2020), a port of `sva::ComBat_seq()`. The corrected table
    is still whole counts.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts (samples × features: whole numbers, not negative).
    batch : name of a column of the metadata, or one value per sample
        The batch of each sample: one value per sample (matched to the samples by name when both are
        named), or the name of a column of `data`. Required, but with `mieco.options.key_defaults` on, a
        Dataset's `keys["batch"]` when left out.
    formula : str, default None
        A one-sided formula over the columns of `data` naming the covariates whose effects are kept,
        such as `~ disease + age`. `None`: Default `None`: none.
    data : DataFrame, dict of columns or Dataset, default None
        A data.frame of sample metadata, with the columns that `batch` and `formula` name. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    shrink : bool, default False
        Shrink each feature's batch effects towards those of the other features, weighted by how well
        they fit it (sva's empirical Bayes "Monte Carlo integration").
    shrink_disp : bool, default False
        With `shrink=True`, also shrink the dispersions.
    n_shrink_features : int, default None
        With `shrink=True`: `None` (the default) to average over every other feature, or a number of
        features to draw at random for each feature (sva's `gene.subset.n`), which saves time on large
        tables. At least 1.
    seed : int, default 0
        Random seed for `n_shrink_features`'s draws (an integer; results are the same for any `cpus`).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `batch`.

        The corrected table: a dense numeric `matrix` of whole counts, a mieco result of kind `batch`,
        in the orientation of `counts` (an object's: samples in rows), with its names. Attributes:

        - `method`: `"combat_seq"`.
        - `batch_effects`: A data frame with a row per feature and batch: `feature`, `batch`,
          `gamma_hat` (the batch's effect on the feature's log mean count, from the negative binomial
          model), `gamma_star` (after shrinkage; equal to `gamma_hat` without `shrink`), `delta_hat`
          (the feature's dispersion in the batch) and `delta_star` (after shrinkage with `shrink_disp`;
          else equal). `NA` for features not adjusted.
        - `adjusted`: A logical per feature: `False` for features with no counts in some batch, which
          are returned unchanged.
        - `dispersion`: Each adjusted feature's dispersion in the batch-free distribution: the mean of
          its batches' (shrunken) dispersions.
        - `common_dispersion`: Each batch's common dispersion, the starting point of its features'
          dispersions.
        - `batch_means`, `batch_means_adjusted`: Feature × batch matrices of the mean counts, before and
          after.
        - `overall_means`: Each feature's mean count over all samples, before.

        See `mmuphin()` for how the class behaves.

    References
    ----------
    Zhang, Y., Parmigiani, G., & Johnson, W. E. (2020). ComBat-seq: batch effect adjustment for RNA-seq
    count data. *NAR Genomics and Bioinformatics*, 2, lqaa078. https://doi.org/10.1093/nargab/lqaa078

    McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of multifactor
    RNA-Seq experiments with respect to biological variation. *Nucleic Acids Research*, 40, 4288-4297.
    https://doi.org/10.1093/nar/gks042

    Cox, D. R., & Reid, N. (1987). Parameter orthogonality and approximate conditional inference.
    *Journal of the Royal Statistical Society B*, 49, 1–39.
    https://doi.org/10.1111/j.2517-6161.1987.tb01422.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.combat_seq(study, batch="run", formula="~ diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/combat_seq.html
    """


@native
def conqur(
    counts: Counts,
    batch: Samples = DEFAULT,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    ref_batch: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    logistic_lasso: bool = False,
    quantile_type: Literal["standard", "lasso", "composite"] = "standard",
    simple_match: bool = False,
    lambda_quantile: Literal["2p/n", "2p/logn"] = "2p/n",
    interpolate: bool = False,
    delta: float = 0.4999,
    taus: Union[float, Sequence[float]] = DEFAULT,
    libsize: bool = False,
    n_folds: int = 10,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """ConQuR Batch Correction.

    Removes batch effects from a count table by conditional quantile regression (ConQuR; Ling et al.
    2022), while keeping the effects of named covariates. Each taxon's whole conditional distribution,
    its zeros included, is aligned with the reference batch's: a logistic regression models presence,
    quantile regressions model the non-zero counts, and each count is moved to the same percentile of
    its batch-free distribution. The corrected table is whole counts, and zeros can become non-zero (and
    the reverse).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts (samples × taxa: whole numbers, not negative).
    batch : name of a column of the metadata, or one value per sample
        The batch of each sample: one value per sample (matched to the samples by name when both are
        named), or the name of a column of `data`. Required, but with `mieco.options.key_defaults` on, a
        Dataset's `keys["batch"]` when left out.
    formula : str, default None
        A one-sided formula over the columns of `data` naming the covariates whose effects are kept,
        such as `~ disease + age`. `None`: Default `None`: none.
    data : DataFrame, dict of columns or Dataset, default None
        A data.frame of sample metadata, with the columns that `batch` and `formula` name. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    ref_batch : str or list of str, default None
        The reference batch, which the others are aligned with (ConQuR's `batch_ref`). `None`: Default
        `None`: the first batch (the first level of a factor, else the smallest value), as the paper's
        "standard ConQuR" figures.
    margin : {1, 2}, default 1
        The margin containing samples.
    logistic_lasso : bool, default False
        Fit presence by lasso logistic regression, with the penalty chosen by 10-fold cross-validation
        (`True`), or by ordinary logistic regression (`False`, the default).
    quantile_type : {"standard", "lasso", "composite"}, default "standard"
        How the non-zero counts' quantiles are modelled: `"standard"` (the default): a quantile
        regression at each level of `taus`; `"lasso"`: L1-penalized quantile regressions; `"composite"`:
        composite quantile regression (the levels share their slopes; L1-penalized), which ConQuR's
        authors call aggressive.
    simple_match : bool, default False
        Match each batch's empirical quantiles to the reference batch's, without regressions (and
        without the covariates).
    lambda_quantile : {"2p/n", "2p/logn"}, default "2p/n"
        The penalty of the lasso and composite quantile regressions: `"2p/n"` (the default) or
        `"2p/logn"`, where p is the number of covariate and batch columns and n the number of non-zero
        counts.
    interpolate : bool, default False
        Interpolate the conditional quantiles linearly between 0 and the quantile at n^(-δ) above the
        zero-positive change point, where the regressions are least stable (ConQuR's `interplt`).
    delta : float, default 0.4999
        The interpolation window's exponent, in (0, 0.5): a larger `delta` gives a narrower window.
        Above 0 and below 0.5.
    taus : float, or several, optional
        The quantile levels modelled, in (0, 1). Default: 0.005, 0.01, ..., 0.995. Above 0 and below 1.
    libsize : bool, default False
        Model the library sizes (ConQuR's `ConQuR_libsize()`): presence depends on each sample's total,
        and the quantiles are those of the log relative abundances, so the corrected table keeps the
        samples' totals' between-batch differences.
    n_folds : int, default 10
        The cross-validation folds of the logistic lasso. At least 3.
    seed : int, default 0
        Random seed (an integer) for the jitter added to the counts before their quantile regressions,
        and the logistic lasso's folds.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `batch`.

        The corrected table: a dense numeric `matrix` of whole counts, a mieco result of kind `batch`,
        in the orientation of `counts` (an object's: samples in rows), with its names. Attributes:

        - `method`: `"conqur"`.
        - `adjusted`: A logical per taxon: `False` for taxa returned unchanged (absent everywhere, or
          with no more non-zero counts than the model has columns; for the lasso, fewer than 2; or, with
          a warning, whose quantile regressions could not be solved).
        - `ref_batch`: The reference batch.
        - `batch_means`, `batch_means_adjusted`: Taxon × batch matrices of the mean counts, before and
          after.
        - `overall_means`: Each taxon's mean count over all samples, before.

        See `mmuphin()` for how the class behaves. ConQuR estimates no batch effect parameters, so
        `plot()` draws only the means.

    References
    ----------
    Ling, W., Lu, J., Zhao, N., Lulla, A., Plantinga, A. M., Fu, W., Zhang, A., Liu, H., Song, H., Li,
    Z., Chen, J., Randolph, T. W., Koay, W. L. A., White, J. R., Launer, L. J., Fodor, A. A., Meyer, K.
    A., & Wu, M. C. (2022). Batch effects removal for microbiome data via conditional quantile
    regression. *Nature Communications*, 13, 5418. https://doi.org/10.1038/s41467-022-33071-9

    Koenker, R., & Bassett, G. (1978). Regression quantiles. *Econometrica*, 46, 33–50.
    https://doi.org/10.2307/1913643

    Machado, J. A. F., & Santos Silva, J. M. C. (2005). Quantiles for counts. *Journal of the American
    Statistical Association*, 100, 1226–1237. https://doi.org/10.1198/016214505000000330

    Zou, H., & Yuan, M. (2008). Composite quantile regression and the oracle model selection theory.
    *The Annals of Statistics*, 36, 1108–1126. https://doi.org/10.1214/07-AOS507

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.conqur(study, batch="run", formula="~ diet", taus=[0.25, 0.5, 0.75])
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/conqur.html
    """


@native
def conqur_tune(
    counts: Counts,
    batch: Samples = DEFAULT,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    ref_batch: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    logistic_lasso: Union[bool, Sequence[bool]] = False,
    quantile_type: Union[Literal["standard", "lasso", "composite"], Sequence[Literal["standard", "lasso", "composite"]]] = ("standard", "lasso"),
    simple_match: Union[bool, Sequence[bool]] = (False, True),
    lambda_quantile: Union[Literal["2p/n", "2p/logn"], Sequence[Literal["2p/n", "2p/logn"]]] = "2p/n",
    interpolate: Union[bool, Sequence[bool]] = False,
    prevalence: Union[float, Sequence[float]] = DEFAULT,
    delta: float = 0.4999,
    taus: Union[float, Sequence[float]] = DEFAULT,
    libsize: Union[bool, Sequence[bool]] = False,
    n_folds: int = 10,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Tune ConQuR's Fitting Strategy.

    Chooses `conqur()`'s reference batch and fitting strategy, as ConQuR's `Tune_ConQuR()`: for each
    candidate reference batch, the taxa are split into bands by prevalence (the share of samples where
    they are present), and in each band every candidate strategy is run on the band's taxa; the band
    keeps the strategy (or the original counts) whose corrected taxa have the smallest PERMANOVA R² of
    batch (on Bray-Curtis dissimilarities). The reference batch whose combined table has the smallest R²
    is chosen.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts (samples × taxa: whole numbers, not negative).
    batch : name of a column of the metadata, or one value per sample
        The batch of each sample: one value per sample (matched to the samples by name when both are
        named), or the name of a column of `data`. Required, but with `mieco.options.key_defaults` on, a
        Dataset's `keys["batch"]` when left out.
    formula : str, default None
        A one-sided formula over the columns of `data` naming the covariates whose effects are kept,
        such as `~ disease + age`. `None`: Default `None`: none.
    data : DataFrame, dict of columns or Dataset, default None
        A data.frame of sample metadata, with the columns that `batch` and `formula` name. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    ref_batch : str or list of str, default None
        The candidate reference batches (ConQuR's `batch_ref_pool`). `None`: Default `None`: every
        batch.
    margin : {1, 2}, default 1
        The margin containing samples.
    logistic_lasso : bool, or several, default False
        The candidate values of `conqur()`'s arguments (ConQuR's `*_pool` arguments).
    quantile_type : {"standard", "lasso", "composite"}, or several, default ("standard", "lasso")
        The candidate values of `conqur()`'s arguments (ConQuR's `*_pool` arguments).
    simple_match : bool, or several, default (False, True)
        The candidate values of `conqur()`'s arguments (ConQuR's `*_pool` arguments).
    lambda_quantile : {"2p/n", "2p/logn"}, or several, default "2p/n"
        The candidate values of `conqur()`'s arguments (ConQuR's `*_pool` arguments).
    interpolate : bool, or several, default False
        The candidate values of `conqur()`'s arguments (ConQuR's `*_pool` arguments).
    prevalence : float, or several, optional
        A numeric vector of increasing band edges between 0 and 1: taxa with a prevalence in (edge, next
        edge] (the first band includes its lower edge) are tuned together. Default: 0, 0.1, ..., 1. At
        least 0 and at most 1.
    delta : float, default 0.4999
        The interpolation window's exponent, in (0, 0.5): a larger `delta` gives a narrower window.
        Above 0 and below 0.5.
    taus : float, or several, optional
        The quantile levels modelled, in (0, 1). Default: 0.005, 0.01, ..., 0.995. Above 0 and below 1.
    libsize : bool, or several, default False
        Model the library sizes (ConQuR's `ConQuR_libsize()`): presence depends on each sample's total,
        and the quantiles are those of the log relative abundances, so the corrected table keeps the
        samples' totals' between-batch differences.
    n_folds : int, default 10
        The cross-validation folds of the logistic lasso. At least 3.
    seed : int, default 0
        Random seed (an integer) for the jitter added to the counts before their quantile regressions,
        and the logistic lasso's folds.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `batch`.

        The corrected table of the chosen reference batch and strategies, as `conqur()`'s (method
        `"conqur"`), with two more attributes:

        - `strategies`: A data frame with a row per band: `band` (prevalence range), `taxa` (how many),
          `strategy` (`"original"`, `"simple_match"`, or the regressions, such as `"standard"` or
          `"logistic lasso + lasso (2p/n), interpolated"`), `r_squared` (its batch R²) and
          `r_squared_original`.
        - `r_squared`: Per candidate reference batch, the combined table's batch R².

    References
    ----------
    Ling, W., Lu, J., Zhao, N., Lulla, A., Plantinga, A. M., Fu, W., Zhang, A., Liu, H., Song, H., Li,
    Z., Chen, J., Randolph, T. W., Koay, W. L. A., White, J. R., Launer, L. J., Fodor, A. A., Meyer, K.
    A., & Wu, M. C. (2022). Batch effects removal for microbiome data via conditional quantile
    regression. *Nature Communications*, 13, 5418. https://doi.org/10.1038/s41467-022-33071-9

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.conqur_tune(
    ...     study, batch="run", formula="~ diet", quantile_type="standard", prevalence=[0, 1],
    ...     taus=[0.25, 0.5, 0.75]
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/conqur_tune.html
    """


@native
def count_rollup(
    counts: Counts,
    feature_groups: Samples,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Sum Features into Groups.

    Rolls a count table up to a higher level, such as from genera to phyla: each group's count in a
    sample is the sum of the counts of its features there. The groups become the features of the result,
    named after them.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table: a numeric matrix, a sparse matrix (`dgCMatrix`, `dgTMatrix`, `dgeMatrix` or
        slam's `simple_triplet_matrix`), or an object holding one (`phyloseq`, `rbiom`,
        `SummarizedExperiment`, `moxi`).
    feature_groups : name of a column of the metadata, or one value per sample
        Each feature's group, such as its phylum: a character, numeric, factor or logical vector with
        one value per feature, matched to the features by name when its values are named by every
        feature of `counts`, else by position.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        The summed table, with a feature for each group: the same class (`matrix`, `dgCMatrix`, ...) as
        `counts`, with the same samples. A table keeps its orientation (`margin`). An object (`rbiom`,
        `phyloseq`, `SummarizedExperiment`, `moxi`) gives its summed count table with the samples in
        rows, as every mieco function takes a table by default, whichever way the object stores it:
        `bray(count_rollup(biom, "Genus"))` needs no `margin`. The table doesn't carry the object's
        sample metadata: give `data=biom` to the functions that read it. A base `matrix` has the class
        `["mieco", "matrix", "array"]` and prints as a plain matrix; every result carries the `.mieco`
        record of the table it was made from (see mieco_norm), and no tree.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.count_rollup(study, feature_groups="Phylum")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/count_rollup.html
    """


@native
def decontam(
    counts: Counts,
    conc: Union[Samples, None] = None,
    neg: Union[Samples, None] = DEFAULT,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    method: Literal["auto", "frequency", "prevalence", "combined", "minimum", "either", "both"] = "auto",
    batch: Union[Samples, None] = DEFAULT,
    batch_combine: Literal["minimum", "product", "fisher"] = "minimum",
    threshold: Union[float, Sequence[float]] = 0.1,
    norm: str = "percent",
    cpus: int = DEFAULT,
) -> Result:
    """Contaminant Identification (decontam).

    Find the features (ASVs, OTUs, taxa, ...) that come from contaminating DNA, by decontam's two
    signatures of contamination (Davis et al. 2018):

    - **Frequency:** a contaminant adds a roughly constant amount of DNA to every sample, so its
      relative abundance falls as the sample's total DNA concentration rises: it goes as 1/C. A true
      sequence's relative abundance doesn't depend on C. Needs `conc`.
    - **Prevalence:** a contaminant is present in more of the negative controls than of the true
      samples. Needs `neg`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features).
    conc : name of a column of the metadata, or one value per sample, default None
        Each sample's DNA concentration before sequencing (for instance a fluorometer reading of the
        amplified DNA, or a qPCR count), in any unit: a positive number, for every sample, controls
        included. `None`: No frequency test.
    neg : name of a column of the metadata, or one value per sample, default None
        Which samples are negative controls: a logical vector, `True` for a control and `False` for a
        true sample, matched as `conc`, or the name of a column of `data`. `None`: No negative controls:
        no prevalence test. With `mieco.options.key_defaults` on, a Dataset's `samp_category`, if that
        has a negative control when left out.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `conc`, `neg` or `batch`
        as columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    margin : {1, 2}, default 1
        The margin containing samples.
    method : {"auto", "frequency", "prevalence", "combined", "minimum", "either", "both"}, default "auto"
        Which test calls the contaminants: `"auto"` (the default): `"frequency"` when only `conc` is
        given, `"prevalence"` when only `neg` is, and `"combined"` when both are, said in a message (see
        mieco_conditions).
    batch : name of a column of the metadata, or one value per sample, default None
        Optional batches (sequencing runs, extraction plates, ...): one value per sample, matched as
        `conc`, or the name of a column of `data`. `None`: one batch. With `mieco.options.key_defaults`
        on, a Dataset's `keys["batch"]` when left out.
    batch_combine : {"minimum", "product", "fisher"}, default "minimum"
        How a feature's scores in the batches are combined into one: `"minimum"` (the default; the
        lowest score of the batches that have one), `"product"` (their product; 1 when no batch has a
        score, as decontam), or `"fisher"` (Fisher's method, with a missing score counted as 0.5).
    threshold : float, or several, default 0.1
        A feature is called a contaminant when its score is strictly less than `threshold`, a number
        from 0 to 1. At least 0 and at most 1.
    norm : {"none", "percent"}, default "percent"
        `"percent"` (the default): each sample's values are divided by its total, as decontam's
        `normalize=True`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `decontam`, `features`.

        A data frame with one row per feature, a mieco result of kind `decontam` (`decontam()`) or
        `decontam_not` (`decontam_not()`), of class `["mieco", "data.frame"]`, with columns:

        - `feature`: The feature's name (its index if it has none).
        - `freq`: Its mean relative abundance over all the samples, controls included (after `norm`).
        - `prev`: The number of samples it is present in.
        - `prev_neg`, `prev_pos`: The number of negative controls and of true samples it is present in
          (`NA` without `neg`).
        - `p_freq`: The frequency score (`decontam()` only; `NA` when the frequency test wasn't run, or
          the feature is in fewer than two true samples of every batch).
        - `p_prev`: The prevalence score (`NA` when the prevalence test wasn't run, or the feature is in
          fewer than two samples of every batch). For `decontam_not()`, one minus the prevalence score.
        - `p`: The score compared with `threshold`, by `method` (for `decontam_not()`, `p_prev`).
        - `contaminant`, or `not_contaminant`: The call: `p < threshold`, with `NA` scores never called.

        Attributes: `method` (`"decontam"` or `"decontam_not"`), `test` (the `method` used, after
        `"auto"`), `threshold`, `batch_combine` (`decontam()` only), and `n_neg` and `n_pos`, the number
        of negative controls and of true samples tested (without `neg`, 0 and every sample). With
        `batch`, `p_freq_batch` and `p_prev_batch` are batch × feature matrices of the scores in each
        batch (for the tests run).

    References
    ----------
    Davis, N. M., Proctor, D. M., Holmes, S. P., Relman, D. A., & Callahan, B. J. (2018). Simple
    statistical identification and removal of contaminant sequences in marker-gene and metagenomics
    data. *Microbiome*, 6, 226. https://doi.org/10.1186/s40168-018-0605-2

    Fierer, N., et al. (2025). Guidelines for preventing and reporting contamination in low-biomass
    microbiome studies. *Nature Microbiology*, 10, 1570–1580. https://doi.org/10.1038/s41564-025-02035-2

    Salter, S. J., et al. (2014). Reagent and laboratory contamination can critically impact
    sequence-based microbiome analyses. *BMC Biology*, 12, 87. https://doi.org/10.1186/s12915-014-0087-z

    Eisenhofer, R., et al. (2019). Contamination in low microbial biomass microbiome studies: issues and
    recommendations. *Trends in Microbiology*, 27, 105–117. https://doi.org/10.1016/j.tim.2018.11.003

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.decontam(study, conc="dna")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/decontam.html
    """


@native
def decontam_not(
    counts: Counts,
    neg: Samples = DEFAULT,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    threshold: float = 0.5,
    norm: str = "percent",
    cpus: int = DEFAULT,
) -> Result:
    """Contaminant Identification (decontam).

    Find the features (ASVs, OTUs, taxa, ...) that come from contaminating DNA, by decontam's two
    signatures of contamination (Davis et al. 2018):

    - **Frequency:** a contaminant adds a roughly constant amount of DNA to every sample, so its
      relative abundance falls as the sample's total DNA concentration rises: it goes as 1/C. A true
      sequence's relative abundance doesn't depend on C. Needs `conc`.
    - **Prevalence:** a contaminant is present in more of the negative controls than of the true
      samples. Needs `neg`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features).
    neg : name of a column of the metadata, or one value per sample
        Which samples are negative controls: a logical vector, `True` for a control and `False` for a
        true sample, matched as `conc`, or the name of a column of `data`. Required, but with
        `mieco.options.key_defaults` on, a Dataset's `samp_category`, if that has a negative control
        when left out.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `conc`, `neg` or `batch`
        as columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    margin : {1, 2}, default 1
        The margin containing samples.
    threshold : float, default 0.5
        A feature is called a non-contaminant when its score is less than `threshold` (default `0.5`).
        At least 0 and at most 1.
    norm : {"none", "percent"}, default "percent"
        `"percent"` (the default): each sample's values are divided by its total, as decontam's
        `normalize=True`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `decontam_not`, `features`.

        A data frame with one row per feature, a mieco result of kind `decontam` (`decontam()`) or
        `decontam_not` (`decontam_not()`), of class `["mieco", "data.frame"]`, with columns:

        - `feature`: The feature's name (its index if it has none).
        - `freq`: Its mean relative abundance over all the samples, controls included (after `norm`).
        - `prev`: The number of samples it is present in.
        - `prev_neg`, `prev_pos`: The number of negative controls and of true samples it is present in
          (`NA` without `neg`).
        - `p_freq`: The frequency score (`decontam()` only; `NA` when the frequency test wasn't run, or
          the feature is in fewer than two true samples of every batch).
        - `p_prev`: The prevalence score (`NA` when the prevalence test wasn't run, or the feature is in
          fewer than two samples of every batch). For `decontam_not()`, one minus the prevalence score.
        - `p`: The score compared with `threshold`, by `method` (for `decontam_not()`, `p_prev`).
        - `contaminant`, or `not_contaminant`: The call: `p < threshold`, with `NA` scores never called.

        Attributes: `method` (`"decontam"` or `"decontam_not"`), `test` (the `method` used, after
        `"auto"`), `threshold`, `batch_combine` (`decontam()` only), and `n_neg` and `n_pos`, the number
        of negative controls and of true samples tested (without `neg`, 0 and every sample). With
        `batch`, `p_freq_batch` and `p_prev_batch` are batch × feature matrices of the scores in each
        batch (for the tests run).

    References
    ----------
    Davis, N. M., Proctor, D. M., Holmes, S. P., Relman, D. A., & Callahan, B. J. (2018). Simple
    statistical identification and removal of contaminant sequences in marker-gene and metagenomics
    data. *Microbiome*, 6, 226. https://doi.org/10.1186/s40168-018-0605-2

    Fierer, N., et al. (2025). Guidelines for preventing and reporting contamination in low-biomass
    microbiome studies. *Nature Microbiology*, 10, 1570–1580. https://doi.org/10.1038/s41564-025-02035-2

    Salter, S. J., et al. (2014). Reagent and laboratory contamination can critically impact
    sequence-based microbiome analyses. *BMC Biology*, 12, 87. https://doi.org/10.1186/s12915-014-0087-z

    Eisenhofer, R., et al. (2019). Contamination in low microbial biomass microbiome studies: issues and
    recommendations. *Trends in Microbiology*, 27, 105–117. https://doi.org/10.1016/j.tim.2018.11.003

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.decontam_not(study, neg="blank")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/decontam.html
    """


@native
def filter_features(
    counts: Counts,
    detection: float = 0,
    prevalence: float = 1,
    total: float = 0,
    other: bool = False,
    value: Literal["table", "logical", "names"] = "table",
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Filter Features by Abundance and Prevalence.

    Keeps the features (taxa, OTUs, ASVs, genes) of a table that reach an abundance, `detection`, in
    enough samples, `prevalence`, and optionally a `total` over all the samples. Each is a fraction when
    it is above 0 and below 1, and a count when it is 1 or more: `detection=0.1` keeps the features that
    are at least 10% of the community in some sample, `prevalence=0.1` those that are non-zero in at
    least 10% of the samples, `detection = 0.1, prevalence = 4` those that are at least 10% of the
    community in at least 4 samples, and `total=10` those with at least 10 reads in all.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or other non-negative values (samples x features by default; see `margin`): a
        numeric matrix, a data frame of numbers.
    detection : float, default 0
        How abundant a feature must be in a sample to be detected there, at least (`>=`): * a fraction,
        above 0 and below 1: a share of the sample's total over every feature of `counts` (its relative
        abundance), so `0.001` is at least 0.1%; * 1 or more: in the table's own units, such as reads,
        so `5` is at least 5 reads (need not be a whole number). At least 0.
    prevalence : float, default 1
        In how many samples a feature must be detected, at least (`>=`): * a fraction, above 0 and below
        1: a share of the samples, at least `prevalence * n` of the `n` samples; * a whole number, 1 or
        more: a number of samples. At least 0.
    total : float, default 0
        How abundant a feature must be over all the samples together, at least (`>=`): * a fraction,
        above 0 and below 1: a share of the table's total, the feature's sum over the sum of every value
        of `counts` (of all the reads), so `0.00005` is at least 0.005% of the reads; * 1 or more: the
        feature's sum over the samples, in the table's own units, so `2` drops the singletons (need not
        be a whole number). At least 0.
    other : bool, default False
        `True` to add a feature named `"Other"`, last, holding each sample's sum of the features
        dropped, so that every sample keeps its total.
    value : {"table", "logical", "names"}, default "table"
        What to return: `"table"` (the default), the filtered table; `"logical"`, one `True` or `False`
        per feature (`True` for those kept), named by feature; `"names"`, the names of the features
        kept.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        With `value="table"`, the table with the features kept, in their order, and every sample:

        - the same class as `counts` (`matrix`, `dgCMatrix`, `dgTMatrix`, `dgeMatrix`,
          `simple_triplet_matrix` or `data.frame`), in the same orientation, sparse tables built from
          their stored values and kept sparse, with the names of `counts`. An object (`rbiom`,
          `phyloseq`, `SummarizedExperiment`, `moxi`) gives its filtered count table with the samples in
          rows, as every mieco function takes a table by default; to filter the object itself, give the
          names (`value="names"`) to its own function, such as phyloseq's `prune_taxa()`.
        - the values of `counts`, unchanged (also with a fractional `detection`), and with `other=True`
          the feature `"Other"`.
        - attributes `n_kept` and `n_dropped`, the numbers of features kept and dropped, and `rule`, the
          filter in words, such as `">= 10% of the sample in >= 4 samples"` or `"> 0 in >= 3 samples,
          total >= 0.005% of the table"`; `print()` and `as.matrix()` leave them out.
        - the `tree` attribute of `counts` (`counts.attrs["tree"]`), when it has one, unchanged: tips
          that are not features count as absent and don't move the root (see `tree` in `faith()`), so
          phylogenetic metrics of the result use the whole tree; prune it with `prune_tree()` for
          phyloseq's values. With `other=True` (`"Other"` is not a tip), no tree.
        - the `.mieco` record of `counts` (see mieco_norm): filtering changes no value, so it records no
          transformation. A base `matrix` has the class `["mieco", "matrix", "array"]` and prints as a
          plain matrix.

        When no feature passes, a table with no features (or only `"Other"`), with a warning.

        With `value="logical"`, a logical vector with one value per feature, named by feature when they
        have names; with `value="names"`, a character vector.

    References
    ----------
    McMurdie, P. J., & Holmes, S. (2013). phyloseq: an R package for reproducible interactive analysis
    and graphics of microbiome census data. *PLoS ONE*, 8(4), e61217.
    https://doi.org/10.1371/journal.pone.0061217

    Lahti, L., & Shetty, S. (2017–). *microbiome R package*. https://github.com/microbiome/microbiome

    Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible, interactive, scalable and
    extensible microbiome data science using QIIME 2. *Nature Biotechnology*, 37, 852–857.
    https://doi.org/10.1038/s41587-019-0209-9

    Bokulich, N. A., Subramanian, S., Faith, J. J., Gevers, D., Gordon, J. I., Knight, R., Mills, D. A.,
    & Caporaso, J. G. (2013). Quality-filtering vastly improves diversity estimates from Illumina
    amplicon sequencing. *Nature Methods*, 10(1), 57–59. https://doi.org/10.1038/nmeth.2276

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.filter_features(study, detection=5, prevalence=0.1)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/filter_features.html
    """


@native
def ilr(
    counts: Counts,
    basis: Union[Matrix, Tree, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    cpus: int = DEFAULT,
) -> Result:
    """Isometric Log-Ratio Transform.

    Coordinates of each sample in an orthonormal basis of the Aitchison simplex: Egozcue et al.'s
    isometric log ratio (ilr). Euclidean distances between them are Aitchison distances, for any basis.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    basis : Result or array or Result, Newick text or a path, or Dataset, default None
        The ilr basis, one of: `None` (the default): the Helmert basis that scikit-bio's `ilr()` uses
        (built by Gram-Schmidt orthogonalization).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. Above 0.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of the D - 1 coordinates, in the orientation of `counts` (an object's:
        samples in rows): samples × coordinates for `margin=1`, coordinates × samples for `margin=2`
        (and for a single sample given as a vector). Sample names are kept. Coordinates are named by
        `rownames(basis)`, or `ilr1`, `ilr2`, .... Attributes:

        - `method`: `"ilr"`.
        - `basis`: the (D - 1) × D basis used (an SBP converted to its basis), with its columns in the
          order of the features of `counts`, so that `coords %*% basis` gives back `normalize(counts,
          "clr")` (for `margin=1`). For the default basis of more than 1000 features, whose matrix would
          take more than 8 MB, it is the string `"helmert"` instead.
        - `pseudocount`: the pseudocount used (`0` for none).

        Its class is `["mieco", "matrix", "array"]` (it prints as a plain matrix), and
        `x.attrs[".mieco"]$norm` records `"ilr"` after what `counts` recorded: see mieco_norm.

    References
    ----------
    Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G., & Barceló-Vidal, C. (2003). Isometric
    logratio transformations for compositional data analysis. *Mathematical Geology*, 35, 279-300.
    https://doi.org/10.1023/A:1023818214614

    Egozcue, J. J., & Pawlowsky-Glahn, V. (2005). Groups of parts and their balances in compositional
    data analysis. *Mathematical Geology*, 37, 795–828. https://doi.org/10.1007/s11004-005-7381-9

    Yerke, A., Fry Brumit, D., & Fodor, A. A. (2024). Proportion-based normalizations outperform
    compositional data transformations in machine learning applications. *Microbiome*, 12, 45.
    https://doi.org/10.1186/s40168-023-01747-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ilr(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ilr.html
    """


@native
def list_batch_corrections(
    val: Literal["data.frame", "list", "func", "id", "name"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
) -> Result:
    """Find and Browse Batch Correction Methods.

    Programmatic access to the list of batch correction methods that `batch_correct()` runs, and their
    associated functions.

    Parameters
    ----------
    val : {"data.frame", "list", "func", "id", "name"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_batch_correction()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"ComBat-seq"`
        - `id` : Method ID, e.g. `"combat_seq"`
        - `means` : What `plot_means()` shows (see batch_plots).
        - `func` : The function for this method, e.g. `mieco::combat_seq`
        - `params` : Formal args for `func`.
        - `design`, `seed`, `tree`, `added` : As in `list_methods()`

        **`list_batch_corrections()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_batch_correction()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_batch_corrections()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/batch_corrections.html
    """


@native
def list_zero_replacements(
    val: Literal["data.frame", "list", "func", "id", "name"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
) -> Result:
    """Find and Browse Zero Replacement Methods.

    Programmatic access to the list of zero replacement methods that `replace_zeros()` runs, and their
    associated functions.

    Parameters
    ----------
    val : {"data.frame", "list", "func", "id", "name"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_zero_replacement()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Multiplicative Replacement"`
        - `id` : Method ID, e.g. `"mult"`
        - `func` : The function for this method, e.g. `mieco::replace_zeros_mult`
        - `params` : Formal args for `func`, e.g. `["counts", "margin", "delta"]`
        - `design`, `seed`, `tree`, `added` : As in `list_methods()`

        **`list_zero_replacements()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_zero_replacement()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_zero_replacements()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/zero_replacements.html
    """


@native
def match_batch_correction(
    method: str,
) -> Result:
    """Find and Browse Batch Correction Methods.

    Programmatic access to the list of batch correction methods that `batch_correct()` runs, and their
    associated functions.

    Parameters
    ----------
    method : str
        The name of a batch correction method to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_batch_correction()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"ComBat-seq"`
        - `id` : Method ID, e.g. `"combat_seq"`
        - `means` : What `plot_means()` shows (see batch_plots).
        - `func` : The function for this method, e.g. `mieco::combat_seq`
        - `params` : Formal args for `func`.
        - `design`, `seed`, `tree`, `added` : As in `list_methods()`

        **`list_batch_corrections()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_batch_correction()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_batch_correction("ComBat-seq")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/batch_corrections.html
    """


@native
def match_zero_replacement(
    method: str,
) -> Result:
    """Find and Browse Zero Replacement Methods.

    Programmatic access to the list of zero replacement methods that `replace_zeros()` runs, and their
    associated functions.

    Parameters
    ----------
    method : str
        The name of a zero replacement method to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_zero_replacement()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Multiplicative Replacement"`
        - `id` : Method ID, e.g. `"mult"`
        - `func` : The function for this method, e.g. `mieco::replace_zeros_mult`
        - `params` : Formal args for `func`, e.g. `["counts", "margin", "delta"]`
        - `design`, `seed`, `tree`, `added` : As in `list_methods()`

        **`list_zero_replacements()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_zero_replacement()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_zero_replacement("Bayes-Laplace")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/zero_replacements.html
    """


@native
def mmuphin(
    counts: Counts,
    batch: Samples = DEFAULT,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    zero_inflation: bool = True,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    tol: float = 0.0001,
    max_iters: int = 1000,
    cpus: int = DEFAULT,
) -> Result:
    """MMUPHin Batch Correction.

    Removes batch effects (study, sequencing run, extraction kit) from a count or relative abundance
    table, while keeping the effects of named covariates: MMUPHin's zero-inflated empirical Bayes
    adjustment (Ma et al. 2022), a port of `MMUPHin::adjust_batch()`. Zeros are left out of the fits and
    stay zero.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative abundances (samples × features): counts, proportions or other
        non-negative values.
    batch : name of a column of the metadata, or one value per sample
        The batch of each sample: one value per sample (matched to the samples by name when both are
        named), or the name of a column of `data`. Required, but with `mieco.options.key_defaults` on, a
        Dataset's `keys["batch"]` when left out.
    formula : str, default None
        A one-sided formula over the columns of `data` naming the covariates whose effects are kept,
        such as `~ disease + age`. `None`: Default `None`: none.
    data : DataFrame, dict of columns or Dataset, default None
        A data.frame of sample metadata, with the columns that `batch` and `formula` name. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    zero_inflation : bool, default True
        Leave zeros out of every fit (`True`, the default), so that a feature is adjusted only in the
        batches where it is present, and its zeros stay zero.
    pseudocount : float or "auto", default "auto"
        Added to every value before the log transform. `"auto"` (the default) uses half the smallest
        value above zero (0.5 for counts), as MMUPHin does (zeros or none), and says so, to 3 digits
        (see mieco_conditions); `None` is the same. At least 0.
    tol : float, default 0.0001
        The convergence tolerance of the shrinkage iteration (MMUPHin's `conv`). Above 0.
    max_iters : int, default 1000
        The most iterations of the shrinkage (MMUPHin's `maxit`); more is an error. At least 1 and at
        most 1e+09.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `batch`.

        The corrected table: a dense numeric `matrix`, a mieco result of kind `batch` (class `["mieco",
        "matrix", "array"]`; see mieco), in the orientation of `counts` (an object's: samples in rows),
        with its names. Each sample keeps its total, zeros stay zero, and a table of whole numbers (that
        is not all ≤1) gives whole numbers (rounded) back. Attributes:

        - `method`: `"mmuphin"`.
        - `batch_effects`: A data frame with a row per feature and batch: `feature`, `batch`,
          `gamma_hat` and `delta_hat` (the feature's location and scale effects in the batch, on the
          standardised log scale), `gamma_star` and `delta_star` (after shrinkage). `NA` where the
          feature was not adjusted in the batch.
        - `adjusted`: A logical per feature: adjusted in any batch. Features that aren't are only
          re-closed, so they move slightly.
        - `pseudocount`: The pseudocount chosen, when `pseudocount="auto"`.
        - `n_iters`: The shrinkage iterations run in each batch.
        - `batch_means`, `batch_means_adjusted`: Feature × batch matrices of mean relative abundances,
          before and after.
        - `overall_means`: Each feature's mean relative abundance over all samples, before.

        The class keeps print() short, and gives it its plots (batch_plots); the result is otherwise an
        ordinary matrix, accepted by every function that takes `counts`, and `x[i, j]` drops the class
        and attributes. Its `.mieco` attribute records `"batch"` after what `counts` recorded (see
        mieco_norm). A sparse input gives a dense result; `Matrix::Matrix(x, sparse = True)` makes it
        sparse again.

    References
    ----------
    Ma, S., Shungin, D., Mallick, H., Schirmer, M., Nguyen, L. H., Kolde, R., Franzosa, E., Vlamakis,
    H., Xavier, R., & Huttenhower, C. (2022). Population structure discovery in meta-analyzed microbial
    communities and inflammatory bowel disease using MMUPHin. *Genome Biology*, 23, 208.
    https://doi.org/10.1186/s13059-022-02753-4

    Johnson, W. E., Li, C., & Rabinovic, A. (2007). Adjusting batch effects in microarray expression
    data using empirical Bayes methods. *Biostatistics*, 8, 118–127.
    https://doi.org/10.1093/biostatistics/kxj037

    Wang, Y., & Lê Cao, K.-A. (2020). Managing batch effects in microbiome data. *Briefings in
    Bioinformatics*, 21, 1954–1970. https://doi.org/10.1093/bib/bbz105

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mmuphin(study, batch="run", formula="~ diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mmuphin.html
    """


@native
def normalize(
    counts: Counts,
    norm: str,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    cpus: int = DEFAULT,
) -> Result:
    """Normalize a Count Table.

    Applies one of the transformations that `beta_div()`, `pca()`, and `envfit()` offer through their
    `norm` argument, and returns the result. The values are exactly those that these functions compute
    internally.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}
        The transformation: `"percent"`: Relative abundance: each sample's counts divided by their sum
        (so they sum to 1).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        The normalized table, with the same orientation (samples in rows or columns, as given by
        `margin`) and dimnames as `counts`, and in the same form where zeros stay zero:

        - A base `matrix` gives a numeric `matrix`.
        - A Matrix `dgCMatrix`, `dgTMatrix`, or `dgeMatrix` gives the same class, and a slam
          `simple_triplet_matrix` gives a `simple_triplet_matrix`. Zeros are not stored.
        - A `phyloseq`, `rbiom`, `SummarizedExperiment` or `moxi` object gives its normalized count
          matrix (not the object), with the samples in rows, however the object stores them.

        `norm="clr"` (and `"log"`) always gives a dense base `matrix`, since every zero becomes a
        (usually negative) value, which can take far more memory than a sparse input. `beta_div()`,
        `pca()`, and `envfit()` accept `norm="clr"` themselves and never make that dense copy, so prefer
        them where you can. `normalize()` warns when the result would have more than 10^8 values (800
        MB).

        The result records `norm` in `x.attrs[".mieco"]$norm` (nothing for `"none"`), after what
        `counts` recorded, and mieco refuses to transform it again in a way that would distort it: see
        mieco_norm. A base `matrix` result has the class `["mieco", "matrix", "array"]`, and prints as a
        plain matrix.

    References
    ----------
    Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013). Differential abundance analysis for
    microbial marker-gene surveys. *Nature Methods*, 10, 1200-1202. https://doi.org/10.1038/nmeth.2658

    Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential expression
    analysis of RNA-seq data. *Genome Biology*, 11, R25. https://doi.org/10.1186/gb-2010-11-3-r25

    Anders, S., & Huber, W. (2010). Differential expression analysis for sequence count data. *Genome
    Biology*, 11, R106. https://doi.org/10.1186/gb-2010-11-10-r106

    Chen, L., Reeve, J., Zhang, L., Huang, S., Wang, X., & Chen, J. (2018). GMPR: a robust normalization
    method for zero-inflated count data with application to microbiome sequencing data. *PeerJ*, 6,
    e4600. https://doi.org/10.7717/peerj.4600

    Yerke, A., Fry Brumit, D., & Fodor, A. A. (2024). Proportion-based normalizations outperform
    compositional data transformations in machine learning applications. *Microbiome*, 12, 45.
    https://doi.org/10.1186/s40168-023-01747-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.normalize(study, norm="clr")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/normalize.html
    """


@native
def percentile_norm(
    counts: Counts,
    batch: Union[Samples, None] = DEFAULT,
    *,
    groups: Samples,
    control: Columns,
    data: Union[Metadata, None] = None,
    min_prevalence: float = 0.3,
    min_controls: int = 10,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Percentile Normalization of Cases Against Controls.

    Removes batch effects from case-control studies without a model (Gibbons et al. 2018): within each
    batch (study, sequencing run), every feature's relative abundance in every sample is replaced by its
    **percentile among the batch's control samples**. The controls become uniform on 0 to 100 in every
    batch, and the cases show how far they sit from their own batch's controls, so that studies can be
    pooled and the cases compared with the controls by a non-parametric test.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative abundances (samples × features): counts, proportions or other
        non-negative values.
    batch : name of a column of the metadata, or one value per sample, default None
        The batch of each sample: one value per sample (matched to the samples by name when both are
        named), or the name of a column of `data`. `None`: Default `None`: all the samples are one
        batch. With `mieco.options.key_defaults` on, a Dataset's `keys["batch"]` when left out.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group, of which one is the controls (`control`) and every other the cases: one
        value per sample, or the name of a column of `data`, as `batch`.
    control : str or list of str
        The value of `groups` that marks the control samples, such as `"healthy"`.
    data : DataFrame, dict of columns or Dataset, default None
        A data.frame of sample metadata, with the columns that `batch` and `groups` name. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    min_prevalence : float, default 0.3
        A feature is normalized in a batch when it is non-zero in at least this share of the batch's
        controls, or of its cases (q2-perc-norm's `otu_thresh`); in other batches its values are `NA`,
        and a feature kept in no batch is left out. At least 0 and at most 1.
    min_controls : int, default 10
        The fewest controls a batch may have (q2-perc-norm's `n_control_thresh`); a batch with fewer is
        an error. At least 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        Random seed (an integer) for the noise that replaces the zeros.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `batch`.

        The normalized table: a dense numeric `matrix` of percentiles (0 to 100), a mieco result of kind
        `batch`, in the orientation of `counts` (an object's: samples in rows), with every sample and
        the features kept in at least one batch, in their input order, and their names. A feature's
        values are `NA` in the batches that didn't keep it. Attributes:

        - `method`: `"percentile_norm"`.
        - `adjusted`: A logical per feature of the result: `True`.
        - `control`: As given.
        - `groups`, `batch`: Each sample's group and batch, named by sample.
        - `kept`: A logical matrix, every feature of `counts` × batch: whether the batch kept the
          feature.
        - `batch_means`: Feature × batch: the batch's mean percentile of the feature against the
          controls of every batch pooled (percentile normalization without batches), for `plot_means()`.
        - `batch_means_adjusted`: The batch's mean percentile against its own controls.
        - `overall_means`: Each feature's mean percentile against the pooled controls, over the batches
          that kept it.

        See `mmuphin()` for how the class behaves. `plot()` draws `plot_means()`: percentile
        normalization estimates no batch effects.

    References
    ----------
    Gibbons, S. M., Duvallet, C., & Alm, E. J. (2018). Correcting for batch effects in case-control
    microbiome studies. *PLoS Computational Biology*, 14(4), e1006102.
    https://doi.org/10.1371/journal.pcbi.1006102

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.percentile_norm(study, batch="run", groups="diet", control="control", min_controls=5)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/percentile_norm.html
    """


@native
def philr(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    part_weights: Union[Literal["uniform", "gm.counts", "enorm", "anorm", "enorm.x.gm.counts", "anorm.x.gm.counts"], Values] = "uniform",
    ilr_weights: Union[Literal["uniform", "blw", "blw.sqrt", "mean.descendants"], Values] = "uniform",
    cpus: int = DEFAULT,
) -> Result:
    """Phylogenetic Isometric Log-Ratio Transform (PhILR).

    Silverman et al.'s PhILR coordinates: an isometric log-ratio transform whose balances follow a
    phylogeny. Each internal node of the tree gives one coordinate, the log ratio of its two child
    clades' (weighted) geometric means, so every coordinate has an evolutionary meaning: "this clade
    against its sister clade".

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts or proportions (samples × features, see `margin`), or an object of
        one of the types in Input Types.
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object whose tips include every feature of `counts`, or `None` to use the tree inside
        `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or
        `counts.attrs["tree"]`).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. Above 0.
    part_weights : {"uniform", "gm.counts", "enorm", "anorm", "enorm.x.gm.counts", "anorm.x.gm.counts"} or array, default "uniform"
        The weights p_j of the features (philr's `part.weights`), which set the reference measure of the
        simplex.
    ilr_weights : {"uniform", "blw", "blw.sqrt", "mean.descendants"} or array, default "uniform"
        The weights f_i of the coordinates (philr's `ilr.weights`), which scale each balance.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of the D - 1 coordinates, one per internal node of the tree, in the
        orientation of `counts` (an object's: samples in rows): samples × coordinates for `margin=1`,
        coordinates × samples for `margin=2`. Sample names are kept. Coordinates are named by the tree's
        node labels when every node has a distinct one (nodes added to resolve a polytomy at node `"X"`
        get `"X.1"`, `"X.2"`, ...), and otherwise `n1`, `n2`, ..., in column order. Attributes:

        - `method`: `"philr"`.
        - `part_weights`: the part weights used, named by feature, in the order of the features of
          `counts`.
        - `ilr_weights`: the ILR weights used, named by coordinate.
        - `tree`: the tree used, as a `phylo` object (see **The tree**). Its internal nodes are numbered
          and labelled in column order (node D + k is coordinate k), and for each node, its first child
          in `tree$edge` is the numerator ("+") clade.
        - `pseudocount`: the pseudocount used (`0` for none).

        These are what philr's `return.all = True` gives as `p`, `ilr.weights` and (through the tree)
        `sbp`. Its contrast matrix `V` is not kept: it has D (D - 1) entries.

        Its class is `["mieco", "matrix", "array"]` (it prints as a plain matrix), and
        `x.attrs[".mieco"]$norm` records `"philr"` after what `counts` recorded: see mieco_norm.

    References
    ----------
    Silverman, J. D., Washburne, A. D., Mukherjee, S., & David, L. A. (2017). A phylogenetic transform
    enhances analysis of compositional microbiota data. *eLife*, 6, e21887.
    https://doi.org/10.7554/eLife.21887

    Egozcue, J. J., & Pawlowsky-Glahn, V. (2016). Changing the reference measure in the simplex and its
    weighting effects. *Austrian Journal of Statistics*, 45(4), 25–44.
    https://doi.org/10.17713/ajs.v45i4.126

    Yerke, A., Fry Brumit, D., & Fodor, A. A. (2024). Proportion-based normalizations outperform
    compositional data transformations in machine learning applications. *Microbiome*, 12, 45.
    https://doi.org/10.1186/s40168-023-01747-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.philr(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/philr.html
    """


@native
def plot_frequency(
    counts: Counts,
    features: Features,
    conc: Samples,
    neg: Union[Samples, None] = DEFAULT,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    models: bool = True,
    log: bool = True,
    legend: Union[Literal["right", "bottom"], bool, None] = "right",
    *,
    width: float = 7,
    height: float = 7,
    **kwargs: Any,
) -> Figure:
    """Plot Feature Frequency against DNA Concentration (decontam).

    decontam's frequency test in pictures (decontam's own function of the same name, drawn with base
    graphics): each sample's relative abundance of a feature against its DNA concentration, on log
    scales, with the two models that `decontam()`'s frequency score compares. A contaminant falls along
    the line of slope -1 (frequency ∝1/C); a true sequence along the horizontal line (frequency
    independent of C).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features).
    features : names or positions of features
        The features to plot: their names, their 1-based indices, or a logical vector with one value per
        feature.
    conc : name of a column of the metadata, or one value per sample
        Each sample's DNA concentration, as for `decontam()`: required.
    neg : name of a column of the metadata, or one value per sample, default None
        Optional: which samples are negative controls, as for `decontam()`. `None`: No negative
        controls: no prevalence test. With `mieco.options.key_defaults` on, a Dataset's `samp_category`,
        if that has a negative control when left out.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `conc`, `neg` or `batch`
        as columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent"}, default "percent"
        `"percent"` (the default): each sample's values are divided by its total, as decontam's
        `normalize=True`.
    models : bool, default True
        Whether to draw the two fitted lines.
    log : bool, default True
        Whether both axes are on a log scale.
    legend : {"right", "bottom"} or bool, default "right"
        Where the legend goes, outside the plot: `"right"` (the default) or `"bottom"`, or `None` (or
        `False`) for none. `None`: No legend.
    width, height : float, default 7
        The size of the page, in inches.
    **kwargs
        Passed on to `graphics::plot()`, such as `main`, `pch` or `cex`.

    Returns
    -------
    Figure
        The figure, a `mieco.Figure`. Its `table` is what R's function returns, a `Result`. A data frame
        of what was drawn, invisibly: `feature`, `sample` (the sample's name, or index), `conc`, `neg`
        and `abundance` (after `norm`), one row per feature and sample.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> figure = mieco.plot_frequency(study, features=["Bacteroides", "Blautia"], conc="dna")
    >>> text = figure.svg()
    >>> table = figure.table.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/plot_frequency.html
    """


@native
def prune_tree(
    tree: Tree,
    tips: Union[str, Table, Sequence[str]],
    root: Literal["mrca", "keep"] = "mrca",
    margin: Literal[1, 2] = 1,
) -> Result:
    """Prune a phylogenetic tree to some of its tips.

    Keeps the tips named in `tips`, or the features of a count table, and removes the others with the
    branches that lead only to them. A node left with one child is merged into it, adding its branch to
    the child's. With the default `root="mrca"`, this is the tree that `ape::keep.tip()`, phyloseq and
    `picante::prune.sample()` make, so that `faith()` and the UniFrac functions on it give phyloseq's
    results, and picante's on a pruned tree.

    Parameters
    ----------
    tree : Result, Newick text or a path, or Dataset
        A `phylo` object, as from `read_tree()`: rooted or unrooted, with or without branch lengths.
    tips : str or DataFrame or array, or several
        The tips to keep: their labels, as a character vector or a factor (repeats are ignored), or a
        count table, whose feature names are used: any table that mieco's functions take, such as a
        matrix, a data frame, a sparse matrix, or a phyloseq, rbiom, (Tree)SummarizedExperiment or moxi
        object.
    root : {"mrca", "keep"}, default "mrca"
        Where the pruned tree is rooted.
    margin : {1, 2}, default 1
        When `tips` is a plain count table: `1` if its samples are rows (its features are columns), `2`
        if they are columns.

    Returns
    -------
    Result
        What the function gives, as R has it.

        A `phylo` object of the kept tips, in `"cladewise"` order, with branch lengths (`edge.length`)
        and node labels (`node.label`) when `tree` has them.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.prune_tree(study, tips=["Bacteroides", "Prevotella", "Blautia", "Roseburia"])
    >>> text = r.to_newick()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/prune_tree.html
    """


@native
def qmp_rarefy(
    counts: Counts,
    load: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Quantitative Microbiome Profiling: Absolute Abundances from a Measured Load.

    Turn relative abundances into estimates of absolute abundance, using each sample's measured total
    microbial **load** (flow cytometry cell counts, total 16S qPCR, a spike-in, DNA yield, ...).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features).
    load : name of a column of the metadata, or one value per sample
        The total microbial load of each sample, in any absolute unit (cells per gram, 16S copies per
        µl, ...): finite and greater than 0.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `load` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the random rarefaction.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        A table of absolute abundances (doubles), in the form of `counts`, as `normalize()` returns it:
        the same orientation (an object's: samples in rows) and dimnames, a base `matrix` for a base
        `matrix`, the same Matrix class (`dgCMatrix`, `dgTMatrix`, `dgeMatrix`) or a slam
        `simple_triplet_matrix` for those, with zeros not stored; and a `phyloseq`, `rbiom`,
        `SummarizedExperiment` or `moxi` object gives its count matrix. Each sample's values sum to its
        `load`.

        `qmp_rarefy()`'s result also has attributes `sampling_depth` (each sample's s_i) and `target`
        (its t_i, the number of reads it was rarefied to), named by sample. They are attached to every
        class, sparse ones too, but subsetting or converting a Matrix or slam object drops them, so read
        them first.

        The result records `"qmp"` in `x.attrs[".mieco"]$norm` (`qmp_rarefy()`: `"rarefy"`, then
        `"qmp"`), after what `counts` recorded: see mieco_norm. A base `matrix` result has the class
        `["mieco", "matrix", "array"]`, and prints as a plain matrix.

    References
    ----------
    Vandeputte, D., Kathagen, G., D'hoe, K., et al. (2017). Quantitative microbiome profiling links gut
    community variation to microbial load. *Nature*, 551, 507–511. https://doi.org/10.1038/nature24460

    Jian, C., Luukkonen, P., Yki-Järvinen, H., Salonen, A., & Korpela, K. (2020). Quantitative PCR
    provides a simple and accessible method for quantitative microbiota profiling. *PLoS ONE*, 15,
    e0227285. https://doi.org/10.1371/journal.pone.0227285

    Nishijima, S., Stankevic, E., Aasmets, O., et al. (2025). Fecal microbial load is a major
    determinant of gut microbiome variation and a confounder for disease associations. *Cell*, 188,
    222-236. https://doi.org/10.1016/j.cell.2024.10.022

    Props, R., Kerckhof, F.-M., Rubbens, P., et al. (2017). Absolute quantification of microbial taxon
    abundances. *The ISME Journal*, 11, 584–587. https://doi.org/10.1038/ismej.2016.117

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.qmp_rarefy(study, load="load")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/qmp.html
    """


@native
def qmp_scale(
    counts: Counts,
    load: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Quantitative Microbiome Profiling: Absolute Abundances from a Measured Load.

    Turn relative abundances into estimates of absolute abundance, using each sample's measured total
    microbial **load** (flow cytometry cell counts, total 16S qPCR, a spike-in, DNA yield, ...).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features).
    load : name of a column of the metadata, or one value per sample
        The total microbial load of each sample, in any absolute unit (cells per gram, 16S copies per
        µl, ...): finite and greater than 0.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `load` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `table`.

        A table of absolute abundances (doubles), in the form of `counts`, as `normalize()` returns it:
        the same orientation (an object's: samples in rows) and dimnames, a base `matrix` for a base
        `matrix`, the same Matrix class (`dgCMatrix`, `dgTMatrix`, `dgeMatrix`) or a slam
        `simple_triplet_matrix` for those, with zeros not stored; and a `phyloseq`, `rbiom`,
        `SummarizedExperiment` or `moxi` object gives its count matrix. Each sample's values sum to its
        `load`.

        `qmp_rarefy()`'s result also has attributes `sampling_depth` (each sample's s_i) and `target`
        (its t_i, the number of reads it was rarefied to), named by sample. They are attached to every
        class, sparse ones too, but subsetting or converting a Matrix or slam object drops them, so read
        them first.

        The result records `"qmp"` in `x.attrs[".mieco"]$norm` (`qmp_rarefy()`: `"rarefy"`, then
        `"qmp"`), after what `counts` recorded: see mieco_norm. A base `matrix` result has the class
        `["mieco", "matrix", "array"]`, and prints as a plain matrix.

    References
    ----------
    Vandeputte, D., Kathagen, G., D'hoe, K., et al. (2017). Quantitative microbiome profiling links gut
    community variation to microbial load. *Nature*, 551, 507–511. https://doi.org/10.1038/nature24460

    Jian, C., Luukkonen, P., Yki-Järvinen, H., Salonen, A., & Korpela, K. (2020). Quantitative PCR
    provides a simple and accessible method for quantitative microbiota profiling. *PLoS ONE*, 15,
    e0227285. https://doi.org/10.1371/journal.pone.0227285

    Nishijima, S., Stankevic, E., Aasmets, O., et al. (2025). Fecal microbial load is a major
    determinant of gut microbiome variation and a confounder for disease associations. *Cell*, 188,
    222-236. https://doi.org/10.1016/j.cell.2024.10.022

    Props, R., Kerckhof, F.-M., Rubbens, P., et al. (2017). Absolute quantification of microbial taxon
    abundances. *The ISME Journal*, 11, 584–587. https://doi.org/10.1038/ismej.2016.117

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.qmp_scale(study, load="load")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/qmp.html
    """


@native
def rarefy(
    counts: Counts,
    depth: Union[int, Literal["auto"], Sequence[int]] = "auto",
    seed: int = 0,
    times: Union[int, None] = None,
    drop: bool = True,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
    warn: bool = DEFAULT,
    coverage: Union[float, None] = None,
) -> Result:
    """Rarefy Observation Counts.

    Sub-sample observations from a feature table such that all samples have the same library size
    (depth). This is performed via random sampling without replacement.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix or sparse matrix object (e.g., `dgCMatrix`).
    depth : int or "auto", or several, default "auto"
        The number of observations to keep per sample: one number for every sample, or one per sample
        (matched to the samples by name when both are named, else in the samples' order), as
        `qmp_rarefy()` uses. `"auto"` chooses one depth for every sample: the smallest that keeps 10% of
        the observations (see "Auto-Depth Selection"). At least 1.
    seed : int, default 0
        An integer seed for the random number generator.
    times : int, default None
        The number of independent rarefactions to perform. `None`: One rarefaction, returned as a table
        (not a list). At least 1 and at most 1e+06.
    drop : bool, default True
        Logical. If `True`, samples with fewer than `depth` observations (their own depth, when there is
        one per sample) are discarded.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
    warn : bool, optional
        Logical. If `True`, emits a warning when samples are dropped or returned unrarefied due to
        insufficient depth.
    coverage : float, default None
        Rarefy to equal coverage instead of equal depth: a sample coverage greater than 0 and at most 1,
        such as `0.95`. `None`: Default: `None` (rarefy to `depth`). Above 0 and at most 1.

    Returns
    -------
    Result
        Of kind `table`.

        A rarefied matrix. The output class (`matrix`, `dgCMatrix`, etc.) matches the input class, and
        so does its orientation (`margin`); a `phyloseq`, `rbiom`, `SummarizedExperiment` or `moxi`
        object gives its rarefied count matrix with the samples in rows, however the object stores them.
        (`rarefy(biom$counts, margin = 2)` keeps rbiom's own taxa-by-samples layout.) It records
        `"rarefy"` in `x.attrs[".mieco"]$norm` (see mieco_norm); a base `matrix` has the class
        `["mieco", "matrix", "array"]`, and prints as a plain matrix. With `times`, a list of such
        matrices.

    References
    ----------
    Chao, A., & Jost, L. (2012). Coverage-based rarefaction and extrapolation: standardizing samples by
    completeness rather than size. *Ecology*, 93, 2533-2547. https://doi.org/10.1890/11-1952.1

    Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H., Colwell, R. K., & Ellison, A. M.
    (2014). Rarefaction and extrapolation with Hill numbers: a framework for sampling and estimation in
    species diversity studies. *Ecological Monographs*, 84, 45--67. https://doi.org/10.1890/13-0133.1

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.rarefy(study, depth=1000)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rarefy.html
    """


@native
def read_tree(
    newick: str,
    underscores: bool = False,
) -> Result:
    """Read a newick formatted phylogenetic tree.

    A phylogenetic tree is required for computing UniFrac distance matrices. You can load a tree from a
    file or by providing the tree string directly. This tree must be in Newick format, also known as
    parenthetic format and New Hampshire format.

    Parameters
    ----------
    newick : str
        Input data as either a file path, URL, or Newick string.
    underscores : bool, default False
        If `True`, underscores in unquoted labels will remain underscores.

    Returns
    -------
    Result
        What the function gives, as R has it.

        A `phylo` class object representing the tree.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.read_tree("((a:1,b:2):0.5,c:3);")
    >>> text = r.to_newick()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/read_tree.html
    """


@native
def replace_zeros(
    counts: Counts,
    method: str,
    **kwargs: Any,
) -> Result:
    """Zero Replacement.

    Replaces the zeros of a count table with small positive values, so that log ratios can be taken
    without a pseudocount. Runs any of mieco's zero replacement methods by name, as `count_ord()` does
    for ordinations.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    method : {"mult", "czm", "gbm", "sq", "bl"}
        The name of a zero replacement method: `"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`.
    **kwargs
        Further arguments for the method's function, such as `margin`, `replace_zeros_mult()`'s `delta`,
        or `frac`, `threshold` and `adjust` (see `replace_zeros_gbm()`).

    Returns
    -------
    Result
        Of kind `table`.

        The method's result: a dense numeric `matrix` of proportions with no zeros, in the orientation
        of `counts` (an object's: samples in rows) (samples × features for `margin=1`, features ×
        samples for `margin=2`), with its names. Each sample sums to 1. Attributes `method` (the
        method's id), then the method's results, ending with `n_replaced`, the number of zeros replaced.
        `replace_zeros(counts, "gbm", ...)` is the same as `replace_zeros_gbm(counts, ...)`.

        The class is `["mieco", "matrix", "array"]` (it prints as a plain matrix), and
        `x.attrs[".mieco"]$norm` records `"zeros"` after what `counts` recorded: see mieco_norm. The
        values are proportions, so the result can't be rarefied or given size factors afterwards.

    References
    ----------
    Martín-Fernández, J. A., Barceló-Vidal, C., & Pawlowsky-Glahn, V. (2003). Dealing with zeros and
    missing values in compositional data sets using nonparametric imputation. *Mathematical Geology*,
    35, 253–278. https://doi.org/10.1023/A:1023866030544

    Martín-Fernández, J. A., Hron, K., Templ, M., Filzmoser, P., & Palarea-Albaladejo, J. (2015).
    Bayesian-multiplicative treatment of count zeros in compositional data sets. *Statistical
    Modelling*, 15, 134–158. https://doi.org/10.1177/1471082X14535524

    Lubbe, S., Filzmoser, P., & Templ, M. (2021). Comparison of zero replacement strategies for
    compositional data with large numbers of zeros. *Chemometrics and Intelligent Laboratory Systems*,
    210, 104248. https://doi.org/10.1016/j.chemolab.2021.104248

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.replace_zeros(study, method="mult")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/replace_zeros.html
    """


@native
def replace_zeros_bl(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    frac: float = 0.65,
    adjust: bool = True,
) -> Result:
    """Bayes-Laplace Bayesian-Multiplicative.

    Replaces the zeros of a count table with small proportions that depend on each sample's depth, and
    scales each sample's non-zero proportions down by the same factor, keeping their ratios. The methods
    of zCompositions' `cmultRepl()` (Martín-Fernández et al. 2015): geometric Bayesian-multiplicative
    (`gbm`, the usual choice), square-root Bayesian-multiplicative (`sq`), Bayes-Laplace
    Bayesian-multiplicative (`bl`), and count zero multiplicative (`czm`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    frac : float, default 0.65
        For `czm`, the fraction of the upper limit (`threshold` reads) that a zero becomes; and, with
        `adjust`, the fraction of a feature's smallest observed proportion that an imputed value above
        it becomes. Above 0 and below 1.
    adjust : bool, default True
        If `True` (the default), an imputed proportion above the smallest proportion observed for that
        feature in any sample is replaced by `frac` times that proportion, so that no zero is imputed
        above what was actually seen.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of proportions with no zeros, in the orientation of `counts` (an
        object's: samples in rows) (samples × features for `margin=1`, features × samples for
        `margin=2`, and for a single sample given as a vector), with its names. Each sample sums to 1.
        Attributes:

        - `method`: `"gbm"`, `"sq"`, `"bl"` or `"czm"`.
        - `n_adjusted`: the number of imputed values that `adjust` lowered.
        - `n_replaced`: the number of zeros replaced.

        Its class is `["mieco", "matrix", "array"]`, and it records `"zeros"` (see mieco_norm).

    References
    ----------
    Martín-Fernández, J. A., Hron, K., Templ, M., Filzmoser, P., & Palarea-Albaladejo, J. (2015).
    Bayesian-multiplicative treatment of count zeros in compositional data sets. *Statistical
    Modelling*, 15, 134–158. https://doi.org/10.1177/1471082X14535524

    Palarea-Albaladejo, J., & Martín-Fernández, J. A. (2015). zCompositions — R package for multivariate
    imputation of left-censored data under a compositional approach. *Chemometrics and Intelligent
    Laboratory Systems*, 143, 85–96. https://doi.org/10.1016/j.chemolab.2015.02.019

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.replace_zeros_bl(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/replace_zeros_cmult.html
    """


@native
def replace_zeros_czm(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    frac: float = 0.65,
    threshold: float = 0.5,
    adjust: bool = True,
) -> Result:
    """Count Zero Multiplicative.

    Replaces the zeros of a count table with small proportions that depend on each sample's depth, and
    scales each sample's non-zero proportions down by the same factor, keeping their ratios. The methods
    of zCompositions' `cmultRepl()` (Martín-Fernández et al. 2015): geometric Bayesian-multiplicative
    (`gbm`, the usual choice), square-root Bayesian-multiplicative (`sq`), Bayes-Laplace
    Bayesian-multiplicative (`bl`), and count zero multiplicative (`czm`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    frac : float, default 0.65
        For `czm`, the fraction of the upper limit (`threshold` reads) that a zero becomes; and, with
        `adjust`, the fraction of a feature's smallest observed proportion that an imputed value above
        it becomes. Above 0 and below 1.
    threshold : float, default 0.5
        For `czm`, the upper limit of a zero, in reads: a zero in a sample of n reads is below
        `threshold / n`. Above 0 and at most 1.
    adjust : bool, default True
        If `True` (the default), an imputed proportion above the smallest proportion observed for that
        feature in any sample is replaced by `frac` times that proportion, so that no zero is imputed
        above what was actually seen.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of proportions with no zeros, in the orientation of `counts` (an
        object's: samples in rows) (samples × features for `margin=1`, features × samples for
        `margin=2`, and for a single sample given as a vector), with its names. Each sample sums to 1.
        Attributes:

        - `method`: `"gbm"`, `"sq"`, `"bl"` or `"czm"`.
        - `n_adjusted`: the number of imputed values that `adjust` lowered.
        - `n_replaced`: the number of zeros replaced.

        Its class is `["mieco", "matrix", "array"]`, and it records `"zeros"` (see mieco_norm).

    References
    ----------
    Martín-Fernández, J. A., Hron, K., Templ, M., Filzmoser, P., & Palarea-Albaladejo, J. (2015).
    Bayesian-multiplicative treatment of count zeros in compositional data sets. *Statistical
    Modelling*, 15, 134–158. https://doi.org/10.1177/1471082X14535524

    Palarea-Albaladejo, J., & Martín-Fernández, J. A. (2015). zCompositions — R package for multivariate
    imputation of left-censored data under a compositional approach. *Chemometrics and Intelligent
    Laboratory Systems*, 143, 85–96. https://doi.org/10.1016/j.chemolab.2015.02.019

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.replace_zeros_czm(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/replace_zeros_cmult.html
    """


@native
def replace_zeros_gbm(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    frac: float = 0.65,
    adjust: bool = True,
) -> Result:
    """Geometric Bayesian-Multiplicative.

    Replaces the zeros of a count table with small proportions that depend on each sample's depth, and
    scales each sample's non-zero proportions down by the same factor, keeping their ratios. The methods
    of zCompositions' `cmultRepl()` (Martín-Fernández et al. 2015): geometric Bayesian-multiplicative
    (`gbm`, the usual choice), square-root Bayesian-multiplicative (`sq`), Bayes-Laplace
    Bayesian-multiplicative (`bl`), and count zero multiplicative (`czm`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    frac : float, default 0.65
        For `czm`, the fraction of the upper limit (`threshold` reads) that a zero becomes; and, with
        `adjust`, the fraction of a feature's smallest observed proportion that an imputed value above
        it becomes. Above 0 and below 1.
    adjust : bool, default True
        If `True` (the default), an imputed proportion above the smallest proportion observed for that
        feature in any sample is replaced by `frac` times that proportion, so that no zero is imputed
        above what was actually seen.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of proportions with no zeros, in the orientation of `counts` (an
        object's: samples in rows) (samples × features for `margin=1`, features × samples for
        `margin=2`, and for a single sample given as a vector), with its names. Each sample sums to 1.
        Attributes:

        - `method`: `"gbm"`, `"sq"`, `"bl"` or `"czm"`.
        - `n_adjusted`: the number of imputed values that `adjust` lowered.
        - `n_replaced`: the number of zeros replaced.

        Its class is `["mieco", "matrix", "array"]`, and it records `"zeros"` (see mieco_norm).

    References
    ----------
    Martín-Fernández, J. A., Hron, K., Templ, M., Filzmoser, P., & Palarea-Albaladejo, J. (2015).
    Bayesian-multiplicative treatment of count zeros in compositional data sets. *Statistical
    Modelling*, 15, 134–158. https://doi.org/10.1177/1471082X14535524

    Palarea-Albaladejo, J., & Martín-Fernández, J. A. (2015). zCompositions — R package for multivariate
    imputation of left-censored data under a compositional approach. *Chemometrics and Intelligent
    Laboratory Systems*, 143, 85–96. https://doi.org/10.1016/j.chemolab.2015.02.019

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.replace_zeros_gbm(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/replace_zeros_cmult.html
    """


@native
def replace_zeros_mult(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    delta: Union[float, Sequence[float], None] = None,
) -> Result:
    """Multiplicative Zero Replacement.

    Replaces every zero with a small proportion δ, and scales each sample's non-zero proportions down by
    the same factor so that the sample still sums to 1 (Martín-Fernández et al. 2003). The ratios
    between non-zero parts are unchanged.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    delta : float, or several, default None
        The proportion that every zero becomes: a single value, or one value per sample (matched to the
        samples by name when both are named, else in order), each between 0 and 1. `None` (the default)
        uses 1 / D^2, with D the number of features, as scikit-bio does. Above 0 and below 1.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of proportions with no zeros, in the orientation of `counts` (an
        object's: samples in rows) (samples × features for `margin=1`, features × samples for
        `margin=2`, and for a single sample given as a vector), with its names. Each sample sums to 1.
        Attributes:

        - `method`: `"mult"`.
        - `delta`: the δ used: one value, or one per sample (named after the samples).
        - `n_replaced`: the number of zeros replaced.

        Its class is `["mieco", "matrix", "array"]`, and it records `"zeros"` (see mieco_norm).

    References
    ----------
    Martín-Fernández, J. A., Barceló-Vidal, C., & Pawlowsky-Glahn, V. (2003). Dealing with zeros and
    missing values in compositional data sets using nonparametric imputation. *Mathematical Geology*,
    35, 253–278. https://doi.org/10.1023/A:1023866030544

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.replace_zeros_mult(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/replace_zeros_mult.html
    """


@native
def replace_zeros_sq(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    frac: float = 0.65,
    adjust: bool = True,
) -> Result:
    """Square-Root Bayesian-Multiplicative.

    Replaces the zeros of a count table with small proportions that depend on each sample's depth, and
    scales each sample's non-zero proportions down by the same factor, keeping their ratios. The methods
    of zCompositions' `cmultRepl()` (Martín-Fernández et al. 2015): geometric Bayesian-multiplicative
    (`gbm`, the usual choice), square-root Bayesian-multiplicative (`sq`), Bayes-Laplace
    Bayesian-multiplicative (`bl`), and count zero multiplicative (`czm`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    frac : float, default 0.65
        For `czm`, the fraction of the upper limit (`threshold` reads) that a zero becomes; and, with
        `adjust`, the fraction of a feature's smallest observed proportion that an imputed value above
        it becomes. Above 0 and below 1.
    adjust : bool, default True
        If `True` (the default), an imputed proportion above the smallest proportion observed for that
        feature in any sample is replaced by `frac` times that proportion, so that no zero is imputed
        above what was actually seen.

    Returns
    -------
    Result
        Of kind `table`.

        A dense numeric `matrix` of proportions with no zeros, in the orientation of `counts` (an
        object's: samples in rows) (samples × features for `margin=1`, features × samples for
        `margin=2`, and for a single sample given as a vector), with its names. Each sample sums to 1.
        Attributes:

        - `method`: `"gbm"`, `"sq"`, `"bl"` or `"czm"`.
        - `n_adjusted`: the number of imputed values that `adjust` lowered.
        - `n_replaced`: the number of zeros replaced.

        Its class is `["mieco", "matrix", "array"]`, and it records `"zeros"` (see mieco_norm).

    References
    ----------
    Martín-Fernández, J. A., Hron, K., Templ, M., Filzmoser, P., & Palarea-Albaladejo, J. (2015).
    Bayesian-multiplicative treatment of count zeros in compositional data sets. *Statistical
    Modelling*, 15, 134–158. https://doi.org/10.1177/1471082X14535524

    Palarea-Albaladejo, J., & Martín-Fernández, J. A. (2015). zCompositions — R package for multivariate
    imputation of left-censored data under a compositional approach. *Chemometrics and Intelligent
    Laboratory Systems*, 143, 85–96. https://doi.org/10.1016/j.chemolab.2015.02.019

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.replace_zeros_sq(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/replace_zeros_cmult.html
    """


@native
def root_midpoint(
    tree: Tree,
    edge_labels: bool = False,
) -> Result:
    """Root a phylogenetic tree at its midpoint.

    Puts the root halfway along the longest path between two tips (the tree's diameter), so that the two
    most distant tips are equally far from it (midpoint rooting, Farris 1972). This is how QIIME 2 roots
    the trees that FastTree, IQ-TREE and RAxML write, which are unrooted.

    Parameters
    ----------
    tree : Result, Newick text or a path, or Dataset
        A `phylo` object with branch lengths, as from `read_tree()`.
    edge_labels : bool, default False
        How to treat node labels (`tree$node.label`).

    Returns
    -------
    Result
        What the function gives, as R has it.

        A `phylo` object: the same tips and the same distances between them, rooted at the midpoint, in
        `"cladewise"` order. `node.label` is kept when the input has one.

    References
    ----------
    Farris, J. S. (1972). Estimating phylogenetic trees from distance matrices. *American Naturalist*,
    106(951), 645-668. https://doi.org/10.1086/282802

    Hess, P. N., & De Moraes Russo, C. A. (2007). An empirical test of the midpoint rooting method.
    *Biological Journal of the Linnean Society*, 92(4), 669-674.
    https://doi.org/10.1111/j.1095-8312.2007.00864.x

    Czech, L., Huerta-Cepas, J., & Stamatakis, A. (2017). A critical review on the use of support values
    in tree viewers and bioinformatics toolkits. *Molecular Biology and Evolution*, 34(6), 1535-1542.
    https://doi.org/10.1093/molbev/msx055

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.root_midpoint(study)
    >>> text = r.to_newick()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/root_midpoint.html
    """


@native
def size_factors(
    counts: Counts,
    norm: str,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Library Size Factors.

    The per-sample divisors behind the library-size normalizations of `normalize()` and every function
    with a `norm` argument: cumulative-sum scaling (CSS, metagenomeSeq), the trimmed mean of M-values
    (TMM, edgeR), relative log expression (RLE, DESeq2's median of ratios, and its `poscounts` variant),
    and the geometric mean of pairwise ratios (GMPR, GUniFrac). `normalize(counts, norm)` divides each
    sample by its factor.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (raw counts are best: these methods model sequencing depth).
    norm : {"none", "percent", "css", "tmm", "rle", "rle_poscounts", "gmpr"}
        Which size factors: `"css"`: Cumulative-sum scaling (Paulson et al. 2013), as metagenomeSeq's
        `cumNorm()` with its default percentile (`cumNormStatFast()`).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        What the function gives, as R has it.

        A numeric vector of the samples' size factors, named by sample, with attribute `norm` (the
        method) and, for CSS and TMM, the values behind them:

        - `norm`: Size factor d_n; `normalize()` then equals; Attributes
        - `"css"`: normFactor_n / 1000; `metagenomeSeq::MRcounts(obj, norm = True)`; `norm_factors`
          (metagenomeSeq's `normFactors()`), `quantile` (the percentile p)
        - `"tmm"`: N_n f_n / 10^6; `edgeR::cpm()` with TMM-normalized library sizes; `norm_factors`
          (edgeR's `norm.factors` f_n, product 1), `lib_size` (N_n), `reference` (the reference sample's
          position)
        - `"rle"`, `"rle_poscounts"`: DESeq2's size factor; `counts(dds, normalized = True)`
        - `"gmpr"`: GMPR's size factor; the counts divided by `GMPR()`

        So edgeR's effective library sizes are `sf.attrs["lib_size"] * sf.attrs["norm_factors"]`, which
        is `sf * 1e6`. `normalize(counts, norm)` is `identical()` to dividing each sample by its factor
        (for `"percent"`, unless every sample already sums to 1, which `normalize()` leaves as it is).

    References
    ----------
    Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013). Differential abundance analysis for
    microbial marker-gene surveys. *Nature Methods*, 10, 1200-1202. https://doi.org/10.1038/nmeth.2658

    Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential expression
    analysis of RNA-seq data. *Genome Biology*, 11, R25. https://doi.org/10.1186/gb-2010-11-3-r25

    Anders, S., & Huber, W. (2010). Differential expression analysis for sequence count data. *Genome
    Biology*, 11, R106. https://doi.org/10.1186/gb-2010-11-10-r106

    Chen, L., Reeve, J., Zhang, L., Huang, S., Wang, X., & Chen, J. (2018). GMPR: a robust normalization
    method for zero-inflated count data with application to microbiome sequencing data. *PeerJ*, 6,
    e4600. https://doi.org/10.7717/peerj.4600

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.size_factors(study, norm="tmm")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/size_factors.html
    """
