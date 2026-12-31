# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Longitudinal."""

from __future__ import annotations

from typing import Literal, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Alpha, Columns, Counts, Distances, Metadata, Samples, Values

__all__ = [
    "ctf",
    "dysbiosis_score",
    "feature_volatility",
    "first_differences",
    "first_distances",
    "nmit",
    "subject_summary",
    "volatility",
]


@native
def ctf(
    counts: Counts,
    subjects: Samples = DEFAULT,
    states: Samples = DEFAULT,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    max_iters: int = 25,
    max_power_iters: int = 25,
    n_starts: int = 25,
    tol: float = 1e-07,
    min_sample_count: float = 0,
    min_feature_count: float = 0,
    min_feature_frequency: float = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Compositional Tensor Factorization (CTF).

    Ordinates the **subjects** of a study with repeated measures (time points, or other conditions, of
    the same subjects): compositional tensor factorization (Martino et al. 2021), as gemelli's `ctf()`
    and QIIME 2's `gemelli ctf` run it. The samples are arranged in a tensor of subjects × features ×
    states, robust-clr transformed, and factorized by a CP (PARAFAC) decomposition that treats zeros and
    the missing samples as missing values, as `rpca()` does for a table. It separates the differences
    **between subjects** (a subject ordination, with feature loadings) from the **changes over states**
    (state loadings, and each subject's trajectory), which an ordination of all the samples confounds.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features, or features × samples with `margin=2`), or any
        of the other objects listed in "Input Types": every sample of every subject, at every state.
    subjects : name of a column of the metadata, or one value per sample
        Which subject each sample comes from: a vector with one value per sample, or the name of a
        column of `data` (gemelli's `individual_id_column`). Required, but with
        `mieco.options.key_defaults` on, a Dataset's `keys["subject"]` when left out.
    states : name of a column of the metadata, or one value per sample
        The state (time point, or other condition) of each sample: a vector with one value per sample,
        or the name of a column of `data` (gemelli's `state_column`). Required, but with
        `mieco.options.key_defaults` on, a Dataset's `keys["time"]` when left out.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata with a row per sample, matched to the samples by row name (or
        else in the same order), when `subjects` or `states` name its columns; or an rbiom or phyloseq
        object, whose sample data is used. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    n_axes : int, default 3
        The rank of the factorization (gemelli's `n_components`), which is also the number of axes
        returned: a whole number from 1 to 10, and at most the largest of the numbers of subjects,
        features and states. At least 1 and at most 10.
    max_iters : int, default 25
        The most iterations of alternating least squares (gemelli's `max_iterations_als`). At least 1
        and at most 1e+06.
    max_power_iters : int, default 25
        The most iterations of the power method from each random start (gemelli's
        `max_iterations_rptm`). At least 1 and at most 1e+06.
    n_starts : int, default 25
        The number of random starts of the power method, for each component (gemelli's
        `n_initializations`). At least 1 and at most 1e+06.
    tol : float, default 1e-07
        Alternating least squares stops when the relative error of the model, ‖T - mask odot hatT‖ / ‖T‖
        over the observed values, is below `tol` (gemelli's `tol_als`). At least 0.
    min_sample_count : float, default 0
        Drop samples whose total count (after the feature filters) is not above this. At least 0.
    min_feature_count : float, default 0
        Drop features whose total count is not above this. At least 0.
    min_feature_frequency : float, default 0
        Drop features that are non-zero in no more than this percentage of samples (0 to 100). At least
        0 and at most 100.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`,
        `"state_loadings"`, `"trajectories"`, `"feature_trajectories"`.

        A numeric matrix with one row per **subject** and one column per axis, named `"PC1"`, `"PC2"`,
        etc. (as gemelli's subject biplot), as described in "Ordination result" below. Its attributes:

        - `method`: `"ctf"`.
        - `eig`, `prop`, `trace`: as `rpca()`'s, from the subject ordination: `eig` is s² / (n - 1) for
          n subjects, and `prop` is s² / Σs² over the axes (see "Differences from gemelli").
        - `loadings`: One row per feature and one column per axis: the unit-length feature loadings of
          the subject biplot.
        - `state_loadings`: One row per state and one column per component of the factorization: the
          unit-length state factors.
        - `trajectories`: A data frame with one row per sample: `sample`, `subject`, `state`, and one
          column per component (`PC1`, ...): the product of the subject's and the state's factors,
          centred over the (subject, state) cells that have samples. Each subject's rows are its
          trajectory over the states.
        - `feature_trajectories`: A data frame with one row per feature and state: `feature`, `state`
          and one column per component, the product of the feature's and the state's factors, centred.
        - `dm`: A `dist` object: the Euclidean distances between the samples' rows of `trajectories`
          (gemelli's distance matrix).
        - `factors`: The CP decomposition itself: a list of `lambda` (the eigenvalues, decreasing), and
          the factor matrices `subjects`, `features` and `states` (one column per component).
        - `cost`: The relative error of the model after each iteration of alternating least squares (see
          `tol`).
        - `n_iters`: The number of iterations run.

    References
    ----------
    Martino, C., Shenhav, L., Marotz, C. A., Armstrong, G., McDonald, D., Vázquez-Baeza, Y., Morton, J.
    T., Jiang, L., Dominguez-Bello, M. G., Swafford, A. D., Halperin, E., & Knight, R. (2021).
    Context-aware dimensionality reduction deconvolutes gut microbial community dynamics. *Nature
    Biotechnology*, 39, 165--168. https://doi.org/10.1038/s41587-020-0660-7

    Anandkumar, A., Ge, R., Hsu, D., Kakade, S. M., & Telgarsky, M. (2014). Tensor decompositions for
    learning latent variable models. *Journal of Machine Learning Research*, 15, 2773--2832.
    https://jmlr.org/papers/v15/anandkumar14b.html

    Matsumoto, M., & Nishimura, T. (1998). Mersenne twister: a 623-dimensionally equidistributed uniform
    pseudo-random number generator. *ACM Transactions on Modeling and Computer Simulation*, 8, 3--30.
    https://doi.org/10.1145/272991.272995

    Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi, A., Knight, R., & Zengler, K.
    (2019). A novel sparse compositional technique reveals microbial perturbations. *mSystems*, 4(1),
    e00016-19. https://doi.org/10.1128/mSystems.00016-19

    Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA and other compositional data
    analysis methods at controlling for uneven sequencing effort. *mSystems*, 11, e00930-26.
    https://doi.org/10.1128/msystems.00930-26

    Schloss, P. D. (2024). Rarefaction is currently the best approach to control for uneven sequencing
    effort in amplicon sequence analyses. *mSphere*, 9, e00354-23.
    https://doi.org/10.1128/msphere.00354-23

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ctf(study, subjects="subject", states="day")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ctf.html
    """


@native
def dysbiosis_score(
    dm: Distances,
    groups: Samples,
    control: Columns,
    data: Union[Metadata, None] = None,
    subjects: Union[Samples, None] = DEFAULT,
    quantile: float = 0.9,
    average: Literal["mean", "median"] = "median",
    split: Union[Samples, None] = None,
) -> Result:
    """Dysbiosis Score: Distance to the Controls.

    How far each sample's community is from those of healthy controls: the median dissimilarity of the
    sample to the control samples, leaving out the controls of its own subject (Lloyd-Price et al. 2019,
    the iHMP study of inflammatory bowel disease). A sample is *dysbiotic* when its score is above the
    90th percentile of the controls' own scores.

    Parameters
    ----------
    dm : Result or square array
        A distance matrix over samples: a `dist` object, such as from `beta_div()` or `bray()`
        (Bray-Curtis, as in the paper), or a symmetric numeric matrix.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group, of which one is the controls (`control`): a vector or factor with one value
        per sample, matched to the samples in `dm` by name when both are named, else in the same order
        as `dm`.
    control : str or list of str
        The value of `groups` that marks the control samples, such as `"nonIBD"` or `"healthy"`.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding the columns named in
        `groups` and `subjects`. `None`: No metadata: variables are given as values, one per sample, not
        as column names.
    subjects : name of a column of the metadata, or one value per sample, default None
        Optional: the subject (individual) of each sample, given as `groups` is. `None` (the default): a
        control's score leaves out only the control itself. With `mieco.options.key_defaults` on, a
        Dataset's `keys["subject"]` when left out.
    quantile : float, default 0.9
        The quantile of the controls' scores that a sample's score must be above to be called dysbiotic:
        a number from 0 to 1. At least 0 and at most 1.
    average : {"mean", "median"}, default "median"
        How a sample's dissimilarities to the controls are combined: `"median"` (the default, as in the
        paper) or `"mean"`.
    split : name of a column of the metadata, or one value per sample, default None
        To score the samples separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.

    Returns
    -------
    Result
        Of kind `dysbiosis_score`, `alpha`. Its tables, for `to_frame()`: `"samples"`, `"levels"`.

        A named numeric vector, the score of each sample of `dm`: a mieco result of kinds
        `dysbiosis_score` and `alpha` (sample values, see mieco_alpha), so that `alpha_test()` and its
        tests, `alpha_lm()` among them, take it as they take alpha diversity values. A sample with no
        control to compare it with (every control is of its own subject, or it is the only control) has
        the score `NA`. Its title is "Dysbiosis Score of" and the title of `dm`. Attributes:

        - `method`: `"dysbiosis_score"`.
        - `cutoff`: The `quantile` quantile of the controls' scores (`NA` when no control has a score).
        - `quantile`, `average`, `control`: As given.
        - `groups`: The group of each sample, named by sample.
        - `dysbiotic`: Whether each sample's score is above `cutoff` (strictly), named by sample; `NA`
          where the score or the cut-off is.

        `to_frame()` gives a row per sample: `sample`, `group`, `control` (whether the sample is a
        control), `dysbiosis_score` and `dysbiotic`. Arithmetic and subsetting give a plain vector, as
        for alpha diversity values.

    References
    ----------
    Lloyd-Price, J., Arze, C., Ananthakrishnan, A. N., et al. (2019). Multi-omics of the gut microbial
    ecosystem in inflammatory bowel diseases. *Nature*, 569, 655-662.
    https://doi.org/10.1038/s41586-019-1237-9

    Gevers, D., Kugathasan, S., Denson, L. A., et al. (2014). The treatment-naive microbiome in
    new-onset Crohn's disease. *Cell Host & Microbe*, 15(3), 382-392.
    https://doi.org/10.1016/j.chom.2014.02.005

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.dysbiosis_score(dm, groups="diet", control="control", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dysbiosis_score.html
    """


@native
def feature_volatility(
    counts: Counts,
    subjects: Samples = DEFAULT,
    states: Samples = DEFAULT,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    n_features: int = 100,
    test_size: float = 0.2,
    rfe: bool = False,
    rfe_step: float = 0.05,
    rfe_folds: Union[int, Literal["auto"]] = "auto",
    importance: Literal["impurity", "permutation"] = "impurity",
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    n_trees: int = 100,
    conf_level: float = 0.95,
    n_bootstraps: int = 1000,
    seed: int = 0,
    cpus: int = DEFAULT,
    max_features: Union[Literal["sqrt", "log2", "all"], float, Literal["auto"], Sequence[Literal["sqrt", "log2", "all"]], Sequence[float]] = "auto",
    min_samples_leaf: Union[int, Sequence[int]] = 1,
    min_samples_split: int = 2,
    max_depth: Union[int, None] = None,
    criterion: Union[Literal["gini", "entropy", "squared_error"], Literal["auto"]] = "auto",
    max_samples: Union[float, None] = None,
    n_folds: Union[int, Literal["auto"]] = 0,
    keep_forest: bool = True,
) -> Result:
    """Feature Volatility.

    Which features change most predictably over time, and how: q2-longitudinal's `feature-volatility`
    pipeline. A random-forest regression of each sample's state (time point) on its features ranks the
    features by importance; the most important ones are summarized (their mean change between states,
    global mean, spread and so on), and `plot()` draws the importances beside the volatility chart of a
    chosen feature.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table: samples × features, or any of the table types listed under Input Types (sparse
        tables stay sparse).
    subjects : name of a column of the metadata, or one value per sample
        Optional: the subject (individual) of each sample, for the chart's trajectories (q2's
        `individual_id_column`): one value per sample, or a column name of `data`. Required, but with
        `mieco.options.key_defaults` on, a Dataset's `keys["subject"]` when left out.
    states : name of a column of the metadata, or one value per sample
        The state (time point) of each sample, the forest's target: numeric, such as days or visit
        numbers (q2's `state_column`), one value per sample or a column name of `data`. Required, but
        with `mieco.options.key_defaults` on, a Dataset's `keys["time"]` when left out.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: the group of each sample, a mean line per group in the chart, given as `states` is.
        `None`: one group of every sample.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding the columns named in
        `subjects`, `states` and `groups`. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    n_features : int, default 100
        How many of the most important features to keep (q2's `feature_count`), of those recursive
        feature elimination selected: a whole number, or `Inf` for all of them. At least 1.
    test_size : float, default 0.2
        The fraction of the samples held out of the forest, to measure its accuracy on (q2's
        `test_size`): ⌈ `test_size` × n ⌉ samples, drawn at random. At least 0 and below 1.
    rfe : bool, default False
        Whether to select features first by recursive feature elimination with cross-validation
        (scikit-learn's `RFECV`), as q2's pipeline always does (its `optimize_feature_selection`).
    rfe_step : float, default 0.05
        How many features recursive feature elimination drops at each round: a fraction of the features
        (below 1) or a count. Above 0.
    rfe_folds : int or "auto", default "auto"
        The number of cross-validation folds that choose how many features to keep. `"auto"` uses 5, as
        q2, or fewer when the training set is too small for each fold to keep two samples (but at least
        2). At least 2 and at most 63.
    importance : {"impurity", "permutation"}, default "impurity"
        What ranks the features: `"impurity"` (the forest's mean decrease in impurity, scikit-learn's
        `feature_importances_`, as q2; the default) or `"permutation"` (out-of-bag permutation
        importance, slower).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log"}, default "percent"
        How the forest's table is normalized: `"percent"` (relative abundances, the default), `"none"`
        (the values as given, as q2 does), or any other `norm` of `normalize()` except `"chisq"` and the
        size-factor ones (see `random_forest()`).
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    n_trees : int, default 100
        The number of trees. At least 1 and at most 1e+06.
    conf_level : float, default 0.95
        The confidence level of the chart's intervals: a number strictly between 0 and 1. Above 0 and
        below 1.
    n_bootstraps : int, default 1000
        The number of bootstrap resamples for each interval. At least 1 and at most 1e+07.
    seed : int, default 0
        An integer seed for the split, the forest and the bootstrap intervals.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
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
    max_samples : float, default None
        The size of each tree's bootstrap sample: `None` (as many draws as training samples), a count,
        or a fraction (below 1) of the training samples (of their total class weight, with
        `class_weight`). Above 0 and at most 1e+07.
    n_folds : int or "auto", default 0
        The number of cross-validation folds; `0` or `1` for none (out-of-bag estimates only). `"auto"`
        uses 5, or fewer where the data have fewer: as many as the smallest class of `y` has samples
        (for numbers, as there are samples), but at least 2. At least 0 and at most 1e+06.
    keep_forest : bool, default True
        Keep the full-data forest in the result, for predict().

    Returns
    -------
    Result
        Of kind `feature_volatility`. Its tables, for `to_frame()`: `"features"`, `"means"`,
        `"samples"`, `"predictions"`, `"performance"`.

        A list, a mieco result of kind `feature_volatility`:

        - `features`: A data frame of the `n_features` most important features, most important first
          (q2's `feature_metadata.tsv`): `feature`, `importance`, `cumulative_avg_decrease` and
          `cumulative_avg_increase` (the sums of the negative and of the positive differences between
          the mean relative abundances at consecutive states), `net_avg_change` (their sum: the last
          state's mean minus the first's), and over all the samples `global_variance`, `global_mean`,
          `global_median`, `global_sd` and `global_cv` (SD / mean).
        - `means`: A data frame, one row per feature, group and state: `feature`, `group`, `state`,
          `mean` (of the relative abundances), `lower` and `upper` (the bootstrap interval of the mean,
          as `volatility()`'s) and `n`.
        - `abundances`: The relative abundances of those features: a samples × features matrix.
        - `samples`: A data frame, one row per sample, in the input order: `sample`, `subject` (with
          `subjects`), `group`, `state` and `set` (`"train"` or `"test"`).
        - `predictions`: A data frame of the held-out samples (in the input order): `sample`, `observed`
          (the state) and `predicted` (by the forest). `None` with `test_size=0`.
        - `performance`: A named numeric vector: of the held-out samples' predictions, `mse`,
          `r_squared` (1 - SS_(res)/SS_(tot)), `slope`, `intercept` and `r` (of the predicted on the
          observed states, as q2's scatter plot); and `oob_r_squared`, the forest's out of bag. The
          held-out values are `NA` with `test_size=0`.
        - `rfe`: With `rfe=True`, recursive feature elimination's results: `ranking`, a named integer
          vector over every feature (1 for the selected ones, then 2, 3, ... for those dropped later to
          earlier), and `scores`, a data frame of each number of features tried (`n_features`), the mean
          and SD (divisor n, as scikit-learn's) of the folds' R², and each fold's (`fold_1`, ...).
          `None` with `rfe=False` (the default).
        - `forest`: The `random_forest()` result, trained on the training samples (with `rfe`, on the
          selected features only): every feature's importances (0 for the features not selected),
          out-of-bag predictions, and (with `keep_forest`, the default) the forest for `predict()`.

        Attributes `conf_level` and `n_bootstraps` describe the intervals, and `test_size` the held-out
        samples. Its title is "Feature Volatility". `plot()` draws the volatility chart of a feature
        (`plot_volatility()`; see feature_volatility_plots).

    References
    ----------
    Bokulich, N. A., Dillon, M. R., Zhang, Y., Rideout, J. R., Bolyen, E., Li, H., Albert, P. S., &
    Caporaso, J. G. (2018). q2-longitudinal: longitudinal and paired-sample analyses of microbiome data.
    *mSystems*, 3, e00219-18. https://doi.org/10.1128/mSystems.00219-18

    Bokulich, N. A., Dillon, M. R., Bolyen, E., Kaehler, B. D., Huttley, G. A., & Caporaso, J. G.
    (2018). q2-sample-classifier: machine-learning tools for microbiome classification and regression.
    *Journal of Open Source Software*, 3, 934. https://doi.org/10.21105/joss.00934

    Breiman, L. (2001). Random forests. *Machine Learning*, 45, 5-32.
    https://doi.org/10.1023/A:1010933404324

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.feature_volatility(
    ...     study, subjects="subject", states="day", n_trees=20, n_bootstraps=20
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/feature_volatility.html
    """


@native
def first_differences(
    x: Union[Samples, str, Values, Counts],
    subjects: Samples = DEFAULT,
    states: Samples = DEFAULT,
    data: Union[Metadata, None] = None,
    baseline: Union[float, None] = None,
    replicates: Literal["error", "drop", "random"] = "error",
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    seed: int = 0,
    split: Union[Samples, None] = None,
) -> Result:
    """First Differences Within Subjects.

    For repeated measures: how much a value changes within each subject from one time point (state) to
    the next, or from a baseline. These paired changes remove each subject's own level, so they show
    change over time that pooled comparisons of time points can't (Bokulich et al. 2018). The same as
    q2-longitudinal's `first-differences` action.

    Parameters
    ----------
    x : name of a column of the metadata, or one value per sample or str or array or table (array, DataFrame or sparse matrix) or Dataset
        What to difference: a numeric vector with one value per sample (such as an `alpha_div()`
        result); the name of a numeric column of `data` (q2's `metric`); or a count table (any of the
        types listed under Input Types), whose features are all differenced at once, after `norm`.
    subjects : name of a column of the metadata, or one value per sample
        The subject (individual) of each sample: one value per sample, matched to the samples by name
        when both are named, else in the samples' order; or, with `data`, the name of one of its columns
        (q2's `individual_id_column`). Required, but with `mieco.options.key_defaults` on, a Dataset's
        `keys["subject"]` when left out.
    states : name of a column of the metadata, or one value per sample
        The time point of each sample, as a number (days, weeks, or visit numbers): given as `subjects`
        is (q2's `state_column`). Required, but with `mieco.options.key_defaults` on, a Dataset's
        `keys["time"]` when left out.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding the columns named in
        `x`, `subjects` and `states`. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    baseline : float, default None
        `None` (the default) for first differences, between consecutive states.
    replicates : {"error", "drop", "random"}, default "error"
        What to do when a subject has more than one sample at a state (q2's `replicate_handling`):
        `"error"` (the default), `"drop"` (that subject is left out of the pairs that involve the state)
        or `"random"` (one of them is picked at random, with `seed`).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        For a count table, how to normalize it first: `"none"` (the default; the values as given),
        `"percent"` (relative abundances, q2's relative frequencies), `"clr"`, or any other `norm` of
        `normalize()`.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. At least 0.
    seed : int, default 0
        An integer seed for `replicates="random"`.
    split : name of a column of the metadata, or one value per sample, default None
        To pair the samples separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.

    Returns
    -------
    Result
        Of kind `first_differences`. Its tables, for `to_frame()`: `"differences"`, `"levels"`.

        A data frame, a mieco result of kind `first_differences`, one row per pair of samples, ordered
        by pair of states and then by subject (in the order of their factor levels, or sorted), with
        columns:

        - `sample`: The later sample of the pair (q2's index): its name, or its position when the
          samples have no names.
        - `subject`: The subject.
        - `state_from`: The earlier state (the baseline, with one).
        - `state`: The later state.
        - `difference`: The value at `state` minus the value at `state_from`. For a count table, one
          column per feature instead, named by feature.

        Pairs whose difference is `NA` are left out, as q2 does. With `baseline`, attribute `baseline`
        holds it. `plot()` draws the differences against the state (`plot_box()`; see
        longitudinal_plots).

    References
    ----------
    Bokulich, N. A., Dillon, M. R., Zhang, Y., Rideout, J. R., Bolyen, E., Li, H., Albert, P. S., &
    Caporaso, J. G. (2018). q2-longitudinal: longitudinal and paired-sample analyses of microbiome data.
    *mSystems*, 3, e00219-18. https://doi.org/10.1128/mSystems.00219-18

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.first_differences(adiv, subjects="subject", states="day", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/first_differences.html
    """


@native
def first_distances(
    dm: Distances,
    subjects: Samples = DEFAULT,
    states: Samples = DEFAULT,
    data: Union[Metadata, None] = None,
    baseline: Union[float, None] = None,
    replicates: Literal["error", "drop", "random"] = "error",
    seed: int = 0,
    split: Union[Samples, None] = None,
) -> Result:
    """First Distances Within Subjects.

    For repeated measures: how far each subject's community moves from one time point (state) to the
    next, or from a baseline: the distance between the subject's two samples, from a distance matrix.
    The same as q2-longitudinal's `first-distances` action. Typical uses are the rate of change of each
    subject's community (consecutive states), and how far it is from its baseline (with `baseline`, such
    as recovery after antibiotics).

    Parameters
    ----------
    dm : Result or square array
        A distance matrix over samples: a `dist` object, such as from `beta_div()` or `bray()`, or a
        symmetric numeric matrix.
    subjects : name of a column of the metadata, or one value per sample
        The subject (individual) of each sample: one value per sample, matched to the samples by name
        when both are named, else in the samples' order; or, with `data`, the name of one of its columns
        (q2's `individual_id_column`). Required, but with `mieco.options.key_defaults` on, a Dataset's
        `keys["subject"]` when left out.
    states : name of a column of the metadata, or one value per sample
        The time point of each sample, as a number (days, weeks, or visit numbers): given as `subjects`
        is (q2's `state_column`). Required, but with `mieco.options.key_defaults` on, a Dataset's
        `keys["time"]` when left out.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding the columns named in
        `subjects` and `states`. `None`: No metadata: variables are given as values, one per sample, not
        as column names.
    baseline : float, default None
        `None` (the default) for first differences, between consecutive states.
    replicates : {"error", "drop", "random"}, default "error"
        What to do when a subject has more than one sample at a state (q2's `replicate_handling`):
        `"error"` (the default), `"drop"` (that subject is left out of the pairs that involve the state)
        or `"random"` (one of them is picked at random, with `seed`).
    seed : int, default 0
        An integer seed for `replicates="random"`.
    split : name of a column of the metadata, or one value per sample, default None
        To pair the samples separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.

    Returns
    -------
    Result
        Of kind `first_distances`. Its tables, for `to_frame()`: `"differences"`, `"levels"`.

        A data frame, a mieco result of kind `first_distances`, one row per pair of samples, ordered by
        pair of states and then by subject, with columns `sample` (the later sample), `subject`,
        `state_from`, `state` and `distance`. With `baseline`, attribute `baseline` holds it. Its title
        is "First Distances of" and the title of `dm`. `plot()` draws the distances against the state
        (`plot_box()`; see longitudinal_plots).

    References
    ----------
    Bokulich, N. A., Dillon, M. R., Zhang, Y., Rideout, J. R., Bolyen, E., Li, H., Albert, P. S., &
    Caporaso, J. G. (2018). q2-longitudinal: longitudinal and paired-sample analyses of microbiome data.
    *mSystems*, 3, e00219-18. https://doi.org/10.1128/mSystems.00219-18

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.first_distances(dm, subjects="subject", states="day", data=study, baseline=0)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/first_distances.html
    """


@native
def nmit(
    counts: Counts,
    subjects: Samples = DEFAULT,
    data: Union[Metadata, None] = None,
    method: Literal["pearson", "spearman", "kendall"] = "kendall",
    matrix_norm: Literal["frobenius", "nuclear"] = "frobenius",
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Nonparametric Microbial Interdependence Test (NMIT) Distances.

    Distances between subjects in how their features vary together over time (Zhang et al. 2017), as
    q2-longitudinal's `nmit` action computes them: for each subject, the correlation of every pair of
    features over that subject's samples (its time points); then, for each pair of subjects, a matrix
    norm of the difference of their correlation matrices. NMIT's test is a PERMANOVA of these distances
    against a grouping of the subjects: run `permanova()` on the result.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table: samples × features, or any of the types listed under Input Types.
    subjects : name of a column of the metadata, or one value per sample
        The subject (individual) of each sample: one value per sample, matched to the samples by name
        when both are named, else in the samples' order; or, with `data`, the name of one of its columns
        (q2's `individual_id_column`). Required, but with `mieco.options.key_defaults` on, a Dataset's
        `keys["subject"]` when left out.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding the `subjects` column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    method : {"pearson", "spearman", "kendall"}, default "kendall"
        The correlation over time: `"kendall"` (Kendall's τ_b, the default, as q2's), `"pearson"` or
        `"spearman"`.
    matrix_norm : {"frobenius", "nuclear"}, default "frobenius"
        The norm of the difference of two subjects' correlation matrices: `"frobenius"` (the default, as
        q2's) or `"nuclear"` (the sum of its singular values).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "percent"
        How to normalize `counts` first: `"percent"` (relative abundances, the default, as q2 expects),
        `"none"`, `"clr"`, or any other `norm` of `normalize()`.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to order the subjects by clustering, as for `beta_div()`: `None` (the default)
        or `False` to keep their order, or one of `stats::hclust()`'s linkage methods (such as
        `"average"`; ties: mieco_clustering), or `"pcoa"`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object over the **subjects**, a mieco result of kind `dist`, labelled by subject and in
        their order (a factor's levels, or sorted), with `method` `"nmit"` and title "NMIT Distance". It
        can be given as `dm` to `permanova()`, `pcoa()` or `stats::hclust()`, and `plot()` draws it as a
        heatmap (see dist_plots).

    References
    ----------
    Zhang, Y., Han, S. W., Cox, L. M., & Li, H. (2017). A multivariate distance-based analytic framework
    for microbial interdependence association test in longitudinal study. *Genetic Epidemiology*, 41,
    769--778. https://doi.org/10.1002/gepi.22065

    Bokulich, N. A., Dillon, M. R., Zhang, Y., Rideout, J. R., Bolyen, E., Li, H., Albert, P. S., &
    Caporaso, J. G. (2018). q2-longitudinal: longitudinal and paired-sample analyses of microbiome data.
    *mSystems*, 3, e00219-18. https://doi.org/10.1128/mSystems.00219-18

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.nmit(study, subjects="subject")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/nmit.html
    """


@native
def subject_summary(
    x: Alpha,
    subjects: Samples = DEFAULT,
    states: Union[Samples, None] = DEFAULT,
    data: Union[Metadata, None] = None,
    measure: Literal["mean", "slope", "auc", "change"] = "mean",
    baseline: Union[float, None] = None,
) -> Result:
    """One Number per Subject.

    For repeated measures: reduces each subject's samples to one number (the mean, the slope over time,
    the area under the curve, or the change from baseline), so that an ordinary test of one value per
    subject can follow, such as `alpha_wilcoxon()` or `alpha_ttest()`. This is the "summary measures"
    analysis of serial measurements (Matthews et al. 1990), the safest repeated-measures analysis for
    small studies.

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The values: a numeric vector with one value per sample (such as from `alpha_div()`), or a matrix
        or data frame with a row per sample and a column per metric (such as `sapply(["shannon",
        "observed"], alpha_div, counts = counts)`).
    subjects : name of a column of the metadata, or one value per sample
        The subject of each sample: whatever was sampled repeatedly (a person, a mouse, a plot of soil,
        a bioreactor). Required, but with `mieco.options.key_defaults` on, a Dataset's `keys["subject"]`
        when left out.
    states : name of a column of the metadata, or one value per sample, default None
        The time of each sample, as a number (days, weeks, or visit numbers): one value per sample, or
        the name of a column of `data`. `None`: Only for `measure="mean"`; the other measures need the
        times. With `mieco.options.key_defaults` on, a Dataset's `keys["time"]` when left out.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, holding `subjects` and `states` when
        they are column names. `None`: No metadata: variables are given as values, one per sample, not
        as column names.
    measure : {"mean", "slope", "auc", "change"}, default "mean"
        The number each subject gets, from its own samples: `"mean"` (the default): the average of its
        values.
    baseline : float, default None
        For `measure="change"`: the time point to measure change from, one of the values of `states`.
        `None` (the default) for each subject's own first time point.

    Returns
    -------
    Result
        What the function gives, as R has it.

        A data frame with a row per subject, its row names the subjects (in the order of their factor
        levels, or sorted). Its columns:

        - The subject: named as the column of `data` that `subjects` names, else `subject`.
        - Every other column of `data` that has a single value within each subject (such as its group,
          sex or treatment), except `states`'s.
        - `n_samples`: the number of the subject's samples.
        - One column per metric of `x` (named as `x`'s columns, or for a vector, its variable name): the
          subject's summary.

        A subject that has too few values for `measure` gets `NA`, with a warning: `"slope"` and `"auc"`
        need two or more time points, and `"change"` a value at `baseline` and at a later time point.
        Attributes: `measure`, and `baseline` when given.

    References
    ----------
    Matthews, J. N. S., Altman, D. G., Campbell, M. J., & Royston, P. (1990). Analysis of serial
    measurements in medical research. *BMJ*, 300, 230-235. https://doi.org/10.1136/bmj.300.6719.230

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.subject_summary(adiv, subjects="subject", states="day", data=study, measure="slope")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/subject_summary.html
    """


@native
def volatility(
    x: Union[Samples, str, Values],
    subjects: Samples = DEFAULT,
    states: Samples = DEFAULT,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    conf_level: float = 0.95,
    n_bootstraps: int = 1000,
    seed: int = 0,
    split: Union[Samples, None] = None,
) -> Result:
    """Volatility of a Variable Over Time.

    The numbers behind q2-longitudinal's volatility chart (a control chart of a variable over time), and
    the chart itself with `plot()`: each group's mean at each state with a bootstrap confidence
    interval, global control limits (the mean ± 2 and 3 standard deviations over all the samples), and
    each subject's trajectory.

    Parameters
    ----------
    x : name of a column of the metadata, or one value per sample or str or array
        The variable: a numeric vector with one value per sample (such as an `alpha_div()` result), or
        the name of a numeric column of `data`.
    subjects : name of a column of the metadata, or one value per sample
        Optional: the subject of each sample, for the trajectories (q2's `individual_id_column`), given
        as `x` is. Required, but with `mieco.options.key_defaults` on, a Dataset's `keys["subject"]`
        when left out.
    states : name of a column of the metadata, or one value per sample
        The time point of each sample, as a number (days, weeks, or visit numbers): given as `x` is
        (q2's `state_column`). Required, but with `mieco.options.key_defaults` on, a Dataset's
        `keys["time"]` when left out.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: the group of each sample (q2's `default_group_column`), given as `x` is: a mean line
        per group. `None`: one group of every sample.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding the columns named in
        `x`, `subjects`, `states` and `groups`. `None`: No metadata: variables are given as values, one
        per sample, not as column names.
    conf_level : float, default 0.95
        The confidence level of the intervals: a number strictly between 0 and 1. Above 0 and below 1.
    n_bootstraps : int, default 1000
        The number of bootstrap resamples for each interval. At least 1 and at most 1e+07.
    seed : int, default 0
        An integer seed for the bootstrap resamples.
    split : name of a column of the metadata, or one value per sample, default None
        To summarize the values separately within each level of a column of `data` (each body site,
        say), on that level's samples alone: its name, or one value per sample. `None` (the default) for
        one analysis of all the samples.

    Returns
    -------
    Result
        Of kind `volatility`. Its tables, for `to_frame()`: `"means"`, `"trajectories"`, `"global"`,
        `"levels"`.

        A list, a mieco result of kind `volatility`:

        - `means`: A data frame, one row per group and state (in the groups' order, then by state):
          `group`, `state`, `mean` (of the values that are not `NA`), `lower` and `upper` (the bootstrap
          interval of the mean) and `n` (the number of values).
        - `global`: A named numeric vector over all the samples' values: `mean`, `sd` (the sample
          standard deviation, with n - 1; 0 for a single value, as Vega's), `lower_3sd`, `lower_2sd`,
          `upper_2sd` and `upper_3sd` (the mean ± 2 and 3 SDs).
        - `trajectories`: With `subjects`, a data frame of each sample (`sample`, `subject`, `group`,
          `state`, `value`), ordered by subject and state; else `None`.

        Attributes `conf_level` and `n_bootstraps` describe the intervals. `plot()` draws the control
        chart (`plot_volatility()`; see longitudinal_plots).

    References
    ----------
    Bokulich, N. A., Dillon, M. R., Zhang, Y., Rideout, J. R., Bolyen, E., Li, H., Albert, P. S., &
    Caporaso, J. G. (2018). q2-longitudinal: longitudinal and paired-sample analyses of microbiome data.
    *mSystems*, 3, e00219-18. https://doi.org/10.1128/mSystems.00219-18

    Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. Chapman & Hall.

    Satyanarayan, A., Russell, R., Hoffswell, J., & Heer, J. (2016). Reactive Vega: a streaming dataflow
    architecture for declarative interactive visualization. *IEEE Transactions on Visualization and
    Computer Graphics*, 22, 659--668. https://doi.org/10.1109/TVCG.2015.2467091

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.volatility(adiv, subjects="subject", states="day", data=study, n_bootstraps=20)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/volatility.html
    """
