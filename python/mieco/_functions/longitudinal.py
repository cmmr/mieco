# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Longitudinal."""

from __future__ import annotations

from typing import Literal, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Distances, Metadata, Samples, Values

__all__ = [
    "dysbiosis_score",
    "first_differences",
    "first_distances",
    "nmit",
    "volatility",
]


@native
def dysbiosis_score(
    dm: Distances,
    groups: Samples,
    control: Columns,
    data: Union[Metadata, None] = None,
    subjects: Union[Samples, None] = None,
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
        control's score leaves out only the control itself.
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
def first_differences(
    x: Union[Samples, str, Values, Counts],
    subjects: Samples,
    states: Samples,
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
        (q2's `individual_id_column`).
    states : name of a column of the metadata, or one value per sample
        The time point of each sample, as a number (days, weeks, or visit numbers): given as `subjects`
        is (q2's `state_column`).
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
    subjects: Samples,
    states: Samples,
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
        (q2's `individual_id_column`).
    states : name of a column of the metadata, or one value per sample
        The time point of each sample, as a number (days, weeks, or visit numbers): given as `subjects`
        is (q2's `state_column`).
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
    subjects: Samples,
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
        (q2's `individual_id_column`).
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
        `"average"`), or `"pcoa"`.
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
def volatility(
    x: Union[Samples, str, Values],
    subjects: Samples,
    states: Samples,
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
        as `x` is.
    states : name of a column of the metadata, or one value per sample
        The time point of each sample, as a number (days, weeks, or visit numbers): given as `x` is
        (q2's `state_column`).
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
        The number of bootstrap resamples for each interval. At least 1.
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
