# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Compositional Data."""

from __future__ import annotations

from typing import Literal, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Counts, Features

__all__ = [
    "balance",
    "log_ratio",
    "log_ratio_features",
    "phi_s",
    "rho_p",
    "variation_array",
    "vlr",
    "zero_pattern",
]


@native
def balance(
    counts: Counts,
    numerator: Features,
    denominator: Features,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
) -> Result:
    """Isometric Log-Ratio Balance.

    One value per sample: the balance between two groups of features, the scaled log ratio of their
    geometric means. This is an isometric log-ratio balance (Egozcue & Pawlowsky-Glahn 2005), not a
    balanced design.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    numerator : names or positions of features
        The features on the top and the bottom of the ratio, each given as feature names, (1-based)
        feature indices, or a logical vector with one value per feature.
    denominator : names or positions of features
        The features on the top and the bottom of the ratio, each given as feature names, (1-based)
        feature indices, or a logical vector with one value per feature.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value of `counts` before taking logs. `"auto"` (the default) adds nothing when
        `counts` has no zeros, else half the smallest value above zero, to two significant digits (0.5
        for counts), and says so (see mieco_conditions); `None` is the same. At least 0.

    Returns
    -------
    Result
        Of kind `log_ratio`.

        A numeric vector with one value per sample, in the order of `counts` and named after the samples
        (unnamed if they have no names), whatever the `margin`. Larger values mean relatively more of
        the numerator. Attributes:

        - `method`: `"balance"`.
        - `numerator`, `denominator`: the selected features' names (their indices when the features have
          no names), in the order of `counts`.
        - `pseudocount`: the pseudocount used (`0` for none).

        It is a mieco result of kind `log_ratio` (class `"mieco"`; see mieco), which gives it a short
        `print()` (a header naming the features, then the values) and a `plot()` by group or against a
        numeric variable (log_ratio_plots). Everything else treats it as a plain numeric vector
        (`is.numeric()` is `True`); subsetting (`x[1:5]`), `sort()`, and arithmetic or maths (`-x`, `x -
        mean(x)`, `abs(x)`) return a plain named vector without the attributes, which no longer describe
        the values.

    References
    ----------
    Egozcue, J. J., & Pawlowsky-Glahn, V. (2005). Groups of parts and their balances in compositional
    data analysis. *Mathematical Geology*, 37, 795–828. https://doi.org/10.1007/s11004-005-7381-9

    Rivera-Pinto, J., Egozcue, J. J., Pawlowsky-Glahn, V., et al. (2018). Balances: a new perspective
    for microbiome analysis. *mSystems*, 3, e00053-18.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.balance(
    ...     study, numerator=["Bifidobacterium", "Faecalibacterium"], denominator=["Bacteroides",
    ...     "Phocaeicola"]
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/balance.html
    """


@native
def log_ratio(
    counts: Counts,
    numerator: Features,
    denominator: Features,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
) -> Result:
    """Log Ratio of Summed Abundances.

    One value per sample: the log of the summed abundance of the `numerator` features over that of the
    `denominator` features, as Qurro plots it.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    numerator : names or positions of features
        The features on the top and the bottom of the ratio, each given as feature names, (1-based)
        feature indices, or a logical vector with one value per feature.
    denominator : names or positions of features
        The features on the top and the bottom of the ratio, each given as feature names, (1-based)
        feature indices, or a logical vector with one value per feature.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every selected value before summing, so r c is added to a numerator of r features.
        `"auto"` (the default; `None` is the same) adds nothing when every sample's numerator and
        denominator sum to more than 0 (a sum is positive unless all of its features are zero, so zeros
        in single features need no pseudocount here, unlike in `balance()`'s geometric means); otherwise
        it adds, to every sample, the other log-ratio functions' pseudocount: half the smallest value
        above zero of the whole table, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions). At least 0.

    Returns
    -------
    Result
        Of kind `log_ratio`.

        A numeric vector with one value per sample, in the order of `counts` and named after the samples
        (unnamed if they have no names), whatever the `margin`. Larger values mean relatively more of
        the numerator. Attributes:

        - `method`: `"log_ratio"`.
        - `numerator`, `denominator`: the selected features' names (their indices when the features have
          no names), in the order of `counts`.
        - `pseudocount`: the pseudocount used (`0` for none).

        It is a mieco result of kind `log_ratio` (class `"mieco"`; see mieco), which gives it a short
        `print()` (a header naming the features, then the values) and a `plot()` by group or against a
        numeric variable (log_ratio_plots). Everything else treats it as a plain numeric vector
        (`is.numeric()` is `True`); subsetting (`x[1:5]`), `sort()`, and arithmetic or maths (`-x`, `x -
        mean(x)`, `abs(x)`) return a plain named vector without the attributes, which no longer describe
        the values.

        The vector drops straight into metadata (`data$ratio <- log_ratio(...)`) and into any test or
        fit that takes a per-sample variable, such as `envfit()` or `mantel()`.

    References
    ----------
    Morton, J. T., Marotz, C., Washburne, A., et al. (2019). Establishing microbial composition
    measurement standards with reference frames. *Nature Communications*, 10, 2719.
    https://doi.org/10.1038/s41467-019-10656-5

    Fedarko, M. W., Martino, C., Morton, J. T., et al. (2020). Visualizing 'omic feature rankings and
    log-ratios using Qurro. *NAR Genomics and Bioinformatics*, 2, lqaa023.
    https://doi.org/10.1093/nargab/lqaa023

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.log_ratio(
    ...     study, numerator=["Bifidobacterium", "Faecalibacterium"], denominator=["Bacteroides",
    ...     "Phocaeicola"]
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/log_ratio.html
    """


@native
def log_ratio_features(
    x: Result,
    n: Union[int, Literal["auto"]] = "auto",
    covariate: Union[str, None] = None,
    axes: Union[int, str, Sequence[int], Sequence[str]] = 1,
) -> Result:
    """Features for a Log Ratio from a Ranking.

    The `n` highest- and `n` lowest-ranked features of a differential abundance result or of an
    ordination's loadings, as the `numerator` and `denominator` of `log_ratio()` or `balance()`: Qurro's
    "autoselection" (Fedarko et al. 2020), after the reference frames of Morton et al. (2019).

    Parameters
    ----------
    x : Result
        What ranks the features: a differential abundance result with a signed effect: from
        `dirmult_ttest()`, `ancombc()`, `ancombc2()`, `da_ttest()`, `da_wilcoxon()`, `da_lm()`, or
        `linda()` (any method whose `effect` column `list_da_tests()` names); its effect column ranks
        them; an ordination with feature loadings, such as `pca()`, `rpca()`, `rpca_phylo()` or `rda()`:
        the loadings on axis `axes` rank them; a numeric vector of effects, named after the features.
    n : int or "auto", default "auto"
        How many features on each side: a whole number of at least 1, with `2 * n` no more than the
        number of ranked features. `"auto"` takes 5, or, when fewer than 10 features are ranked, half of
        them (rounded down, at least 1). At least 1.
    covariate : str, default None
        For a model result (`ancombc()`, `ancombc2()`, `da_lm()`, `linda()`): which covariate's effects
        rank the features, as named in the result's `covariate` column. `None`: The covariate of the
        term of interest, else the first one.
    axes : int or str, or several, default 1
        For an ordination: which axis's loadings rank the features, one axis number. At least 1.

    Returns
    -------
    Result
        What the function gives, as R has it.

        A list of two vectors, `numerator` (the `n` features with the largest effects, largest first)
        and `denominator` (the `n` with the smallest, smallest first): feature names, or indices into
        the features when they have none. So `do.call(log_ratio, c(list(counts), sel))` is the log ratio
        of the top over the bottom of the ranking.

    References
    ----------
    Morton, J. T., Marotz, C., Washburne, A., et al. (2019). Establishing microbial composition
    measurement standards with reference frames. *Nature Communications*, 10, 2719.
    https://doi.org/10.1038/s41467-019-10656-5

    Fedarko, M. W., Martino, C., Morton, J. T., et al. (2020). Visualizing 'omic feature rankings and
    log-ratios using Qurro. *NAR Genomics and Bioinformatics*, 2, lqaa023.
    https://doi.org/10.1093/nargab/lqaa023

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> da = mieco.linda(study, formula="~ diet")
    >>> r = mieco.log_ratio_features(da)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/log_ratio_features.html
    """


@native
def phi_s(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    denominator: Union[Features, None] = None,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Symmetric Proportionality.

    The symmetric proportionality measure φ_s of Quinn et al. (2017), propr's `"phs"`: the variance of
    the log ratio of two features relative to that of their log product. `0` means perfectly
    proportional.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    denominator : names or positions of features, default None
        The reference that each feature's log abundance is taken relative to, for the variances
        var(z_i). `None` (the default) uses the centered log ratio (clr): each sample's geometric mean
        of all features, as propr's default `ivar="clr"`.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. At least 0.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the samples (rows and columns) before returning the distance matrix:
        `None` (the default) or `False` to keep them in their input order, or one of `stats::hclust()`'s
        linkage methods, `"average"` (UPGMA), `"complete"`, `"single"`, `"ward.D"`, `"ward.D2"`,
        `"mcquitty"` (WPGMA), `"median"` or `"centroid"`, or `"pcoa"` to order them along the first axis
        of `pcoa()` (those at one place on it, and all of them when every distance is the same, stay in
        their input order).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object over the features, as `rho_p()` returns, with `method` `"phi_s"`. It is a
        dissimilarity, so it can be given as `dm` to `pcoa()`, `dist_ord()` or `stats::hclust()`.

    References
    ----------
    Lovell, D., Pawlowsky-Glahn, V., Egozcue, J. J., Marguerat, S., & Bähler, J. (2015).
    Proportionality: a valid alternative to correlation for relative data. *PLoS Computational Biology*,
    11, e1004075. https://doi.org/10.1371/journal.pcbi.1004075

    Quinn, T. P., Richardson, M. F., Lovell, D., & Crowley, T. M. (2017). propr: an R-package for
    identifying proportionally abundant features using compositional data analysis. *Scientific
    Reports*, 7, 16252.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.phi_s(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/phi_s.html
    """


@native
def rho_p(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    denominator: Union[Features, None] = None,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Proportionality Correlation.

    The proportionality coefficient ρ_p of Erb & Notredame (2016), propr's default `"rho"`: a
    correlation-like measure of how close each pair of features is to keeping a constant ratio. `1`
    means perfectly proportional.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    denominator : names or positions of features, default None
        The reference that each feature's log abundance is taken relative to, for the variances
        var(z_i). `None` (the default) uses the centered log ratio (clr): each sample's geometric mean
        of all features, as propr's default `ivar="clr"`.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. At least 0.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the samples (rows and columns) before returning the distance matrix:
        `None` (the default) or `False` to keep them in their input order, or one of `stats::hclust()`'s
        linkage methods, `"average"` (UPGMA), `"complete"`, `"single"`, `"ward.D"`, `"ward.D2"`,
        `"mcquitty"` (WPGMA), `"median"` or `"centroid"`, or `"pcoa"` to order them along the first axis
        of `pcoa()` (those at one place on it, and all of them when every distance is the same, stay in
        their input order).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object over the features, as `vlr()` returns, with `method` `"rho_p"`.

        ρ_p is a **similarity** in a `dist` container: `as.matrix()` puts 0 on the diagonal, where ρ_p
        is 1, and it must not be given as `dm` to an ordination or test. `assoc_pairs()` lists the most
        proportional pairs, such as `assoc_pairs(rho, threshold = 0.7)`, and `as.matrix(rho) > 0.7`
        gives an adjacency matrix. For a dissimilarity, use `1 - rho_p(x)`, which is vlr_(ij) /
        (var(z_i) + var(z_j)).

    References
    ----------
    Erb, I., & Notredame, C. (2016). How should we measure proportionality on relative gene expression
    data? *Theory in Biosciences*, 135, 21–36.

    Lovell, D., Pawlowsky-Glahn, V., Egozcue, J. J., Marguerat, S., & Bähler, J. (2015).
    Proportionality: a valid alternative to correlation for relative data. *PLoS Computational Biology*,
    11, e1004075. https://doi.org/10.1371/journal.pcbi.1004075

    Quinn, T. P., Richardson, M. F., Lovell, D., & Crowley, T. M. (2017). propr: an R-package for
    identifying proportionally abundant features using compositional data analysis. *Scientific
    Reports*, 7, 16252.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.rho_p(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rho_p.html
    """


@native
def variation_array(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Variation Array.

    Aitchison's variation array, the standard first summary of a composition: for every pair of
    features, the variance of their log ratio (above the diagonal) and its mean (below), with each
    feature's share of the total variance. Small variances mark nearly proportional pairs.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. At least 0.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to reorder the features: `None` (the default) or `False` to keep their input
        order, or one of `stats::hclust()`'s linkage methods (`"average"`, `"complete"`, `"single"`,
        `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"`, `"centroid"`), or `"pcoa"` to order them
        along the first axis of `pcoa()`, each of the distances √(τ_ij).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `variation_array`. Its tables, for `to_frame()`: `"pairs"`, `"features"`.

        A D x D numeric matrix, a mieco result of kind `variation_array` (class `["mieco", "matrix",
        "array"]`; see mieco), with the features as its row and column names (their positions when
        `counts` has no feature names). Element `[i, j]` is

        - above the diagonal (i < j): τ_(ij), the variance of log(x_i / x_j), which is `vlr()`;
        - below the diagonal (i > j): ξ_(ij), the mean of log(x_i / x_j), **row over column**: positive
          when the row's feature is the more abundant, on average in log terms;
        - on the diagonal: `NA`.

        Attributes:

        - `clr_var`: each feature's clr variance, named;
        - `total_var`: the total variance, their sum;
        - `pseudocount`: the pseudocount added before taking logs (`0` for none);
        - `n`: the number of samples;
        - `order` (with `clust`): each feature's position in the input;
        - `method`: `"variation_array"`.

        Its `.mieco` attribute holds its title, `"Variation Array"`, and `clust`. `print()` shows the
        first 10 features and the total variance; `plot()` draws the array with `plot_heatmap()` (see
        variation_array_plots). Arithmetic, and subsetting with `[`, give a plain matrix.

    References
    ----------
    Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*. Chapman & Hall, London.

    Pawlowsky-Glahn, V., & Egozcue, J. J. (2011). Exploring compositional data with the CoDa-dendrogram.
    *Austrian Journal of Statistics*, 40, 103–113. https://doi.org/10.17713/ajs.v40i1&2.202

    Lovell, D., Pawlowsky-Glahn, V., Egozcue, J. J., Marguerat, S., & Bähler, J. (2015).
    Proportionality: a valid alternative to correlation for relative data. *PLoS Computational Biology*,
    11, e1004075. https://doi.org/10.1371/journal.pcbi.1004075

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.variation_array(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/variation_array.html
    """


@native
def vlr(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Variance of Log Ratios.

    How far each pair of features is from being proportional: the variance, across samples, of the log
    of their ratio. `0` means the two features keep exactly the same ratio in every sample.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. At least 0.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the samples (rows and columns) before returning the distance matrix:
        `None` (the default) or `False` to keep them in their input order, or one of `stats::hclust()`'s
        linkage methods, `"average"` (UPGMA), `"complete"`, `"single"`, `"ward.D"`, `"ward.D2"`,
        `"mcquitty"` (WPGMA), `"median"` or `"centroid"`, or `"pcoa"` to order them along the first axis
        of `pcoa()` (those at one place on it, and all of them when every distance is the same, stay in
        their input order).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `beta_div()` returns over
        samples), labelled with the feature names, a mieco result of kind `dist`, so that `plot()` draws
        it as a heatmap (see dist_plots). Besides `dist`'s `Size`, `Labels`, `Diag` and `Upper`, it has
        the attribute `method` (`"vlr"`), and with `clust`, `order`. Its title is `"Variance of Log
        Ratios"`, as `beta_div()`'s results have the metric's.

        It is a dissimilarity, so it can be given as `dm` to `pcoa()`, `dist_ord()` or `stats::hclust()`
        to ordinate or cluster the features. Use `as.matrix()` for the full D × D matrix.

    References
    ----------
    Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*. Chapman & Hall, London.

    Lovell, D., Pawlowsky-Glahn, V., Egozcue, J. J., Marguerat, S., & Bähler, J. (2015).
    Proportionality: a valid alternative to correlation for relative data. *PLoS Computational Biology*,
    11, e1004075. https://doi.org/10.1371/journal.pcbi.1004075

    Pearson, K. (1897). Mathematical contributions to the theory of evolution. On a form of spurious
    correlation which may arise when indices are used in the measurement of organs. *Proceedings of the
    Royal Society of London*, 60, 489–498.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.vlr(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/vlr.html
    """


@native
def zero_pattern(
    counts: Counts,
    margin: Literal[1, 2] = 1,
) -> Result:
    """Zero Patterns.

    Which combinations of zero features occur among the samples, how often each occurs, and how often
    each feature is zero: a look at the zeros before choosing a pseudocount or a `replace_zeros()`
    method.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.

    Returns
    -------
    Result
        Of kind `zero_pattern`. Its tables, for `to_frame()`: `"samples"`, `"patterns"`, `"features"`.

        An integer vector with one value per sample, its pattern's id, named by the samples, a mieco
        result of kind `zero_pattern`. Pattern 1 is the most frequent; patterns as frequent as each
        other are numbered by their first sample. Attributes:

        - `patterns`: a logical matrix, patterns × features, `True` where the feature is zero, with the
          ids as row names;
        - `n_samples`: the number of samples with each pattern;
        - `zeros`: each feature's proportion of samples where it is zero, named;
        - `n`, `D`: the numbers of samples and features.

        `print()` summarizes it, and `plot()` draws the patterns with `plot_heatmap()` (see
        zero_pattern_plots).

    References
    ----------
    Palarea-Albaladejo, J., & Martín-Fernández, J. A. (2015). zCompositions — R package for multivariate
    imputation of left-censored data under a compositional approach. *Chemometrics and Intelligent
    Laboratory Systems*, 143, 85–96. https://doi.org/10.1016/j.chemolab.2015.02.019

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.zero_pattern(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/zero_pattern.html
    """
