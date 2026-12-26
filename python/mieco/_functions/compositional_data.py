# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Compositional Data."""

from __future__ import annotations

from typing import Literal, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Counts, Features

__all__ = [
    "phi_s",
    "rho_p",
    "vlr",
]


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
        of `pcoa()`.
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
        of `pcoa()`.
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
        of `pcoa()`.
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
