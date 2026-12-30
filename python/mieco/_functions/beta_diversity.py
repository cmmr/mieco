# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Beta Diversity."""

from __future__ import annotations

from typing import Any, Callable, Literal, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Counts, Distances, Metadata, Samples, Tree

__all__ = [
    "aitchison",
    "alt_gower",
    "beta_div",
    "beta_div_rarefied",
    "beta_partition",
    "beta_partition_multi",
    "bhattacharyya",
    "binomial_deviance",
    "bray",
    "bray_balanced",
    "bray_gradient",
    "canberra",
    "cao",
    "chao_jaccard",
    "chebyshev",
    "chisq_distance",
    "chord",
    "clark",
    "divergence",
    "euclidean",
    "generalized_unifrac",
    "gower",
    "hamming",
    "hellinger",
    "horn",
    "jaccard",
    "jaccard_nestedness",
    "jaccard_turnover",
    "jensen",
    "jsd",
    "kulczynski",
    "lorentzian",
    "mahalanobis_distance",
    "manhattan",
    "matusita",
    "minkowski",
    "morisita",
    "motyka",
    "mountford",
    "normalized_unifrac",
    "ochiai",
    "philr_distance",
    "psym_chisq",
    "raup_crick",
    "robust_aitchison",
    "soergel",
    "soergel_balanced",
    "soergel_gradient",
    "sorensen",
    "sorensen_nestedness",
    "sorensen_turnover",
    "squared_chisq",
    "squared_chord",
    "squared_euclidean",
    "topsoe",
    "unweighted_unifrac",
    "variance_adjusted_unifrac",
    "wave_hedges",
    "weighted_unifrac",
]


@native
def aitchison(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Aitchison distance.

    Calculates the Euclidean distance between centered log-ratio (CLR) transformed abundances.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*. Chapman & Hall, London.

    Aitchison, J. (1982). The statistical analysis of compositional data. *Journal of the Royal
    Statistical Society: Series B (Methodological)*, 44(2), 139-160.
    https://doi.org/10.1111/j.2517-6161.1982.tb01195.x

    Costea, P. I., Zeller, G., Sunagawa, S., & Bork, P. (2014). A fair comparison. *Nature Methods*,
    11(4), 359. https://doi.org/10.1038/nmeth.2897

    Gloor, G. B., Macklaim, J. M., Pawlowsky-Glahn, V., & Egozcue, J. J. (2017). Microbiome datasets are
    compositional: and this is not optional. *Frontiers in Microbiology*, 8, 2224.
    https://doi.org/10.3389/fmicb.2017.02224

    Kaul, A., Mandal, S., Davidov, O., & Peddada, S. D. (2017). Analysis of microbiome data in the
    presence of excess zeros. *Frontiers in Microbiology*, 8, 2114.
    https://doi.org/10.3389/fmicb.2017.02114

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.aitchison(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/aitchison.html
    """


@native
def alt_gower(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Alternative Gower distance.

    The mean absolute difference over the features found in either sample (Anderson et al. 2006),
    vegan's `"altGower"`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Anderson, M. J., Ellingsen, K. E., & McArdle, B. H. (2006). Multivariate dispersion as a measure of
    beta diversity. *Ecology Letters*, 9(6), 683-693. https://doi.org/10.1111/j.1461-0248.2006.00926.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.alt_gower(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alt_gower.html
    """


@native
def beta_div(
    counts: Counts,
    metric: str,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    power: float = 1.5,
    alpha: float = 0.5,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Beta Diversity Wrapper Function.

    Beta Diversity Wrapper Function

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    metric : str
        The name of a beta diversity metric.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    power : float, default 1.5
        Only used when `metric="minkowski"`. Above 0.
    alpha : float, default 0.5
        Only used when `metric="generalized_unifrac"`. At least 0 and at most 1.
    tree : Result, Newick text or a path, or Dataset, default None
        Only used by phylogeny-aware metrics. `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        `weighted_beta_mpd()` and `weighted_beta_mntd()` only: dissimilarities among the taxa, instead
        of `tree` (see `beta_mpd()`). `None`: The features' distances come from `tree`.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object with one distance per pair of samples (the packed lower
        triangle), labelled with the sample names, as `stats::dist()` returns. It is a mieco result of
        kind `dist`, with class `["mieco", "dist"]`, so that `plot()` draws it as a heatmap (see
        dist_plots); every function for `dist` objects, such as `as.matrix()`, works on it as before.
        Each metric's own function, such as `bray()`, returns the same. A distance is missing when one
        of its samples has a missing count: `NA`, or `NaN` where counts of the two are `NaN` and none is
        `NA`.

        Besides `dist`'s `Size`, `Labels`, `Diag` and `Upper`, it has attributes `method`, the metric's
        ID (such as `"bray"`), as `stats::dist()` sets it; with `clust`, `order` (see `clust`); and
        `.mieco`, which holds its title, the metric's display name (such as `"Bray-Curtis
        Dissimilarity"`), which ordinations and tests of the matrix name in theirs; its `norm`, when one
        was given; and with `clust`, the clustering method.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.beta_div(study, metric="bray")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_div.html
    """


@native
def beta_div_rarefied(
    counts: Counts,
    metric: str,
    depth: Union[int, Literal["auto"]] = "auto",
    times: int = 100,
    average: Literal["mean", "median", "medoid"] = "mean",
    sd: bool = False,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    power: float = 1.5,
    alpha: float = 0.5,
    tree: Union[Tree, None] = None,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Diversity Averaged over Repeated Rarefactions.

    Rarefy a count table many times, compute alpha or beta diversity from each rarefied table, and
    average the results. A single rarefaction throws reads away at random, so its diversity values carry
    sampling noise; averaging many keeps rarefaction's control for uneven sequencing depth and removes
    most of that noise. This is mothur's `dist.shared(subsample = T)`, vegan's `avgdist()`, and QIIME
    2's q2-boots.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features) of whole numbers.
    metric : str
        The name of a diversity metric: for `beta_div_rarefied()`, one of `beta_div()`'s metrics, such
        as `"bray"`; for `alpha_div_rarefied()`, one of `alpha_div()`'s, such as `"shannon"`.
    depth : int or "auto", default "auto"
        The number of observations to rarefy every sample to: a single whole number of at least 1.
        `"auto"` chooses the depth as `rarefy()` does: the smallest that keeps 10% of the observations
        (see "Choosing the depth"). At least 1.
    times : int, default 100
        The number of rarefactions to average, a whole number of at least 1. At least 1 and at most
        1e+06.
    average : {"mean", "median", "medoid"}, default "mean"
        How the rarefactions' values are combined: `"mean"` (the default), `"median"`, or for
        `beta_div_rarefied()` only, `"medoid"`.
    sd : bool, default False
        Also return the standard deviation of each value over the `times` rarefactions, as attribute
        `sd`.
    margin : {1, 2}, default 1
        The margin containing samples: `1` if samples are rows, `2` if samples are columns.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    power : float, default 1.5
        Only used when `metric="minkowski"`. Above 0.
    alpha : float, default 0.5
        Only used when `metric="generalized_unifrac"`. At least 0 and at most 1.
    tree : Result, Newick text or a path, or Dataset, default None
        Only used by phylogeny-aware metrics. `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    pairs : int or bool or function of two positions, or several, default None
        Which pairs of samples to compute distances for, as in `beta_div()`: indexes into the distance
        matrix of the samples that are kept (not dropped for having fewer than `depth` observations), as
        with `beta_div(rarefy(counts, depth), metric, pairs = pairs)`. `None`: Default: `None` (all
        pairs). At least 1.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the samples (rows and columns) before returning the distance matrix:
        `None` (the default) or `False` to keep them in their input order, or one of `stats::hclust()`'s
        linkage methods, `"average"` (UPGMA), `"complete"`, `"single"`, `"ward.D"`, `"ward.D2"`,
        `"mcquitty"` (WPGMA), `"median"` or `"centroid"`, or `"pcoa"` to order them along the first axis
        of `pcoa()` (those at one place on it, and all of them when every distance is the same, stay in
        their input order).
    seed : int, default 0
        An integer seed for the rarefactions: iteration t uses `seed + t - 1`, as `rarefy(times = )`
        does.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        `beta_div_rarefied()`: a distance matrix (a mieco result of kind `dist`, of class `["mieco",
        "dist"]`) over the kept samples, as `beta_div()` returns, with attribute `method` (the metric's
        ID). Its title (in its `.mieco` attribute; see mieco) names the metric and the rarefactions,
        such as `"Bray-Curtis Dissimilarity (rarefied 100×)"`, so ordinations and tests of it are titled
        after it. Further attributes:

        - `depth`: the depth every sample was rarefied to.
        - `dropped`: the names (or, without names, the positions) of the samples dropped for having
          fewer than `depth` observations; empty if none.
        - `sd` (with `sd=True`): the standard deviations, a distance matrix over the same samples, in
          the same order.
        - `medoid` (with `average="medoid"`): the iteration t whose distance matrix was returned.
        - `order` (with `clust`): see `beta_div()`.

        `alpha_div_rarefied()`: a named numeric vector over the kept samples, a mieco result of kind
        `alpha`, as `alpha_div()` returns (see mieco_alpha). Its title names the metric and the
        rarefactions, such as `"Shannon Diversity Index (rarefied 100×)"`, so tests of it are titled
        after it. Further attributes: `depth`, `dropped`, and with `sd=True`, `sd` (a named numeric
        vector).

    References
    ----------
    Raspet, I., Gehret, E., Herman, C., Meilander, J., Manley, A., Simard, A., Bolyen, E., & Caporaso,
    J. G. (2025). Facilitating bootstrapped and rarefaction-based microbiome diversity analysis with
    q2-boots. *F1000Research*, 14, 87. https://doi.org/10.12688/f1000research.156295.1

    Schloss, P. D. (2024). Rarefaction is currently the best approach to control for uneven sequencing
    effort in amplicon sequence analyses. *mSphere*, 9, e00354-23.
    https://doi.org/10.1128/msphere.00354-23

    Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA and other compositional data
    analysis methods at controlling for uneven sequencing effort. *mSystems*, 11, e00930-26.
    https://doi.org/10.1128/msystems.00930-26

    McMurdie, P. J., & Holmes, S. (2014). Waste not, want not: why rarefying microbiome data is
    inadmissible. *PLoS Computational Biology*, 10, e1003531.
    https://doi.org/10.1371/journal.pcbi.1003531

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.beta_div_rarefied(study, metric="bray", depth=1000, times=5)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rarefied_diversity.html
    """


@native
def beta_partition(
    counts: Counts,
    index: Literal["sorensen", "jaccard", "bray", "ruzicka"] = "sorensen",
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Partition beta diversity into turnover and nestedness.

    Baselga's partition of the dissimilarity between every pair of samples into turnover and nestedness
    (presence/absence), or into balanced variation and abundance gradients (abundances): all three
    distance matrices of one family, computed in one pass, as betapart's `beta.pair()` and
    `beta.pair.abund()` return them.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    index : {"sorensen", "jaccard", "bray", "ruzicka"}, default "sorensen"
        The family of dissimilarities, as betapart's `index.family`: `"sorensen"` (the default) or
        `"jaccard"`, of presence/absence, or `"bray"` (Bray-Curtis) or `"ruzicka"` (`"soergel"` is
        accepted too), of abundances.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Only for `index="bray"` or `"ruzicka"`.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the samples, as for any metric (see `beta_div()`): the samples are
        ordered by the clustering of the total dissimilarity, and all three matrices are put in that
        order, so that they stay aligned. `None` (the default) keeps the input order.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To partition the dissimilarities separately within each level of a column of `data` (each body
        site, say), on that level's samples alone: its name, or one value per sample. `None` (the
        default) for one analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `beta_partition`. Its tables, for `to_frame()`: `"pairs"`, `"levels"`.

        A list, a mieco result of kind `beta_partition`, with three distance matrices (mieco results of
        kind `dist`): `turnover`, `nestedness` and `total` for the presence/absence indices, or
        `balanced`, `gradient` and `total` for the abundance indices. Attribute `index` is the family.
        `plot()` draws each pair's two components against each other with `plot_scatter()` (see
        beta_partition_plots).

    References
    ----------
    Baselga, A. (2010). Partitioning the turnover and nestedness components of beta diversity. *Global
    Ecology and Biogeography*, 19, 134-143. https://doi.org/10.1111/j.1466-8238.2009.00490.x

    Baselga, A. (2013). Separating the two components of abundance-based dissimilarity: balanced changes
    in abundance vs. abundance gradients. *Methods in Ecology and Evolution*, 4, 552-557.
    https://doi.org/10.1111/2041-210X.12029

    Baselga, A., & Orme, C. D. L. (2012). betapart: an R package for the study of beta diversity.
    *Methods in Ecology and Evolution*, 3, 808-812. https://doi.org/10.1111/j.2041-210X.2012.00224.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.beta_partition(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_partition.html
    """


@native
def beta_partition_multi(
    counts: Counts,
    index: Literal["sorensen", "jaccard", "bray", "ruzicka"] = "sorensen",
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    n_sites: Union[int, None] = None,
    n_draws: int = 100,
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Multiple-site partition of beta diversity.

    Baselga's multiple-site dissimilarity of a whole set of samples, and its partition into turnover and
    nestedness (presence/absence) or balanced variation and abundance gradients (abundances), as
    betapart's `beta.multi()` and `beta.multi.abund()` compute them; and, with `n_sites`, the same for
    random subsets of a fixed number of samples, as `beta.sample()` and `beta.sample.abund()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    index : {"sorensen", "jaccard", "bray", "ruzicka"}, default "sorensen"
        The family of dissimilarities, as betapart's `index.family`: `"sorensen"` (the default) or
        `"jaccard"`, of presence/absence, or `"bray"` (Bray-Curtis) or `"ruzicka"` (`"soergel"` is
        accepted too), of abundances.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Only for `index="bray"` or `"ruzicka"`.
    n_sites : int, default None
        `None` (the default) for the values of all the samples only; or a number of samples (at least 2,
        at most the number of samples) to draw, without replacement, `n_draws` times (betapart's
        `sites`). At least 2.
    n_draws : int, default 100
        How many random subsets of `n_sites` samples to draw (betapart's `samples`). At least 1 and at
        most 1e+06.
    seed : int, default 0
        Random seed for the draws: any integer.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To partition the dissimilarity separately within each level of a column of `data` (each body
        site, say), on that level's samples alone: its name, or one value per sample. `None` (the
        default) for one analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `beta_partition_multi`. Its tables, for `to_frame()`: `"value"`, `"draws"`, `"levels"`.

        A list, a mieco result of kind `beta_partition_multi` that `plot_partition()` draws (see
        beta_partition_plots):

        - `value`: the three values of all the samples, named `turnover`, `nestedness` and `total` (or
          `balanced`, `gradient` and `total` for the abundance indices).
        - With `n_sites`: `draws`, a matrix of the three values (columns) of each draw (rows); and
          `mean` and `sd`, their means and standard deviations.

        Attributes: `index`, the family; `n_samples`, the number of samples behind `value`; and with
        `n_sites`, `n_sites` and `n_draws`.

    References
    ----------
    Baselga, A. (2010). Partitioning the turnover and nestedness components of beta diversity. *Global
    Ecology and Biogeography*, 19, 134-143. https://doi.org/10.1111/j.1466-8238.2009.00490.x

    Baselga, A. (2012). The relationship between species replacement, dissimilarity derived from
    nestedness, and nestedness. *Global Ecology and Biogeography*, 21, 1223-1232.
    https://doi.org/10.1111/j.1466-8238.2011.00756.x

    Baselga, A. (2017). Partitioning abundance-based multiple-site dissimilarity into components:
    balanced variation in abundance and abundance gradients. *Methods in Ecology and Evolution*, 8,
    799-808. https://doi.org/10.1111/2041-210X.12693

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.beta_partition_multi(study, n_sites=10, n_draws=20)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_partition_multi.html
    """


@native
def bhattacharyya(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Bhattacharyya distance.

    Measures the similarity of two probability distributions.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Bhattacharyya, A. (1943). On a measure of divergence between two statistical populations defined by
    their probability distributions. *Bulletin of the Calcutta Mathematical Society*, 35, 99-109.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.bhattacharyya(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bhattacharyya.html
    """


@native
def binomial_deviance(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Binomial deviance dissimilarity.

    The deviance of a binomial model of each feature's split between two samples (Anderson & Millar
    2004).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Anderson, M. J., & Millar, R. B. (2004). Spatial variation and effects of habitat on temperate reef
    fish assemblages in northeastern New Zealand. *Journal of Experimental Marine Biology and Ecology*,
    305, 191-221. https://doi.org/10.1016/j.jembe.2003.12.011

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.binomial_deviance(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/binomial_deviance.html
    """


@native
def bray(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Bray-Curtis dissimilarity.

    A standard ecological metric quantifying the dissimilarity between communities.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Bray, J. R., & Curtis, J. T. (1957). An ordination of the upland forest communities of southern
    Wisconsin. *Ecological Monographs*, 27(4), 325-349. https://doi.org/10.2307/1942268

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.bray(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bray.html
    """


@native
def bray_balanced(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Bray-Curtis Balanced Variation.

    Baselga's partition of the Bray-Curtis and Ruzicka (Soergel) dissimilarities between two samples
    into **balanced variation** in abundance (some features gain what others lose) and **abundance
    gradients** (every feature is less abundant in one sample).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts first: `"none"` (the default, as betapart and abdiv), `"percent"`
        (relative abundances), `"chord"`, `"hellinger"`, `"binary"`, `"chisq"`, or a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`).
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2013). Separating the two components of abundance-based dissimilarity: balanced changes
    in abundance vs. abundance gradients. *Methods in Ecology and Evolution*, 4, 552-557.
    https://doi.org/10.1111/2041-210X.12029

    Baselga, A. (2017). Partitioning abundance-based multiple-site dissimilarity into components:
    balanced variation in abundance and abundance gradients. *Methods in Ecology and Evolution*, 8,
    799-808. https://doi.org/10.1111/2041-210X.12693

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.bray_balanced(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bray_balanced.html
    """


@native
def bray_gradient(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Bray-Curtis Abundance Gradient.

    Baselga's partition of the Bray-Curtis and Ruzicka (Soergel) dissimilarities between two samples
    into **balanced variation** in abundance (some features gain what others lose) and **abundance
    gradients** (every feature is less abundant in one sample).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts first: `"none"` (the default, as betapart and abdiv), `"percent"`
        (relative abundances), `"chord"`, `"hellinger"`, `"binary"`, `"chisq"`, or a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`).
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2013). Separating the two components of abundance-based dissimilarity: balanced changes
    in abundance vs. abundance gradients. *Methods in Ecology and Evolution*, 4, 552-557.
    https://doi.org/10.1111/2041-210X.12029

    Baselga, A. (2017). Partitioning abundance-based multiple-site dissimilarity into components:
    balanced variation in abundance and abundance gradients. *Methods in Ecology and Evolution*, 8,
    799-808. https://doi.org/10.1111/2041-210X.12693

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.bray_gradient(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bray_balanced.html
    """


@native
def canberra(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Canberra distance.

    A weighted version of the Manhattan distance, sensitive to differences when both values are small.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Lance, G. N., & Williams, W. T. (1966). Computer programs for hierarchical polythetic classification
    ("similarity analyses"). *The Computer Journal*, 9(1), 60-64. https://doi.org/10.1093/comjnl/9.1.60

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.canberra(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/canberra.html
    """


@native
def cao(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Cao dissimilarity (CYd).

    The Cao (CY) index of dissimilarity (Cao et al. 1997), for counts.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cao, Y., Williams, W. P., & Bark, A. W. (1997). Similarity measure bias in river benthic Aufwuchs
    community analysis. *Water Environment Research*, 69, 95-106.
    https://doi.org/10.2175/106143097X125227

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.cao(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/cao.html
    """


@native
def chao_jaccard(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Chao-Jaccard dissimilarity.

    Chao et al.'s (2005) abundance-based Jaccard dissimilarity, which estimates the shares of
    individuals that belong to shared species, including shared species not seen.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Chao, A., Chazdon, R. L., Colwell, R. K., & Shen, T.-J. (2005). A new statistical approach for
    assessing similarity of species composition with incidence and abundance data. *Ecology Letters*, 8,
    148-159. https://doi.org/10.1111/j.1461-0248.2004.00707.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.chao_jaccard(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/chao_jaccard.html
    """


@native
def chebyshev(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Chebyshev distance.

    The maximum difference between any single feature across two samples.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cantrell, C. D. (2000). Modern mathematical methods for physicists and engineers. Cambridge
    University Press.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.chebyshev(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/chebyshev.html
    """


@native
def chisq_distance(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Chi-square distance.

    The Euclidean distance after the chi-square transformation: the distance that correspondence
    analysis (`ca()`) preserves.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Legendre, P., & Gallagher, E. D. (2001). Ecologically meaningful transformations for ordination of
    species data. *Oecologia*, 129(2), 271-280. https://doi.org/10.1007/s004420100716

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.chisq_distance(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/chisq_distance.html
    """


@native
def chord(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Chord distance.

    Euclidean distance between normalized vectors.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Orlóci, L. (1967). An agglomerative method for classification of plant communities. *Journal of
    Ecology*, 55(1), 193-206. https://doi.org/10.2307/2257725

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.chord(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/chord.html
    """


@native
def clark(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Clark's divergence distance.

    Also known as the coefficient of divergence.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Clark, P. J. (1952). An extension of the coefficient of divergence for use with multiple characters.
    *Copeia*, 1952(2), 61-64. https://doi.org/10.2307/1438598

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.clark(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/clark.html
    """


@native
def divergence(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Divergence.

    A probabilistic divergence metric.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cha, S.-H. (2007). Comprehensive survey on distance/similarity measures between probability density
    functions. *International Journal of Mathematical Models and Methods in Applied Sciences*, 1(4),
    300–307.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.divergence(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/divergence.html
    """


@native
def euclidean(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Euclidean distance.

    The straight-line distance between two points in multidimensional space.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.euclidean(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/euclidean.html
    """


@native
def generalized_unifrac(
    counts: Counts,
    tree: Union[Tree, None] = None,
    alpha: float = 0.5,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Generalized UniFrac (GUniFrac).

    A unified UniFrac distance that balances the weight of abundant and rare lineages.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    alpha : float, default 0.5
        How much weight to give to relative abundances; a value between 0 and 1, inclusive. At least 0
        and at most 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Chen, J., Bittinger, K., Charlson, E. S., Hoffmann, C., Lewis, J., Wu, G. D., ... & Li, H. (2012).
    Associating microbiome composition with environmental covariates using generalized UniFrac
    distances. *Bioinformatics*, 28(16), 2106-2113. https://doi.org/10.1093/bioinformatics/bts342

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.generalized_unifrac(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/generalized_unifrac.html
    """


@native
def gower(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Gower distance.

    A distance metric that normalizes differences by the range of the feature.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Gower, J. C. (1971). A general coefficient of similarity and some of its properties. *Biometrics*,
    27(4), 857-871. https://doi.org/10.2307/2528823

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.gower(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/gower.html
    """


@native
def hamming(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Hamming distance.

    Measures the minimum number of substitutions required to change one string into the other.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Hamming, R. W. (1950). Error detecting and error correcting codes. *Bell System Technical Journal*,
    29(2), 147-160. https://doi.org/10.1002/j.1538-7305.1950.tb00463.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.hamming(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/hamming.html
    """


@native
def hellinger(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Hellinger distance.

    A distance metric related to the Bhattacharyya distance, often used for community data with many
    zeros.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Rao, C. R. (1995). A review of canonical coordinates and an alternative to correspondence analysis
    using Hellinger distance. *Qüestiió*, 19, 23-63.

    Hellinger, E. (1909). Neue Begründung der Theorie quadratischer Formen von unendlichvielen
    Veränderlichen. *Journal für die reine und angewandte Mathematik*, 136, 210–271.
    https://doi.org/10.1515/crll.1909.136.210

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.hellinger(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/hellinger.html
    """


@native
def horn(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Horn-Morisita dissimilarity.

    A similarity index based on Simpson's diversity index, suitable for abundance data.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Horn, H. S. (1966). Measurement of "overlap" in comparative ecological studies. *The American
    Naturalist*, 100(914), 419-424. https://doi.org/10.1086/282436

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.horn(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/horn.html
    """


@native
def jaccard(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Jaccard distance.

    Measures dissimilarity between sample sets.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Jaccard, P. (1912). The distribution of the flora in the alpine zone. *New Phytologist*, 11(2),
    37-50. https://doi.org/10.1111/j.1469-8137.1912.tb05611.x

    Jaccard, P. (1908). Nouvelles recherches sur la distribution florale. *Bulletin de la Societe
    Vaudoise des Sciences Naturelles*, 44(163), 223-270. https://doi.org/10.5169/seals-268384

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.jaccard(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/jaccard.html
    """


@native
def jaccard_nestedness(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Jaccard Nestedness.

    Baselga's partition of the Sorensen and Jaccard dissimilarities between two samples into
    **turnover** (features replaced by others) and **nestedness-resultant** dissimilarity (one sample
    holding a subset of the other's features).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2010). Partitioning the turnover and nestedness components of beta diversity. *Global
    Ecology and Biogeography*, 19, 134-143. https://doi.org/10.1111/j.1466-8238.2009.00490.x

    Baselga, A. (2012). The relationship between species replacement, dissimilarity derived from
    nestedness, and nestedness. *Global Ecology and Biogeography*, 21, 1223-1232.
    https://doi.org/10.1111/j.1466-8238.2011.00756.x

    Lennon, J. J., Koleff, P., Greenwood, J. J. D., & Gaston, K. J. (2001). The geographical structure
    of British bird distributions: diversity, spatial turnover and scale. *Journal of Animal Ecology*,
    70, 966-979. https://doi.org/10.1046/j.0021-8790.2001.00563.x

    Podani, J., & Schmera, D. (2011). A new conceptual and methodological framework for exploring and
    explaining pattern in presence-absence data. *Oikos*, 120, 1625-1638.
    https://doi.org/10.1111/j.1600-0706.2011.19451.x

    Carvalho, J. C., Cardoso, P., & Gomes, P. (2012). Determining the relative roles of species
    replacement and species richness differences in generating beta-diversity patterns. *Global Ecology
    and Biogeography*, 21, 760-771. https://doi.org/10.1111/j.1466-8238.2011.00694.x

    Baselga, A., & Leprieur, F. (2015). Comparing methods to separate components of beta diversity.
    *Methods in Ecology and Evolution*, 6, 1069-1079. https://doi.org/10.1111/2041-210X.12388

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.jaccard_nestedness(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/sorensen_turnover.html
    """


@native
def jaccard_turnover(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Jaccard Turnover.

    Baselga's partition of the Sorensen and Jaccard dissimilarities between two samples into
    **turnover** (features replaced by others) and **nestedness-resultant** dissimilarity (one sample
    holding a subset of the other's features).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2010). Partitioning the turnover and nestedness components of beta diversity. *Global
    Ecology and Biogeography*, 19, 134-143. https://doi.org/10.1111/j.1466-8238.2009.00490.x

    Baselga, A. (2012). The relationship between species replacement, dissimilarity derived from
    nestedness, and nestedness. *Global Ecology and Biogeography*, 21, 1223-1232.
    https://doi.org/10.1111/j.1466-8238.2011.00756.x

    Lennon, J. J., Koleff, P., Greenwood, J. J. D., & Gaston, K. J. (2001). The geographical structure
    of British bird distributions: diversity, spatial turnover and scale. *Journal of Animal Ecology*,
    70, 966-979. https://doi.org/10.1046/j.0021-8790.2001.00563.x

    Podani, J., & Schmera, D. (2011). A new conceptual and methodological framework for exploring and
    explaining pattern in presence-absence data. *Oikos*, 120, 1625-1638.
    https://doi.org/10.1111/j.1600-0706.2011.19451.x

    Carvalho, J. C., Cardoso, P., & Gomes, P. (2012). Determining the relative roles of species
    replacement and species richness differences in generating beta-diversity patterns. *Global Ecology
    and Biogeography*, 21, 760-771. https://doi.org/10.1111/j.1466-8238.2011.00694.x

    Baselga, A., & Leprieur, F. (2015). Comparing methods to separate components of beta diversity.
    *Methods in Ecology and Evolution*, 6, 1069-1079. https://doi.org/10.1111/2041-210X.12388

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.jaccard_turnover(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/sorensen_turnover.html
    """


@native
def jensen(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Jensen-Shannon distance.

    The square root of the Jensen-Shannon divergence.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Endres, D. M., & Schindelin, J. E. (2003). A new metric for probability distributions. *IEEE
    Transactions on Information Theory*, 49(7), 1858-1860. https://doi.org/10.1109/TIT.2003.813506

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.jensen(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/jensen.html
    """


@native
def jsd(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Jensen-Shannon divergence (JSD).

    A symmetrized and smoothed version of the Kullback-Leibler divergence.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Lin, J. (1991). Divergence measures based on the Shannon entropy. *IEEE Transactions on Information
    Theory*, 37(1), 145-151. https://doi.org/10.1109/18.61115

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.jsd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/jsd.html
    """


@native
def kulczynski(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Kulczynski dissimilarity.

    The quantitative Kulczynski dissimilarity: one minus the mean of the shares of each sample's total
    that the two samples have in common.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Kulczynski, S. (1927). Die Pflanzenassoziationen der Pieninen. *Bulletin International de l'Academie
    Polonaise des Sciences et des Lettres, Classe des Sciences Mathematiques et Naturelles, Serie B*,
    Suppl. II, 57-203.

    Faith, D. P., Minchin, P. R., & Belbin, L. (1987). Compositional dissimilarity as a robust measure
    of ecological distance. *Vegetatio*, 69, 57-68. https://doi.org/10.1007/BF00038687

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.kulczynski(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/kulczynski.html
    """


@native
def lorentzian(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Lorentzian distance.

    A log-based distance metric that is robust to outliers.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cha, S.-H. (2007). Comprehensive survey on distance/similarity measures between probability density
    functions. *International Journal of Mathematical Models and Methods in Applied Sciences*, 1(4),
    300–307.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.lorentzian(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/lorentzian.html
    """


@native
def mahalanobis_distance(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Mahalanobis distance.

    The Euclidean distance after the features are centred, scaled to unit variance, and decorrelated:
    distances that account for the features' covariance.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "chord", "hellinger", "binary", "log", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Mahalanobis, P. C. (1936). On the generalized distance in statistics. *Proceedings of the National
    Institute of Sciences of India*, 2, 49-55.

    Mardia, K. V., Kent, J. T., & Bibby, J. M. (1979). *Multivariate Analysis*. Academic Press.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mahalanobis_distance(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mahalanobis_distance.html
    """


@native
def manhattan(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Manhattan distance.

    The sum of absolute differences, also known as the taxicab geometry.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Krause, E. F. (1987). Taxicab geometry: An adventure in non-Euclidean geometry. Dover Publications.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.manhattan(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/manhattan.html
    """


@native
def matusita(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Matusita distance.

    A distance measure closely related to the Hellinger distance.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Matusita, K. (1955). Decision rules, based on the distance, for problems of fit, two samples, and
    estimation. *The Annals of Mathematical Statistics*, 26(4), 631-640.
    https://doi.org/10.1214/aoms/1177728422

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.matusita(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/matusita.html
    """


@native
def minkowski(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    power: float = 1.5,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Minkowski distance.

    A generalized metric that includes Euclidean and Manhattan distance as special cases.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    power : float, default 1.5
        Scaling factor for the magnitude of differences between communities (p). Above 0.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Deza, M. M., & Deza, E. (2009). Encyclopedia of distances. Springer.

    Minkowski, H. (1896). *Geometrie der Zahlen*. Teubner.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.minkowski(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/minkowski.html
    """


@native
def morisita(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Morisita dissimilarity.

    A measure of overlap between samples that is independent of sample size. Requires integer counts.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Morisita, M. (1959). Measuring of interspecific association and similarity between communities.
    *Memoirs of the Faculty of Science, Kyushu University, Series E (Biology)*, 3, 65-80.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.morisita(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/morisita.html
    """


@native
def motyka(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Motyka dissimilarity.

    Also known as the Bray-Curtis dissimilarity when applied to abundance data, but formulated slightly
    differently.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Motyka, J. (1947). O celach i metodach badan geobotanicznych. *Annales Universitatis Mariae
    Curie-Sklodowska, Sectio C*, 3, 1-168.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.motyka(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/motyka.html
    """


@native
def mountford(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Mountford dissimilarity.

    Mountford's (1962) index of similarity, from Fisher's log-series, as a dissimilarity.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Mountford, M. D. (1962). An index of similarity and its application to classification problems. In
    P. W. Murphy (Ed.), *Progress in Soil Zoology* (pp. 43-50). Butterworths.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mountford(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mountford.html
    """


@native
def normalized_unifrac(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Normalized Weighted UniFrac.

    Weighted UniFrac normalized by the tree length to allow comparison between trees.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Lozupone, C. A., Hamady, M., Kelley, S. T., & Knight, R. (2007). Quantitative and qualitative beta
    diversity measures lead to different insights into factors that structure microbial communities.
    *Applied and Environmental Microbiology*, 73(5), 1576-1585. https://doi.org/10.1128/AEM.01996-06

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.normalized_unifrac(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/normalized_unifrac.html
    """


@native
def ochiai(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Otsuka-Ochiai dissimilarity.

    Also known as the cosine similarity for binary data.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Ochiai, A. (1957). Zoogeographic studies on the soleoid fishes found in Japan and its neighbouring
    regions. *Bulletin of the Japanese Society of Scientific Fisheries*, 22, 526-530.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ochiai(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ochiai.html
    """


@native
def philr_distance(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """PhILR Distance.

    Euclidean distances between samples' PhILR coordinates, with the weights that Silverman et al.
    (2017) recommend: a compositional, phylogenetic beta diversity.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts or proportions (samples × features, see `margin`), or an object of
        one of the types in Input Types.
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths, whose tips include every feature of `counts`, or `None` to
        use the tree inside `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or
        `counts.attrs["tree"]`).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a mieco result of kind `dist`, of class `["mieco", "dist"]`, as every metric
        function returns (see `beta_div()` and dist_plots). Its `d.attrs[".mieco"]$norm` records
        `"philr"` after what `counts` recorded: see mieco_norm.

    References
    ----------
    Silverman, J. D., Washburne, A. D., Mukherjee, S., & David, L. A. (2017). A phylogenetic transform
    enhances analysis of compositional microbiota data. *eLife*, 6, e21887.
    https://doi.org/10.7554/eLife.21887

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.philr_distance(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/philr_distance.html
    """


@native
def psym_chisq(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Probabilistic Symmetric Chi-Squared distance.

    A chi-squared based distance metric for comparing probability distributions.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cha, S.-H. (2007). Comprehensive survey on distance/similarity measures between probability density
    functions. *International Journal of Mathematical Models and Methods in Applied Sciences*, 1(4),
    300–307.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.psym_chisq(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/psym_chisq.html
    """


@native
def raup_crick(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Raup-Crick dissimilarity.

    The probability, under random placement of features, of the two samples sharing at least as many
    features as they do (Raup & Crick 1979): the analytic, presence/absence form of vegan's `vegdist()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Raup, D. M., & Crick, R. E. (1979). Measurement of faunal similarity in paleontology. *Journal of
    Paleontology*, 53, 1213-1227.

    Chase, J. M., Kraft, N. J. B., Smith, K. G., Vellend, M., & Inouye, B. D. (2011). Using null models
    to disentangle variation in community dissimilarity from variation in alpha-diversity. *Ecosphere*,
    2(2), art24. https://doi.org/10.1890/ES10-00117.1

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.raup_crick(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/raup_crick.html
    """


@native
def robust_aitchison(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Robust Aitchison distance.

    Calculates the pairwise Robust Aitchison distance for compositional data. This method is
    specifically engineered for sparse datasets - such as microbiome OTU/ASV tables - by calculating
    distances based only on observed positive abundances, avoiding the need for pseudo-counts.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi, A., Knight, R., & Zengler, K.
    (2019). A novel sparse compositional technique reveals microbial perturbations. *mSystems*, 4(1),
    e00016-19. https://doi.org/10.1128/mSystems.00016-19

    Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA and other compositional data
    analysis methods at controlling for uneven sequencing effort. *mSystems*, 11, e00930-26.
    https://doi.org/10.1128/msystems.00930-26

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.robust_aitchison(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/robust_aitchison.html
    """


@native
def soergel(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Soergel distance.

    A distance metric related to the Bray-Curtis and Jaccard indices.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cha, S.-H. (2007). Comprehensive survey on distance/similarity measures between probability density
    functions. *International Journal of Mathematical Models and Methods in Applied Sciences*, 1(4),
    300–307.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.soergel(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/soergel.html
    """


@native
def soergel_balanced(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Ruzicka Balanced Variation.

    Baselga's partition of the Bray-Curtis and Ruzicka (Soergel) dissimilarities between two samples
    into **balanced variation** in abundance (some features gain what others lose) and **abundance
    gradients** (every feature is less abundant in one sample).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts first: `"none"` (the default, as betapart and abdiv), `"percent"`
        (relative abundances), `"chord"`, `"hellinger"`, `"binary"`, `"chisq"`, or a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`).
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2013). Separating the two components of abundance-based dissimilarity: balanced changes
    in abundance vs. abundance gradients. *Methods in Ecology and Evolution*, 4, 552-557.
    https://doi.org/10.1111/2041-210X.12029

    Baselga, A. (2017). Partitioning abundance-based multiple-site dissimilarity into components:
    balanced variation in abundance and abundance gradients. *Methods in Ecology and Evolution*, 8,
    799-808. https://doi.org/10.1111/2041-210X.12693

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.soergel_balanced(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bray_balanced.html
    """


@native
def soergel_gradient(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Ruzicka Abundance Gradient.

    Baselga's partition of the Bray-Curtis and Ruzicka (Soergel) dissimilarities between two samples
    into **balanced variation** in abundance (some features gain what others lose) and **abundance
    gradients** (every feature is less abundant in one sample).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts first: `"none"` (the default, as betapart and abdiv), `"percent"`
        (relative abundances), `"chord"`, `"hellinger"`, `"binary"`, `"chisq"`, or a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`).
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2013). Separating the two components of abundance-based dissimilarity: balanced changes
    in abundance vs. abundance gradients. *Methods in Ecology and Evolution*, 4, 552-557.
    https://doi.org/10.1111/2041-210X.12029

    Baselga, A. (2017). Partitioning abundance-based multiple-site dissimilarity into components:
    balanced variation in abundance and abundance gradients. *Methods in Ecology and Evolution*, 8,
    799-808. https://doi.org/10.1111/2041-210X.12693

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.soergel_gradient(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bray_balanced.html
    """


@native
def sorensen(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Dice-Sorensen dissimilarity.

    A statistic used for comparing the similarity of two samples.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Sørensen, T. (1948). A method of establishing groups of equal amplitude in plant sociology based on
    similarity of species content. *Kongelige Danske Videnskabernes Selskab, Biologiske Skrifter*, 5,
    1-34.

    Dice, L. R. (1945). Measures of the amount of ecologic association between species. *Ecology*,
    26(3), 297–302. https://doi.org/10.2307/1932409

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.sorensen(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/sorensen.html
    """


@native
def sorensen_nestedness(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Sorensen Nestedness.

    Baselga's partition of the Sorensen and Jaccard dissimilarities between two samples into
    **turnover** (features replaced by others) and **nestedness-resultant** dissimilarity (one sample
    holding a subset of the other's features).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2010). Partitioning the turnover and nestedness components of beta diversity. *Global
    Ecology and Biogeography*, 19, 134-143. https://doi.org/10.1111/j.1466-8238.2009.00490.x

    Baselga, A. (2012). The relationship between species replacement, dissimilarity derived from
    nestedness, and nestedness. *Global Ecology and Biogeography*, 21, 1223-1232.
    https://doi.org/10.1111/j.1466-8238.2011.00756.x

    Lennon, J. J., Koleff, P., Greenwood, J. J. D., & Gaston, K. J. (2001). The geographical structure
    of British bird distributions: diversity, spatial turnover and scale. *Journal of Animal Ecology*,
    70, 966-979. https://doi.org/10.1046/j.0021-8790.2001.00563.x

    Podani, J., & Schmera, D. (2011). A new conceptual and methodological framework for exploring and
    explaining pattern in presence-absence data. *Oikos*, 120, 1625-1638.
    https://doi.org/10.1111/j.1600-0706.2011.19451.x

    Carvalho, J. C., Cardoso, P., & Gomes, P. (2012). Determining the relative roles of species
    replacement and species richness differences in generating beta-diversity patterns. *Global Ecology
    and Biogeography*, 21, 760-771. https://doi.org/10.1111/j.1466-8238.2011.00694.x

    Baselga, A., & Leprieur, F. (2015). Comparing methods to separate components of beta diversity.
    *Methods in Ecology and Evolution*, 6, 1069-1079. https://doi.org/10.1111/2041-210X.12388

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.sorensen_nestedness(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/sorensen_turnover.html
    """


@native
def sorensen_turnover(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Simpson Dissimilarity (Sorensen Turnover).

    Baselga's partition of the Sorensen and Jaccard dissimilarities between two samples into
    **turnover** (features replaced by others) and **nestedness-resultant** dissimilarity (one sample
    holding a subset of the other's features).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

        A distance matrix: a `dist` object of class `["mieco", "dist"]` (a mieco result of kind `dist`),
        as `beta_div()` returns.

    References
    ----------
    Baselga, A. (2010). Partitioning the turnover and nestedness components of beta diversity. *Global
    Ecology and Biogeography*, 19, 134-143. https://doi.org/10.1111/j.1466-8238.2009.00490.x

    Baselga, A. (2012). The relationship between species replacement, dissimilarity derived from
    nestedness, and nestedness. *Global Ecology and Biogeography*, 21, 1223-1232.
    https://doi.org/10.1111/j.1466-8238.2011.00756.x

    Lennon, J. J., Koleff, P., Greenwood, J. J. D., & Gaston, K. J. (2001). The geographical structure
    of British bird distributions: diversity, spatial turnover and scale. *Journal of Animal Ecology*,
    70, 966-979. https://doi.org/10.1046/j.0021-8790.2001.00563.x

    Podani, J., & Schmera, D. (2011). A new conceptual and methodological framework for exploring and
    explaining pattern in presence-absence data. *Oikos*, 120, 1625-1638.
    https://doi.org/10.1111/j.1600-0706.2011.19451.x

    Carvalho, J. C., Cardoso, P., & Gomes, P. (2012). Determining the relative roles of species
    replacement and species richness differences in generating beta-diversity patterns. *Global Ecology
    and Biogeography*, 21, 760-771. https://doi.org/10.1111/j.1466-8238.2011.00694.x

    Baselga, A., & Leprieur, F. (2015). Comparing methods to separate components of beta diversity.
    *Methods in Ecology and Evolution*, 6, 1069-1079. https://doi.org/10.1111/2041-210X.12388

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.sorensen_turnover(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/sorensen_turnover.html
    """


@native
def squared_chisq(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Squared Chi-Squared distance.

    The squared version of the Chi-Squared distance.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cha, S.-H. (2007). Comprehensive survey on distance/similarity measures between probability density
    functions. *International Journal of Mathematical Models and Methods in Applied Sciences*, 1(4),
    300–307.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.squared_chisq(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/squared_chisq.html
    """


@native
def squared_chord(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Squared Chord distance.

    The squared version of the Chord distance.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.squared_chord(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/squared_chord.html
    """


@native
def squared_euclidean(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Squared Euclidean distance.

    The squared Euclidean distance between two vectors.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.squared_euclidean(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/squared_euclidean.html
    """


@native
def topsoe(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Topsoe distance.

    A symmetric divergence measure based on the Jensen-Shannon divergence.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Topsoe, F. (2000). Some inequalities for information divergence and related measures of
    discrimination. *IEEE Transactions on Information Theory*, 46(4), 1602-1609.
    https://doi.org/10.1109/18.850703

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.topsoe(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/topsoe.html
    """


@native
def unweighted_unifrac(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Unweighted UniFrac.

    A phylogenetic distance metric that accounts for the presence/absence of lineages.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Lozupone, C., & Knight, R. (2005). UniFrac: a new phylogenetic method for comparing microbial
    communities. *Applied and Environmental Microbiology*, 71(12), 8228-8235.
    https://doi.org/10.1128/AEM.71.12.8228-8235.2005

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.unweighted_unifrac(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/unweighted_unifrac.html
    """


@native
def variance_adjusted_unifrac(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Variance-Adjusted Weighted UniFrac.

    A weighted UniFrac that adjusts for the expected variance of the metric.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Chang, Q., Luan, Y., & Sun, F. (2011). Variance adjusted weighted UniFrac: a powerful beta diversity
    measure for comparing communities based on phylogeny. *BMC Bioinformatics*, 12, 118.
    https://doi.org/10.1186/1471-2105-12-118

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.variance_adjusted_unifrac(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R:
    https://cmmr.github.io/mieco/reference/variance_adjusted_unifrac.html
    """


@native
def wave_hedges(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Wave Hedges distance.

    A distance metric derived from the Hedges' distance.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Cha, S.-H. (2007). Comprehensive survey on distance/similarity measures between probability density
    functions. *International Journal of Mathematical Models and Methods in Applied Sciences*, 1(4),
    300–307.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.wave_hedges(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/wave_hedges.html
    """


@native
def weighted_unifrac(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Weighted UniFrac.

    A phylogenetic distance metric that accounts for the relative abundance of lineages.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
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

    References
    ----------
    Lozupone, C. A., Hamady, M., Kelley, S. T., & Knight, R. (2007). Quantitative and qualitative beta
    diversity measures lead to different insights into factors that structure microbial communities.
    *Applied and Environmental Microbiology*, 73(5), 1576-1585. https://doi.org/10.1128/AEM.01996-06

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.weighted_unifrac(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/weighted_unifrac.html
    """
