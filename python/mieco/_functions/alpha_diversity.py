# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Alpha Diversity."""

from __future__ import annotations

from typing import Literal, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Counts, Distances, Matrix, Metadata, Samples, Tree

__all__ = [
    "ace",
    "alpha_div",
    "alpha_div_rarefied",
    "berger",
    "brillouin",
    "bwpd",
    "chao1",
    "dominance",
    "faith",
    "fisher",
    "gini",
    "goods_coverage",
    "heip",
    "hill",
    "hill_extrapolation",
    "hill_phylo",
    "hill_standardize",
    "inv_simpson",
    "margalef",
    "mcintosh",
    "mcintosh_evenness",
    "menhinick",
    "observed",
    "pielou",
    "rarefaction_curve",
    "renyi",
    "shannon",
    "shannon_phylo",
    "simpson",
    "simpson_evenness",
    "species_accumulation",
    "species_pool",
    "species_pool_accumulation",
    "squares",
    "strong",
    "tsallis",
]


@native
def ace(
    counts: Counts,
    cutoff: int = 10,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Abundance-based Coverage Estimator (ACE).

    A non-parametric estimator of species richness that separates features into abundant and rare
    groups.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    cutoff : int, default 10
        The maximum number of observations to consider "rare". At least 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Chao, A., & Lee, S. M. (1992). Estimating the number of classes via sample coverage. *Journal of the
    American Statistical Association*, 87(417), 210-217. https://doi.org/10.1080/01621459.1992.10475194

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ace(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ace.html
    """


@native
def alpha_div(
    counts: Counts,
    metric: str,
    norm: str = "percent",
    cutoff: int = 10,
    digits: int = 3,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    q: float = 2,
    bias_corrected: bool = True,
    cpus: int = DEFAULT,
    taxa_dm: Union[Distances, None] = None,
    theta: float = 0.5,
) -> Result:
    """Alpha Diversity Wrapper Function.

    Alpha Diversity Wrapper Function

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    metric : str
        The name of an alpha diversity metric.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "percent"
        Normalize the incoming counts.
    cutoff : int, default 10
        The maximum number of observations to consider "rare". At least 1.
    digits : int, default 3
        Precision of the returned values, in number of decimal places. At least 0 and at most 10.
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples.
    q : float, default 2
        The order of a Hill number, or of Rényi's or Tsallis's entropy: a single number of at least 0,
        where `Inf` is allowed. At least 0.
    bias_corrected : bool, default True
        For Chao1 only: use the bias-corrected form (the default, as scikit-bio and QIIME 2), or the
        classic form when a sample has both singletons and doubletons (`False`).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
    taxa_dm : Result or square array, default None
        `weighted_mpd()` and `weighted_mntd()` only: dissimilarities among the taxa, instead of `tree`
        (see `mpd()`). `None`: The features' distances come from `tree`.
    theta : float, default 0.5
        The exponent of `bwpd()`'s balance weights: a single number between 0 and 1. At least 0 and at
        most 1.

    Returns
    -------
    Result
        Of kind `alpha`.

        A numeric vector, one value per sample, named by the samples. That of a sample with a missing
        count is missing too, by every metric that takes such a table: `NA`, or `NaN` where the count is
        `NaN` and no other `NA`. To compute several metrics, call `alpha_div()` once for each (see the
        examples).

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.alpha_div(study, metric="shannon")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_div.html
    """


@native
def alpha_div_rarefied(
    counts: Counts,
    metric: str,
    depth: Union[int, Literal["auto"]] = "auto",
    times: int = 100,
    average: Literal["mean", "median"] = "mean",
    sd: bool = False,
    cutoff: int = 10,
    digits: int = 3,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    q: float = 2,
    bias_corrected: bool = True,
    seed: int = 0,
    cpus: int = DEFAULT,
    theta: float = 0.5,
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
    average : {"mean", "median"}, default "mean"
        How the rarefactions' values are combined: `"mean"` (the default), `"median"`, or for
        `beta_div_rarefied()` only, `"medoid"`.
    sd : bool, default False
        Also return the standard deviation of each value over the `times` rarefactions, as attribute
        `sd`.
    cutoff : int, default 10
        The maximum number of observations to consider "rare". At least 1.
    digits : int, default 3
        Precision of the returned values, in number of decimal places. At least 0 and at most 10.
    tree : Result, Newick text or a path, or Dataset, default None
        Only used by phylogeny-aware metrics. `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples: `1` if samples are rows, `2` if samples are columns.
    q : float, default 2
        The order of a Hill number, or of Rényi's or Tsallis's entropy: a single number of at least 0,
        where `Inf` is allowed. At least 0.
    bias_corrected : bool, default True
        For Chao1 only: use the bias-corrected form (the default, as scikit-bio and QIIME 2), or the
        classic form when a sample has both singletons and doubletons (`False`).
    seed : int, default 0
        An integer seed for the rarefactions: iteration t uses `seed + t - 1`, as `rarefy(times = )`
        does.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
    theta : float, default 0.5
        The exponent of `bwpd()`'s balance weights: a single number between 0 and 1. At least 0 and at
        most 1.

    Returns
    -------
    Result
        Of kind `alpha`.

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
    >>> r = mieco.alpha_div_rarefied(study, metric="shannon", depth=1000, times=5)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rarefied_diversity.html
    """


@native
def berger(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Berger-Parker Index.

    A measure of the numerical importance of the most abundant species.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Berger, W. H., & Parker, F. L. (1970). Diversity of planktonic foraminifera in deep-sea sediments.
    *Science*, 168(3937), 1345-1347. https://doi.org/10.1126/science.168.3937.1345

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.berger(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/berger.html
    """


@native
def brillouin(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Brillouin Index.

    A diversity index derived from information theory, appropriate for fully censused communities.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Brillouin, L. (1956). Science and information theory. Academic Press.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.brillouin(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/brillouin.html
    """


@native
def bwpd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    theta: float = 0.5,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Balance-Weighted Phylogenetic Diversity (BWPD).

    McCoy & Matsen's (2013) abundance-weighted, unrooted phylogenetic diversity: each branch counts by
    how evenly the sample's abundance is split across it. It doesn't depend on where (or whether) the
    tree is rooted, and depends less on sequencing depth than Faith's PD, because rare features add
    little.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    theta : float, default 0.5
        How strongly the balance weights count: a single number between 0 and 1. At least 0 and at most
        1.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    McCoy, C. O., & Matsen, F. A. (2013). Abundance-weighted phylogenetic diversity measures distinguish
    microbial community states and are robust to sampling depth. *PeerJ*, 1, e157.
    https://doi.org/10.7717/peerj.157

    Pardi, F., & Goldman, N. (2007). Resource-aware taxon selection for maximizing phylogenetic
    diversity. *Systematic Biology*, 56(3), 431-444. https://doi.org/10.1080/10635150701411279

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.bwpd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bwpd.html
    """


@native
def chao1(
    counts: Counts,
    bias_corrected: bool = True,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Chao1 Richness Estimator.

    A non-parametric estimator of the lower bound of species richness.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    bias_corrected : bool, default True
        For Chao1 only: use the bias-corrected form (the default, as scikit-bio and QIIME 2), or the
        classic form when a sample has both singletons and doubletons (`False`).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Chao, A. (1984). Nonparametric estimation of the number of classes in a population. *Scandinavian
    Journal of Statistics*, 11, 265-270.

    Chao, A. (1987). Estimating the population size for capture-recapture data with unequal
    catchability. *Biometrics*, 43(4), 783-791. https://doi.org/10.2307/2531532

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.chao1(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/chao1.html
    """


@native
def dominance(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Simpson's Dominance Index.

    The probability that two entities taken at random (with replacement) are of the same type.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Simpson, E. H. (1949). Measurement of diversity. *Nature*, 163, 688.
    https://doi.org/10.1038/163688a0

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.dominance(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dominance.html
    """


@native
def faith(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Faith's Phylogenetic Diversity (PD).

    Calculates the sum of the branch lengths for all species present in a sample.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        `shannon_phylo()` and the UniFrac variants other than `weighted_unifrac()`, the result depends
        on where the tree is rooted; an unrooted tree (for example from FastTree) should be rooted
        first, e.g. with `root_midpoint()`, and gets a warning when its root isn't at the midpoint.
        `None`: Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its
        `tree` attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Faith, D. P. (1992). Conservation evaluation and phylogenetic diversity. *Biological Conservation*,
    61(1), 1-10. https://doi.org/10.1016/0006-3207(92)91201-3

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.faith(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/faith.html
    """


@native
def fisher(
    counts: Counts,
    digits: int = 3,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Fisher's Alpha.

    A parametric diversity index assuming species abundances follow a log-series distribution.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    digits : int, default 3
        Precision of the returned values, in number of decimal places. At least 0 and at most 10.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Fisher, R. A., Corbet, A. S., & Williams, C. B. (1943). The relation between the number of species
    and the number of individuals in a random sample of an animal population. *Journal of Animal
    Ecology*, 12, 42-58. https://doi.org/10.2307/1411

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.fisher(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/fisher.html
    """


@native
def gini(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Gini Index.

    The inequality of the features' abundances: 0 when all features of the table are equally abundant,
    approaching 1 when one feature has them all.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Gini, C. (1912). *Variabilità e mutabilità*. Cuppini, Bologna.

    Wittebolle, L., Marzorati, M., Clement, L., Balloi, A., Daffonchio, D., Heylen, K., De Vos, P.,
    Verstraete, W., & Boon, N. (2009). Initial community evenness favours functionality under selective
    stress. *Nature*, 458, 623-626. https://doi.org/10.1038/nature07840

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.gini(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/gini.html
    """


@native
def goods_coverage(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Good's Coverage.

    The estimated fraction of a community's individuals that belong to the features observed in the
    sample: a check that sequencing was deep enough.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Good, I. J. (1953). The population frequencies of species and the estimation of population
    parameters. *Biometrika*, 40, 237-264. https://doi.org/10.1093/biomet/40.3-4.237

    Chao, A., & Jost, L. (2012). Coverage-based rarefaction and extrapolation: standardizing samples by
    completeness rather than size. *Ecology*, 93, 2533-2547. https://doi.org/10.1890/11-1952.1

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.goods_coverage(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/goods_coverage.html
    """


@native
def heip(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Heip's Evenness.

    An evenness index derived from the exponential of Shannon's entropy.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Heip, C. (1974). A new index measuring evenness. *Journal of the Marine Biological Association of
    the UK*, 54, 555-557. https://doi.org/10.1017/S0025315400022736

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.heip(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/heip.html
    """


@native
def hill(
    counts: Counts,
    q: float = 2,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Hill Numbers.

    The effective number of species of order q: how many equally abundant features would give the same
    diversity.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    q : float, default 2
        The order of a Hill number, or of Rényi's or Tsallis's entropy: a single number of at least 0,
        where `Inf` is allowed. At least 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Hill, M. O. (1973). Diversity and evenness: a unifying notation and its consequences. *Ecology*, 54,
    427-432. https://doi.org/10.2307/1934352

    Jost, L. (2006). Entropy and diversity. *Oikos*, 113, 363-375.
    https://doi.org/10.1111/j.2006.0030-1299.14714.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.hill(study, q=1)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/hill.html
    """


@native
def hill_extrapolation(
    counts: Counts,
    q: Union[Literal[0, 1, 2], Sequence[Literal[0, 1, 2]]] = (0, 1, 2),
    incidence: bool = False,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    depths: Union[int, Sequence[int], None] = None,
    max_depth: Union[int, None] = None,
    n_depths: int = 40,
    n_bootstraps: int = 50,
    conf_level: float = 0.95,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Interpolated and extrapolated Hill numbers.

    Diversity grows with sequencing depth, so samples of unequal depth can't be compared directly.
    `hill_extrapolation()` gives each sample's Hill numbers of order q = 0, 1, 2 (richness, Shannon
    diversity and Simpson diversity) at a range of depths, by **rarefaction** (interpolation) below the
    sample's size and **extrapolation** above it, with the **sample coverage** at each depth and the
    **asymptotic** estimates (Chao et al. 2014), as `iNEXT::iNEXT()` does. `hill_standardize()` gives
    the Hill numbers of every sample at one common depth or, by default, one common coverage (as
    `iNEXT::estimateD()`): values that can be compared, and tested with `alpha_test()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features) of whole numbers.
    q : {0, 1, 2}, or several, default (0, 1, 2)
        The orders of the Hill numbers: any of `0` (richness), `1` (Shannon diversity) and `2` (Simpson
        diversity).
    incidence : bool, default False
        `False` (the default) for abundance data, each sample's observations; `True` for incidence data,
        each group of samples one assemblage and its samples the sampling units (see "Incidence data").
    groups : name of a column of the metadata, or one value per sample, default None
        With `incidence=True`: each sample's group, the assemblages. `None`: all samples in one group
        (`"all"`).
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata (matched to the samples by row name, else in order), when
        `groups` names one of its columns. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    depths : int, or several, default None
        The depths to compute the curves at, for every sample: whole numbers of at least 1 (numbers of
        samples, with `incidence=True`). `n_depths` depths from 1 to `max_depth` (see "The depths"). At
        least 1.
    max_depth : int, default None
        The largest depth: `None` (the default) for twice each sample's size, or a whole number for the
        same for all samples. At least 1.
    n_depths : int, default 40
        The number of depths in the default grid, a whole number of at least 2. At least 2 and at most
        1e+06.
    n_bootstraps : int, default 50
        The number of bootstrap replicates for the standard errors and intervals, a whole number; `0`
        for none. At least 0 and at most 1e+07.
    conf_level : float, default 0.95
        The confidence level of the intervals, between 0 and 1. Above 0 and below 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the bootstrap.
    split : name of a column of the metadata, or one value per sample, default None
        To estimate the curves separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `hill_extrapolation`. Its tables, for `to_frame()`: `"size"`, `"coverage"`,
        `"asymptotic"`, `"info"`, `"levels"`.

        `hill_extrapolation()`: a list, a mieco result of kind `hill_extrapolation` that `plot_curve()`
        draws (hill_extrapolation_plots), of four data frames, with attributes `conf_level`,
        `n_bootstraps` and `incidence` (`True` or `False`):

        - `size`: the curves by depth (iNEXT's `size_based`), with columns `sample`, `q`, `depth`,
          `method` (`"rarefaction"`, `"observed"` or `"extrapolation"`), `estimate`, `lower`, `upper`,
          `coverage`, `coverage_lower` and `coverage_upper`. Ordered by sample, `q` and depth.
        - `coverage`: the same curves by coverage (iNEXT's `coverage_based`): columns `sample`, `q`,
          `coverage`, `depth`, `method`, `estimate`, `lower` and `upper`. Each row has a `size` row's
          coverage, at the smallest depth that reaches it (coverage can be flat over a range of depths,
          which then gives one row); its interval is at that fixed coverage.
        - `asymptotic`: columns `sample`, `q`, `observed`, `estimate`, `se`, `lower` and `upper`
          (iNEXT's `AsyEst`).
        - `info`: columns `sample`, `n` (the size), `s_obs` (the richness), `coverage` (at the sample's
          size), and `f1` to `f10`, the numbers of features seen once to ten times (iNEXT's `DataInfo`).

        Without bootstrap (`n_bootstraps` of 0 or 1), the interval and `se` columns are `NA`. An empty
        sample has no rows in `size` and `coverage`, and `NA`s in `asymptotic` and `info` (with a
        warning).

        With `incidence=True`, the rows are by group: column `sample` is `group` and `depth` is `units`
        (the number of samples), and `info` has columns `group`, `units` (T), `incidences` (U), `s_obs`,
        `coverage` and `Q1` to `Q10`, the numbers of features found in one to ten samples (iNEXT's
        `DataInfo` for incidence data).

        `hill_standardize()`: a numeric matrix with one row per sample and one column per order (`q0`,
        `q1`, `q2`), a mieco result of kind `hill_standardize` (it prints a preview; `unclass()` gives
        the plain matrix), with attributes:

        - `lower`, `upper`: matrices of the interval limits (only with `n_bootstraps > 1`).
        - With `incidence=True`, the rows are groups, and the attribute `units` (each group's number of
          samples there) replaces `depth`, and `base` is `"units"` instead of `"depth"`.
        - `depth`, `coverage`: each sample's depth and coverage there (one of them is the common level;
          the depth can be fractional at a fixed coverage, and `Inf` at coverage 1).
        - `method`: each sample's `"rarefaction"`, `"observed"` or `"extrapolation"`.
        - `level` and `base` (`"coverage"` or `"depth"`): what was held equal.
        - `conf_level`, and `incidence` (`True` or `False`).

    References
    ----------
    Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H., Colwell, R. K., & Ellison, A. M.
    (2014). Rarefaction and extrapolation with Hill numbers: a framework for sampling and estimation in
    species diversity studies. *Ecological Monographs*, 84, 45--67. https://doi.org/10.1890/13-0133.1

    Chao, A., & Jost, L. (2012). Coverage-based rarefaction and extrapolation: standardizing samples by
    completeness rather than size. *Ecology*, 93, 2533-2547. https://doi.org/10.1890/11-1952.1

    Chao, A., Wang, Y. T., & Jost, L. (2013). Entropy and the species accumulation curve: a novel
    entropy estimator via discovery rates of new species. *Methods in Ecology and Evolution*, 4,
    1091--1100. https://doi.org/10.1111/2041-210X.12108

    Hsieh, T. C., Ma, K. H., & Chao, A. (2016). iNEXT: an R package for rarefaction and extrapolation of
    species diversity (Hill numbers). *Methods in Ecology and Evolution*, 7, 1451--1456.
    https://doi.org/10.1111/2041-210X.12613

    Chao, A., Thorn, S., Chiu, C.-H., Moyes, F., Hu, K.-H., Chazdon, R. L., Wu, J., Magnago, L. F. S.,
    Dornelas, M., Zelený, D., Colwell, R. K., & Magurran, A. E. (2023). Rarefaction and extrapolation
    with beta diversity under a framework of Hill numbers: the iNEXT.beta3D standardization. *Ecological
    Monographs*, 93, e1588. https://doi.org/10.1002/ecm.1588

    Chao, A. (1984). Nonparametric estimation of the number of classes in a population. *Scandinavian
    Journal of Statistics*, 11, 265-270.

    Chao, A. (1987). Estimating the population size for capture-recapture data with unequal
    catchability. *Biometrics*, 43(4), 783-791. https://doi.org/10.2307/2531532

    Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X., Chazdon, R. L., & Longino, J. T.
    (2012). Models and estimators linking individual-based and sample-based rarefaction, extrapolation
    and comparison of assemblages. *Journal of Plant Ecology*, 5, 3--21.
    https://doi.org/10.1093/jpe/rtr044

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.hill_extrapolation(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/hill_extrapolation.html
    """


@native
def hill_phylo(
    counts: Counts,
    tree: Union[Tree, None] = None,
    q: float = 2,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Phylogenetic Hill Numbers.

    Phylogenetic diversity of order q (Chao, Chiu & Jost 2010): the total branch length of a sample,
    with each branch counted by how much of the sample's abundance lies below it. Order 0 is Faith's PD;
    higher orders discount branches that lead only to rare features.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    tree : Result, Newick text or a path, or Dataset, default None
        `shannon_phylo()` and the UniFrac variants other than `weighted_unifrac()`, the result depends
        on where the tree is rooted; an unrooted tree (for example from FastTree) should be rooted
        first, e.g. with `root_midpoint()`, and gets a warning when its root isn't at the midpoint.
        `None`: Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its
        `tree` attribute) where a tree is needed.
    q : float, default 2
        The order: a single number of at least 0, where `Inf` is allowed. At least 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Chao, A., Chiu, C.-H., & Jost, L. (2010). Phylogenetic diversity measures based on Hill numbers.
    *Philosophical Transactions of the Royal Society B*, 365(1558), 3599-3609.
    https://doi.org/10.1098/rstb.2010.0272

    Chao, A., Chiu, C.-H., & Jost, L. (2014). Unifying species diversity, phylogenetic diversity,
    functional diversity, and related similarity and differentiation measures through Hill numbers.
    *Annual Review of Ecology, Evolution, and Systematics*, 45, 297-324.
    https://doi.org/10.1146/annurev-ecolsys-120213-091540

    Alberdi, A., & Gilbert, M. T. P. (2019). A guide to the application of Hill numbers to DNA-based
    diversity analyses. *Molecular Ecology Resources*, 19(4), 804-817.
    https://doi.org/10.1111/1755-0998.13014

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.hill_phylo(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/hill_phylo.html
    """


@native
def hill_standardize(
    counts: Counts,
    q: Union[Literal[0, 1, 2], Sequence[Literal[0, 1, 2]]] = (0, 1, 2),
    incidence: bool = False,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    coverage: Union[float, None] = None,
    depth: Union[int, None] = None,
    n_bootstraps: int = 50,
    conf_level: float = 0.95,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Interpolated and extrapolated Hill numbers.

    Diversity grows with sequencing depth, so samples of unequal depth can't be compared directly.
    `hill_extrapolation()` gives each sample's Hill numbers of order q = 0, 1, 2 (richness, Shannon
    diversity and Simpson diversity) at a range of depths, by **rarefaction** (interpolation) below the
    sample's size and **extrapolation** above it, with the **sample coverage** at each depth and the
    **asymptotic** estimates (Chao et al. 2014), as `iNEXT::iNEXT()` does. `hill_standardize()` gives
    the Hill numbers of every sample at one common depth or, by default, one common coverage (as
    `iNEXT::estimateD()`): values that can be compared, and tested with `alpha_test()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features) of whole numbers.
    q : {0, 1, 2}, or several, default (0, 1, 2)
        The orders of the Hill numbers: any of `0` (richness), `1` (Shannon diversity) and `2` (Simpson
        diversity).
    incidence : bool, default False
        `False` (the default) for abundance data, each sample's observations; `True` for incidence data,
        each group of samples one assemblage and its samples the sampling units (see "Incidence data").
    groups : name of a column of the metadata, or one value per sample, default None
        With `incidence=True`: each sample's group, the assemblages. `None`: all samples in one group
        (`"all"`).
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata (matched to the samples by row name, else in order), when
        `groups` names one of its columns. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    coverage : float, default None
        The sample coverage to compare the samples at, a number in (0, 1]. `None`: With no `depth`
        either: the smallest coverage the samples reach at twice their size. Above 0 and at most 1.
    depth : int, default None
        The depth (number of observations; with `incidence=True`, of samples) to compare the samples at
        instead, a whole number of at least 1. `None`: Standardized to a coverage instead. At least 1.
    n_bootstraps : int, default 50
        The number of bootstrap replicates for the standard errors and intervals, a whole number; `0`
        for none. At least 0 and at most 1e+07.
    conf_level : float, default 0.95
        The confidence level of the intervals, between 0 and 1. Above 0 and below 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the bootstrap.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `hill_standardize`.

        `hill_extrapolation()`: a list, a mieco result of kind `hill_extrapolation` that `plot_curve()`
        draws (hill_extrapolation_plots), of four data frames, with attributes `conf_level`,
        `n_bootstraps` and `incidence` (`True` or `False`):

        - `size`: the curves by depth (iNEXT's `size_based`), with columns `sample`, `q`, `depth`,
          `method` (`"rarefaction"`, `"observed"` or `"extrapolation"`), `estimate`, `lower`, `upper`,
          `coverage`, `coverage_lower` and `coverage_upper`. Ordered by sample, `q` and depth.
        - `coverage`: the same curves by coverage (iNEXT's `coverage_based`): columns `sample`, `q`,
          `coverage`, `depth`, `method`, `estimate`, `lower` and `upper`. Each row has a `size` row's
          coverage, at the smallest depth that reaches it (coverage can be flat over a range of depths,
          which then gives one row); its interval is at that fixed coverage.
        - `asymptotic`: columns `sample`, `q`, `observed`, `estimate`, `se`, `lower` and `upper`
          (iNEXT's `AsyEst`).
        - `info`: columns `sample`, `n` (the size), `s_obs` (the richness), `coverage` (at the sample's
          size), and `f1` to `f10`, the numbers of features seen once to ten times (iNEXT's `DataInfo`).

        Without bootstrap (`n_bootstraps` of 0 or 1), the interval and `se` columns are `NA`. An empty
        sample has no rows in `size` and `coverage`, and `NA`s in `asymptotic` and `info` (with a
        warning).

        With `incidence=True`, the rows are by group: column `sample` is `group` and `depth` is `units`
        (the number of samples), and `info` has columns `group`, `units` (T), `incidences` (U), `s_obs`,
        `coverage` and `Q1` to `Q10`, the numbers of features found in one to ten samples (iNEXT's
        `DataInfo` for incidence data).

        `hill_standardize()`: a numeric matrix with one row per sample and one column per order (`q0`,
        `q1`, `q2`), a mieco result of kind `hill_standardize` (it prints a preview; `unclass()` gives
        the plain matrix), with attributes:

        - `lower`, `upper`: matrices of the interval limits (only with `n_bootstraps > 1`).
        - With `incidence=True`, the rows are groups, and the attribute `units` (each group's number of
          samples there) replaces `depth`, and `base` is `"units"` instead of `"depth"`.
        - `depth`, `coverage`: each sample's depth and coverage there (one of them is the common level;
          the depth can be fractional at a fixed coverage, and `Inf` at coverage 1).
        - `method`: each sample's `"rarefaction"`, `"observed"` or `"extrapolation"`.
        - `level` and `base` (`"coverage"` or `"depth"`): what was held equal.
        - `conf_level`, and `incidence` (`True` or `False`).

    References
    ----------
    Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H., Colwell, R. K., & Ellison, A. M.
    (2014). Rarefaction and extrapolation with Hill numbers: a framework for sampling and estimation in
    species diversity studies. *Ecological Monographs*, 84, 45--67. https://doi.org/10.1890/13-0133.1

    Chao, A., & Jost, L. (2012). Coverage-based rarefaction and extrapolation: standardizing samples by
    completeness rather than size. *Ecology*, 93, 2533-2547. https://doi.org/10.1890/11-1952.1

    Chao, A., Wang, Y. T., & Jost, L. (2013). Entropy and the species accumulation curve: a novel
    entropy estimator via discovery rates of new species. *Methods in Ecology and Evolution*, 4,
    1091--1100. https://doi.org/10.1111/2041-210X.12108

    Hsieh, T. C., Ma, K. H., & Chao, A. (2016). iNEXT: an R package for rarefaction and extrapolation of
    species diversity (Hill numbers). *Methods in Ecology and Evolution*, 7, 1451--1456.
    https://doi.org/10.1111/2041-210X.12613

    Chao, A., Thorn, S., Chiu, C.-H., Moyes, F., Hu, K.-H., Chazdon, R. L., Wu, J., Magnago, L. F. S.,
    Dornelas, M., Zelený, D., Colwell, R. K., & Magurran, A. E. (2023). Rarefaction and extrapolation
    with beta diversity under a framework of Hill numbers: the iNEXT.beta3D standardization. *Ecological
    Monographs*, 93, e1588. https://doi.org/10.1002/ecm.1588

    Chao, A. (1984). Nonparametric estimation of the number of classes in a population. *Scandinavian
    Journal of Statistics*, 11, 265-270.

    Chao, A. (1987). Estimating the population size for capture-recapture data with unequal
    catchability. *Biometrics*, 43(4), 783-791. https://doi.org/10.2307/2531532

    Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X., Chazdon, R. L., & Longino, J. T.
    (2012). Models and estimators linking individual-based and sample-based rarefaction, extrapolation
    and comparison of assemblages. *Journal of Plant Ecology*, 5, 3--21.
    https://doi.org/10.1093/jpe/rtr044

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.hill_standardize(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/hill_extrapolation.html
    """


@native
def inv_simpson(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Inverse Simpson Index.

    A transformation of the Simpson index that represents the "effective number of species".

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Simpson, E. H. (1949). Measurement of diversity. *Nature*, 163, 688.
    https://doi.org/10.1038/163688a0

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.inv_simpson(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/inv_simpson.html
    """


@native
def margalef(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Margalef's Richness Index.

    A richness metric that normalizes the number of species by the log of the total sample size.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Margalef, R. (1958). Information theory in ecology. *General Systems*, 3, 36-71.

    Gamito, S. (2010). Caution is needed when applying Margalef diversity index. *Ecological
    Indicators*, 10(2), 550-551. https://doi.org/10.1016/j.ecolind.2009.07.006

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.margalef(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/margalef.html
    """


@native
def mcintosh(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """McIntosh Index.

    A dominance index based on the Euclidean distance from the origin.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    McIntosh, R. P. (1967). An index of diversity and the relation of certain concepts to diversity.
    *Ecology*, 48(3), 392-404. https://doi.org/10.2307/1932674

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mcintosh(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mcintosh.html
    """


@native
def mcintosh_evenness(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """McIntosh's Evenness.

    An evenness index derived from the McIntosh index.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Heip, C., & Engels, P. (1974). Comparing species diversity and evenness indices. *Journal of the
    Marine Biological Association of the UK*, 54, 559-563. https://doi.org/10.1017/S0025315400022748

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mcintosh_evenness(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mcintosh_evenness.html
    """


@native
def menhinick(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Menhinick's Richness Index.

    A richness metric that normalizes the number of species by the square root of the total sample size.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Menhinick, E. F. (1964). A comparison of some species-individuals diversity indices applied to
    samples of field insects. *Ecology*, 45(4), 859-861. https://doi.org/10.2307/1934933

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.menhinick(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/menhinick.html
    """


@native
def observed(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Observed Features.

    The count of unique features (richness) in a sample.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.observed(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/observed.html
    """


@native
def pielou(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Pielou's Evenness.

    Shannon's entropy relative to its largest possible value for the number of observed features.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Pielou, E. C. (1966). The measurement of diversity in different types of biological collections.
    *Journal of Theoretical Biology*, 13, 131-144. https://doi.org/10.1016/0022-5193(66)90013-0

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.pielou(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/pielou.html
    """


@native
def rarefaction_curve(
    counts: Counts,
    metric: Union[str, Sequence[str]] = "observed",
    depths: Union[int, Sequence[int], None] = None,
    n_depths: int = 20,
    max_depth: Union[int, None] = None,
    times: int = 10,
    analytic: Union[bool, None] = None,
    average: Literal["mean", "median"] = "mean",
    cutoff: int = 10,
    digits: int = 3,
    tree: Union[Tree, None] = None,
    q: float = 2,
    bias_corrected: bool = True,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
    theta: float = 0.5,
) -> Result:
    """Rarefaction Curves.

    Alpha diversity against sequencing depth: each sample's diversity when it is subsampled (rarefied)
    to a range of depths. A curve that levels off says the sample was sequenced deeply enough to see
    most of its features; one still rising says deeper sequencing would find more. The curves also show
    which depth to rarefy to, and how many samples that depth keeps.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features) of whole numbers.
    metric : str, or several, default "observed"
        One or more alpha diversity metrics, such as `["observed", "shannon"]`: any of `alpha_div()`'s,
        matched as it matches them (case-insensitive, with prefixes and aliases).
    depths : int, or several, default None
        The depths to compute the curves at: whole numbers of at least 1 (sorted, and duplicates
        dropped). `None`: a grid of `n_depths` depths from 1 to `max_depth` (see "The depths"). At least
        1.
    n_depths : int, default 20
        The number of depths in the default grid, a whole number of at least 2. At least 2 and at most
        1e+06.
    max_depth : int, default None
        The largest depth computed. `None`: the largest library size (with `depths`, the largest of
        them). At least 1.
    times : int, default 10
        The number of rarefactions at each depth, for the metrics that are resampled, a whole number of
        at least 1. At least 1 and at most 1e+06.
    analytic : bool, default None
        Which metrics to compute in closed form. `None` (the default): `"observed"` in closed form and
        every other metric by resampling.
    average : {"mean", "median"}, default "mean"
        How the rarefactions' values at a depth are combined, for the resampled metrics: `"mean"` (the
        default) or `"median"`.
    cutoff : int, default 10
        The maximum number of observations to consider "rare". At least 1.
    digits : int, default 3
        Precision of the returned values, in number of decimal places. At least 0 and at most 10.
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    q : float, default 2
        The order of a Hill number, or of Rényi's or Tsallis's entropy: a single number of at least 0,
        where `Inf` is allowed. At least 0.
    bias_corrected : bool, default True
        For Chao1 only: use the bias-corrected form (the default, as scikit-bio and QIIME 2), or the
        classic form when a sample has both singletons and doubletons (`False`).
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the rarefactions: rarefaction t at every depth uses `seed + t - 1`, as
        `rarefy(times = )` does (see "Nested rarefactions").
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To compute the curves separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
    theta : float, default 0.5
        The exponent of `bwpd()`'s balance weights: a single number between 0 and 1. At least 0 and at
        most 1.

    Returns
    -------
    Result
        Of kind `rarefaction_curve`. Its tables, for `to_frame()`: `"curves"`, `"levels"`.

        A data frame, a mieco result of kind `rarefaction_curve` (see mieco_kinds) that `plot_curve()`
        draws (rarefaction_curve_plots), with one row per sample, metric and depth, ordered by sample,
        then metric (in the order given), then depth. Columns:

        - `sample`: the sample's name, or its position (as text) in an unnamed table.
        - `metric`: the metric's ID, as in `list_metrics()`.
        - `depth`: the depth (an integer).
        - `value`: the metric's expected value (closed form), or the mean or median over the `times`
          rarefactions.
        - `sd`: the standard deviation of a subsample's value: Heck et al.'s (closed form; 0 at the
          sample's total), or over the rarefactions (with n - 1 in the denominator; `NA` with
          `times=1`).
        - `coverage`: the expected sample coverage at that depth. It does not depend on the metric.

        Attributes:

        - `totals`: each sample's library size, named by sample.
        - `analytic`: the IDs of the metrics computed in closed form (possibly none).
        - `times` and `average`: how the resampled metrics' `value` and `sd` were made.

    References
    ----------
    Hurlbert, S. H. (1971). The nonconcept of species diversity: a critique and alternative parameters.
    *Ecology*, 52, 577--586. https://doi.org/10.2307/1934145

    Heck, K. L., van Belle, G., & Simberloff, D. (1975). Explicit calculation of the rarefaction
    diversity measurement and the determination of sufficient sample size. *Ecology*, 56, 1459--1461.
    https://doi.org/10.2307/1934716

    Chao, A., & Jost, L. (2012). Coverage-based rarefaction and extrapolation: standardizing samples by
    completeness rather than size. *Ecology*, 93, 2533-2547. https://doi.org/10.1890/11-1952.1

    Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H., Colwell, R. K., & Ellison, A. M.
    (2014). Rarefaction and extrapolation with Hill numbers: a framework for sampling and estimation in
    species diversity studies. *Ecological Monographs*, 84, 45--67. https://doi.org/10.1890/13-0133.1

    Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible, interactive, scalable and
    extensible microbiome data science using QIIME 2. *Nature Biotechnology*, 37, 852–857.
    https://doi.org/10.1038/s41587-019-0209-9

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.rarefaction_curve(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rarefaction_curve.html
    """


@native
def renyi(
    counts: Counts,
    q: float = 2,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Rényi Entropy.

    The generalized entropy of order q: the logarithm of the Hill number of the same order.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    q : float, default 2
        The order of a Hill number, or of Rényi's or Tsallis's entropy: a single number of at least 0,
        where `Inf` is allowed. At least 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Rényi, A. (1961). On measures of entropy and information. *Proceedings of the Fourth Berkeley
    Symposium on Mathematical Statistics and Probability*, 1, 547-561.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.renyi(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/renyi.html
    """


@native
def shannon(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Shannon Diversity Index.

    A commonly used diversity index accounting for both abundance and evenness.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Shannon, C. E. (1948). A mathematical theory of communication. *Bell System Technical Journal*, 27,
    379-423.

    Shannon, C. E., & Weaver, W. (1949). *The Mathematical Theory of Communication*. University of
    Illinois Press.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.shannon(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/shannon.html
    """


@native
def shannon_phylo(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Phylogenetic Entropy.

    Allen et al.'s (2009) phylogenetic generalisation of Shannon's entropy: each branch of the tree
    contributes its length times the Shannon term of the proportion of the sample's abundance below it.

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
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Allen, B., Kon, M., & Bar-Yam, Y. (2009). A new phylogenetic diversity measure generalizing the
    Shannon index and its application to phyllostomid bats. *American Naturalist*, 174(2), 236-243.
    https://doi.org/10.1086/600101

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.shannon_phylo(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/shannon_phylo.html
    """


@native
def simpson(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Gini-Simpson Index.

    The probability that two entities taken at random from the dataset represent different types.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Simpson, E. H. (1949). Measurement of diversity. *Nature*, 163, 688.
    https://doi.org/10.1038/163688a0

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.simpson(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/simpson.html
    """


@native
def simpson_evenness(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Simpson's Evenness.

    The inverse Simpson index relative to the number of observed features.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Smith, B., & Wilson, J. B. (1996). A consumer's guide to evenness indices. *Oikos*, 76, 70-82.
    https://doi.org/10.2307/3545749

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.simpson_evenness(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/simpson_evenness.html
    """


@native
def species_accumulation(
    counts: Counts,
    method: Literal["exact", "random", "collector", "coleman", "rarefaction"] = "exact",
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    permutations: Union[int, Matrix] = 100,
    conditioned: bool = True,
    gamma: Literal["jack1", "jack2", "chao2", "boot", "ice"] = "jack1",
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Species Accumulation Curves.

    How the number of features found grows as **samples** are added: the sample-based counterpart of a
    rarefaction curve, which adds *reads* within one sample (see `rarefaction_curve()`). It answers
    "have we sampled enough units (patients, plots, time points) to see most of the features of this
    habitat?". A curve still rising at its last sample says more samples would find more features; its
    slope there is how many one more sample would add.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative values (samples × features by default; see `margin`): a matrix, a
        `Matrix` or `slam` sparse matrix, or a `phyloseq`, `rbiom`, `SummarizedExperiment`,
        `TreeSummarizedExperiment` or `moxi` object.
    method : {"exact", "random", "collector", "coleman", "rarefaction"}, default "exact"
        The accumulator: `"exact"` (the default), `"random"`, `"collector"`, `"coleman"` or
        `"rarefaction"`.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: one curve per group of samples, as BiodiversityR's `accumcomp()`. `None`: all samples
        together.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata (matched to the samples by row name, else in order), when
        `groups` names one of its columns. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    permutations : int or Result or array, default 100
        For `method="random"`: the number of random orders (default `100`), or a matrix with one order
        of the samples per row (whole numbers from 1 to the number of samples), as vegan accepts. At
        least 1 and at most 1e+08.
    conditioned : bool, default True
        For `method="exact"`: `True` (the default) for the standard deviation conditional on the
        samples, `False` for the unconditional one.
    gamma : {"jack1", "jack2", "chao2", "boot", "ice"}, default "jack1"
        For `method="exact"` with `conditioned=False`: the estimate of total richness the unconditional
        sd needs, one of `species_pool()`'s (with its defaults): `"jack1"` (the default, vegan's),
        `"jack2"`, `"chao2"` (vegan's `"chao"`; Colwell et al. 2012 and EstimateS use it), `"boot"` or
        `"ice"`.
    margin : {1, 2}, default 1
        The table's orientation: `1` (the default) if samples are rows, `2` if they are columns.
    seed : int, default 0
        An integer seed for the random orders.
    split : name of a column of the metadata, or one value per sample, default None
        To accumulate the samples separately within each level of a column of `data` (each body site,
        say), on that level's samples alone: its name, or one value per sample. `None` (the default) for
        one analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `species_accumulation`. Its tables, for `to_frame()`: `"curves"`, `"levels"`.

        A data frame, a mieco result of kind `species_accumulation` (see species_accumulation_plots for
        its plots), one row per group (if any) and number of samples:

        - `group`: the group (a factor; only with `groups`).
        - `sites`: the number of samples m, from 1 to the group's.
        - `richness`: the expected or mean number of features (for `"collector"`, the number found).
        - `sd`: its standard deviation (`NA` for `"collector"`, and for `"random"` with one order).
        - `individuals`: only for `"rarefaction"`, the reads d that m samples hold on average.

        Attributes: `method` (`"species_accumulation"`), `accumulator` (the `method` used), `n_sites`
        (the samples in each group); for `"exact"`, `conditioned`, and with `conditioned=False`,
        `gamma`; for `"random"`, `n_perm` and `richness_perm`, the richness after each sample of each
        order (an orders × samples matrix, or with `groups`, a list of them by group).

    References
    ----------
    Chiarucci, A., Bacaro, G., Rocchini, D., & Fattorini, L. (2008). Discovering and rediscovering the
    sample-based rarefaction formula in the ecological literature. *Community Ecology*, 9, 121--123.
    https://doi.org/10.1556/ComEc.9.2008.1.14

    Coleman, B. D., Mares, M. A., Willig, M. R., & Hsieh, Y.-H. (1982). Randomness, area, and species
    richness. *Ecology*, 63, 1121--1133. https://doi.org/10.2307/1937249

    Colwell, R. K., Mao, C. X., & Chang, J. (2004). Interpolating, extrapolating, and comparing
    incidence-based species accumulation curves. *Ecology*, 85, 2717--2727.
    https://doi.org/10.1890/03-0557

    Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X., Chazdon, R. L., & Longino, J. T.
    (2012). Models and estimators linking individual-based and sample-based rarefaction, extrapolation
    and comparison of assemblages. *Journal of Plant Ecology*, 5, 3--21.
    https://doi.org/10.1093/jpe/rtr044

    Gotelli, N. J., & Colwell, R. K. (2001). Quantifying biodiversity: procedures and pitfalls in the
    measurement and comparison of species richness. *Ecology Letters*, 4, 379--391.
    https://doi.org/10.1046/j.1461-0248.2001.00230.x

    Heck, K. L., van Belle, G., & Simberloff, D. (1975). Explicit calculation of the rarefaction
    diversity measurement and the determination of sufficient sample size. *Ecology*, 56, 1459--1461.
    https://doi.org/10.2307/1934716

    Hurlbert, S. H. (1971). The nonconcept of species diversity: a critique and alternative parameters.
    *Ecology*, 52, 577--586. https://doi.org/10.2307/1934145

    Ugland, K. I., Gray, J. S., & Ellingsen, K. E. (2003). The species-accumulation curve and estimation
    of species richness. *Journal of Animal Ecology*, 72, 888--897.
    https://doi.org/10.1046/j.1365-2656.2003.00748.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.species_accumulation(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/species_accumulation.html
    """


@native
def species_pool(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    small_sample: bool = True,
    bias_corrected: bool = False,
    cutoff: int = 10,
    conf_level: float = 0.95,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Species Pool Estimates.

    How many features the habitat that a set of samples came from holds in all, including those found in
    none of the samples: nonparametric estimates of total richness from how often features recur across
    the samples (Colwell & Coddington 1994). `species_pool()` gives each estimate and its standard error
    for all samples, or per group of samples; `species_pool_accumulation()` gives each estimate as
    samples are added in random orders, to show whether it has levelled off.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative values (samples × features by default; see `margin`); only presence (a
        value above 0) is used, except with `abundance=True`, which needs whole numbers.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: one pool per group of samples, as vegan's `specpool(pool = )`. `None`: all samples
        together.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata (matched to the samples by row name, else in order), when
        `groups` names one of its columns. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    small_sample : bool, default True
        `True` (the default) to multiply Chao2's added term by (N - 1)/N (Chiu et al. 2014; vegan's
        `smallsample`).
    bias_corrected : bool, default False
        `False` (the default) for Chao2's classic form, Q_1^2 / (2 Q_2), switching to the bias-corrected
        one only when Q_2 = 0 (as vegan and iNEXT); `True` for the bias-corrected form, Q_1 (Q_1 - 1) /
        (2 (Q_2 + 1)), always.
    cutoff : int, default 10
        The largest number of samples (for ICE) or reads (for ACE) that counts as rare. At least 1 and
        at most 1e+06.
    conf_level : float, default 0.95
        The confidence level of the intervals (and of the envelopes of `species_pool_accumulation()`).
        Above 0 and below 1.
    margin : {1, 2}, default 1
        The table's orientation: `1` (the default) if samples are rows, `2` if they are columns.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `species_pool`.

        `species_pool()`: a data frame, a mieco result of kind `species_pool`, one row per group (or one
        row): `group` (only with `groups`), `n_sites` (N, counting samples with no features),
        `observed`, `chao2`, `chao2_se`, `chao2_lower`, `chao2_upper`, `jack1`, `jack1_se`, `jack2`,
        `boot`, `boot_se`, `ice`, `ice_se`, `ice_lower`, `ice_upper`. The estimates are `NA` for a group
        of one sample, with a warning. Attributes: `conf_level`, `small_sample`, `bias_corrected`,
        `cutoff`.

        `species_pool_accumulation()`: a data frame, a mieco result of kind `species_pool_accumulation`
        that `plot_curve()` draws, one row per group (if any), estimator and number of samples: `group`
        (only with `groups`), `estimator` (a factor: `observed`, `chao2`, `jack1`, `jack2`, `boot`,
        `ice`; or with `abundance=True`, `observed`, `chao1`, `ace`), `sites`, and over the random
        orders, `mean`, `sd`, and `lower` and `upper`, the quantiles that leave (1 - `conf_level`) / 2
        of the orders outside on each side (R's `stats::quantile()`, type 7, as vegan's
        `summary.poolaccum()`). These envelopes are of the estimates over orders, not standard errors of
        the estimates. Attributes: `n_perm`, `conf_level`, `n_sites`.

    References
    ----------
    Burnham, K. P., & Overton, W. S. (1978). Estimation of the size of a closed population when capture
    probabilities vary among animals. *Biometrika*, 65, 625--633.
    https://doi.org/10.1093/biomet/65.3.625

    Chao, A. (1987). Estimating the population size for capture-recapture data with unequal
    catchability. *Biometrics*, 43(4), 783-791. https://doi.org/10.2307/2531532

    Chao, A., & Chiu, C.-H. (2016). Species richness: estimation and comparison. *Wiley StatsRef:
    Statistics Reference Online*, 1--26. https://doi.org/10.1002/9781118445112.stat03432.pub2

    Chiu, C.-H., Wang, Y.-T., Walther, B. A., & Chao, A. (2014). An improved nonparametric lower bound
    of species richness via a modified Good-Turing frequency formula. *Biometrics*, 70, 671--682.
    https://doi.org/10.1111/biom.12200

    Colwell, R. K., & Coddington, J. A. (1994). Estimating terrestrial biodiversity through
    extrapolation. *Philosophical Transactions of the Royal Society B*, 345, 101--118.
    https://doi.org/10.1098/rstb.1994.0091

    Heltshe, J. F., & Forrester, N. E. (1983). Estimating species richness using the jackknife
    procedure. *Biometrics*, 39, 1--11. https://doi.org/10.2307/2530802

    Lee, S.-M., & Chao, A. (1994). Estimating population size via sample coverage for closed
    capture-recapture models. *Biometrics*, 50, 88--97. https://doi.org/10.2307/2533199

    Smith, E. P., & van Belle, G. (1984). Nonparametric estimation of species richness. *Biometrics*,
    40, 119--129. https://doi.org/10.2307/2530750

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.species_pool(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/species_pool.html
    """


@native
def species_pool_accumulation(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    permutations: Union[int, Matrix] = 100,
    abundance: bool = False,
    min_sites: Union[int, None] = None,
    small_sample: bool = True,
    bias_corrected: Union[bool, None] = None,
    cutoff: int = 10,
    conf_level: float = 0.95,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Species Pool Estimates.

    How many features the habitat that a set of samples came from holds in all, including those found in
    none of the samples: nonparametric estimates of total richness from how often features recur across
    the samples (Colwell & Coddington 1994). `species_pool()` gives each estimate and its standard error
    for all samples, or per group of samples; `species_pool_accumulation()` gives each estimate as
    samples are added in random orders, to show whether it has levelled off.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative values (samples × features by default; see `margin`); only presence (a
        value above 0) is used, except with `abundance=True`, which needs whole numbers.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: one pool per group of samples, as vegan's `specpool(pool = )`. `None`: all samples
        together.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata (matched to the samples by row name, else in order), when
        `groups` names one of its columns. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    permutations : int or Result or array, default 100
        The number of random orders (default `100`), or a matrix with one order of the samples per row
        (only with `groups=None`). At least 1 and at most 1e+08.
    abundance : bool, default False
        `False` (the default) for the incidence estimators above (vegan's `poolaccum()`), `True` for
        Chao1 and ACE of the pooled reads (vegan's `estaccumR()`).
    min_sites : int, default None
        The fewest samples reported. `None`: vegan's: 3 (`poolaccum()`'s `minsize`), or 1 with
        `abundance=True`. At least 1.
    small_sample : bool, default True
        `True` (the default) to multiply Chao2's added term by (N - 1)/N (Chiu et al. 2014; vegan's
        `smallsample`).
    bias_corrected : bool, default None
        The same for Chao2, or with `abundance=True` for Chao1 (as `chao1()`); `None` (the default) is
        vegan's choice: `False` for Chao2 and `True` for Chao1.
    cutoff : int, default 10
        The largest number of samples (for ICE) or reads (for ACE) that counts as rare. At least 1 and
        at most 1e+06.
    conf_level : float, default 0.95
        The confidence level of the intervals (and of the envelopes of `species_pool_accumulation()`).
        Above 0 and below 1.
    margin : {1, 2}, default 1
        The table's orientation: `1` (the default) if samples are rows, `2` if they are columns.
    seed : int, default 0
        An integer seed for the random orders.
    split : name of a column of the metadata, or one value per sample, default None
        To accumulate the estimates separately within each level of a column of `data` (each body site,
        say), on that level's samples alone: its name, or one value per sample. `None` (the default) for
        one analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `species_pool_accumulation`. Its tables, for `to_frame()`: `"curves"`, `"levels"`.

        `species_pool()`: a data frame, a mieco result of kind `species_pool`, one row per group (or one
        row): `group` (only with `groups`), `n_sites` (N, counting samples with no features),
        `observed`, `chao2`, `chao2_se`, `chao2_lower`, `chao2_upper`, `jack1`, `jack1_se`, `jack2`,
        `boot`, `boot_se`, `ice`, `ice_se`, `ice_lower`, `ice_upper`. The estimates are `NA` for a group
        of one sample, with a warning. Attributes: `conf_level`, `small_sample`, `bias_corrected`,
        `cutoff`.

        `species_pool_accumulation()`: a data frame, a mieco result of kind `species_pool_accumulation`
        that `plot_curve()` draws, one row per group (if any), estimator and number of samples: `group`
        (only with `groups`), `estimator` (a factor: `observed`, `chao2`, `jack1`, `jack2`, `boot`,
        `ice`; or with `abundance=True`, `observed`, `chao1`, `ace`), `sites`, and over the random
        orders, `mean`, `sd`, and `lower` and `upper`, the quantiles that leave (1 - `conf_level`) / 2
        of the orders outside on each side (R's `stats::quantile()`, type 7, as vegan's
        `summary.poolaccum()`). These envelopes are of the estimates over orders, not standard errors of
        the estimates. Attributes: `n_perm`, `conf_level`, `n_sites`.

    References
    ----------
    Burnham, K. P., & Overton, W. S. (1978). Estimation of the size of a closed population when capture
    probabilities vary among animals. *Biometrika*, 65, 625--633.
    https://doi.org/10.1093/biomet/65.3.625

    Chao, A. (1987). Estimating the population size for capture-recapture data with unequal
    catchability. *Biometrics*, 43(4), 783-791. https://doi.org/10.2307/2531532

    Chao, A., & Chiu, C.-H. (2016). Species richness: estimation and comparison. *Wiley StatsRef:
    Statistics Reference Online*, 1--26. https://doi.org/10.1002/9781118445112.stat03432.pub2

    Chiu, C.-H., Wang, Y.-T., Walther, B. A., & Chao, A. (2014). An improved nonparametric lower bound
    of species richness via a modified Good-Turing frequency formula. *Biometrics*, 70, 671--682.
    https://doi.org/10.1111/biom.12200

    Colwell, R. K., & Coddington, J. A. (1994). Estimating terrestrial biodiversity through
    extrapolation. *Philosophical Transactions of the Royal Society B*, 345, 101--118.
    https://doi.org/10.1098/rstb.1994.0091

    Heltshe, J. F., & Forrester, N. E. (1983). Estimating species richness using the jackknife
    procedure. *Biometrics*, 39, 1--11. https://doi.org/10.2307/2530802

    Lee, S.-M., & Chao, A. (1994). Estimating population size via sample coverage for closed
    capture-recapture models. *Biometrics*, 50, 88--97. https://doi.org/10.2307/2533199

    Smith, E. P., & van Belle, G. (1984). Nonparametric estimation of species richness. *Biometrics*,
    40, 119--129. https://doi.org/10.2307/2530750

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.species_pool_accumulation(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/species_pool.html
    """


@native
def squares(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Squares Richness Estimator.

    A richness estimator based on the concept of "squares" (counts of species observed once or twice).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Alroy, J. (2018). Limits to species richness estimates based on subsampling. *Paleobiology*, 44(2),
    177-194. https://doi.org/10.1017/pab.2017.38

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.squares(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/squares.html
    """


@native
def strong(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Strong's Dominance Index.

    The largest gap between the cumulative share of the most abundant features and the share they would
    have if all were equally abundant.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Strong, W. L. (2002). Assessing species abundance unevenness within and between plant communities.
    *Community Ecology*, 3, 237-246. https://doi.org/10.1556/ComEc.3.2002.2.9

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.strong(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/strong.html
    """


@native
def tsallis(
    counts: Counts,
    q: float = 2,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Tsallis Entropy.

    The non-additive generalized entropy of order q.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    q : float, default 2
        The order of a Hill number, or of Rényi's or Tsallis's entropy: a single number of at least 0,
        where `Inf` is allowed. At least 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

    References
    ----------
    Tsallis, C. (1988). Possible generalization of Boltzmann-Gibbs statistics. *Journal of Statistical
    Physics*, 52, 479-487. https://doi.org/10.1007/BF01016429

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.tsallis(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/tsallis.html
    """
