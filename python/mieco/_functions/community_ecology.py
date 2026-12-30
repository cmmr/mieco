# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Community Ecology."""

from __future__ import annotations

from typing import Any, Callable, Literal, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Distances, Matrix, Metadata, Samples, Table, Tree, Values

__all__ = [
    "abundance_classes",
    "assembly_processes",
    "beta_mntd",
    "beta_mpd",
    "beta_nti",
    "core_abundance",
    "core_features",
    "core_occupancy",
    "dbmem",
    "dmm",
    "enterotype",
    "feast",
    "geo_dist",
    "icamp",
    "mntd",
    "mntd_ses",
    "moran_i",
    "mpd",
    "mpd_ses",
    "neutral_model",
    "niche_breadth",
    "niche_breadth_community",
    "niche_breadth_test",
    "nodf",
    "nodf_test",
    "phylo_signal",
    "raup_crick_bray",
    "raup_crick_null",
    "shared_features",
    "sourcetracker",
    "stochasticity_ratio",
    "valencia",
    "weighted_beta_mntd",
    "weighted_beta_mpd",
    "weighted_mntd",
    "weighted_mpd",
    "weighted_nodf",
]


@native
def abundance_classes(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    abundant: float = 0.01,
    rare: float = 0.0001,
    rule: Literal["all_samples", "mean"] = "all_samples",
    margin: Literal[1, 2] = 1,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Abundant, Rare and Conditionally Rare or Abundant Taxa.

    Classes each feature (taxon, OTU, ASV) by its relative abundance in every sample as **abundant**,
    **rare**, or **conditionally** rare or abundant, the six classes that environmental microbiome
    studies use to split a community into abundant and rare sub-communities (the "rare biosphere") and
    repeat their analyses on each.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or of relative abundances (samples x features), with values of at least 0.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: class the features separately within each group of samples (a habitat, a season, ...),
        as studies that compare habitats do. `None`: one set of classes over every sample.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    abundant : float, default 0.01
        The threshold of abundance, a relative abundance: a feature is abundant in a sample when its
        relative abundance is at least `abundant`. Above 0 and below 1.
    rare : float, default 0.0001
        The threshold of rarity, a relative abundance: a feature is rare in a sample when its relative
        abundance is below `rare`. Above 0 and below 1.
    rule : {"all_samples", "mean"}, default "all_samples"
        How features are classed: `"all_samples"` (the default), by their relative abundance in each
        sample, into the six classes below; or `"mean"`, by their mean relative abundance over the
        samples, into abundant (at least `abundant`), rare (below `rare`) and moderate (the rest) only.
    margin : {1, 2}, default 1
        The margin containing samples.
    split : name of a column of the metadata, or one value per sample, default None
        To class the features separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `abundance_classes`, `features`. Its tables, for `to_frame()`: `"features"`, `"levels"`.

        A data frame, a mieco result of kinds `["abundance_classes", "features"]` (its plots:
        abundance_classes_plots), with one row per feature, in the table's order (with `groups`, one per
        group and feature, by group). Columns:

        - `group`: The group (a factor; only with `groups`).
        - `feature`: The feature's name (its index if it has none).
        - `class`: Only with `rule="all_samples"`: a factor with levels `AAT`, `ART`, `MT`, `CRT`, `CAT`
          and `CRAT` (see Details); `NA` for a feature whose values are all 0 (in the group).
        - `pooled`: A factor with levels `abundant`, `moderate` and `rare`: with `rule="all_samples"`,
          abundant for `AAT`, `CAT` and `CRAT`, moderate for `MT`, rare for `CRT` and `ART`; with
          `rule="mean"`, the class by the mean. `NA` for a feature whose values are all 0.
        - `min`, `max`, `mean`: The smallest, largest and mean relative abundance of the feature over
          the samples (of the group), zeros included.
        - `n_present`: The number of samples with the feature (a value above 0).
        - `n_abundant`, `n_rare`: The number of samples in which the feature is abundant (at least
          `abundant`) and rare (below `rare`, zeros included).

        Attributes:

        - `method`: `"abundance_classes"`.
        - `abundant`, `rare`, `rule`: As used.
        - `n_samples`: The samples used (with `groups`, a named integer per group).
        - `n_left_out`: The samples left out: those whose values are all 0, and with `groups`, those
          whose group is `NA`.

    References
    ----------
    Lynch, M. D. J., & Neufeld, J. D. (2015). Ecology and exploration of the rare biosphere. *Nature
    Reviews Microbiology*, 13, 217-229. https://doi.org/10.1038/nrmicro3400

    Dai, T., Zhang, Y., Tang, Y., Bai, Y., Tao, Y., Huang, B., & Wen, D. (2016). Identifying the key
    taxonomic categories that characterize microbial community diversity using full-scale
    classification: a case study of microbial communities in the sediments of Hangzhou Bay. *FEMS
    Microbiology Ecology*, 92(10), fiw150. https://doi.org/10.1093/femsec/fiw150

    Xue, Y., Chen, H., Yang, J. R., Liu, M., Huang, B., & Yang, J. (2018). Distinct patterns and
    processes of abundant and rare eukaryotic plankton communities following a reservoir cyanobacterial
    bloom. *ISME Journal*, 12, 2263-2277.

    Chen, W., Ren, K., Isabwe, A., Chen, H., Liu, M., & Yang, J. (2019). Stochastic processes shape
    microeukaryotic community assembly in a subtropical river across wet and dry seasons. *Microbiome*,
    7, 138. https://doi.org/10.1186/s40168-019-0749-8

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.abundance_classes(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/abundance_classes.html
    """


@native
def assembly_processes(
    counts: Union[Counts, None] = None,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    n_draws: int = 999,
    nti_threshold: float = 2,
    rc_threshold: float = 0.95,
    beta_nti: Union[Distances, None] = None,
    rc_bray: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Community Assembly Processes (QPEN).

    Estimates which ecological process most shaped the difference between each pair of samples, by
    Stegen et al.'s (2013, 2015) framework (iCAMP's "quantitative process estimation", QPEN):
    **selection** where the phylogenetic turnover differs from chance (`beta_nti()`), otherwise
    **dispersal** where the turnover of individuals does (`raup_crick_bray()`), and otherwise **drift**
    ("undominated"). The proportions of pairs in each class summarize a study, or each group.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        A numeric matrix of counts (samples × taxa), or any of the other objects listed in "Input
        Types"; whole numbers, for `raup_crick_bray()` (rarefy first). `None`: Can be `None` when
        `beta_nti` and `rc_bray` are both given.
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: the samples' groups (one value per sample, or the name of a column of `data`). `None`:
        Default: `None` (all pairs, one group).
    data : DataFrame, dict of columns or Dataset, default None
        A data frame with one row per sample, holding `groups`. `None`: Default: `None` Samples with a
        missing value (`NA`) in a variable the call uses are left out, with a warning: see
        mieco_missing.
    n_draws : int, default 999
        The number of null draws for `beta_nti()` and `raup_crick_bray()`. At least 1 and at most 1e+08.
    nti_threshold : float, default 2
        |βNTI| above this is selection. At least 0.
    rc_threshold : float, default 0.95
        |RC_bray| above this is dispersal. At least 0.
    beta_nti : Result or square array, default None
        Optional: results of `beta_nti()` and `raup_crick_bray()` (or any `dist` or square matrix of the
        values) to classify, instead of computing them. `None`: Computed from `counts`.
    rc_bray : Result or square array, default None
        Optional: results of `beta_nti()` and `raup_crick_bray()` (or any `dist` or square matrix of the
        values) to classify, instead of computing them. `None`: Computed from `counts`.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the shuffles.
    split : name of a column of the metadata, or one value per sample, default None
        To find the processes separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `assembly`. Its tables, for `to_frame()`: `"pairs"`, `"proportions"`, `"levels"`.

        A data frame with one row per classified pair, a mieco result of kind `assembly` (see "Plots"
        below), with columns:

        - `sample_1`, `sample_2`: The pair's samples.
        - `group`: Their group (with `groups` only).
        - `beta_nti`, `rc_bray`: The pair's βNTI and RC_(bray).
        - `process`: A factor with levels `"homogeneous selection"`, `"heterogeneous selection"`,
          `"homogenizing dispersal"`, `"dispersal limitation"` and `"undominated"`.

        Attributes: `proportions`, a data frame with one row for all the pairs (`group` `"all"`) and one
        per group, giving `n_pairs` and the proportion of pairs in each of the five classes;
        `nti_threshold`, `rc_threshold` and `n_draws` (`NA` when both were given).

    References
    ----------
    Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W., Murray, C. J., Rockhold, M.
    L., & Konopka, A. (2013). Quantifying community assembly processes and identifying features that
    impose them. *ISME Journal*, 7(11), 2069-2079. https://doi.org/10.1038/ismej.2013.93

    Stegen, J. C., Lin, X., Fredrickson, J. K., & Konopka, A. E. (2015). Estimating and mapping
    ecological processes influencing microbial community assembly. *Frontiers in Microbiology*, 6, 370.
    https://doi.org/10.3389/fmicb.2015.00370

    Zhou, J., & Ning, D. (2017). Stochastic community assembly: does it matter in microbial ecology?
    *Microbiology and Molecular Biology Reviews*, 81(4), e00002-17.
    https://doi.org/10.1128/MMBR.00002-17

    Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K.,
    & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial
    community assembly in response to warming. *Nature Communications*, 11, 4717.
    https://doi.org/10.1038/s41467-020-18560-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.assembly_processes(study, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assembly_processes.html
    """


@native
def beta_mntd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Beta Mean Nearest Taxon Distance (betaMNTD).

    Phylogenetic dissimilarity between samples: how far apart, along a phylogeny (or any dissimilarity
    among the taxa), the taxa of one sample are from those of the other. **Beta MPD** (βMPD) is the mean
    distance between a taxon of one sample and a taxon of the other; **beta MNTD** (βMNTD) the mean
    distance from each taxon to its nearest relative in the other sample (Webb et al. 2008; Fine &
    Kembel 2011; Stegen et al. 2012). These are the between-sample forms of `mpd()` and `mntd()`,
    picante's `comdist()` and `comdistnt()`; the weighted forms weight each taxon by its relative
    abundance. Beta MNTD is the statistic behind `beta_nti()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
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
        as `beta_div()` returns. A pair with an empty sample is `NA`.

    References
    ----------
    Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software for the analysis of
    phylogenetic community structure and trait evolution. *Bioinformatics*, 24(18), 2098-2100.
    https://doi.org/10.1093/bioinformatics/btn358

    Fine, P. V. A., & Kembel, S. W. (2011). Phylogenetic community structure and phylogenetic turnover
    across space and edaphic gradients in western Amazonian tree communities. *Ecography*, 34(4),
    552-565. https://doi.org/10.1111/j.1600-0587.2010.06548.x

    Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012). Stochastic and deterministic
    assembly processes in subsurface microbial communities. *ISME Journal*, 6(9), 1653-1664.
    https://doi.org/10.1038/ismej.2012.22

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.beta_mntd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_mpd.html
    """


@native
def beta_mpd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Beta Mean Pairwise Distance (betaMPD).

    Phylogenetic dissimilarity between samples: how far apart, along a phylogeny (or any dissimilarity
    among the taxa), the taxa of one sample are from those of the other. **Beta MPD** (βMPD) is the mean
    distance between a taxon of one sample and a taxon of the other; **beta MNTD** (βMNTD) the mean
    distance from each taxon to its nearest relative in the other sample (Webb et al. 2008; Fine &
    Kembel 2011; Stegen et al. 2012). These are the between-sample forms of `mpd()` and `mntd()`,
    picante's `comdist()` and `comdistnt()`; the weighted forms weight each taxon by its relative
    abundance. Beta MNTD is the statistic behind `beta_nti()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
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
        as `beta_div()` returns. A pair with an empty sample is `NA`.

    References
    ----------
    Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software for the analysis of
    phylogenetic community structure and trait evolution. *Bioinformatics*, 24(18), 2098-2100.
    https://doi.org/10.1093/bioinformatics/btn358

    Fine, P. V. A., & Kembel, S. W. (2011). Phylogenetic community structure and phylogenetic turnover
    across space and edaphic gradients in western Amazonian tree communities. *Ecography*, 34(4),
    552-565. https://doi.org/10.1111/j.1600-0587.2010.06548.x

    Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012). Stochastic and deterministic
    assembly processes in subsurface microbial communities. *ISME Journal*, 6(9), 1653-1664.
    https://doi.org/10.1038/ismej.2012.22

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.beta_mpd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_mpd.html
    """


@native
def beta_nti(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    weighted: bool = True,
    n_draws: int = 999,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Beta Nearest Taxon Index.

    Whether the phylogenetic turnover between two samples is greater or less than chance: the
    standardized effect size of `weighted_beta_mntd()` against randomly shuffled taxa (Stegen et al.
    2012, 2013). Values above +2 mean more turnover than expected (**heterogeneous selection**), below
    -2 less (**homogeneous selection**); `assembly_processes()` classifies the pairs.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    weighted : bool, default True
        Use the abundance-weighted beta MNTD, as Stegen et al. and iCAMP do (`weighted_beta_mntd()`), or
        the unweighted one (`beta_mntd()`).
    n_draws : int, default 999
        The number of shuffles (null draws). At least 1 and at most 1e+08.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
    seed : int, default 0
        An integer seed for the shuffles.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A distance matrix of the βNTI values (class `["mieco", "dist"]`, a mieco result of kind `dist`;
        `method` `"beta_nti"`; negative values are normal), with attributes:

        - `beta_mntd`, `null_mean`, `null_sd`: the observed beta MNTD, and the mean and standard
          deviation (divisor n - 1) of the null values, each one per element of the distance matrix, in
          the same order.
        - `n_draws`, `weighted`.

        A pair with an empty sample is `NA`. When every null value equals the observed one (`null_sd` is
        0), βNTI is 0, as in iCAMP.

    References
    ----------
    Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012). Stochastic and deterministic
    assembly processes in subsurface microbial communities. *ISME Journal*, 6(9), 1653-1664.
    https://doi.org/10.1038/ismej.2012.22

    Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W., Murray, C. J., Rockhold, M.
    L., & Konopka, A. (2013). Quantifying community assembly processes and identifying features that
    impose them. *ISME Journal*, 7(11), 2069-2079. https://doi.org/10.1038/ismej.2013.93

    Kembel, S. W. (2009). Disentangling niche and neutral influences on community assembly: assessing
    the performance of community phylogenetic structure tests. *Ecology Letters*, 12(9), 949-960.
    https://doi.org/10.1111/j.1461-0248.2009.01354.x

    Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K.,
    & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial
    community assembly in response to warming. *Nature Communications*, 11, 4717.
    https://doi.org/10.1038/s41467-020-18560-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.beta_nti(study, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_nti.html
    """


@native
def core_abundance(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    detection: float = 0,
    prevalence: float = 0.5,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Core Features (the Core Microbiome).

    The **core microbiome**: the features (taxa, ASVs, genes) found in most samples. A sample **has** a
    feature when the feature reaches `detection` there, and a feature is **core** when it is in at least
    `prevalence` of the samples: by default, non-zero in at least half of them. `detection` and
    `prevalence` mean what they mean in `filter_features()`, fractions or counts (see **The rule**);
    only `prevalence`'s default differs. `core_features()` reports every feature's prevalence and
    abundance with the core at one (`detection`, `prevalence`) pair, and keeps how the core changes over
    a grid of both, which its plot() draws. `core_abundance()` returns only the core's share of each
    sample.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or of relative abundances (samples x features), with values of at least 0.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: find the core separately within each group of samples (a habitat, a body site, a host
        stage, ...). `None`: one core of every sample.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    detection : float, default 0
        How abundant a feature must be in a sample for the sample to have it, at least (`>=`): a
        fraction (above 0 and below 1) is a share of the sample's total (`0.001` is 0.1%); 1 or more is
        in the table's own units, such as reads (exactly `1` is one read); `0` is any non-zero value (`>
        0`). At least 0.
    prevalence : float, default 0.5
        In how many samples (of its group) a feature must be for it to be core, at least (`>=`): a
        fraction (above 0 and below 1) is a share of the samples; a whole number of 1 or more is a
        number of samples (exactly `1` is one sample); `Inf` is every sample (of each group); `0` makes
        every feature core. At least 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `core_abundance`, `alpha`.

        `core_features()`: a data frame, a mieco result of kinds `["core_features", "features"]` (its
        plots: core_features_plots), with one row per feature that has a non-zero value in at least one
        sample (with `groups`, per group and feature: in one of the group's samples). Rows are ordered
        by group, then core features first, then by prevalence and by mean abundance (both descending),
        ties in the table's order. Columns:

        - `group`: The group (a factor; only with `groups`).
        - `feature`: The feature's name (its index if it has none).
        - `n_present`: The number of samples that have the feature (at or above `detection`; above 0 for
          `detection=0`).
        - `prevalence`: `n_present` over the number of samples (of the group).
        - `mean_abundance`, `median_abundance`: The mean and median of the feature's relative abundances
          (each sample divided by its total) over the samples (of the group), zeros included.
        - `core`: `True` for a core feature.

        Attributes (with `groups`, a value per group where it says so):

        - `method`: `"core_features"`.
        - `detection`, `prevalence`: As used.
        - `n_samples`: The samples used (a named integer per group).
        - `n_absent`: The features with no non-zero value, which have no row (per group).
        - `n_left_out`: The samples left out: those whose values are all 0, and with `groups`, those
          whose group is `NA`.
        - `core_abundance`: Each sample's sum of the relative abundances of the core features, named by
          sample (`NA` for a sample whose values are all 0). With `groups`, a list by group of its
          samples' values, each sample's from its own group's core.
        - `quantiles`: q2-feature-table's seven-number summary of each row: a matrix with one row per
          row of the result and columns `"2%"`, `"9%"`, `"25%"`, `"50%"`, `"75%"`, `"91%"` and `"98%"`,
          the quantiles of the feature's relative abundances over the samples (of the group), zeros
          included, as `stats::quantile()` computes them (its default, type 7, is also pandas' linear
          interpolation). Like `n_present_grid`, it is not subset with the rows.
        - `detections`, `prevalences`: The grids, sorted.
        - `n_present_grid`: An integer matrix: the `n_present` of each row (rows as the result's) at
          each of `detections` (columns).
        - `core_sizes`: An integer matrix: the number of core features at each detection (rows) and
          prevalence (columns) of the grids; with `groups`, a list of such matrices, by group.

        `core_abundance()`: the core abundance of each sample, a numeric vector with one value per
        sample, in their order (named when they are), `NA` for samples left out. It is a mieco result of
        kinds `core_abundance` and `alpha` (sample values, see mieco_alpha), titled "Core Abundance",
        which `alpha_test()` can test. With `groups`, each sample's from its own group's core.

    References
    ----------
    Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt for a core microbiome.
    *Environmental Microbiology*, 14, 4–12. https://doi.org/10.1111/j.1462-2920.2011.02585.x

    Neu, A. T., Allen, E. E., & Roy, K. (2021). Defining and quantifying the core microbiome: challenges
    and prospects. *PNAS*, 118, e2104429118. https://doi.org/10.1073/pnas.2104429118

    Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible, interactive, scalable and
    extensible microbiome data science using QIIME 2. *Nature Biotechnology*, 37, 852–857.
    https://doi.org/10.1038/s41587-019-0209-9

    Lahti, L., & Shetty, S. (2017–). *microbiome R package*. https://github.com/microbiome/microbiome

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.core_abundance(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/core_features.html
    """


@native
def core_features(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    detection: float = 0,
    prevalence: float = 0.5,
    detections: Union[float, Sequence[float], None] = None,
    prevalences: Union[float, Sequence[float], None] = None,
    margin: Literal[1, 2] = 1,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Core Features (the Core Microbiome).

    The **core microbiome**: the features (taxa, ASVs, genes) found in most samples. A sample **has** a
    feature when the feature reaches `detection` there, and a feature is **core** when it is in at least
    `prevalence` of the samples: by default, non-zero in at least half of them. `detection` and
    `prevalence` mean what they mean in `filter_features()`, fractions or counts (see **The rule**);
    only `prevalence`'s default differs. `core_features()` reports every feature's prevalence and
    abundance with the core at one (`detection`, `prevalence`) pair, and keeps how the core changes over
    a grid of both, which its plot() draws. `core_abundance()` returns only the core's share of each
    sample.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or of relative abundances (samples x features), with values of at least 0.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: find the core separately within each group of samples (a habitat, a body site, a host
        stage, ...). `None`: one core of every sample.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    detection : float, default 0
        How abundant a feature must be in a sample for the sample to have it, at least (`>=`): a
        fraction (above 0 and below 1) is a share of the sample's total (`0.001` is 0.1%); 1 or more is
        in the table's own units, such as reads (exactly `1` is one read); `0` is any non-zero value (`>
        0`). At least 0.
    prevalence : float, default 0.5
        In how many samples (of its group) a feature must be for it to be core, at least (`>=`): a
        fraction (above 0 and below 1) is a share of the samples; a whole number of 1 or more is a
        number of samples (exactly `1` is one sample); `Inf` is every sample (of each group); `0` makes
        every feature core. At least 0.
    detections : float, or several, default None
        The detection limits of the grid that the plots draw (`n_present_grid` and `core_sizes`), each
        read as `detection` is: all fractions, or all 1 or more (with 0 in either), and of the kind of
        `detection`. `None`: 0 and then 19 values log-spaced from 0.001 to the largest relative
        abundance in the table (below 1), as microbiome's `plot_core()` draws them; with a `detection`
        of 1 or more, from 1 to the largest value. At least 0.
    prevalences : float, or several, default None
        The prevalence thresholds of the grid of core sizes (`core_sizes`), each read as `prevalence`
        is: fractions, numbers of samples, or both. `None`: q2-feature-table's fractions from 0.5 to
        0.95 (`seq(0.5, 1, length.out = 11)` without 1, which is one sample here; add `Inf` for every
        sample). At least 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    split : name of a column of the metadata, or one value per sample, default None
        To find the core separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `core_features`, `features`. Its tables, for `to_frame()`: `"features"`, `"levels"`.

        `core_features()`: a data frame, a mieco result of kinds `["core_features", "features"]` (its
        plots: core_features_plots), with one row per feature that has a non-zero value in at least one
        sample (with `groups`, per group and feature: in one of the group's samples). Rows are ordered
        by group, then core features first, then by prevalence and by mean abundance (both descending),
        ties in the table's order. Columns:

        - `group`: The group (a factor; only with `groups`).
        - `feature`: The feature's name (its index if it has none).
        - `n_present`: The number of samples that have the feature (at or above `detection`; above 0 for
          `detection=0`).
        - `prevalence`: `n_present` over the number of samples (of the group).
        - `mean_abundance`, `median_abundance`: The mean and median of the feature's relative abundances
          (each sample divided by its total) over the samples (of the group), zeros included.
        - `core`: `True` for a core feature.

        Attributes (with `groups`, a value per group where it says so):

        - `method`: `"core_features"`.
        - `detection`, `prevalence`: As used.
        - `n_samples`: The samples used (a named integer per group).
        - `n_absent`: The features with no non-zero value, which have no row (per group).
        - `n_left_out`: The samples left out: those whose values are all 0, and with `groups`, those
          whose group is `NA`.
        - `core_abundance`: Each sample's sum of the relative abundances of the core features, named by
          sample (`NA` for a sample whose values are all 0). With `groups`, a list by group of its
          samples' values, each sample's from its own group's core.
        - `quantiles`: q2-feature-table's seven-number summary of each row: a matrix with one row per
          row of the result and columns `"2%"`, `"9%"`, `"25%"`, `"50%"`, `"75%"`, `"91%"` and `"98%"`,
          the quantiles of the feature's relative abundances over the samples (of the group), zeros
          included, as `stats::quantile()` computes them (its default, type 7, is also pandas' linear
          interpolation). Like `n_present_grid`, it is not subset with the rows.
        - `detections`, `prevalences`: The grids, sorted.
        - `n_present_grid`: An integer matrix: the `n_present` of each row (rows as the result's) at
          each of `detections` (columns).
        - `core_sizes`: An integer matrix: the number of core features at each detection (rows) and
          prevalence (columns) of the grids; with `groups`, a list of such matrices, by group.

        `core_abundance()`: the core abundance of each sample, a numeric vector with one value per
        sample, in their order (named when they are), `NA` for samples left out. It is a mieco result of
        kinds `core_abundance` and `alpha` (sample values, see mieco_alpha), titled "Core Abundance",
        which `alpha_test()` can test. With `groups`, each sample's from its own group's core.

    References
    ----------
    Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt for a core microbiome.
    *Environmental Microbiology*, 14, 4–12. https://doi.org/10.1111/j.1462-2920.2011.02585.x

    Neu, A. T., Allen, E. E., & Roy, K. (2021). Defining and quantifying the core microbiome: challenges
    and prospects. *PNAS*, 118, e2104429118. https://doi.org/10.1073/pnas.2104429118

    Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible, interactive, scalable and
    extensible microbiome data science using QIIME 2. *Nature Biotechnology*, 37, 852–857.
    https://doi.org/10.1038/s41587-019-0209-9

    Lahti, L., & Shetty, S. (2017–). *microbiome R package*. https://github.com/microbiome/microbiome

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.core_features(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/core_features.html
    """


@native
def core_occupancy(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    max_rank: int = 500,
    rule: Literal["last_increase", "elbow"] = "last_increase",
    increase: float = 1.02,
    margin: Literal[1, 2] = 1,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Abundance-Occupancy Core (Shade & Stopnisek).

    Ranks the features by how consistently they occur, then finds how many of the top-ranked features it
    takes to account for the community's Bray-Curtis dissimilarity (Shade & Stopnisek 2019): the
    **core** is the top k at the last rank where adding a feature still raises the mean Bray-Curtis
    dissimilarity by at least 2%, or at the elbow of that curve. A port of ShadeLab's script.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts, rarefied to equal depth (see `rarefy()`), samples x features.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: time points, sites, genotypes, or any other grouping of the samples, to rank features
        by their occupancy within each group and by the number of groups they occupy fully (see
        Ranking). `None`: Rank by occupancy.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    max_rank : int, default 500
        How many of the ranked features the Bray-Curtis curve adds, one at a time: the core is chosen
        among the top `max_rank`. At least 1.
    rule : {"last_increase", "elbow"}, default "last_increase"
        Which cut-off makes the core (the `core` column): `"last_increase"` (default), the last rank
        whose feature raises the mean Bray-Curtis dissimilarity by at least `increase`; or `"elbow"`,
        the rank of the curve's largest first-order difference.
    increase : float, default 1.02
        The ratio of the mean Bray-Curtis dissimilarity at rank k to that at k - 1 that counts as an
        increase, at least (`>=`). At least 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    split : name of a column of the metadata, or one value per sample, default None
        To rank the features and find the core separately within each level of a column of `data` (each
        body site, say), on that level's samples alone: its name, or one value per sample. `None` (the
        default) for one analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `core_occupancy`, `features`. Its tables, for `to_frame()`: `"features"`, `"curve"`,
        `"levels"`.

        A data frame, a mieco result of kinds `["core_occupancy", "features"]` (its plots:
        core_occupancy_plots), with one row per feature, in rank order. Columns:

        - `feature`: The feature's name (its index if it has none).
        - `occupancy`: The share of the samples it is present (non-zero) in.
        - `mean_abundance`: The mean over the samples of its relative abundance (each sample divided by
          its total), zeros included.
        - `index`: With `groups` only: the ranking index, (Σ_g F_g + Σ_g [F_g = 1]) / 2G, between 0 and
          1 (see **Ranking**).
        - `rank`: Its rank: by `index` with `groups`, else by `occupancy`, highest first; ties keep the
          table's order.
        - `core`: `True` for the core: rank at most `last_increase` (or `elbow`, by `rule`).

        Attributes:

        - `method`: `"core_occupancy"`.
        - `curve`: A data frame, one row per rank k up to `max_rank` (or the number of features):
          `rank`; `mean_bc`, the mean over the pairs of samples of their Bray-Curtis dissimilarity on
          the top k features, with the samples' totals as denominators; `proportion_bc`, its share of
          `total_bc`; `increase`, `mean_bc` over that at the rank before (`NA` at rank 1); `fo_diff`,
          the first-order difference that finds the elbow (`NA` at the last rank). Also
          `to_frame("curve")`.
        - `last_increase`, `elbow`: The two cut-offs, ranks: the last rank whose `increase` is at least
          `increase` (1 if none is), and the rank of the largest `fo_diff`.
        - `rule`, `increase`: As used.
        - `total_bc`: The mean Bray-Curtis dissimilarity of the whole table, over the pairs of samples.
        - `depth`: The samples' common total, or `NA` when they differ (and relative abundances were
          used).
        - `n_samples`: The samples used (with `groups`, a named integer per group).
        - `n_left_out`: The samples left out: those whose values are all 0, and with `groups`, those
          whose group is `NA`.

    References
    ----------
    Shade, A., & Stopnisek, N. (2019). Abundance-occupancy distributions to prioritize plant core
    microbiome membership. *Current Opinion in Microbiology*, 49, 50-58.
    https://doi.org/10.1016/j.mib.2019.09.008

    Stopnisek, N., & Shade, A. (2021). Persistent microbiome members in the common bean rhizosphere: an
    integrated analysis of space, time, and plant genotype. *The ISME Journal*, 15, 2708-2722.
    https://doi.org/10.1038/s41396-021-00955-5

    Burns, A. R., Stephens, W. Z., Stagaman, K., Wong, S., Rawls, J. F., Guillemin, K., & Bohannan, B.
    J. M. (2016). Contribution of neutral processes to the assembly of gut microbial communities in the
    zebrafish over host development. *The ISME Journal*, 10, 655–664.
    https://doi.org/10.1038/ismej.2015.142

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.core_occupancy(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/core_occupancy.html
    """


@native
def dbmem(
    space: Union[Matrix, Distances, Columns],
    data: Union[Metadata, None] = None,
    threshold: Union[float, None] = None,
    autocor: Literal["positive", "negative", "non-null", "all"] = "positive",
    cpus: int = DEFAULT,
) -> Result:
    """Distance-Based Moran's Eigenvector Maps.

    Turns the samples' positions into a set of uncorrelated spatial variables, from broad-scale patterns
    to fine-scale ones: distance-based Moran's eigenvector maps (dbMEM, formerly PCNM, principal
    coordinates of neighbour matrices). Used as explanatory variables, in `rda()`, `dbrda()`,
    `varpart()` or `forward_select()`, they model the spatial structure of a community. Gives the same
    MEMs as `adespatial::dbmem()`, computed in parallel C.

    Parameters
    ----------
    space : Result or array or Result or square array or str or list of str
        The samples' positions, as for `moran_i()` but without spatial weights: Coordinates: a data
        frame, or a matrix that isn't square, with one row per sample and one numeric column per
        coordinate; or, with `data`, the names of its coordinate columns.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, whose coordinate columns `space`
        names. `None`: No metadata: variables are given as values, one per sample, not as column names.
    threshold : float, default None
        The truncation distance t: samples at most t apart are neighbours. `None` (the default) uses the
        longest edge of the minimum spanning tree of the distances, the smallest distance that leaves no
        sample, or group of samples, without a neighbour outside it. Above 0.
    autocor : {"positive", "negative", "non-null", "all"}, default "positive"
        Which MEMs to return, by the sign of their spatial autocorrelation (Moran's I), as adespatial's
        `MEM.autocor`: `"positive"`: positive autocorrelation (the default), the MEMs usually used to
        model spatial structure; `"negative"`: negative autocorrelation; `"non-null"`: either; `"all"`:
        all n - 1, including any whose eigenvalue is 0.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dbmem`.

        A numeric matrix with one row per sample (named as the samples of `space`) and one column per
        MEM, named `MEM1`, `MEM2`, ..., in order of decreasing eigenvalue (from broad-scale positive
        autocorrelation to fine-scale negative). Each column has mean 0 and sum of squares n, and the
        columns are orthogonal. Its attributes are:

        - `values`: The eigenvalues, as adespatial gives them: those of the doubly centred spatial
          weights W, divided by n.
        - `moran_i`: Each MEM's Moran's I, with the weights W as they are (`moran_i(x, style =
          "none")`): n² λ/ S_0, for eigenvalue λ (`values`) and S_0 the sum of the weights.
        - `threshold`: The truncation distance t.
        - `method`: `"dbmem"`.

        The matrix can be given as is wherever a table of explanatory variables is taken (or converted
        with `to_frame()`). Columns taken with `[` are a plain matrix, without the attributes. `plot()`
        draws each MEM's Moran's I with `plot_bar()`, and `plot_map()` maps MEMs over the samples'
        coordinates (see dbmem_plots).

    References
    ----------
    Borcard, D., & Legendre, P. (2002). All-scale spatial analysis of ecological data by means of
    principal coordinates of neighbour matrices. *Ecological Modelling*, 153(1-2), 51-68.
    https://doi.org/10.1016/S0304-3800(01)00501-4

    Dray, S., Legendre, P., & Peres-Neto, P. R. (2006). Spatial modelling: a comprehensive framework for
    principal coordinate analysis of neighbour matrices (PCNM). *Ecological Modelling*, 196(3-4),
    483-493. https://doi.org/10.1016/j.ecolmodel.2006.02.015

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.dbmem(["ph", "age"], data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dbmem.html
    """


@native
def dmm(
    counts: Counts,
    n_types: Union[int, Literal["auto"], Sequence[int]] = "auto",
    criterion: Literal["laplace", "aic", "bic"] = "laplace",
    n_starts: int = 1,
    max_iters: int = 1000,
    tol: float = 1e-10,
    eta: float = 0.1,
    nu: float = 0.1,
    seed: int = 0,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Dirichlet-multinomial mixtures.

    Clusters samples into community types with the Dirichlet-multinomial mixture (DMM) model of Holmes,
    Harris & Quince (2012): each type is a Dirichlet distribution of compositions, and each sample's
    counts are a multinomial draw from a composition drawn from its type. The model is fitted by
    expectation maximization (EM) for each number of types, and the number of types is chosen by the
    Laplace approximation to the model evidence.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of raw counts (whole numbers), such as a matrix, a `dgCMatrix` or a phyloseq, rbiom or
        moxi object.
    n_types : int or "auto", or several, default "auto"
        The numbers of types to fit (each from 1 to the number of samples); a single value fixes it.
        `"auto"` fits 1 to 7, or 1 to n for fewer than 7 samples, and says which (see mieco_conditions);
        `None` is the same. At least 1.
    criterion : {"laplace", "aic", "bic"}, default "laplace"
        Which criterion chooses the number of types, the smallest value winning: `"laplace"` (the
        default), the negative log of the Laplace approximation to the model evidence, as in Holmes et
        al. (2012); `"aic"`; or `"bic"`.
    n_starts : int, default 1
        The number of random starts for each number of types; the fit with the largest posterior is
        kept. At least 1 and at most 1e+06.
    max_iters : int, default 1000
        The most EM iterations for each start. At least 1 and at most 1e+09.
    tol : float, default 1e-10
        EM stops when the negative log posterior changes by less than `tol` times its value. At least 0.
    eta : float, default 0.1
        The shape and rate of the Gamma prior on every Dirichlet parameter. Above 0.
    nu : float, default 0.1
        The shape and rate of the Gamma prior on every Dirichlet parameter. Above 0.
    seed : int, default 0
        An integer seed for the random starts.
    margin : {1, 2}, default 1
        If your samples are in the table's rows, set to `1` (the default).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dmm`, `types`.

        A data frame, a mieco result of kinds `dmm` and `types` (see mieco_types), one row per sample,
        with columns `sample`, `type` (a factor, levels `"1"`, `"2"`, ... in decreasing weight) and
        `probability` (the posterior probability of the assigned type). Its attributes:

        - `types`: a data frame, one row per type, with `type`, `n_samples`, `top_feature` (the feature
          of largest Dirichlet mean), `weight` (π_k) and `precision` (A_k).
        - `profiles`: the types × features matrix of Dirichlet means, α_(kj) / A_k.
        - `selection`: a data frame, one row per number of types, with `n_types`, `laplace`, `aic`,
          `bic`, `nle`, `n_iters` (EM iterations), `converged` and `selected`.
        - `posterior`: the samples × types matrix of posterior probabilities z_(ik).
        - `alpha`: the types × features matrix of Dirichlet parameters.
        - `criterion`: the criterion that chose the number of types.
        - `method`: `"dmm"`.

        `plot()` draws the types' profiles (`plot_bar()`); `plot_curve()` draws the criterion against
        the number of types (see types_plots). Its title is "Dirichlet-Multinomial Mixtures".

    References
    ----------
    Holmes, I., Harris, K., & Quince, C. (2012). Dirichlet multinomial mixtures: generative models for
    microbial metagenomics. *PLoS ONE*, 7, e30126. https://doi.org/10.1371/journal.pone.0030126

    Ding, T., & Schloss, P. D. (2014). Dynamics and associations of microbial community types across the
    human body. *Nature*, 509, 357-360. https://doi.org/10.1038/nature13178

    Arthur, D., & Vassilvitskii, S. (2007). k-means++: the advantages of careful seeding. *Proceedings
    of the 18th ACM-SIAM Symposium on Discrete Algorithms*, 1027-1035.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.dmm(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dmm.html
    """


@native
def enterotype(
    x: Union[Counts, Distances],
    n_types: Union[int, Literal["auto"], Sequence[int]] = "auto",
    ch: Literal["medoids", "centroids"] = "medoids",
    counts: Union[Counts, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Enterotypes.

    Clusters samples into community types as Arumugam et al. (2011) did for the human gut: partitioning
    around medoids (PAM) on Jensen-Shannon distances, with the number of types chosen by the
    Calinski-Harabasz (CH) index, and each sample's fit given by its silhouette.

    Parameters
    ----------
    x : table (array, DataFrame or sparse matrix) or Dataset or Result or square array
        A count table (or proportions), from which `jensen()` distances are computed; or a `dist`
        object, such as one from `beta_div()`, used as it is, so that other distances can be tried.
    n_types : int or "auto", or several, default "auto"
        The numbers of types to try (each from 2 to the number of samples minus 1); a single value fixes
        it. `"auto"` tries 2 to 10, or 2 to n - 1 for fewer than 11 samples, and says which (see
        mieco_conditions); `None` is the same. At least 2.
    ch : {"medoids", "centroids"}, default "medoids"
        Which form of the Calinski-Harabasz index chooses the number of types: `"medoids"` (the
        default), as `clusterSim::index.G1(centrotypes = "medoids")` computes it in Arumugam et al.'s
        published script, or `"centroids"`, the pseudo-F of the distances.
    counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        Only with distances as `x`: an optional count table of the same samples (matched by name, or
        else by position), from which each type's mean composition (`profiles`) and `top_feature` are
        computed. `None`: With distances: no profiles of the types.
    margin : {1, 2}, default 1
        If your samples are in the table's rows, set to `1` (the default).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `enterotype`, `types`.

        A data frame, a mieco result of kinds `enterotype` and `types` (see mieco_types), one row per
        sample, with columns `sample`, `type` (a factor) and `silhouette`. Its attributes:

        - `types`: a data frame, one row per type, with `type`, `n_samples`, `top_feature` (the feature
          of largest mean proportion), `medoid` (the medoid sample's name, or its position) and
          `silhouette` (the mean of the type's samples).
        - `profiles`: a types × features matrix of mean proportions, or `None` for distances without
          `counts`.
        - `selection`: a data frame, one row per number of types tried, with `n_types`, `ch`,
          `silhouette` (the mean), `objective` (PAM's mean distance to the nearest medoid) and
          `selected`.
        - `objective`: PAM's mean distance from each sample to its nearest medoid for the chosen number
          of types, after BUILD and after SWAP, as `cluster::pam()` reports it.
        - `ch`: how the CH index was computed, `"medoids"` or `"centroids"`.
        - `method`: `"enterotype"`.

        `plot()` draws the types' profiles (`plot_bar()`; not for distances without `counts`);
        `plot_curve()` draws the CH index against the number of types (see types_plots). Its title is
        "Enterotypes of" the distance's title.

    References
    ----------
    Arumugam, M., Raes, J., Pelletier, E., et al. (2011). Enterotypes of the human gut microbiome.
    *Nature*, 473, 174-180. https://doi.org/10.1038/nature09944

    Costea, P. I., Hildebrand, F., Arumugam, M., et al. (2018). Enterotypes in the landscape of gut
    microbial community composition. *Nature Microbiology*, 3, 8-16.
    https://doi.org/10.1038/s41564-017-0072-8

    Kaufman, L., & Rousseeuw, P. J. (1990). *Finding Groups in Data: An Introduction to Cluster
    Analysis*. Wiley. https://doi.org/10.1002/9780470316801

    Calinski, T., & Harabasz, J. (1974). A dendrite method for cluster analysis. *Communications in
    Statistics*, 3, 1-27. https://doi.org/10.1080/03610927408827101

    Rousseeuw, P. J. (1987). Silhouettes: a graphical aid to the interpretation and validation of
    cluster analysis. *Journal of Computational and Applied Mathematics*, 20, 53-65.
    https://doi.org/10.1016/0377-0427(87)90125-7

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.enterotype(study, n_types=[2, 3])
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/enterotype.html
    """


@native
def feast(
    counts: Counts,
    sources: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    environments: bool = False,
    depth: Union[int, None] = None,
    max_iters: int = 1000,
    tol: float = 1e-06,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Microbial source tracking (FEAST).

    Estimates what share of each **sink** sample's community came from each **source**, and from an
    **unknown** source, by FEAST's expectation-maximization (Shenhav et al. 2019): a maximum-likelihood
    fit of the sink as a mixture of the sources, re-estimating the sources' distributions together with
    the mixing proportions.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of whole-number counts (samples × features), sources and sinks together, or any
        table type listed under "Input Types".
    sources : name of a column of the metadata, or one value per sample
        Each sample's source environment: a vector with one value per sample (matched by name when both
        are named), or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample (matched to the samples by row
        name when both have names), for `sources` to name a column of. `None`: No metadata: variables
        are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    environments : bool, default False
        Pool the source samples of each environment (the values of `sources`) into one source, by
        summing their counts.
    depth : int, default None
        Rarefy every sample (sources and sinks) to this many reads first, or `None` (the default) not to
        rarefy. At least 1.
    max_iters : int, default 1000
        The most EM iterations for each sink. At least 1 and at most 1e+08.
    tol : float, default 1e-06
        The EM stops when the log-likelihood rises by less than this per iteration (checked every 10
        iterations). Above 0.
    seed : int, default 0
        Random seed for the rarefaction (used only with `depth`): any integer.
    split : name of a column of the metadata, or one value per sample, default None
        To track the sources separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `source`. Its tables, for `to_frame()`: `"proportions"`, `"fit"`, `"levels"`.

        A numeric matrix, a mieco result of kind `source` (class `["mieco", "matrix", "array"]`; see
        mieco), as `sourcetracker()`'s: one row per sink, and one column per source, then `"Unknown"`.
        Each row holds the sink's estimated mixing proportions, and sums to 1. The sources are the
        source samples, in the order of `counts`, named by sample; with `environments=True`, the
        environments (in the order of `levels(sources)` for a factor, otherwise sorted by name in the C
        locale).

        Attributes:

        - `n_iters`: The EM iterations run for each sink.
        - `converged`: For each sink, whether the EM stopped by `tol` (`False`: it reached `max_iters`).
        - `log_lik`: Each sink's log-likelihood at the estimates: of the sink and the sources together,
          multinomial coefficients included.
        - `method`: `"feast"`.

        It is still a matrix: `x[, "Unknown"]`, `rowSums(x)` and `barplot(t(x))` work as for any other.
        `plot()` draws the usual stacked bar chart, with `plot_bar()` (see source_plots);
        `to_frame("fit")` gives the attributes as a table.

    References
    ----------
    Shenhav, L., Thompson, M., Joseph, T. A., Briscoe, L., Furman, O., Bogumil, D., Mizrahi, I., Pe'er,
    I., & Halperin, E. (2019). FEAST: fast expectation-maximization for microbial source tracking.
    *Nature Methods*, 16, 627-632. https://doi.org/10.1038/s41592-019-0431-x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.feast(study, sources="source")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/feast.html
    """


@native
def geo_dist(
    space: Union[Matrix, Columns],
    data: Union[Metadata, None] = None,
    method: Literal["haversine", "geodesic"] = "haversine",
    radius: float = 6371.0088,
    units: Literal["km", "m"] = "km",
    cpus: int = DEFAULT,
) -> Result:
    """Great-Circle and Geodesic Distances Between Sites.

    Distances between sampling sites from their longitudes and latitudes, as a distance matrix that
    `mantel()`, `mantel_partial()`, `mantel_correlogram()`, `mantel_regression()`, `moran_i()` and
    `dbmem()` take as it is: along a great circle of a sphere (the haversine formula, the default), or
    along the geodesic of the WGS84 ellipsoid (Karney's algorithm, as `geosphere::distGeo()` and
    `geodist(measure = "geodesic")`). In kilometres by default. Computed in parallel C.

    Parameters
    ----------
    space : Result or array or str or list of str
        The sites' positions, longitude first, then latitude, in decimal degrees (east and north
        positive), one row per site: a data frame or a numeric matrix with two columns; or with `data`,
        the names of its two columns, such as `["Long", "Lat"]`.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per site, whose columns `space` names.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    method : {"haversine", "geodesic"}, default "haversine"
        `"haversine"` (the default): the great-circle distance on a sphere of radius `radius`.
    radius : float, default 6371.0088
        For `method="haversine"`: the sphere's radius, in kilometres whatever `units` is. Above 0 and at
        most 100000.
    units : {"km", "m"}, default "km"
        The units of the distances: `"km"` (the default) or `"m"`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object of the distances between the sites, in `units`, labelled with the sites' names
        when they have them, with attributes `method` (`"haversine"` or `"geodesic"`), `radius` (the
        haversine's, in km) and `units`.

    References
    ----------
    Karney, C. F. F. (2013). Algorithms for geodesics. *Journal of Geodesy*, 87, 43-55.
    https://doi.org/10.1007/s00190-012-0578-z

    Moritz, H. (2000). Geodetic Reference System 1980. *Journal of Geodesy*, 74, 128-133.
    https://doi.org/10.1007/s001900050278

    Sinnott, R. W. (1984). Virtues of the haversine. *Sky and Telescope*, 68(2), 159.

    Vincenty, T. (1975). Direct and inverse solutions of geodesics on the ellipsoid with application of
    nested equations. *Survey Review*, 23(176), 88-93. https://doi.org/10.1179/sre.1975.23.176.88

    Examples
    --------

    No example: its sites have longitudes and latitudes, and the study's samples have none.

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/geo_dist.html
    """


@native
def icamp(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    max_distance: float = 0.2,
    min_bin_size: int = 24,
    index: Literal["confidence", "ses_rc"] = "confidence",
    nti_threshold: float = 1.96,
    rc_threshold: float = 0.95,
    conf_threshold: float = 0.975,
    n_draws: int = 1000,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """iCAMP: Community Assembly by Phylogenetic Bin.

    How much of the turnover between each pair of samples is due to **selection**, **dispersal** and
    **drift**, as fractions that add up to 1, by Ning et al.'s (2020) iCAMP: Stegen et al.'s framework
    (`assembly_processes()`) applied within **phylogenetic bins**, groups of closely related taxa, where
    phylogenetic turnover is a better guide to niche turnover than over the whole community. Each bin's
    process in each pair is weighted by the bin's abundance in the two samples, so a pair is not given
    one label, and the bins (lineages) behind each process are known.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × taxa, see `margin`), or any of the other objects listed in
        "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A phylogenetic tree (a `phylo` object, as `read_tree()` returns) whose tips are the taxa of
        `counts`, rooted: the bins are cut at a depth below the root. `None`: Taken from `counts` (a
        phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree
        is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`, the dissimilarities among the taxa (a `dist`, or a square matrix, with the
        taxa's names). `None`: The features' distances come from `tree`.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: the samples' groups (one value per sample, or the name of a column of `data`). `None`:
        Default: `None` (all pairs, one group).
    data : DataFrame, dict of columns or Dataset, default None
        A data frame with one row per sample, holding `groups`. `None`: Default: `None` Samples with a
        missing value (`NA`) in a variable the call uses are left out, with a warning: see
        mieco_missing.
    max_distance : float, default 0.2
        The phylogenetic distance within which taxa are put in one bin before small bins are merged
        (iCAMP's `ds`): the tree is cut at depth (D - `max_distance`)/2 below its root, D its largest
        distance between two tips, so that the taxa of a clade below the cut are at most `max_distance`
        apart on an ultrametric tree. At least 0.
    min_bin_size : int, default 24
        The fewest taxa in a bin (iCAMP's `bin.size.limit`): smaller bins are merged with their nearest
        relatives (see "Details"). At least 1.
    index : {"confidence", "ses_rc"}, default "confidence"
        How each bin's null values are judged: `"confidence"` (iCAMP's default `"Confidence"`): the
        share of null values on the other side of the observed one, above `conf_threshold`; or
        `"ses_rc"` (iCAMP's `"SES.RC"`, Stegen's framework): βNRI against `nti_threshold` and RC_bray
        against `rc_threshold`.
    nti_threshold : float, default 1.96
        With `index="ses_rc"`: |βNRI| above this is selection. At least 0.
    rc_threshold : float, default 0.95
        With `index="ses_rc"`: |RC_bray| above this is dispersal. At least 0.
    conf_threshold : float, default 0.975
        With `index="confidence"`: a share of null values above this (one-sided) is significant. At
        least 0 and at most 1.
    n_draws : int, default 1000
        The number of null draws: shuffles of each bin's taxa across its tips, and null communities. At
        least 2 and at most 1e+08.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the shuffles.
    split : name of a column of the metadata, or one value per sample, default None
        To find the processes separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `icamp`. Its tables, for `to_frame()`: `"pairs"`, `"groups"`, `"bins"`,
        `"contributions"`, `"taxa"`, `"levels"`.

        A list of data frames.

        - `pairs`: One row per pair of samples analysed: `sample_1`, `sample_2`, their `group` (with
          `groups`), and the relative importance of the five processes in their turnover,
          `homogeneous_selection`, `heterogeneous_selection`, `homogenizing_dispersal`,
          `dispersal_limitation` and `drift`, which add up to 1 (`NA` for a pair with an empty sample).
        - `groups`: One row for all the pairs (`group` `"all"`) and, with `groups`, one per group:
          `n_pairs` and the mean importance of each process over the pairs (iCAMP's `Pt`).
        - `bins`: One row per bin, for all the pairs and, with `groups`, for each group: `group`, `bin`,
          `n_taxa`, `abundance` (the bin's mean relative abundance in the samples of the pairs),
          `process` (the process of most importance in the bin) and the relative importance of each
          process in the bin's turnovers (iCAMP's `Ptk`).
        - `contributions`: Likewise, the bin's contribution to each process, `abundance` times its
          importance in the bin (iCAMP's `BPtk`): over the bins, they add up to the group's importance
          of the process.
        - `taxa`: Each taxon's `bin` (`NA` for taxa absent from every sample, which are left out).

        Attributes: `index`, `nti_threshold`, `rc_threshold`, `conf_threshold`, `n_draws`,
        `max_distance`, `min_bin_size`, and `cut`, the depth below the root at which the tree was cut.

        `to_frame(part)` gives each part; `plot()` draws them (see icamp_plots).

    References
    ----------
    Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K.,
    & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial
    community assembly in response to warming. *Nature Communications*, 11, 4717.
    https://doi.org/10.1038/s41467-020-18560-z

    Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W., Murray, C. J., Rockhold, M.
    L., & Konopka, A. (2013). Quantifying community assembly processes and identifying features that
    impose them. *ISME Journal*, 7(11), 2069-2079. https://doi.org/10.1038/ismej.2013.93

    Stegen, J. C., Lin, X., Fredrickson, J. K., & Konopka, A. E. (2015). Estimating and mapping
    ecological processes influencing microbial community assembly. *Frontiers in Microbiology*, 6, 370.
    https://doi.org/10.3389/fmicb.2015.00370

    Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002). Phylogenies and community
    ecology. *Annual Review of Ecology and Systematics*, 33, 475-505.
    https://doi.org/10.1146/annurev.ecolsys.33.010802.150448

    Kembel, S. W. (2009). Disentangling niche and neutral influences on community assembly: assessing
    the performance of community phylogenetic structure tests. *Ecology Letters*, 12(9), 949-960.
    https://doi.org/10.1111/j.1461-0248.2009.01354.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.icamp(study, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/icamp.html
    """


@native
def mntd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Mean Nearest Taxon Distance (MNTD).

    How closely related the taxa in each sample are, along a phylogeny (or any dissimilarity among the
    taxa): the mean phylogenetic distance between pairs of the sample's taxa (MPD), or from each taxon
    to its nearest relative in the sample (MNTD) (Webb 2000; Webb et al. 2002). MPD responds to
    structure deep in the tree, MNTD to structure near its tips. The `weighted_*` forms weight each
    taxon by its abundance. To test them against a null model (NRI and NTI), see `mpd_ses()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths (none negative or missing), whose tips include every taxon
        of `counts` (see `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

        A numeric vector with one value per sample, named by sample. A sample with fewer than two taxa
        is `NA`.

    References
    ----------
    Webb, C. O. (2000). Exploring the phylogenetic structure of ecological communities: an example for
    rain forest trees. *American Naturalist*, 156(2), 145-155. https://doi.org/10.1086/303378

    Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002). Phylogenies and community
    ecology. *Annual Review of Ecology and Systematics*, 33, 475-505.
    https://doi.org/10.1146/annurev.ecolsys.33.010802.150448

    Rao, C. R. (1982). Diversity and dissimilarity coefficients: a unified approach. *Theoretical
    Population Biology*, 21(1), 24-43. https://doi.org/10.1016/0040-5809(82)90004-1

    Botta-Dukát, Z. (2005). Rao's quadratic entropy as a measure of functional diversity based on
    multiple traits. *Journal of Vegetation Science*, 16(5), 533-540.
    https://doi.org/10.1111/j.1654-1103.2005.tb02393.x

    Kembel, S. W., Cowan, P. D., Helmus, M. R., Cornwell, W. K., Morlon, H., Ackerly, D. D., Blomberg,
    S. P., & Webb, C. O. (2010). Picante: R tools for integrating phylogenies and ecology.
    *Bioinformatics*, 26(11), 1463-1464. https://doi.org/10.1093/bioinformatics/btq166

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mntd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mpd.html
    """


@native
def mntd_ses(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    weighted: bool = False,
    null_model: Literal["taxa_labels", "richness", "frequency", "sample_pool", "phylogeny_pool", "independent_swap", "trial_swap"] = "taxa_labels",
    n_draws: int = 999,
    n_swaps: int = 1000,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Net Relatedness and Nearest Taxon Indices (SES of MPD and MNTD).

    Tests whether the taxa in each sample are more closely related (phylogenetic clustering) or more
    distantly related (overdispersion) than in random communities: the standardized effect sizes of
    `mpd()` and `mntd()` against a null model. Their negatives are Webb's Net Relatedness Index
    (**NRI**, from MPD) and Nearest Taxon Index (**NTI**, from MNTD), so positive values mean
    clustering. This is picante's `ses.mpd()` and `ses.mntd()`, and phylocom's `comstruct`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths (none negative or missing), whose tips include every taxon
        of `counts` (see `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    weighted : bool, default False
        Weight each taxon by its abundance: `weighted_mpd()` and `weighted_mntd()` (picante's
        `abundance.weighted`, phylocom's `-a`).
    null_model : {"taxa_labels", "richness", "frequency", "sample_pool", "phylogeny_pool", "independent_swap", "trial_swap"}, default "taxa_labels"
        How the random communities are made.
    n_draws : int, default 999
        The number of random communities per sample (picante's `runs`). At least 1 and at most 1e+08.
    n_swaps : int, default 1000
        For the two swap models: the number of swaps that make each random table from the observed one
        (picante's `iterations`). At least 0 and at most 1e+09.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the random communities.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mntd_ses`.

        A data frame with one row per sample, a mieco result of kind `mpd_ses` (`mntd_ses`) that
        `plot_dotchart()` draws (see "Plots" below), with columns:

        - `sample`: The sample's name.
        - `n_taxa`: Its number of taxa (non-zero values).
        - `obs`: Its MPD (MNTD).
        - `null_mean`, `null_sd`: The mean and standard deviation (divisor n - 1) of MPD (MNTD) over the
          random communities.
        - `z`: The standardized effect size, `(obs - null_mean) / null_sd` (picante's `mpd.obs.z`).
        - `nri` (`nti`): `-z`.
        - `rank`: The rank of `obs` among itself and the random values, ties averaged.
        - `p_value`: `rank / (n_draws + 1)`: the lower tail, so a small `p_value` means clustering, and
          one near 1 overdispersion (picante's `mpd.obs.p`).
        - `n_draws`: The random communities used: those where MPD (MNTD) is defined (with `"frequency"`,
          a random sample can have fewer than two taxa).

        With `null_model="exact"`, `null_mean` and `null_sd` are exact, and `rank`, `p_value` and
        `n_draws` are `NA`.

        Attributes: `method` (`"mpd_ses"` or `"mntd_ses"`), `null_model`, `n_draws` (as given),
        `n_swaps` (the swap models only) and `weighted`.

    References
    ----------
    Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002). Phylogenies and community
    ecology. *Annual Review of Ecology and Systematics*, 33, 475-505.
    https://doi.org/10.1146/annurev.ecolsys.33.010802.150448

    Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software for the analysis of
    phylogenetic community structure and trait evolution. *Bioinformatics*, 24(18), 2098-2100.
    https://doi.org/10.1093/bioinformatics/btn358

    Kembel, S. W. (2009). Disentangling niche and neutral influences on community assembly: assessing
    the performance of community phylogenetic structure tests. *Ecology Letters*, 12(9), 949-960.
    https://doi.org/10.1111/j.1461-0248.2009.01354.x

    Hardy, O. J. (2008). Testing the spatial phylogenetic structure of local communities: statistical
    performances of different null models and test statistics on a locally neutral community. *Journal
    of Ecology*, 96(5), 914-926. https://doi.org/10.1111/j.1365-2745.2008.01421.x

    Gotelli, N. J. (2000). Null model analysis of species co-occurrence patterns. *Ecology*, 81(9),
    2606-2621. https://doi.org/10.1890/0012-9658(2000)081[2606:NMAOSC]2.0.CO;2

    Miklós, I., & Podani, J. (2004). Randomization of presence-absence matrices: comments and new
    algorithms. *Ecology*, 85(1), 86-92. https://doi.org/10.1890/03-0101

    Tsirogiannis, C., Sandel, B., & Cheliotis, D. (2012). Efficient computation of popular phylogenetic
    tree measures. *Algorithms in Bioinformatics* (WABI 2012), LNCS 7534, 30-43.
    https://doi.org/10.1007/978-3-642-33122-0_3

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mntd_ses(study, n_draws=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mpd_ses.html
    """


@native
def moran_i(
    x: Samples,
    space: Union[Matrix, Distances, Columns],
    data: Union[Metadata, None] = None,
    style: Literal["row", "binary", "variance", "none"] = "row",
    alternative: Literal["two.sided", "less", "greater"] = "greater",
    permutations: Union[int, Matrix] = 999,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Moran's I Test of Spatial Autocorrelation.

    Tests whether a numeric variable, such as a taxon's abundance or a sample's alpha diversity, is more
    similar (or less similar) at nearby sites than at distant ones. Gives the same statistic and
    analytic tests as PySAL's `esda.Moran`, with a permutation test computed in parallel C.

    Parameters
    ----------
    x : name of a column of the metadata, or one value per sample
        The variable: a numeric vector with one value per sample, matched to the samples of `space` by
        name when both have names, otherwise in the same order.
    space : Result or array or Result or square array or str or list of str
        The samples' positions, in one of three forms: Spatial weights: a square numeric matrix, samples
        × samples, where `space[i, j]` is the weight of sample `j` as a neighbour of sample `i`: larger
        for closer samples, and 0 for samples that aren't neighbours.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, whose columns `x` and `space`
        can name. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    style : {"row", "binary", "variance", "none"}, default "row"
        How the weights are transformed before use, as esda's `transformation` (and spdep's `style`):
        `"row"`: row-standardised, so that each sample's weights sum to 1 (esda's and spdep's default);
        `"binary"`: every non-zero weight becomes 1; `"variance"`: variance-stabilising (Tiefelsdorf et
        al. 1999): each sample's weights are divided by the square root of their sum of squares, then
        all are scaled to sum to the number of samples; `"none"`: as given.
    alternative : {"two.sided", "less", "greater"}, default "greater"
        Which values of I count as more extreme than the observed one, for both the permutation and the
        analytic p-values: `"greater"` (more positive: neighbours are more alike than by chance),
        `"less"` (more negative: neighbours are less alike), or `"two.sided"`.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    seed : int, default 0
        An integer seed for the random permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `moran_i`, `test`. Its tables, for `to_frame()`: `"test"`.

        A list with:

        - `statistic`: Moran's I, `c(I = ...)`.
        - `p_value`: The permutation p-value.
        - `z`: The standardized effect size, `(I - mean(i_perm)) / sd(i_perm)`.
        - `n_perm`: The number of permutations.
        - `expected`: The expected value of I under no spatial autocorrelation, -1 / (n - 1).
        - `sd_norm`, `p_value_norm`: The standard deviation of I, and the analytic p-value of (I - E[I])
          / sd, under the normality assumption (esda's `seI_norm` and `p_norm`).
        - `sd_rand`, `p_value_rand`: The same under the randomisation assumption (esda's `seI_rand` and
          `p_rand`; spdep's default; and `ape::Moran.I()`'s `sd` and `p.value`).
        - `style`: How the weights were transformed.
        - `alternative`: `"greater"`, `"less"`, or `"two.sided"`.
        - `n`: The number of samples.
        - `space_type`: What `space` was, which says how the weights were made: `"weights"`,
          `"distances"` or `"coordinates"`.
        - `permutation`: `"free"` or `"supplied matrix"`.

        Attribute `i_perm` is a vector of the statistics of the permutations, as esda's `sim`.
        `to_frame()` gives the main results as one row, and `plot()` draws `plot_null()` (see
        test_plots).

    References
    ----------
    Cliff, A. D., & Ord, J. K. (1981). *Spatial Processes: Models and Applications*. Pion.

    Moran, P. A. P. (1950). Notes on continuous stochastic phenomena. *Biometrika*, 37(1/2), 17-23.
    https://doi.org/10.2307/2332142

    Tiefelsdorf, M., Griffith, D. A., & Boots, B. (1999). A variance-stabilizing coding scheme for
    spatial link matrices. *Environment and Planning A*, 31(1), 165-180. https://doi.org/10.1068/a310165

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.moran_i("dna", space=["ph", "age"], data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/moran_i.html
    """


@native
def mpd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Mean Pairwise Distance (MPD).

    How closely related the taxa in each sample are, along a phylogeny (or any dissimilarity among the
    taxa): the mean phylogenetic distance between pairs of the sample's taxa (MPD), or from each taxon
    to its nearest relative in the sample (MNTD) (Webb 2000; Webb et al. 2002). MPD responds to
    structure deep in the tree, MNTD to structure near its tips. The `weighted_*` forms weight each
    taxon by its abundance. To test them against a null model (NRI and NTI), see `mpd_ses()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths (none negative or missing), whose tips include every taxon
        of `counts` (see `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

        A numeric vector with one value per sample, named by sample. A sample with fewer than two taxa
        is `NA`.

    References
    ----------
    Webb, C. O. (2000). Exploring the phylogenetic structure of ecological communities: an example for
    rain forest trees. *American Naturalist*, 156(2), 145-155. https://doi.org/10.1086/303378

    Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002). Phylogenies and community
    ecology. *Annual Review of Ecology and Systematics*, 33, 475-505.
    https://doi.org/10.1146/annurev.ecolsys.33.010802.150448

    Rao, C. R. (1982). Diversity and dissimilarity coefficients: a unified approach. *Theoretical
    Population Biology*, 21(1), 24-43. https://doi.org/10.1016/0040-5809(82)90004-1

    Botta-Dukát, Z. (2005). Rao's quadratic entropy as a measure of functional diversity based on
    multiple traits. *Journal of Vegetation Science*, 16(5), 533-540.
    https://doi.org/10.1111/j.1654-1103.2005.tb02393.x

    Kembel, S. W., Cowan, P. D., Helmus, M. R., Cornwell, W. K., Morlon, H., Ackerly, D. D., Blomberg,
    S. P., & Webb, C. O. (2010). Picante: R tools for integrating phylogenies and ecology.
    *Bioinformatics*, 26(11), 1463-1464. https://doi.org/10.1093/bioinformatics/btq166

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mpd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mpd.html
    """


@native
def mpd_ses(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    weighted: bool = False,
    null_model: Literal["taxa_labels", "richness", "frequency", "sample_pool", "phylogeny_pool", "independent_swap", "trial_swap", "exact"] = "taxa_labels",
    n_draws: int = 999,
    n_swaps: int = 1000,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Net Relatedness and Nearest Taxon Indices (SES of MPD and MNTD).

    Tests whether the taxa in each sample are more closely related (phylogenetic clustering) or more
    distantly related (overdispersion) than in random communities: the standardized effect sizes of
    `mpd()` and `mntd()` against a null model. Their negatives are Webb's Net Relatedness Index
    (**NRI**, from MPD) and Nearest Taxon Index (**NTI**, from MNTD), so positive values mean
    clustering. This is picante's `ses.mpd()` and `ses.mntd()`, and phylocom's `comstruct`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths (none negative or missing), whose tips include every taxon
        of `counts` (see `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    weighted : bool, default False
        Weight each taxon by its abundance: `weighted_mpd()` and `weighted_mntd()` (picante's
        `abundance.weighted`, phylocom's `-a`).
    null_model : {"taxa_labels", "richness", "frequency", "sample_pool", "phylogeny_pool", "independent_swap", "trial_swap", "exact"}, default "taxa_labels"
        How the random communities are made.
    n_draws : int, default 999
        The number of random communities per sample (picante's `runs`). At least 1 and at most 1e+08.
    n_swaps : int, default 1000
        For the two swap models: the number of swaps that make each random table from the observed one
        (picante's `iterations`). At least 0 and at most 1e+09.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the random communities.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mpd_ses`.

        A data frame with one row per sample, a mieco result of kind `mpd_ses` (`mntd_ses`) that
        `plot_dotchart()` draws (see "Plots" below), with columns:

        - `sample`: The sample's name.
        - `n_taxa`: Its number of taxa (non-zero values).
        - `obs`: Its MPD (MNTD).
        - `null_mean`, `null_sd`: The mean and standard deviation (divisor n - 1) of MPD (MNTD) over the
          random communities.
        - `z`: The standardized effect size, `(obs - null_mean) / null_sd` (picante's `mpd.obs.z`).
        - `nri` (`nti`): `-z`.
        - `rank`: The rank of `obs` among itself and the random values, ties averaged.
        - `p_value`: `rank / (n_draws + 1)`: the lower tail, so a small `p_value` means clustering, and
          one near 1 overdispersion (picante's `mpd.obs.p`).
        - `n_draws`: The random communities used: those where MPD (MNTD) is defined (with `"frequency"`,
          a random sample can have fewer than two taxa).

        With `null_model="exact"`, `null_mean` and `null_sd` are exact, and `rank`, `p_value` and
        `n_draws` are `NA`.

        Attributes: `method` (`"mpd_ses"` or `"mntd_ses"`), `null_model`, `n_draws` (as given),
        `n_swaps` (the swap models only) and `weighted`.

    References
    ----------
    Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002). Phylogenies and community
    ecology. *Annual Review of Ecology and Systematics*, 33, 475-505.
    https://doi.org/10.1146/annurev.ecolsys.33.010802.150448

    Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software for the analysis of
    phylogenetic community structure and trait evolution. *Bioinformatics*, 24(18), 2098-2100.
    https://doi.org/10.1093/bioinformatics/btn358

    Kembel, S. W. (2009). Disentangling niche and neutral influences on community assembly: assessing
    the performance of community phylogenetic structure tests. *Ecology Letters*, 12(9), 949-960.
    https://doi.org/10.1111/j.1461-0248.2009.01354.x

    Hardy, O. J. (2008). Testing the spatial phylogenetic structure of local communities: statistical
    performances of different null models and test statistics on a locally neutral community. *Journal
    of Ecology*, 96(5), 914-926. https://doi.org/10.1111/j.1365-2745.2008.01421.x

    Gotelli, N. J. (2000). Null model analysis of species co-occurrence patterns. *Ecology*, 81(9),
    2606-2621. https://doi.org/10.1890/0012-9658(2000)081[2606:NMAOSC]2.0.CO;2

    Miklós, I., & Podani, J. (2004). Randomization of presence-absence matrices: comments and new
    algorithms. *Ecology*, 85(1), 86-92. https://doi.org/10.1890/03-0101

    Tsirogiannis, C., Sandel, B., & Cheliotis, D. (2012). Efficient computation of popular phylogenetic
    tree measures. *Algorithms in Bioinformatics* (WABI 2012), LNCS 7534, 30-43.
    https://doi.org/10.1007/978-3-642-33122-0_3

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.mpd_ses(study, n_draws=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mpd_ses.html
    """


@native
def neutral_model(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    pool: Union[Counts, None] = None,
    margin: Literal[1, 2] = 1,
    conf_level: float = 0.95,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Sloan's Neutral Community Model.

    Fits Sloan et al.'s (2006) neutral community model to a count table, as Burns et al. (2016) do: each
    feature's **occurrence frequency** (the share of samples it is detected in) against its **mean
    relative abundance**, with one free parameter, the immigration probability m. Features detected more
    often than the fit predicts (above its confidence band) may be favoured by the habitat or disperse
    well; those detected less often (below it) may be dispersal-limited or selected against.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features) of whole numbers, rarefied to equal depth (see `rarefy()`).
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: fit the model separately within each group of samples (a habitat, a host stage, ...).
        `None`: one fit to every sample.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    pool : table (array, DataFrame or sparse matrix) or Dataset, default None
        Optional count table (samples × features, the same `margin` as `counts`) of the source
        metacommunity: each feature's mean relative abundance p is its share of the pool's counts
        instead of the share of the counts in `counts`. `None`: the samples themselves.
    margin : {1, 2}, default 1
        The margin containing samples.
    conf_level : float, default 0.95
        The confidence level of the interval for m and of the Wilson band around the fit: a number
        strictly between 0 and 1. Above 0 and below 1.
    split : name of a column of the metadata, or one value per sample, default None
        To fit the model separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `neutral_model`, `features`. Its tables, for `to_frame()`: `"features"`, `"fit"`,
        `"levels"`.

        A data frame, a mieco result of kinds `["neutral_model", "features"]` that `plot_neutral()` and
        `plot_binomial()` draw (see neutral_model_plots), one row per feature fitted (with `groups`, per
        group and feature), ordered by mean abundance (within each group), with columns:

        - `group`: The group (a factor; only with `groups`).
        - `feature`: The feature's name (its index if it has none).
        - `mean_abundance`: p, its mean relative abundance in the metacommunity: its share of all the
          counts (of the group, or of `pool`).
        - `occurrence`: The share of the samples it is present in.
        - `predicted`: The neutral model's occurrence at the fitted m.
        - `lower`, `upper`: The Wilson interval (Wilson 1927) of a proportion `predicted` among
          `n_samples` samples, at `conf_level`.
        - `partition`: `"above"` (`occurrence > upper`), `"below"` (`occurrence < lower`) or
          `"neutral"`: a factor. A difference must exceed 10^(-12), so that rounding doesn't decide at
          the band's edges (at occurrence 1, the upper end is 1 to within rounding).
        - `predicted_binomial`, `predicted_poisson`: The occurrence that random sampling alone predicts:
          1 - (1 - p)^N (binomial) and 1 - e^(-Np) (Poisson), with no parameter to fit.

        Features that are absent from every sample (of the group), or whose p is 0, can't be fitted and
        are left out (as Burns et al. do); their names are in attribute `dropped`.

        Attributes, each a number (with `groups`, a named vector, one value per group):

        - `method`: `"neutral_model"`.
        - `m`, `m_lower`, `m_upper`: The least-squares immigration probability and its profile
          confidence interval at `conf_level` (0 or `Inf` when the residual sum of squares stays within
          the cutoff on that side).
        - `m_se`: The standard error of `m` by the delta method, as neufit (lmfit) reports it.
        - `nm`: Nm, the number of immigrants per generation.
        - `n_individuals`: N, the reads per sample (their mean).
        - `detection`: The detection limit 1/N.
        - `n_samples`: The number of samples fitted.
        - `r_squared`, `rmse`, `aic`, `bic`: The fit's R² (1 - SS_(res) / SS_(tot); it can be negative,
          and is `NA` when every feature has the same occurrence), the root mean squared error
          √(SS_(res) / (K - 1)) for K features, and the AIC and BIC of a Gaussian likelihood of the
          residuals (2 parameters: m and the variance).
        - `r_squared_binomial`, `rmse_binomial`, `aic_binomial`, `bic_binomial`, and the same with
          `_poisson`: The same for the binomial and Poisson models, whose likelihoods have a fitted mean
          and variance (2 parameters), as Burns et al.'s. A lower AIC than the neutral model's means
          random sampling alone fits better.
        - `conf_level`: As given.
        - `dropped`: The features left out (with `groups`, a list by group).

    References
    ----------
    Sloan, W. T., Lunn, M., Woodcock, S., Head, I. M., Nee, S., & Curtis, T. P. (2006). Quantifying the
    roles of immigration and chance in shaping prokaryote community structure. *Environmental
    Microbiology*, 8, 732–740. https://doi.org/10.1111/j.1462-2920.2005.00956.x

    Burns, A. R., Stephens, W. Z., Stagaman, K., Wong, S., Rawls, J. F., Guillemin, K., & Bohannan, B.
    J. M. (2016). Contribution of neutral processes to the assembly of gut microbial communities in the
    zebrafish over host development. *The ISME Journal*, 10, 655–664.
    https://doi.org/10.1038/ismej.2015.142

    Sieber, M., Pita, L., Weiland-Bräuer, N., et al. (2019). Neutrality in the metaorganism. *PLoS
    Biology*, 17, e3000298. https://doi.org/10.1371/journal.pbio.3000298

    Wilson, E. B. (1927). Probable inference, the law of succession, and statistical inference. *Journal
    of the American Statistical Association*, 22, 209–212.
    https://doi.org/10.1080/01621459.1927.10502953

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.neutral_model(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/neutral_model.html
    """


@native
def niche_breadth(
    counts: Counts,
    index: Literal["levins_std", "levins", "shannon", "hurlbert", "feinsinger", "occurrence"] = "levins_std",
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    resources: Union[float, Sequence[float], None] = None,
    norm: str = "percent",
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Niche Breadth, and Generalists and Specialists.

    How evenly each feature spreads over **states** (samples, or groups of samples): Levins' niche
    breadth and its relatives (`niche_breadth()`); each feature classed as a **habitat generalist**,
    **specialist** or neither by comparing its breadth with null tables that keep the margins
    (`niche_breadth_test()`, as EcolUtils' `spec.gen()`); and each sample's community-level breadth, the
    mean breadth of its features (`niche_breadth_community()`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or other non-negative values (samples × features).
    index : {"levins_std", "levins", "shannon", "hurlbert", "feinsinger", "occurrence"}, default "levins_std"
        Which index to compute: `"levins_std"` (the default), `"levins"`, `"shannon"`, `"hurlbert"`,
        `"feinsinger"` or `"occurrence"`; see Details.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: states are groups of samples (habitats, sites, bins of a gradient) instead of single
        samples, and a feature's value in a state is the mean of its (normalized) values over the
        group's samples. `None`: each sample is a state.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    resources : float, or several, default None
        Optional: how much of the resource (or habitat) each state offers, q_j, for `"hurlbert"` and
        `"feinsinger"`. `None`: every state offers the same, q_j = 1/K. Above 0.
    norm : {"none", "percent", "chord", "hellinger", "binary"}, default "percent"
        How each sample's values are normalized before states are compared: `"percent"` (the default:
        relative abundances, so that a deeply sequenced sample doesn't count for more than a shallow
        one), `"none"` (the values as given, as spaa, MicroNiche and EcolUtils use them), `"hellinger"`
        (square roots of relative abundances), `"chord"` (each sample scaled to unit length) or
        `"binary"` (presence / absence).
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `niche_breadth`, `features`.

        `niche_breadth()`: a data frame, a mieco result of kinds `["niche_breadth", "features"]` that
        `plot_breadth()` draws (see niche_breadth_plots), one row per feature, with columns `feature`,
        `total` (the sum of its state values: its normalized values, averaged within groups),
        `occurrence` (the number of states it is present in) and one column per `index`. A feature
        absent from every state has `NA` indices. Attributes: `method` (`"niche_breadth"`), `n_states`
        (K), `norm` (the units of `total`), and `resources` (the q_j used, named by state) when `index`
        includes `"hurlbert"` or `"feinsinger"`.

        `niche_breadth_test()`: a data frame, a mieco result of kinds `["niche_breadth_test",
        "features"]` that `plot_occurrence()` and `plot_breadth()` draw, one row per feature, with
        columns:

        - `feature`, `total`, `occurrence`: As in `niche_breadth()`.
        - `obs`: The feature's `index`.
        - `null_mean`, `null_sd`: The mean and standard deviation of its null values.
        - `lower`, `upper`: The (1 -`conf_level`)/2 and (1 +`conf_level`)/2 quantiles of its null values
          (`stats::quantile()`'s default type 7, as EcolUtils).
        - `z`: (`obs`-`null_mean`) /`null_sd` (`NA` when the null values are all equal, to within
          rounding).
        - `p_value`: The two-sided permutation p-value: twice the smaller of the shares of null values
          at or above `obs` and at or below it, counting `obs` itself among them, at most 1. A null
          value within a relative 10^(-12) of `obs` counts as equal.
        - `class`: A factor: `"specialist"` (`obs < lower`), `"generalist"` (`obs > upper`) or
          `"neutral"`; a difference must exceed a relative 10^(-12), so that rounding doesn't decide at
          the interval's ends.

        Attributes: `method` (`"niche_breadth_test"`), `index`, `null_model`, `n_draws`, `conf_level`,
        `n_states`, `norm`, and `resources` as above.

        `niche_breadth_community()`: a numeric vector, one value per sample (named by sample): the mean
        breadth of the features present in it (weighted by their relative abundances with
        `weighted=True`). `NA` for a sample with no feature that has a breadth.

    References
    ----------
    Levins, R. (1968). *Evolution in Changing Environments*. Princeton University Press.

    Hurlbert, S. H. (1978). The measurement of niche overlap and some relatives. *Ecology*, 59, 67–77.
    https://doi.org/10.2307/1936632

    Feinsinger, P., Spears, E. E., & Poole, R. W. (1981). A simple measure of niche breadth. *Ecology*,
    62, 27–32. https://doi.org/10.2307/1936664

    Pandit, S. N., Kolasa, J., & Cottenie, K. (2009). Contrasts between habitat generalists and
    specialists: an empirical extension to the basic metacommunity framework. *Ecology*, 90, 2253–2262.
    https://doi.org/10.1890/08-0851.1

    Logares, R., Lindström, E. S., Langenheder, S., et al. (2013). Biogeography of bacterial communities
    exposed to progressive long-term environmental change. *The ISME Journal*, 7, 937–948.
    https://doi.org/10.1038/ismej.2012.168

    Miklós, I., & Podani, J. (2004). Randomization of presence-absence matrices: comments and new
    algorithms. *Ecology*, 85(1), 86-92. https://doi.org/10.1890/03-0101

    Patefield, W. M. (1981). Algorithm AS 159: an efficient method of generating random R × C tables
    with given row and column totals. *Applied Statistics*, 30, 91–97. https://doi.org/10.2307/2346669

    Finn, D. R., Yu, J., Ilhan, Z. E., et al. (2020). MicroNiche: an R package for assessing microbial
    niche breadth and overlap from amplicon sequencing data. *FEMS Microbiology Ecology*, 96, fiaa131.
    https://doi.org/10.1093/femsec/fiaa131

    Salazar, G. (2015). EcolUtils: utilities for community ecology analysis. R package,
    https://github.com/GuillemSalazar/EcolUtils.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.niche_breadth(study, groups="site")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/niche_breadth.html
    """


@native
def niche_breadth_community(
    counts: Counts,
    breadth: Union[Result, Values, None] = None,
    weighted: bool = True,
    index: Literal["levins_std", "levins", "shannon", "hurlbert", "feinsinger", "occurrence"] = "levins_std",
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Niche Breadth, and Generalists and Specialists.

    How evenly each feature spreads over **states** (samples, or groups of samples): Levins' niche
    breadth and its relatives (`niche_breadth()`); each feature classed as a **habitat generalist**,
    **specialist** or neither by comparing its breadth with null tables that keep the margins
    (`niche_breadth_test()`, as EcolUtils' `spec.gen()`); and each sample's community-level breadth, the
    mean breadth of its features (`niche_breadth_community()`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or other non-negative values (samples × features).
    breadth : Result or array, default None
        Each feature's breadth, as a `niche_breadth()` result (its `index` column is used) or a numeric
        vector, matched to the features of `counts` by name when both are named, else in order.
        `niche_breadth(counts, index)`.
    weighted : bool, default True
        Weight each feature's breadth by its relative abundance in the sample (`True`, the default, as
        EcoNiche's `levins_calc_group()`) or average the breadths of the features present (`False`).
    index : {"levins_std", "levins", "shannon", "hurlbert", "feinsinger", "occurrence"}, default "levins_std"
        Which index to compute: `"levins_std"` (the default), `"levins"`, `"shannon"`, `"hurlbert"`,
        `"feinsinger"` or `"occurrence"`; see Details.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        What the function gives, as R has it.

        `niche_breadth()`: a data frame, a mieco result of kinds `["niche_breadth", "features"]` that
        `plot_breadth()` draws (see niche_breadth_plots), one row per feature, with columns `feature`,
        `total` (the sum of its state values: its normalized values, averaged within groups),
        `occurrence` (the number of states it is present in) and one column per `index`. A feature
        absent from every state has `NA` indices. Attributes: `method` (`"niche_breadth"`), `n_states`
        (K), `norm` (the units of `total`), and `resources` (the q_j used, named by state) when `index`
        includes `"hurlbert"` or `"feinsinger"`.

        `niche_breadth_test()`: a data frame, a mieco result of kinds `["niche_breadth_test",
        "features"]` that `plot_occurrence()` and `plot_breadth()` draw, one row per feature, with
        columns:

        - `feature`, `total`, `occurrence`: As in `niche_breadth()`.
        - `obs`: The feature's `index`.
        - `null_mean`, `null_sd`: The mean and standard deviation of its null values.
        - `lower`, `upper`: The (1 -`conf_level`)/2 and (1 +`conf_level`)/2 quantiles of its null values
          (`stats::quantile()`'s default type 7, as EcolUtils).
        - `z`: (`obs`-`null_mean`) /`null_sd` (`NA` when the null values are all equal, to within
          rounding).
        - `p_value`: The two-sided permutation p-value: twice the smaller of the shares of null values
          at or above `obs` and at or below it, counting `obs` itself among them, at most 1. A null
          value within a relative 10^(-12) of `obs` counts as equal.
        - `class`: A factor: `"specialist"` (`obs < lower`), `"generalist"` (`obs > upper`) or
          `"neutral"`; a difference must exceed a relative 10^(-12), so that rounding doesn't decide at
          the interval's ends.

        Attributes: `method` (`"niche_breadth_test"`), `index`, `null_model`, `n_draws`, `conf_level`,
        `n_states`, `norm`, and `resources` as above.

        `niche_breadth_community()`: a numeric vector, one value per sample (named by sample): the mean
        breadth of the features present in it (weighted by their relative abundances with
        `weighted=True`). `NA` for a sample with no feature that has a breadth.

    References
    ----------
    Levins, R. (1968). *Evolution in Changing Environments*. Princeton University Press.

    Hurlbert, S. H. (1978). The measurement of niche overlap and some relatives. *Ecology*, 59, 67–77.
    https://doi.org/10.2307/1936632

    Feinsinger, P., Spears, E. E., & Poole, R. W. (1981). A simple measure of niche breadth. *Ecology*,
    62, 27–32. https://doi.org/10.2307/1936664

    Pandit, S. N., Kolasa, J., & Cottenie, K. (2009). Contrasts between habitat generalists and
    specialists: an empirical extension to the basic metacommunity framework. *Ecology*, 90, 2253–2262.
    https://doi.org/10.1890/08-0851.1

    Logares, R., Lindström, E. S., Langenheder, S., et al. (2013). Biogeography of bacterial communities
    exposed to progressive long-term environmental change. *The ISME Journal*, 7, 937–948.
    https://doi.org/10.1038/ismej.2012.168

    Miklós, I., & Podani, J. (2004). Randomization of presence-absence matrices: comments and new
    algorithms. *Ecology*, 85(1), 86-92. https://doi.org/10.1890/03-0101

    Patefield, W. M. (1981). Algorithm AS 159: an efficient method of generating random R × C tables
    with given row and column totals. *Applied Statistics*, 30, 91–97. https://doi.org/10.2307/2346669

    Finn, D. R., Yu, J., Ilhan, Z. E., et al. (2020). MicroNiche: an R package for assessing microbial
    niche breadth and overlap from amplicon sequencing data. *FEMS Microbiology Ecology*, 96, fiaa131.
    https://doi.org/10.1093/femsec/fiaa131

    Salazar, G. (2015). EcolUtils: utilities for community ecology analysis. R package,
    https://github.com/GuillemSalazar/EcolUtils.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.niche_breadth_community(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/niche_breadth.html
    """


@native
def niche_breadth_test(
    counts: Counts,
    index: Literal["levins_std", "levins", "shannon", "hurlbert", "feinsinger", "occurrence"] = "levins_std",
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    resources: Union[float, Sequence[float], None] = None,
    norm: str = "percent",
    null_model: Literal["quasiswap_count", "r2dtable"] = "quasiswap_count",
    n_draws: int = 1000,
    conf_level: float = 0.95,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Niche Breadth, and Generalists and Specialists.

    How evenly each feature spreads over **states** (samples, or groups of samples): Levins' niche
    breadth and its relatives (`niche_breadth()`); each feature classed as a **habitat generalist**,
    **specialist** or neither by comparing its breadth with null tables that keep the margins
    (`niche_breadth_test()`, as EcolUtils' `spec.gen()`); and each sample's community-level breadth, the
    mean breadth of its features (`niche_breadth_community()`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or other non-negative values (samples × features).
    index : {"levins_std", "levins", "shannon", "hurlbert", "feinsinger", "occurrence"}, default "levins_std"
        Which index to compute: `"levins_std"` (the default), `"levins"`, `"shannon"`, `"hurlbert"`,
        `"feinsinger"` or `"occurrence"`; see Details.
    groups : name of a column of the metadata, or one value per sample, default None
        Optional: states are groups of samples (habitats, sites, bins of a gradient) instead of single
        samples, and a feature's value in a state is the mean of its (normalized) values over the
        group's samples. `None`: each sample is a state.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    resources : float, or several, default None
        Optional: how much of the resource (or habitat) each state offers, q_j, for `"hurlbert"` and
        `"feinsinger"`. `None`: every state offers the same, q_j = 1/K. Above 0.
    norm : {"none", "percent", "chord", "hellinger", "binary"}, default "percent"
        How each sample's values are normalized before states are compared: `"percent"` (the default:
        relative abundances, so that a deeply sequenced sample doesn't count for more than a shallow
        one), `"none"` (the values as given, as spaa, MicroNiche and EcolUtils use them), `"hellinger"`
        (square roots of relative abundances), `"chord"` (each sample scaled to unit length) or
        `"binary"` (presence / absence).
    null_model : {"quasiswap_count", "r2dtable"}, default "quasiswap_count"
        How null tables are made: `"quasiswap_count"` (the default; also `"quasiswap"`, as EcolUtils'
        `perm.method` names it) keeps every sample's depth, every feature's total and the table's number
        of non-zero cells; `"r2dtable"` keeps the depths and totals only.
    n_draws : int, default 1000
        The number of null tables. At least 1 and at most 1e+07.
    conf_level : float, default 0.95
        The central share of each feature's null values between `lower` and `upper`: a number strictly
        between 0 and 1. Above 0 and below 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the null tables.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `niche_breadth_test`, `features`.

        `niche_breadth()`: a data frame, a mieco result of kinds `["niche_breadth", "features"]` that
        `plot_breadth()` draws (see niche_breadth_plots), one row per feature, with columns `feature`,
        `total` (the sum of its state values: its normalized values, averaged within groups),
        `occurrence` (the number of states it is present in) and one column per `index`. A feature
        absent from every state has `NA` indices. Attributes: `method` (`"niche_breadth"`), `n_states`
        (K), `norm` (the units of `total`), and `resources` (the q_j used, named by state) when `index`
        includes `"hurlbert"` or `"feinsinger"`.

        `niche_breadth_test()`: a data frame, a mieco result of kinds `["niche_breadth_test",
        "features"]` that `plot_occurrence()` and `plot_breadth()` draw, one row per feature, with
        columns:

        - `feature`, `total`, `occurrence`: As in `niche_breadth()`.
        - `obs`: The feature's `index`.
        - `null_mean`, `null_sd`: The mean and standard deviation of its null values.
        - `lower`, `upper`: The (1 -`conf_level`)/2 and (1 +`conf_level`)/2 quantiles of its null values
          (`stats::quantile()`'s default type 7, as EcolUtils).
        - `z`: (`obs`-`null_mean`) /`null_sd` (`NA` when the null values are all equal, to within
          rounding).
        - `p_value`: The two-sided permutation p-value: twice the smaller of the shares of null values
          at or above `obs` and at or below it, counting `obs` itself among them, at most 1. A null
          value within a relative 10^(-12) of `obs` counts as equal.
        - `class`: A factor: `"specialist"` (`obs < lower`), `"generalist"` (`obs > upper`) or
          `"neutral"`; a difference must exceed a relative 10^(-12), so that rounding doesn't decide at
          the interval's ends.

        Attributes: `method` (`"niche_breadth_test"`), `index`, `null_model`, `n_draws`, `conf_level`,
        `n_states`, `norm`, and `resources` as above.

        `niche_breadth_community()`: a numeric vector, one value per sample (named by sample): the mean
        breadth of the features present in it (weighted by their relative abundances with
        `weighted=True`). `NA` for a sample with no feature that has a breadth.

    References
    ----------
    Levins, R. (1968). *Evolution in Changing Environments*. Princeton University Press.

    Hurlbert, S. H. (1978). The measurement of niche overlap and some relatives. *Ecology*, 59, 67–77.
    https://doi.org/10.2307/1936632

    Feinsinger, P., Spears, E. E., & Poole, R. W. (1981). A simple measure of niche breadth. *Ecology*,
    62, 27–32. https://doi.org/10.2307/1936664

    Pandit, S. N., Kolasa, J., & Cottenie, K. (2009). Contrasts between habitat generalists and
    specialists: an empirical extension to the basic metacommunity framework. *Ecology*, 90, 2253–2262.
    https://doi.org/10.1890/08-0851.1

    Logares, R., Lindström, E. S., Langenheder, S., et al. (2013). Biogeography of bacterial communities
    exposed to progressive long-term environmental change. *The ISME Journal*, 7, 937–948.
    https://doi.org/10.1038/ismej.2012.168

    Miklós, I., & Podani, J. (2004). Randomization of presence-absence matrices: comments and new
    algorithms. *Ecology*, 85(1), 86-92. https://doi.org/10.1890/03-0101

    Patefield, W. M. (1981). Algorithm AS 159: an efficient method of generating random R × C tables
    with given row and column totals. *Applied Statistics*, 30, 91–97. https://doi.org/10.2307/2346669

    Finn, D. R., Yu, J., Ilhan, Z. E., et al. (2020). MicroNiche: an R package for assessing microbial
    niche breadth and overlap from amplicon sequencing data. *FEMS Microbiology Ecology*, 96, fiaa131.
    https://doi.org/10.1093/femsec/fiaa131

    Salazar, G. (2015). EcolUtils: utilities for community ecology analysis. R package,
    https://github.com/GuillemSalazar/EcolUtils.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.niche_breadth_test(study, groups="site", n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/niche_breadth.html
    """


@native
def nodf(
    counts: Counts,
    order: bool = True,
    margin: Literal[1, 2] = 1,
) -> Result:
    """Nestedness: NODF and WNODF.

    How **nested** a table is: whether poorer samples hold subsets of the features of richer samples,
    and rarer features occur only where commoner ones do. `nodf()` gives NODF, the nestedness metric
    based on overlap and decreasing fill (Almeida-Neto et al. 2008), from presences and absences;
    `weighted_nodf()` gives WNODF, its quantitative form (Almeida-Neto & Ulrich 2011). Test either
    against null models with `nodf_test()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative values (samples × features).
    order : bool, default True
        Sort the samples and the features by decreasing fill (number of non-zero values) first, so that
        the result doesn't depend on the table's order (`True`, vegan's default and bipartite's
        `NODF2`), or use them in the order given (`False`, bipartite's `NODF`), e.g. to test a
        hypothesis about an ordering such as samples along a gradient.
    margin : {1, 2}, default 1
        The margin containing samples.

    Returns
    -------
    Result
        Of kind `nodf`.

        A named numeric vector `c(nodf, nodf_samples, nodf_features)` (vegan's `"NODF"`, `"N.rows"` and
        `"N.columns"` with samples as rows), that is a mieco result of kind `nodf`, with attributes
        `method` (`"nodf"` or `"weighted_nodf"`), `order`, `fill` (the share of non-zero cells),
        `wbinary` (`weighted_nodf()` only), and what `plot_heatmap()` draws (nodf_plots): `samples` and
        `features` (labels, in the plotted order) and `cells` (a matrix of the non-zero cells' positions
        in that order and their values). A part is `NA` when there are no pairs (one sample, or one
        feature).

    References
    ----------
    Almeida-Neto, M., Guimarães, P., Guimarães, P. R., Loyola, R. D., & Ulrich, W. (2008). A consistent
    metric for nestedness analysis in ecological systems: reconciling concept and measurement. *Oikos*,
    117, 1227–1239. https://doi.org/10.1111/j.0030-1299.2008.16644.x

    Almeida-Neto, M., & Ulrich, W. (2011). A straightforward computational approach for measuring
    nestedness using quantitative matrices. *Environmental Modelling & Software*, 26, 173–178.
    https://doi.org/10.1016/j.envsoft.2010.08.003

    Beckett, S. J., Boulton, C. A., & Williams, H. T. P. (2014). FALCON: a software package for analysis
    of nestedness in bipartite networks. *F1000Research*, 3, 185.
    https://doi.org/10.12688/f1000research.4831.1

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.nodf(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/nodf.html
    """


@native
def nodf_test(
    counts: Counts,
    weighted: bool = False,
    order: bool = True,
    null_model: Literal["curveball", "quasiswap", "independent_swap", "trial_swap", "r00", "r0", "r1", "r2", "c0"] = "curveball",
    n_draws: int = 999,
    n_swaps: Union[int, Literal["auto"]] = "auto",
    alternative: Literal["two.sided", "less", "greater"] = "greater",
    wbinary: bool = False,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Nestedness Against Null Models.

    Tests whether a table is more nested (by NODF or WNODF, see `nodf()`) than tables drawn from a null
    model, as vegan's `oecosimu()` does with `nestednodf()`: the observed statistic against its values
    in `n_draws` random tables that keep some of the observed table's properties.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative values (samples × features).
    weighted : bool, default False
        Test WNODF (`True`) rather than NODF (`False`).
    order : bool, default True
        Sort the samples and the features by decreasing fill (number of non-zero values) first, so that
        the result doesn't depend on the table's order (`True`, vegan's default and bipartite's
        `NODF2`), or use them in the order given (`False`, bipartite's `NODF`), e.g. to test a
        hypothesis about an ordering such as samples along a gradient.
    null_model : {"curveball", "quasiswap", "independent_swap", "trial_swap", "r00", "r0", "r1", "r2", "c0"}, default "curveball"
        How null tables are made: one of `"curveball"`, `"quasiswap"`, `"independent_swap"`,
        `"trial_swap"`, `"r00"`, `"r0"`, `"r1"`, `"r2"` or `"c0"` (see below).
    n_draws : int, default 999
        The number of null tables. At least 1 and at most 1e+07.
    n_swaps : int or "auto", default "auto"
        For the sequential models, the steps each null table takes from the observed table: curveball
        trades, successful swaps (`"independent_swap"`) or attempted swaps (`"trial_swap"`). `"auto"`
        (the default) picks 20 × the number of samples (curveball trades), 10 × the number of presences
        (independent swaps) or 1,000 × it (trial swaps), and at least 1,000, and says how many (see
        mieco_conditions); `None` is the same. At least 0 and at most 1e+09.
    alternative : {"two.sided", "less", "greater"}, default "greater"
        `"greater"` (more nested than the null tables), `"less"` or `"two.sided"`.
    wbinary : bool, default False
        For WNODF: count a pair of non-zero values as nested when the first is at least as large as the
        second (`True`, so that presence-absence data give NODF), rather than strictly larger (`False`,
        Almeida-Neto & Ulrich's definition).
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the null tables.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `nodf_test`, `test`. Its tables, for `to_frame()`: `"test"`.

        A list, a mieco result of kinds `["nodf_test", "test"]` that `plot_null()` draws (test_plots):
        `statistic` (`c(nodf =)`, NODF or WNODF), `p_value`, `z`, `n_perm` (= `n_draws`), `null_mean`,
        `null_sd`, and `nodf_samples` and `nodf_features`, each a list of `statistic`, `null_mean`,
        `null_sd`, `z` and `p_value` for that part; `null_model`, `n_swaps` (the sequential models),
        `n_greedy` (`"quasiswap"`: how many null tables took greedy steps), `weighted`, `order`,
        `alternative`, `fill`. Attributes `nodf_perm` (the null values of NODF) and `parts_perm` (an
        `n_draws` × 2 matrix of the parts' null values).

    References
    ----------
    Gotelli, N. J., & Entsminger, G. L. (2001). Swap and fill algorithms in null model analysis:
    rethinking the knight's tour. *Oecologia*, 129, 281–291. https://doi.org/10.1007/s004420100717

    Jonsson, B. G. (2001). A null model for randomization tests of nestedness in species assemblages.
    *Oecologia*, 127, 309–313. https://doi.org/10.1007/s004420000601

    Miklós, I., & Podani, J. (2004). Randomization of presence-absence matrices: comments and new
    algorithms. *Ecology*, 85(1), 86-92. https://doi.org/10.1890/03-0101

    Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz, J. (2014). A fast and
    unbiased procedure to randomize ecological binary matrices with fixed row and column totals. *Nature
    Communications*, 5, 4114. https://doi.org/10.1038/ncomms5114

    Ulrich, W., & Gotelli, N. J. (2007). Null model analysis of species nestedness patterns. *Ecology*,
    88, 1824–1831. https://doi.org/10.1890/06-1208.1

    Ulrich, W., Almeida-Neto, M., & Gotelli, N. J. (2009). A consumer's guide to nestedness analysis.
    *Oikos*, 118, 3–17. https://doi.org/10.1111/j.1600-0706.2008.17053.x

    Wright, D. H., Patterson, B. D., Mikkelson, G. M., Cutler, A., & Atmar, W. (1998). A comparative
    analysis of nested subset patterns of species composition. *Oecologia*, 113, 1–20.
    https://doi.org/10.1007/s004420050348

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.nodf_test(study, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/nodf_test.html
    """


@native
def phylo_signal(
    counts: Counts,
    data: Union[Metadata, None] = None,
    formula: Union[str, None] = None,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    scale: bool = True,
    margin: Literal[1, 2] = 1,
    breaks: Union[float, Sequence[float], None] = None,
    n_classes: Union[int, str] = 50,
    method: Literal["pearson", "spearman", "kendall"] = "pearson",
    permutations: Union[int, Matrix] = 999,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none", "sidak"] = "holm",
    progressive: bool = True,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = DEFAULT,
    cpus: int = DEFAULT,
) -> Result:
    """Phylogenetic Signal in Niche Preferences.

    Do closely related taxa prefer similar environments? The check behind βNTI (`beta_nti()`,
    `assembly_processes()`) and iCAMP: a Mantel correlogram of the differences between taxa's
    environmental optima against their phylogenetic distances (Stegen et al. 2012, 2013; Dini-Andreote
    et al. 2015). Significant positive correlations in the first classes, at short phylogenetic
    distances, are the "phylogenetic signal across short phylogenetic distances" that justifies reading
    phylogenetic turnover (βNTI) as niche turnover.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    data : DataFrame, dict of columns or Dataset, default None
        The environmental variables: a data frame (or numeric matrix) with one row per sample, matched
        to the samples of `counts` by row name, or else in the same order. `None`: The sample metadata
        of `counts` (a phyloseq, rbiom or SummarizedExperiment object); otherwise an error.
    formula : str, default None
        Which variables of `data` to use: a one-sided formula (`~ pH + temperature`), its text, or
        column names (`["pH", "temperature"]`). `None`: every numeric column of `data` that varies among
        the samples.
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths (none negative or missing), whose tips include every taxon
        of `counts` (see `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    scale : bool, default True
        Standardize each variable over the samples (divide it by its standard deviation) before the
        niche differences are taken, so that variables in different units weigh alike, as Stegen et al.
        and iCAMP do.
    margin : {1, 2}, default 1
        The margin containing samples.
    breaks : float, or several, default None
        The boundaries of the classes of phylogenetic distance: an increasing numeric vector, `n_classes
        + 1` values from the start of the first class to the end of the last. `None`: for `n_classes`
        classes.
    n_classes : int or str, default 50
        The number of classes of equal width, from the smallest phylogenetic distance between two taxa
        to the largest, when `breaks` isn't given. At least 1 and at most 1e+06.
    method : {"pearson", "spearman", "kendall"}, default "pearson"
        The correlation of the Mantel statistics: `"pearson"`, `"spearman"` or `"kendall"`.
    permutations : int or Result or array, default 999
        The number of permutations of the taxa. At least 0 and at most 1e+08.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none", "sidak"}, default "holm"
        How to adjust the classes' p-values for multiple testing: any method of `stats::p.adjust()`
        (`"none"` for no adjustment), or `"sidak"`.
    progressive : bool, default True
        `True` for a progressive adjustment, as `vegan::mantel.correlog()` does by default (Legendre &
        Legendre 2012): the first tested class's p-value is not adjusted, and the k-th's is adjusted
        together with those of the k - 1 tested classes before it, at shorter distances.
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To test the signal separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    split_adjust : {"all", "level"}, optional
        With `split`, and `progressive=False`: `"all"` (the default) adjusts the p-values by `p_adjust`
        over the classes of all the levels together, `"level"` within each level.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `phylo_signal`, `mantel_correlogram`. Its tables, for `to_frame()`: `"classes"`,
        `"optima"`, `"levels"`.

        (then `mantel_correlogram`): a data frame with one row per class of phylogenetic distance, in
        order of distance, with the columns of `mantel_correlogram()`'s result:

        - `class_from`, `class_to`, `class_mid`: The class's boundaries and midpoint, in the units of
          the tree's branch lengths (or `taxa_dm`).
        - `n_pairs`: The number of pairs of taxa in the class.
        - `r`: The Mantel statistic: positive when taxa this far apart in the tree have more similar
          optima than other pairs (phylogenetic signal), negative when they have less similar ones. `NA`
          for a class that isn't tested.
        - `p_value`, `p_adjusted`: Its permutation p-value, in the direction of its sign, and that
          p-value adjusted for multiple testing (`p_adjust`, `progressive`).

        As in `vegan::mantel.correlog()` (`cutoff=True`), a class after the first half is tested only
        when its pairs include every taxon.

        Attributes: those of `mantel_correlogram()`'s result (`breaks`, `method`, `alternative`,
        `p_adjust`, `progressive`, `n_perm`, `permutation`, `r_perm`), and:

        - `optima`: A matrix of the taxa's optima, taxa × variables, in the variables' own units (not
          standardized), for the taxa used.
        - `variables`: The variables' names.
        - `scale`: As given.
        - `dropped`: The taxa left out because they are absent from every sample.

        `plot()` draws the correlogram with `plot_correlogram()` (see phylo_signal_plots);
        `to_frame("optima")` gives the optima as a data frame with a column `feature`.

    References
    ----------
    Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012). Stochastic and deterministic
    assembly processes in subsurface microbial communities. *ISME Journal*, 6(9), 1653-1664.
    https://doi.org/10.1038/ismej.2012.22

    Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W., Murray, C. J., Rockhold, M.
    L., & Konopka, A. (2013). Quantifying community assembly processes and identifying features that
    impose them. *ISME Journal*, 7(11), 2069-2079. https://doi.org/10.1038/ismej.2013.93

    Dini-Andreote, F., Stegen, J. C., van Elsas, J. D., & Salles, J. F. (2015). Disentangling mechanisms
    that mediate the balance between stochastic and deterministic processes in microbial succession.
    *PNAS*, 112(11), E1326-E1332. https://doi.org/10.1073/pnas.1414261112

    Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K.,
    & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial
    community assembly in response to warming. *Nature Communications*, 11, 4717.
    https://doi.org/10.1038/s41467-020-18560-z

    Borcard, D., & Legendre, P. (2012). Is the Mantel correlogram powerful enough to be useful in
    ecological analysis? A simulation study. *Ecology*, 93(6), 1473-1481.
    https://doi.org/10.1890/11-1737.1

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.), section 13.1. Elsevier.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.phylo_signal(
    ...     study, data=study, formula="~ ph + age", tree=study, n_classes=10, permutations=99
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/phylo_signal.html
    """


@native
def raup_crick_bray(
    counts: Counts,
    n_draws: int = 999,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Raup-Crick Dissimilarity from Null Communities.

    Whether two samples share fewer (or more) individuals or taxa than communities assembled at random
    from the regional pool. Removes the effect of differences in richness from beta diversity (Chase et
    al. 2011).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        Whole numbers (individuals are drawn): rarefy first (see `rarefy()`), as Stegen et al. did.
    n_draws : int, default 999
        The number of null tables (one null community per sample). At least 1 and at most 1e+08.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
    seed : int, default 0
        An integer seed for the shuffles.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A distance matrix (class `["mieco", "dist"]`, a mieco result of kind `dist`) with `method`
        `"raup_crick_bray"` or `"raup_crick_null"`, and attributes:

        - `raup_crick_bray()`: `bray`, the observed Bray-Curtis dissimilarities, one per element of the
          distance matrix, in the same order; and `n_draws`. RC_(bray) is in -1 .. 1.
        - `raup_crick_null()`: `shared`, the observed numbers of shared taxa; and `n_draws`. Values are
          in 1/(n_(draws) + 1) .. 1.

        A pair with an empty sample is `NA`.

    References
    ----------
    Chase, J. M., Kraft, N. J. B., Smith, K. G., Vellend, M., & Inouye, B. D. (2011). Using null models
    to disentangle variation in community dissimilarity from variation in alpha-diversity. *Ecosphere*,
    2(2), art24. https://doi.org/10.1890/ES10-00117.1

    Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W., Murray, C. J., Rockhold, M.
    L., & Konopka, A. (2013). Quantifying community assembly processes and identifying features that
    impose them. *ISME Journal*, 7(11), 2069-2079. https://doi.org/10.1038/ismej.2013.93

    Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K.,
    & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial
    community assembly in response to warming. *Nature Communications*, 11, 4717.
    https://doi.org/10.1038/s41467-020-18560-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.raup_crick_bray(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/raup_crick_bray.html
    """


@native
def raup_crick_null(
    counts: Counts,
    n_draws: int = 999,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Raup-Crick Dissimilarity from Null Communities.

    Whether two samples share fewer (or more) individuals or taxa than communities assembled at random
    from the regional pool. Removes the effect of differences in richness from beta diversity (Chase et
    al. 2011).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × taxa, see `margin`), or any of the other objects listed in
        "Input Types".
    n_draws : int, default 999
        The number of null tables (one null community per sample). At least 1 and at most 1e+08.
    margin : {1, 2}, default 1
        The margin containing samples.
    pairs : int or bool or function of two positions, or several, default None
        Which combinations of samples should distances be calculated for? The default value (`None`)
        calculates all-vs-all. At least 1.
    seed : int, default 0
        An integer seed for the shuffles.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A distance matrix (class `["mieco", "dist"]`, a mieco result of kind `dist`) with `method`
        `"raup_crick_bray"` or `"raup_crick_null"`, and attributes:

        - `raup_crick_bray()`: `bray`, the observed Bray-Curtis dissimilarities, one per element of the
          distance matrix, in the same order; and `n_draws`. RC_(bray) is in -1 .. 1.
        - `raup_crick_null()`: `shared`, the observed numbers of shared taxa; and `n_draws`. Values are
          in 1/(n_(draws) + 1) .. 1.

        A pair with an empty sample is `NA`.

    References
    ----------
    Chase, J. M., Kraft, N. J. B., Smith, K. G., Vellend, M., & Inouye, B. D. (2011). Using null models
    to disentangle variation in community dissimilarity from variation in alpha-diversity. *Ecosphere*,
    2(2), art24. https://doi.org/10.1890/ES10-00117.1

    Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W., Murray, C. J., Rockhold, M.
    L., & Konopka, A. (2013). Quantifying community assembly processes and identifying features that
    impose them. *ISME Journal*, 7(11), 2069-2079. https://doi.org/10.1038/ismej.2013.93

    Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y., Arkin, A. P., Firestone, M. K.,
    & Zhou, J. (2020). A quantitative framework reveals ecological drivers of grassland microbial
    community assembly in response to warming. *Nature Communications*, 11, 4717.
    https://doi.org/10.1038/s41467-020-18560-z

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.raup_crick_null(study, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/raup_crick_bray.html
    """


@native
def shared_features(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    detection: float = 0,
    prevalence: float = 1,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Shared Features of Groups (Venn and UpSet).

    Which features (taxa, ASVs, genes) each group of samples has, and how many are shared by each
    combination of groups: the counts that a Venn diagram or an UpSet plot of shared features shows. A
    feature is **in** a group when it reaches `detection` in at least `prevalence` of the group's
    samples: by default, when it is non-zero in any of them. `detection` and `prevalence` mean what they
    mean in `filter_features()` and `core_features()`, fractions or counts. The result has one row for
    each combination of groups that some features are in exactly, which its plot() draws.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of counts or of relative abundances (samples x features), with values of at least 0.
    groups : name of a column of the metadata, or one value per sample
        The group of each sample (a body site, a treatment, a host, ...): one value per sample, matched
        to the samples by name when both are named, else in the samples' order; or, with `data`, the
        name of one of its columns.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` as a column.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    detection : float, default 0
        How abundant a feature must be in a sample for the sample to have it, at least (`>=`): a
        fraction (above 0 and below 1) is a share of the sample's total (`0.001` is 0.1%); 1 or more is
        in the table's own units, such as reads (exactly `1` is one read); `0` is any non-zero value (`>
        0`). At least 0.
    prevalence : float, default 1
        In how many of a group's samples a feature must be for it to be in the group, at least (`>=`): a
        fraction (above 0 and below 1) is a share of the group's samples; a whole number of 1 or more is
        a number of samples (exactly `1` is one sample); `Inf` is every sample of each group; `0` puts
        every feature in every group. At least 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `shared_features`.

        A data frame, a mieco result of kind `shared_features` (its plots: shared_features_plots), with
        one row for each **exclusive** intersection that is not empty: each combination of groups that
        some features are in, and in no other group. These are the regions of a Venn diagram and the
        bars of an UpSet plot. Rows are ordered by `n_features` (descending), then by `degree`, then by
        the groups' order (combinations with earlier groups first). Columns:

        - `groups`: The groups of the intersection, joined by `" & "`.
        - `degree`: Their number.
        - `n_features`: The number of features in exactly these groups.
        - `share_features`: `n_features` over the number of features in any group.
        - `n_inclusive`: The number of features in all of these groups, whether or not they are also in
          others (ComplexUpset's "inclusive intersection", ComplexHeatmap's `mode="intersect"`).
        - `mean_abundance`: The sum, over the intersection's features, of each feature's abundance: its
          mean relative abundance (each sample divided by its total) in the samples of each group it is
          in, summed over those groups and divided by the number of groups, so that each group counts
          equally whatever its number of samples, and a feature's values in groups it is not in don't
          count. This is the value of MicEco's `ps_venn(weight = True)` (see **Details**).
        - `share_abundance`: `mean_abundance` over its sum over all the rows.

        Attributes:

        - `method`: `"shared_features"`.
        - `detection`, `prevalence`: As used.
        - `n_samples`: The samples in each group (a named integer).
        - `set_sizes`: The number of features in each group (a named integer).
        - `patterns`: A logical matrix, one row per row of the result and one column per group: the
          groups of each intersection.
        - `members`: A list with the names of the features of each row (their indices if they have
          none), named by `groups`.
        - `presence`: A logical matrix of every feature (rows, named) x group: whether the feature is in
          the group.
        - `n_absent`: The number of features in no group, which no row counts.
        - `n_left_out`: The samples left out: those whose group is `NA`, and those whose values are all
          0.

        When no feature is in any group, a table with no rows, with a warning.

    References
    ----------
    Lex, A., Gehlenborg, N., Strobelt, H., Vuillemot, R., & Pfister, H. (2014). UpSet: visualization of
    intersecting sets. *IEEE Transactions on Visualization and Computer Graphics*, 20, 1983–1992.
    https://doi.org/10.1109/TVCG.2014.2346248

    Conway, J. R., Lex, A., & Gehlenborg, N. (2017). UpSetR: an R package for the visualization of
    intersecting sets and their properties. *Bioinformatics*, 33, 2938–2940.
    https://doi.org/10.1093/bioinformatics/btx364

    Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt for a core microbiome.
    *Environmental Microbiology*, 14, 4–12. https://doi.org/10.1111/j.1462-2920.2011.02585.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.shared_features(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/shared_features.html
    """


@native
def sourcetracker(
    counts: Counts,
    sources: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    depth: int = 1000,
    sink_depth: int = DEFAULT,
    alpha1: float = 0.001,
    alpha2: float = 0.1,
    beta: float = 10,
    n_restarts: int = 10,
    n_draws: int = 1,
    n_burnin: int = 100,
    thin: int = 1,
    loo: bool = False,
    features: bool = False,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Microbial source tracking (SourceTracker).

    Estimates what share of each **sink** sample's community came from each of several **source**
    environments, and from an **unknown** source, with SourceTracker's Bayesian Gibbs sampler (Knights
    et al. 2011), as SourceTracker2 implements it.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of whole-number counts (samples × features), sources and sinks together, or any
        table type listed under "Input Types".
    sources : name of a column of the metadata, or one value per sample
        Each sample's source environment: a vector with one value per sample (matched by name when both
        are named), or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample (matched to the samples by row
        name when both have names), for `sources` to name a column of. `None`: No metadata: variables
        are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    depth : int, default 1000
        The rarefaction depth of the pooled source environments, or `None` not to rarefy them. At least
        1.
    sink_depth : int, optional
        The rarefaction depth of the sinks, or `None` not to rarefy them. At least 1.
    alpha1 : float, default 0.001
        The prior count added to every feature of every known source environment. At least 0.
    alpha2 : float, default 0.1
        The prior count of every feature in the unknown source, as a fraction of the sink's depth. Above
        0.
    beta : float, default 10
        The prior count of the sink's reads in each source (the unknown included). Above 0.
    n_restarts : int, default 10
        The number of independent Gibbs chains for each sink. At least 1 and at most 1.67772e+07.
    n_draws : int, default 1
        The number of draws taken from each chain. At least 1 and at most 1e+08.
    n_burnin : int, default 100
        The number of passes over the sink's reads before the first draw. At least 0 and at most 1e+08.
    thin : int, default 1
        The number of passes between draws. At least 1 and at most 1e+08.
    loo : bool, default False
        Leave one out: instead of the sinks, track each pooled and rarefied source environment in turn
        against the others.
    features : bool, default False
        Also return each sink's reads by source and feature (attribute `features`).
    seed : int, default 0
        Random seed for the rarefaction and the Gibbs chains: any integer.
    split : name of a column of the metadata, or one value per sample, default None
        To track the sources separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `source`. Its tables, for `to_frame()`: `"proportions"`, `"sd"`, `"levels"`.

        A numeric matrix, a mieco result of kind `source` (class `["mieco", "matrix", "array"]`; see
        mieco): one row per sink, and one column per source environment (in the order of
        `levels(sources)` for a factor, otherwise sorted by name in the C locale), then `"Unknown"`.
        Each row holds the sink's mean source proportions, and sums to 1. With `loo=True`, there is one
        row per environment, and 0 in each environment's own column.

        Attributes:

        - `sd`: The standard deviations of the proportions over the draws, in the same shape. With the
          defaults they rest on only 10 draws (`n_restarts` × `n_draws`).
        - `n_draws`: The number of draws in total for each sink: `n_restarts * n_draws`.
        - `features`: With `features=True`: a list with one matrix per sink, of the sink's reads
          assigned to each source (rows, as the columns of the result) from each feature (columns),
          averaged over the draws. Each matrix sums to the sink's (rarefied) depth.
        - `method`: `"sourcetracker"`.

        It is still a matrix: `x[, "Unknown"]`, `rowSums(x)` and `barplot(t(x))` work as for any other.
        `plot()` draws the usual stacked bar chart, with `plot_bar()` (see source_plots).

    References
    ----------
    Knights, D., Kuczynski, J., Charlson, E. S., Zaneveld, J., Mozer, M. C., Collman, R. G., Bushman, F.
    D., Knight, R., & Kelley, S. T. (2011). Bayesian community-wide culture-independent microbial source
    tracking. *Nature Methods*, 8, 761-763. https://doi.org/10.1038/nmeth.1650

    Shenhav, L., Thompson, M., Joseph, T. A., Briscoe, L., Furman, O., Bogumil, D., Mizrahi, I., Pe'er,
    I., & Halperin, E. (2019). FEAST: fast expectation-maximization for microbial source tracking.
    *Nature Methods*, 16, 627-632. https://doi.org/10.1038/s41592-019-0431-x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.sourcetracker(study, sources="source", depth=100, n_restarts=2, n_burnin=10)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/sourcetracker.html
    """


@native
def stochasticity_ratio(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    metric: Literal["jaccard", "bray"] = "jaccard",
    null_model: Literal["pf", "pe", "ff"] = "pf",
    abundance_weighted: bool = True,
    n_draws: int = 1000,
    compare: bool = True,
    n_bootstraps: int = 999,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Stochasticity Ratios (NST, MST).

    How stochastic was the assembly of a group of communities? Compares the observed similarities
    between the group's samples with those of null communities that keep chosen properties of the table,
    and gives one number per group: the normalized stochasticity ratio (**NST**; Ning et al. 2019), the
    modified stochasticity ratio (**MST**; Liang et al. 2020) and the stochasticity ratio (**ST**; Zhou
    et al. 2014), as the NST package's `tNST()` does. Values above 0.5 (50%) are read as more stochastic
    assembly, below as more deterministic. With `compare=True`, the groups are bootstrapped and every
    pair of groups compared, as NST's `nst.boot()` does.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features, see `margin`), or any of the other objects
        listed in "Input Types".
    groups : name of a column of the metadata, or one value per sample, default None
        The samples' groups (treatments, sites, times), whose ratios are computed apart from the pairs
        of samples within each: one value per sample, or the name of a column of `data`. `None`: One
        group of all the samples.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame with one row per sample, holding `groups`. `None`: No metadata: variables are given
        as values, one per sample, not as column names.
    metric : {"jaccard", "bray"}, default "jaccard"
        The similarity of two samples: `"jaccard"` (Jaccard, or with abundances Ruzicka, Σ min / Σ max;
        NST's default) or `"bray"` (Sørensen, or with abundances 1 - Bray-Curtis).
    null_model : {"pf", "pe", "ff"}, default "pf"
        How the null tables are made, by NST's codes (Gotelli 2000), the first letter for the features'
        occurrences, the second for the samples' richness: `"pf"`: each sample keeps its richness, and
        its features are drawn with probabilities proportional to their occurrences (the number of
        samples they are in).
    abundance_weighted : bool, default True
        `True` to use abundances: the similarity is abundance-based, and each null community gets one
        individual of each of its features and the rest of the sample's individuals at random, in
        proportion to the features' total counts over the table.
    n_draws : int, default 1000
        The number of null tables. At least 1 and at most 100000.
    compare : bool, default True
        `True` to bootstrap each group's samples, giving the variation of its ratios, and to compare
        every pair of groups.
    n_bootstraps : int, default 999
        The number of bootstrap resamples of each group. At least 1 and at most 100000.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How the comparisons' p-values are adjusted, over the pairs of groups, for each ratio: one of
        `stats::p.adjust.methods`.
    margin : {1, 2}, default 1
        The margin containing samples.
    seed : int, default 0
        An integer seed for the null tables and the bootstrap.
    split : name of a column of the metadata, or one value per sample, default None
        To estimate the ratios separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `stochasticity_ratio`. Its tables, for `to_frame()`: `"groups"`, `"pairs"`,
        `"bootstrap"`, `"comparisons"`, `"levels"`.

        A data frame with one row per group:

        - `group`: The group (`NA` without `groups`).
        - `n_samples`, `n_pairs`: Its samples, and the pairs of them.
        - `st`: The stochasticity ratio, ST.
        - `nst`: The normalized stochasticity ratio, NST.
        - `mst`: The modified stochasticity ratio, MST.

        A group of one sample has no pairs, and `NA` ratios.

        Attributes: `metric` (`"jaccard"`, `"ruzicka"`, `"sorensen"` or `"bray"`: the similarity used),
        `null_model`, `abundance_weighted`, `n_draws`, `n_bootstraps` and `p_adjust` (with `compare`);
        `pairs`, a data frame of the pairs of samples within groups (`item1`, `item2`, `group`,
        `similarity` (C), `null_similarity` (barE), and their `st` and `mst`); with `compare`,
        `bootstrap`, a summary of each group's bootstrap values of each ratio (`group`, `index`,
        `observed`, `mean`, `sd`, `min`, `q25`, `median`, `q75`, `max`), `comparisons`, a row per pair
        of groups and ratio (`index`, `group1`, `group2`, `difference`, `p_value`, `p_adjusted`), and
        `bootstrap_values`, a list of three matrices (`st`, `nst`, `mst`) with a column per group and a
        row per bootstrap value, the observed value first.

        `to_frame()` gives the groups, and with `part="pairs"`, `"bootstrap"` or `"comparisons"` the
        other tables.

    References
    ----------
    Ning, D., Deng, Y., Tiedje, J. M., & Zhou, J. (2019). A general framework for quantitatively
    assessing ecological stochasticity. *PNAS*, 116(34), 16892-16898.
    https://doi.org/10.1073/pnas.1904623116

    Zhou, J., Deng, Y., Zhang, P., Xue, K., Liang, Y., Van Nostrand, J. D., Yang, Y., He, Z., Wu, L.,
    Stahl, D. A., Hazen, T. C., Tiedje, J. M., & Arkin, A. P. (2014). Stochasticity, succession, and
    environmental perturbations in a fluidic ecosystem. *PNAS*, 111(9), E836-E845.
    https://doi.org/10.1073/pnas.1324044111

    Liang, Y., Ning, D., Lu, Z., Zhang, N., Hale, L., Wu, L., Clark, I. M., McGrath, S. P., Storkey, J.,
    Hirsch, P. R., Sun, B., & Zhou, J. (2020). Century long fertilization reduces stochasticity
    controlling grassland microbial community succession. *Soil Biology and Biochemistry*, 151, 108023.
    https://doi.org/10.1016/j.soilbio.2020.108023

    Zhou, J., & Ning, D. (2017). Stochastic community assembly: does it matter in microbial ecology?
    *Microbiology and Molecular Biology Reviews*, 81(4), e00002-17.
    https://doi.org/10.1128/MMBR.00002-17

    Gotelli, N. J. (2000). Null model analysis of species co-occurrence patterns. *Ecology*, 81(9),
    2606-2621. https://doi.org/10.1890/0012-9658(2000)081[2606:NMAOSC]2.0.CO;2

    Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W., Murray, C. J., Rockhold, M.
    L., & Konopka, A. (2013). Quantifying community assembly processes and identifying features that
    impose them. *ISME Journal*, 7(11), 2069-2079. https://doi.org/10.1038/ismej.2013.93

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.stochasticity_ratio(study, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/stochasticity_ratio.html
    """


@native
def valencia(
    counts: Counts,
    centroids: Table = DEFAULT,
    totals: Union[float, Sequence[float], None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """VALENCIA community state types.

    Assigns vaginal microbiome samples to community state types (CSTs) with VALENCIA (France et al.
    2020): each sample goes to the most similar of 13 reference centroids (sub-CSTs), by Yue and
    Clayton's (2005) similarity of relative abundances.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (or relative abundances) whose features are named as VALENCIA names its taxa (see
        "Taxon names").
    centroids : DataFrame or array, optional
        The reference centroids: a matrix of relative abundances, one row per sub-CST (named in the row
        names) and one column per taxon (named in the column names).
    totals : float, or several, default None
        Each sample's total read count, by which its counts are divided, as VALENCIA's `read_count`
        column: a vector with one value per sample (matched by name, or else by position), normally at
        least the sample's sum (it warns otherwise). `None`: Default `None` uses each sample's sum.
        Above 0.
    margin : {1, 2}, default 1
        If your samples are in the table's rows, set to `1` (the default).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `valencia`, `types`.

        A data frame, a mieco result of kinds `valencia` and `types` (see mieco_types), one row per
        sample, with columns:

        - `sample`: the sample's name.
        - `type`: its sub-CST, a factor whose levels are the centroids' names (`"I-A"` to `"V"`), in the
          centroids' order.
        - `cst`: its CST, a factor (levels `"I"`, `"II"`, `"III"`, `"IV-A"`, `"IV-B"`, `"IV-C"`, `"V"`).
        - `score`: its similarity to its sub-CST's centroid, from 0 to 1.
        - `matched`: the proportion of its reads in taxa that the centroids name.

        Its attributes:

        - `types`: a data frame, one row per sub-CST, with `type`, `n_samples`, `top_feature` (the
          centroid's most abundant taxon), `cst`, `score_mean` (the mean score of the samples assigned
          to it), and `reference_score_mean` and `reference_score_sd`, VALENCIA's mean and standard
          deviation of the scores of its reference samples (`NA` for centroids of other names).
        - `profiles`: the centroids, a sub-CSTs × taxa matrix.
        - `scores`: a samples × sub-CSTs matrix of every similarity.
        - `method`: `"valencia"`.

        There is no `selection`: the number of types is fixed by the centroids. `plot()` draws the
        centroids' profiles (`plot_bar()`); `plot_box()` draws the samples' scores by sub-CST, when a
        sample has one (see types_plots). Its title is "VALENCIA Community State Types".

    References
    ----------
    France, M. T., Ma, B., Gajer, P., Brown, S., Humphrys, M. S., Holm, J. B., Waetjen, L. E., Brotman,
    R. M., & Ravel, J. (2020). VALENCIA: a nearest centroid classification method for vaginal microbial
    communities based on composition. *Microbiome*, 8, 166. https://doi.org/10.1186/s40168-020-00934-6

    Yue, J. C., & Clayton, M. K. (2005). A similarity measure based on species proportions.
    *Communications in Statistics - Theory and Methods*, 34, 2123-2131.
    https://doi.org/10.1080/STA-200066418

    Ravel, J., Gajer, P., Abdo, Z., et al. (2011). Vaginal microbiome of reproductive-age women.
    *Proceedings of the National Academy of Sciences*, 108, 4680-4687.
    https://doi.org/10.1073/pnas.1002611107

    Examples
    --------

    No example: its types are of vaginal communities, and the study's samples are not.

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/valencia.html
    """


@native
def weighted_beta_mntd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Abundance-Weighted Beta Mean Nearest Taxon Distance.

    Phylogenetic dissimilarity between samples: how far apart, along a phylogeny (or any dissimilarity
    among the taxa), the taxa of one sample are from those of the other. **Beta MPD** (βMPD) is the mean
    distance between a taxon of one sample and a taxon of the other; **beta MNTD** (βMNTD) the mean
    distance from each taxon to its nearest relative in the other sample (Webb et al. 2008; Fine &
    Kembel 2011; Stegen et al. 2012). These are the between-sample forms of `mpd()` and `mntd()`,
    picante's `comdist()` and `comdistnt()`; the weighted forms weight each taxon by its relative
    abundance. Beta MNTD is the statistic behind `beta_nti()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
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
        as `beta_div()` returns. A pair with an empty sample is `NA`.

    References
    ----------
    Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software for the analysis of
    phylogenetic community structure and trait evolution. *Bioinformatics*, 24(18), 2098-2100.
    https://doi.org/10.1093/bioinformatics/btn358

    Fine, P. V. A., & Kembel, S. W. (2011). Phylogenetic community structure and phylogenetic turnover
    across space and edaphic gradients in western Amazonian tree communities. *Ecography*, 34(4),
    552-565. https://doi.org/10.1111/j.1600-0587.2010.06548.x

    Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012). Stochastic and deterministic
    assembly processes in subsurface microbial communities. *ISME Journal*, 6(9), 1653-1664.
    https://doi.org/10.1038/ismej.2012.22

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.weighted_beta_mntd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_mpd.html
    """


@native
def weighted_beta_mpd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    pairs: Union[int, bool, Callable[[int, int], Any], Sequence[int], Sequence[bool], None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Abundance-Weighted Beta Mean Pairwise Distance.

    Phylogenetic dissimilarity between samples: how far apart, along a phylogeny (or any dissimilarity
    among the taxa), the taxa of one sample are from those of the other. **Beta MPD** (βMPD) is the mean
    distance between a taxon of one sample and a taxon of the other; **beta MNTD** (βMNTD) the mean
    distance from each taxon to its nearest relative in the other sample (Webb et al. 2008; Fine &
    Kembel 2011; Stegen et al. 2012). These are the between-sample forms of `mpd()` and `mntd()`,
    picante's `comdist()` and `comdistnt()`; the weighted forms weight each taxon by its relative
    abundance. Beta MNTD is the statistic behind `beta_nti()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo`-class object representing the phylogenetic tree for the OTUs in `counts`. `None`:
        Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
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
        as `beta_div()` returns. A pair with an empty sample is `NA`.

    References
    ----------
    Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software for the analysis of
    phylogenetic community structure and trait evolution. *Bioinformatics*, 24(18), 2098-2100.
    https://doi.org/10.1093/bioinformatics/btn358

    Fine, P. V. A., & Kembel, S. W. (2011). Phylogenetic community structure and phylogenetic turnover
    across space and edaphic gradients in western Amazonian tree communities. *Ecography*, 34(4),
    552-565. https://doi.org/10.1111/j.1600-0587.2010.06548.x

    Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012). Stochastic and deterministic
    assembly processes in subsurface microbial communities. *ISME Journal*, 6(9), 1653-1664.
    https://doi.org/10.1038/ismej.2012.22

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.weighted_beta_mpd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/beta_mpd.html
    """


@native
def weighted_mntd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Abundance-Weighted Mean Nearest Taxon Distance.

    How closely related the taxa in each sample are, along a phylogeny (or any dissimilarity among the
    taxa): the mean phylogenetic distance between pairs of the sample's taxa (MPD), or from each taxon
    to its nearest relative in the sample (MNTD) (Webb 2000; Webb et al. 2002). MPD responds to
    structure deep in the tree, MNTD to structure near its tips. The `weighted_*` forms weight each
    taxon by its abundance. To test them against a null model (NRI and NTI), see `mpd_ses()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths (none negative or missing), whose tips include every taxon
        of `counts` (see `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

        A numeric vector with one value per sample, named by sample. A sample with fewer than two taxa
        is `NA`.

    References
    ----------
    Webb, C. O. (2000). Exploring the phylogenetic structure of ecological communities: an example for
    rain forest trees. *American Naturalist*, 156(2), 145-155. https://doi.org/10.1086/303378

    Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002). Phylogenies and community
    ecology. *Annual Review of Ecology and Systematics*, 33, 475-505.
    https://doi.org/10.1146/annurev.ecolsys.33.010802.150448

    Rao, C. R. (1982). Diversity and dissimilarity coefficients: a unified approach. *Theoretical
    Population Biology*, 21(1), 24-43. https://doi.org/10.1016/0040-5809(82)90004-1

    Botta-Dukát, Z. (2005). Rao's quadratic entropy as a measure of functional diversity based on
    multiple traits. *Journal of Vegetation Science*, 16(5), 533-540.
    https://doi.org/10.1111/j.1654-1103.2005.tb02393.x

    Kembel, S. W., Cowan, P. D., Helmus, M. R., Cornwell, W. K., Morlon, H., Ackerly, D. D., Blomberg,
    S. P., & Webb, C. O. (2010). Picante: R tools for integrating phylogenies and ecology.
    *Bioinformatics*, 26(11), 1463-1464. https://doi.org/10.1093/bioinformatics/btq166

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.weighted_mntd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mpd.html
    """


@native
def weighted_mpd(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Abundance-Weighted Mean Pairwise Distance.

    How closely related the taxa in each sample are, along a phylogeny (or any dissimilarity among the
    taxa): the mean phylogenetic distance between pairs of the sample's taxa (MPD), or from each taxon
    to its nearest relative in the sample (MNTD) (Webb 2000; Webb et al. 2002). MPD responds to
    structure deep in the tree, MNTD to structure near its tips. The `weighted_*` forms weight each
    taxon by its abundance. To test them against a null model (NRI and NTI), see `mpd_ses()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths (none negative or missing), whose tips include every taxon
        of `counts` (see `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom,
        TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix
        (picante's `dis`, which may be functional-trait distances, for instance). `None`: The features'
        distances come from `tree`.
    margin : {1, 2}, default 1
        The margin containing samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha`.

        A numeric vector with one value per sample, named by sample. A sample with fewer than two taxa
        is `NA`.

    References
    ----------
    Webb, C. O. (2000). Exploring the phylogenetic structure of ecological communities: an example for
    rain forest trees. *American Naturalist*, 156(2), 145-155. https://doi.org/10.1086/303378

    Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002). Phylogenies and community
    ecology. *Annual Review of Ecology and Systematics*, 33, 475-505.
    https://doi.org/10.1146/annurev.ecolsys.33.010802.150448

    Rao, C. R. (1982). Diversity and dissimilarity coefficients: a unified approach. *Theoretical
    Population Biology*, 21(1), 24-43. https://doi.org/10.1016/0040-5809(82)90004-1

    Botta-Dukát, Z. (2005). Rao's quadratic entropy as a measure of functional diversity based on
    multiple traits. *Journal of Vegetation Science*, 16(5), 533-540.
    https://doi.org/10.1111/j.1654-1103.2005.tb02393.x

    Kembel, S. W., Cowan, P. D., Helmus, M. R., Cornwell, W. K., Morlon, H., Ackerly, D. D., Blomberg,
    S. P., & Webb, C. O. (2010). Picante: R tools for integrating phylogenies and ecology.
    *Bioinformatics*, 26(11), 1463-1464. https://doi.org/10.1093/bioinformatics/btq166

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.weighted_mpd(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mpd.html
    """


@native
def weighted_nodf(
    counts: Counts,
    order: bool = True,
    wbinary: bool = False,
    margin: Literal[1, 2] = 1,
) -> Result:
    """Nestedness: NODF and WNODF.

    How **nested** a table is: whether poorer samples hold subsets of the features of richer samples,
    and rarer features occur only where commoner ones do. `nodf()` gives NODF, the nestedness metric
    based on overlap and decreasing fill (Almeida-Neto et al. 2008), from presences and absences;
    `weighted_nodf()` gives WNODF, its quantitative form (Almeida-Neto & Ulrich 2011). Test either
    against null models with `nodf_test()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of non-negative values (samples × features).
    order : bool, default True
        Sort the samples and the features by decreasing fill (number of non-zero values) first, so that
        the result doesn't depend on the table's order (`True`, vegan's default and bipartite's
        `NODF2`), or use them in the order given (`False`, bipartite's `NODF`), e.g. to test a
        hypothesis about an ordering such as samples along a gradient.
    wbinary : bool, default False
        For WNODF: count a pair of non-zero values as nested when the first is at least as large as the
        second (`True`, so that presence-absence data give NODF), rather than strictly larger (`False`,
        Almeida-Neto & Ulrich's definition).
    margin : {1, 2}, default 1
        The margin containing samples.

    Returns
    -------
    Result
        Of kind `nodf`.

        A named numeric vector `c(nodf, nodf_samples, nodf_features)` (vegan's `"NODF"`, `"N.rows"` and
        `"N.columns"` with samples as rows), that is a mieco result of kind `nodf`, with attributes
        `method` (`"nodf"` or `"weighted_nodf"`), `order`, `fill` (the share of non-zero cells),
        `wbinary` (`weighted_nodf()` only), and what `plot_heatmap()` draws (nodf_plots): `samples` and
        `features` (labels, in the plotted order) and `cells` (a matrix of the non-zero cells' positions
        in that order and their values). A part is `NA` when there are no pairs (one sample, or one
        feature).

    References
    ----------
    Almeida-Neto, M., Guimarães, P., Guimarães, P. R., Loyola, R. D., & Ulrich, W. (2008). A consistent
    metric for nestedness analysis in ecological systems: reconciling concept and measurement. *Oikos*,
    117, 1227–1239. https://doi.org/10.1111/j.0030-1299.2008.16644.x

    Almeida-Neto, M., & Ulrich, W. (2011). A straightforward computational approach for measuring
    nestedness using quantitative matrices. *Environmental Modelling & Software*, 26, 173–178.
    https://doi.org/10.1016/j.envsoft.2010.08.003

    Beckett, S. J., Boulton, C. A., & Williams, H. T. P. (2014). FALCON: a software package for analysis
    of nestedness in bipartite networks. *F1000Research*, 3, 185.
    https://doi.org/10.12688/f1000research.4831.1

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.weighted_nodf(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/nodf.html
    """
