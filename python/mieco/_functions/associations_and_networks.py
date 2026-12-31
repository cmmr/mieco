# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Associations and Networks."""

from __future__ import annotations

from typing import Any, Literal, Mapping, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Distances, Matrix, Metadata, Samples, Table, Values

__all__ = [
    "assoc_cohesion",
    "assoc_network",
    "assoc_network_compare",
    "assoc_network_diff",
    "assoc_network_random",
    "assoc_network_robustness",
    "assoc_network_vulnerability",
    "assoc_pairs",
    "assoc_pearson",
    "assoc_rmt",
    "assoc_spearman",
    "cross_assoc",
    "feature_assoc",
    "halla",
    "list_feature_assocs",
    "match_feature_assoc",
    "secom_dcor",
    "secom_pearson",
    "secom_spearman",
    "sparcc",
    "spiec_easi_glasso",
    "spiec_easi_mb",
]


@native
def assoc_cohesion(
    counts: Counts,
    x: Union[Distances, None] = None,
    null_model: Literal["taxa_shuffle", "row_shuffle"] = "taxa_shuffle",
    n_draws: int = 200,
    persistence: float = 0.05,
    min_abundance: float = 0,
    margin: Literal[1, 2] = 1,
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Cohesion.

    Two numbers per sample that summarise how connected its community is (Herren & McMahon 2017):
    **positive cohesion** and **negative cohesion**, the sums of each feature's relative abundance times
    its positive, or negative, **connectedness** (its average null-corrected correlation with the other
    features). Used as predictors of community turnover and stability.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    x : Result or square array, default None
        Associations to use instead of the null-corrected correlations: a result of an association
        method, such as `sparcc()`, `rho_p()` or `spiec_easi_mb()`, or a symmetric matrix with the
        features' names, over the same features as `counts` (matched by name; features missing from `x`
        are dropped with a warning). `None`: Default `None`: the null model's corrected correlations.
    null_model : {"taxa_shuffle", "row_shuffle"}, default "taxa_shuffle"
        How the null model shuffles the data: `"taxa_shuffle"` (the default, the paper's) permutes each
        other feature's values across the samples; `"row_shuffle"` permutes, in each sample, the other
        features' non-zero values among them (zeros stay).
    n_draws : int, default 200
        How many shuffles per feature. At least 1 and at most 1e+06.
    persistence : float, default 0.05
        Keep only the features present in more than `ceiling(persistence * n)` of the n samples (the
        script's `pers.cutoff` and rule). At least 0 and at most 1.
    min_abundance : float, default 0
        Also keep only the features whose mean relative abundance is at least this.
    margin : {1, 2}, default 1
        If your samples are in the matrix's rows, set to `1` (the default).
    seed : int, default 0
        An integer seed for the null model's shuffles.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To compute cohesion separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `cohesion`. Its tables, for `to_frame()`: `"samples"`, `"connectedness"`, `"levels"`.

        A data frame, a mieco result of kind `cohesion`, one row per sample (in the order of `counts`),
        with `sample`, `positive` and `negative` (`NA` for a sample without counts). Its title is
        "Cohesion". Attributes:

        - `method`: `"assoc_cohesion"`.
        - `connectedness`: a data frame of the kept features, with `feature`, `positive` and `negative`.
        - `null_model`: `"taxa_shuffle"`, `"row_shuffle"`, or `"custom"` when `x` was given; and
          `n_draws` (with the null model).
        - `dropped`: the features left out, by the filters or (with `x`) for missing from `x`.

        `plot()` draws negative against positive cohesion (see cohesion_plots).

    References
    ----------
    Herren, C. M., & McMahon, K. D. (2017). Cohesion: a method for quantifying the connectivity of
    microbial communities. *The ISME Journal*, 11, 2426–2438.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.assoc_cohesion(study, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_cohesion.html
    """


@native
def assoc_network(
    x: Distances,
    threshold: Union[Literal["rmt"], float, Literal["auto"]] = "auto",
    alpha: Union[float, None] = None,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    sign: Literal["signed", "unsigned", "positive"] = "signed",
    clusters: Literal["greedy", "none"] = "greedy",
    hubs: Union[Literal["degree", "betweenness", "closeness", "eigenvector"], Sequence[Literal["degree", "betweenness", "closeness", "eigenvector"]]] = "eigenvector",
    hub_quantile: float = 0.95,
    weighted_degree: bool = False,
    role_cutoffs: Union[float, Sequence[float]] = (2.5, 0.62),
    cpus: int = DEFAULT,
) -> Result:
    """Association Network.

    Makes a network of the features from their associations, such as `sparcc()` correlations: an edge
    joins two features whose association is strong (and significant) enough. Then measures each
    feature's centrality, finds the hubs and clusters, and summarises the whole network, as NetCoMi's
    `netConstruct()` and `netAnalyze()` do.

    Parameters
    ----------
    x : Result or square array
        Associations between features: a result of `sparcc()` or `rho_p()` (or of `feature_assoc()` with
        a similarity), or a symmetric matrix of correlations with 1 on the diagonal, such as from
        `stats::cor()`.
    threshold : {"rmt"} or float or "auto", default "auto"
        An edge needs an association of at least this in absolute value (|r| ≥ `threshold`). `"auto"`
        (the default) is the result's own cutoff when its method chooses one (for a method whose result
        is a selected graph, its non-zero entries; for one that returns a `threshold` attribute, that),
        and otherwise `0.3`, NetCoMi's default and the SparCC paper's cutoff; a message says which (see
        mieco_conditions), and `None` is the same. At least 0.
    alpha : float, default None
        Also make edges only of pairs whose adjusted p-value is at most this. `None` (the default) for
        no p-value filter. Above 0 and at most 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every pair: one of stats::p.adjust.methods.
    sign : {"signed", "unsigned", "positive"}, default "signed"
        How an edge's association r becomes its length (a dissimilarity d) and weight (a similarity s =
        1 - d): `"signed"` (the default): d = √((1 - r)/2), so that negative associations make long,
        weak edges; `"unsigned"`: d = √(1 - r^2), so that strong negative associations make short,
        strong edges; `"positive"`: as `"signed"`, with the negative edges left out.
    clusters : {"greedy", "none"}, default "greedy"
        How to find clusters: `"greedy"` (the default), fast greedy modularity optimisation (Clauset et
        al. 2004) on the edge weights s, or `"none"`.
    hubs : {"degree", "betweenness", "closeness", "eigenvector"}, or several, default "eigenvector"
        Which centralities make a hub: one or more of `"degree"`, `"betweenness"`, `"closeness"` and
        `"eigenvector"`.
    hub_quantile : float, default 0.95
        The quantile a hub must be above. At least 0 and at most 1.
    weighted_degree : bool, default False
        If `True`, a node's degree is the sum of its edges' weights s rather than their number, and so
        are the links counted for its Zi-Pi role.
    role_cutoffs : float, or several, default (2.5, 0.62)
        The two cutoffs of the Zi-Pi roles: a node is a hub when its within-module degree z-score is
        above the first, and a connector (or network hub) when its participation coefficient is above
        the second.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `network`. Its tables, for `to_frame()`: `"nodes"`, `"edges"`, `"global"`.

        A list, a mieco result of kind `network` (see mieco and mieco_kinds):

        - `edges`: a data frame, one row per edge, with `from` and `to` (the two features, `from` first
          in the input table), `association` (r), `similarity` (s, the edge's weight), `distance` (d,
          its length), `sign` (`1` or `-1`), and `p_value` and `p_adjusted` when `x` has p-values.
          Ordered by `from`, then `to`.
        - `nodes`: a data frame, one row per feature (in the input table's order), with `feature`,
          `degree`, `betweenness`, `closeness`, `eigenvector` (computed on the largest connected
          component: 0 for nodes outside it), `cluster` (an integer, `0` for a feature alone in its
          cluster, as every feature without edges is), `within_module` (Zi), `participation` (Pi) and
          `role` (a factor: `peripheral`, `connector`, `module_hub` or `network_hub`; see **Roles**),
          `hub` (logical) and `in_lcc` (logical: whether it is in the largest connected component).
        - `global`: a named numeric vector of the whole network's properties: `n_nodes`, `n_edges`,
          `density`, `positive_fraction`, `n_components`, `lcc_size`, `average_dissimilarity`,
          `average_path_length`, `clustering_coefficient`, `modularity` and `natural_connectivity` (see
          **Details**).

        Attributes: `method` (the method that made `x`, such as `"sparcc"`; absent for a matrix),
        `n_samples` (when `x` has it), `threshold` (the cutoff used), `rmt` (with `threshold="rmt"`: the
        `assoc_rmt()` scan that chose it), `alpha` and `p_adjust` (when used), `sign`, `hubs` and
        `hub_quantile` (which define the `hub` column), and `role_cutoffs` (which define the `role`
        column). Its title is "Association Network of" the title of `x`.

        `to_frame()` gives the `nodes` table; `plot()` draws the network (`plot_network()`), and
        `plot_scatter()` the Zi-Pi plot of the nodes' roles when the network has them (see
        network_plots). `assoc_network_robustness()` and `assoc_network_vulnerability()` measure how
        well it withstands the loss of features.

    References
    ----------
    Peschel, S., Müller, C. L., von Mutius, E., Boulesteix, A.-L., & Depner, M. (2021). NetCoMi: network
    construction and comparison for microbiome data in R. *Briefings in Bioinformatics*, 22, bbaa290.

    Brandes, U. (2001). A faster algorithm for betweenness centrality. *Journal of Mathematical
    Sociology*, 25, 163–177.

    Clauset, A., Newman, M. E. J., & Moore, C. (2004). Finding community structure in very large
    networks. *Physical Review E*, 70, 066111.

    Barrat, A., Barthélemy, M., Pastor-Satorras, R., & Vespignani, A. (2004). The architecture of
    complex weighted networks. *PNAS*, 101, 3747–3752.

    Newman, M. E. J. (2006). Modularity and community structure in networks. *PNAS*, 103, 8577–8582.

    Guimerà, R., & Amaral, L. A. N. (2005). Functional cartography of complex metabolic networks.
    *Nature*, 433, 895–900.

    Olesen, J. M., Bascompte, J., Dupont, Y. L., & Jordano, P. (2007). The modularity of pollination
    networks. *PNAS*, 104, 19891–19896.

    Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012). Molecular ecological network
    analyses. *BMC Bioinformatics*, 13, 113.

    Wu, J., Barahona, M., Tan, Y.-J., & Deng, H.-Z. (2010). Natural connectivity of complex networks.
    *Chinese Physics Letters*, 27, 078902.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> r = mieco.assoc_network(assoc, threshold=0.4)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_network.html
    """


@native
def assoc_network_compare(
    x: Result,
    y: Result,
    quantile: float = 0.75,
    permutations: Union[int, Matrix] = 999,
    counts: Union[Counts, None] = None,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    assoc_args: Union[float, Sequence[Any], Mapping[str, Any]] = DEFAULT,
    network_args: Union[float, Sequence[Any], Mapping[str, Any]] = DEFAULT,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Compare Two Association Networks.

    Compares two groups' association networks made by `assoc_network()`: the differences in each
    feature's centralities and in the networks' global properties, how much their most central features
    and hubs overlap (Jaccard index), and how similar their clusterings are (adjusted Rand index), as
    NetCoMi's `netCompare()` does. Given the count table and the groups, it also tests the differences
    by permuting the samples' groups.

    Parameters
    ----------
    x : Result
        Two networks from `assoc_network()` over the same features (matched by name): `x` of the first
        group, `y` of the second.
    y : Result
        Two networks from `assoc_network()` over the same features (matched by name): `x` of the first
        group, `y` of the second.
    quantile : float, default 0.75
        The "most central" features of a network are those above this quantile of a centrality (type 7,
        see `stats::quantile()`), over all the features. At least 0 and at most 1.
    permutations : int or Result or array, default 999
        How many permutations for the tests: of the features' cluster labels, for the adjusted Rand
        index; and, with `counts` and `groups`, of the samples' groups. At least 0 and at most 1e+08.
    counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        The count table both networks were estimated from (all samples of both groups), or `None` (the
        default) for no group-permutation tests.
    groups : name of a column of the metadata, or one value per sample, default None
        Each sample's group, two different values (or the name of a column of `data`). `None`: Needed
        with `counts`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame with the samples' metadata, when `groups` is a column name. `None`: No metadata:
        variables are given as values, one per sample, not as column names.
    assoc_args : one value, or a list or dict of them, optional
        A list of the arguments that made the associations of `x` and `y` (besides `counts`), for
        `feature_assoc()` with the networks' method: e.g. `list(n_draws = 20)` for `sparcc()`.
    network_args : one value, or a list or dict of them, optional
        A list of the arguments that made `x` and `y` with `assoc_network()` (besides `x`), e.g.
        `list(threshold = 0.4)`.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the centralities' permutation p-values for testing every feature: one of
        stats::p.adjust.methods.
    seed : int, default 0
        An integer seed for the random permutations, and for the seeds of each permutation's association
        runs.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `network_compare`. Its tables, for `to_frame()`: `"nodes"`, `"global"`, `"jaccard"`,
        `"clusters"`, `"edges_x"`, `"edges_y"`, `"ari"`.

        A list, a mieco result of kind `network_compare`:

        - `nodes`: a data frame, one row per feature and centrality, with `feature`, `centrality`
          (`"degree"`, `"betweenness"`, `"closeness"` or `"eigenvector"`), `x`, `y`, `difference` (`x -
          y`), and, with the group-permutation test, `p_value` and `p_adjusted` (over the features, for
          each centrality).
        - `global`: a data frame, one row per global property of `assoc_network()`, with `property`,
          `x`, `y`, `difference` and, with the group-permutation test, `p_value`.
        - `jaccard`: a data frame, one row per set (`"degree"`, `"betweenness"`, `"closeness"`,
          `"eigenvector"`: the most central features; `"hubs"`), with `jaccard` (the Jaccard index of
          the two networks' sets), and `p_less` and `p_greater`, the probabilities of a Jaccard index at
          most and at least as large by chance (see **Details**).
        - `ari`: the adjusted Rand index of the two clusterings, `value`, and its permutation `p_value`.
        - `clusters`: a data frame, one row per feature, with `feature`, `cluster_x`, `cluster_y`,
          `hub_x` and `hub_y`: each network's clusters and hubs.
        - `edges_x`, `edges_y`: the two networks' `edges`, which `plot()` draws with `plot_network()`
          (see network_plots).

        Attributes: `method`, `quantile`, `permutations`, and `groups` (the two group names, when
        given). Its title is "Comparison of" the title of `x`. Its history continues that of `x`, with
        that of `y` under the step's `inputs`.

    References
    ----------
    Peschel, S., Müller, C. L., von Mutius, E., Boulesteix, A.-L., & Depner, M. (2021). NetCoMi: network
    construction and comparison for microbiome data in R. *Briefings in Bioinformatics*, 22, bbaa290.

    Hubert, L., & Arabie, P. (1985). Comparing partitions. *Journal of Classification*, 2, 193–218.

    Real, R., & Vargas, J. M. (1996). The probabilistic basis of Jaccard's index of similarity.
    *Systematic Biology*, 45, 380–385.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> net = mieco.assoc_network(assoc, threshold=0.4)
    >>> assoc2 = mieco.assoc_spearman(study, norm="percent")
    >>> net2 = mieco.assoc_network(assoc2, threshold=0.4)
    >>> r = mieco.assoc_network_compare(net, y=net2)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R:
    https://cmmr.github.io/mieco/reference/assoc_network_compare.html
    """


@native
def assoc_network_diff(
    x: Distances,
    y: Distances,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    n_samples: Union[int, Sequence[int], None] = None,
) -> Result:
    """Differential Associations.

    Tests, for every pair of features, whether their correlation differs between two groups of samples,
    with Fisher's z test, as NetCoMi's `diffnet(diffMethod = "fisherTest")` does.

    Parameters
    ----------
    x : Result or square array
        The two groups' correlations between the same features: two results of the same method, one
        whose values are Pearson-type correlations (`sparcc()`, `secom_pearson()`, `assoc_pearson()`,
        `assoc_spearman()`), or two symmetric matrices of Pearson correlations with 1 on the diagonal
        (with `n_samples`).
    y : Result or square array
        The two groups' correlations between the same features: two results of the same method, one
        whose values are Pearson-type correlations (`sparcc()`, `secom_pearson()`, `assoc_pearson()`,
        `assoc_spearman()`), or two symmetric matrices of Pearson correlations with 1 on the diagonal
        (with `n_samples`).
    alpha : float, default 0.05
        The adjusted p-value at most which a difference is called significant (the `reject` column).
        Above 0 and at most 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every pair: one of stats::p.adjust.methods.
    n_samples : int, or several, default None
        The numbers of samples that `x` and `y` were estimated from: one number for both, or two.
        `None`: Needed for matrices; `None` (the default) takes them from the results' `n_samples`
        attributes. At least 4 and at most 1e+06.

    Returns
    -------
    Result
        Of kind `network_diff`.

        A data frame, a mieco result of kind `network_diff`, one row per pair of features, with columns:

        - `feature1`, `feature2`: the pair, `feature1` first in `x`'s input table.
        - `association_x`, `association_y`: their correlation in each group.
        - `z`: Fisher's z statistic.
        - `p_value`, `p_adjusted`: its two-sided p-value, and that adjusted by `p_adjust` over all
          pairs.
        - `reject`: whether `p_adjusted` is at most `alpha`.

        Attributes: `method` (the method that made `x` and `y`, when they are results), `alpha` and
        `p_adjust`. Its title is "Differential Associations of" the title of `x`; its history continues
        that of `x`, with that of `y` under the step's `inputs`. `plot()` draws the pairs with `reject`
        as a network (`plot_network()`; see network_plots).

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> assoc2 = mieco.assoc_spearman(study, norm="percent")
    >>> r = mieco.assoc_network_diff(assoc, y=assoc2)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_network_diff.html
    """


@native
def assoc_network_random(
    net: Result,
    n_random: int = 100,
    model: Literal["rewire", "gnm"] = "rewire",
    n_swaps: int = 10,
    connected: bool = False,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Network Properties Against Random Networks.

    Compares an association network's modularity, clustering and path length with those of random
    networks of the same size: networks rewired with every feature's number of edges kept (Maslov &
    Sneppen 2002), as the MENA pipeline does (Deng et al. 2012), or Erdős-Rényi networks with the same
    numbers of features and edges. Each property is reported as observed against the random networks'
    mean and standard deviation, with a z-score, as papers report them ("modularity 0.75 against 0.41 ±
    0.01 in random networks"), with the small-world coefficient σ (Humphries & Gurney 2008).

    Parameters
    ----------
    net : Result
        An association network from `assoc_network()`.
    n_random : int, default 100
        How many random networks. At least 1 and at most 1e+07.
    model : {"rewire", "gnm"}, default "rewire"
        How the random networks are made: `"rewire"` (the default), by swapping the ends of pairs of
        edges, which keeps every feature's degree (NetworkX's `random_reference()`); or `"gnm"`,
        Erdős-Rényi networks with the same numbers of features and edges (NetworkX's
        `gnm_random_graph()`, igraph's `sample_gnm()`).
    n_swaps : int, default 10
        For `"rewire"`: how many times each edge is rewired, on average (NetworkX's `niter`). At least 1
        and at most 1e+06.
    connected : bool, default False
        For `"rewire"`: if `True`, a swap that would cut the network apart is undone, so the random
        networks have the observed network's components or fewer (NetworkX's `connectivity`).
    seed : int, default 0
        An integer seed for the random networks.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `network_random`.

        A data frame, a mieco result of kind `network_random`, one row per property: `property`,
        `observed` (of the network, unweighted), `random_mean` and `random_sd` (over the random
        networks), `z` ((observed - mean) / sd) and `p_value`. The properties:

        - `modularity`: Newman's modularity of the clusters found by the greedy algorithm of
          `assoc_network()` (`clusters="greedy"`), with every edge weighing 1.
        - `clustering_coefficient`: the mean of the nodes' local clustering coefficients (the share of a
          node's pairs of neighbours that are neighbours), over the nodes with two neighbours or more.
        - `transitivity`: three times the triangles over the connected triples (the global clustering
          coefficient).
        - `average_path_length`: the mean number of edges on the shortest path between two features,
          over the pairs joined by a path.

        Attributes: `method` (`"assoc_network_random"`), `model`, `n_random`, `n_swaps` and `connected`
        (for `"rewire"`), `n_nodes` and `n_edges` (of the network compared), `sigma` (the small-world
        coefficient, see **Details**), and `random` (a matrix of each random network's properties: one
        row per network, one column per property). Its title is "Random Networks of" the network's
        title.

        `plot()` draws the random networks' values with the observed ones (`plot_null()`; see
        network_random_plots).

    References
    ----------
    Maslov, S., & Sneppen, K. (2002). Specificity and stability in topology of protein networks.
    *Science*, 296, 910-913. https://doi.org/10.1126/science.1065103

    Erdős, P., & Rényi, A. (1959). On random graphs I. *Publicationes Mathematicae Debrecen*, 6,
    290-297.

    Humphries, M. D., & Gurney, K. (2008). Network 'small-world-ness': a quantitative method for
    determining canonical network equivalence. *PLoS ONE*, 3(4), e0002002.
    https://doi.org/10.1371/journal.pone.0002002

    Hagberg, A. A., Schult, D. A., & Swart, P. J. (2008). Exploring network structure, dynamics, and
    function using NetworkX. In *Proceedings of the 7th Python in Science Conference (SciPy 2008)* (pp.
    11-15).

    Newman, M. E. J. (2006). Modularity and community structure in networks. *PNAS*, 103, 8577–8582.

    Clauset, A., Newman, M. E. J., & Moore, C. (2004). Finding community structure in very large
    networks. *Physical Review E*, 70, 066111.

    Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012). Molecular ecological network
    analyses. *BMC Bioinformatics*, 13, 113.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> net = mieco.assoc_network(assoc, threshold=0.4)
    >>> r = mieco.assoc_network_random(net, n_random=10)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_network_random.html
    """


@native
def assoc_network_robustness(
    net: Result,
    counts: Union[Counts, None] = None,
    removal: Literal["random", "degree", "betweenness", "keystone"] = "random",
    fractions: Union[float, Sequence[float]] = DEFAULT,
    n_draws: int = 100,
    weighted: bool = True,
    margin: Literal[1, 2] = 1,
    natural_connectivity: bool = True,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Network robustness.

    How well an association network withstands the loss of its features: features are removed at random
    (or the most connected ones first), and after each removal the share of features that survive, the
    share in the largest connected component, and the natural connectivity are measured, as Yuan et al.
    (2021) and the MENAP, iNAP and ggClusterNet pipelines do.

    Parameters
    ----------
    net : Result
        An association network from `assoc_network()`.
    counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        The count table the network was estimated from, with the features' names. `None`: Not needed,
        apart from `weighted=True`.
    removal : {"random", "degree", "betweenness", "keystone"}, default "random"
        Which features go first: `"random"` (the default), in random order; or targeted, in a fixed
        order: `"degree"` or `"betweenness"` (the highest centrality in `net$nodes` first, ties in the
        network's order), or `"keystone"` (the keystone features, those whose Zi-Pi `role` in
        `net$nodes` is not peripheral, by decreasing within-module degree; then the others by decreasing
        degree).
    fractions : float, or several, optional
        The shares of the features removed: numbers from 0 to Default `seq(0.05, 1, by = 0.05)`.
        Default: 0.05, 0.1, ..., 1. At least 0 and at most 1.
    n_draws : int, default 100
        How many random orders. At least 1 and at most 1e+07.
    weighted : bool, default True
        If `True` (the default), a feature's associations are weighted by its partners' mean relative
        abundances (Yuan et al.'s `abundance.weighted = True`); if `False`, unweighted, and `counts`
        isn't needed.
    margin : {1, 2}, default 1
        If your samples are in the matrix's rows, set to `1` (the default).
    natural_connectivity : bool, default True
        Whether to compute the natural connectivity, the costly measure (see Size).
    seed : int, default 0
        An integer seed for the random orders.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `network_robustness`.

        A data frame, a mieco result of kind `network_robustness`, one row per value of `fractions` (in
        increasing order), with `fraction`, `n_removed`, and the mean and standard deviation over the
        draws of each measure: `surviving`, `surviving_sd`, `lcc_fraction`, `lcc_fraction_sd`,
        `natural_connectivity` and `natural_connectivity_sd` (standard deviations are `NA` for targeted
        removal).

        Attributes: `method` (`"assoc_network_robustness"`), `removal`, `weighted` and `n_draws` (1 for
        targeted removal); `robustness` (the area under the surviving fraction's curve, see
        **Details**); `robustness_half` (the surviving fraction with half the features removed, Yuan et
        al.'s robustness, when `fractions` has 0.5); `draws` (a matrix of each draw's surviving
        fraction: one row per fraction, one column per draw). Its title is "Robustness of" the network's
        title.

        `plot()` draws the three curves (`plot_curve()`; see network_robustness_plots).

    References
    ----------
    Montesinos-Navarro, A., Hiraldo, F., Tella, J. L., & Blanco, G. (2017). Network structure embracing
    mutualism–antagonism continuums increases community robustness. *Nature Ecology & Evolution*, 1,
    1661–1669.

    Wu, J., Barahona, M., Tan, Y.-J., & Deng, H.-Z. (2010). Natural connectivity of complex networks.
    *Chinese Physics Letters*, 27, 078902.

    Yuan, M. M., Guo, X., Wu, L., Zhang, Y., Xiao, N., Ning, D., et al. (2021). Climate warming enhances
    microbial network complexity and stability. *Nature Climate Change*, 11, 343–348.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> net = mieco.assoc_network(assoc, threshold=0.4)
    >>> r = mieco.assoc_network_robustness(net, counts=study, n_draws=10)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R:
    https://cmmr.github.io/mieco/reference/assoc_network_robustness.html
    """


@native
def assoc_network_vulnerability(
    net: Result,
    lengths: Literal["hops", "distance"] = "hops",
    cpus: int = DEFAULT,
) -> Result:
    """Network vulnerability.

    How much each feature holds an association network together: the drop in the network's global
    efficiency when the feature is removed (Gol'dshtein et al. 2004), as Yuan et al. (2021) report it
    for microbial co-occurrence networks. The network's vulnerability is the largest drop.

    Parameters
    ----------
    net : Result
        An association network from `assoc_network()`.
    lengths : {"hops", "distance"}, default "hops"
        The length of a path: `"hops"` (the default), its number of edges, as Yuan et al. (2021) and
        ggClusterNet count it; or `"distance"`, the sum of its edges' lengths d (the `distance` column
        of `net$edges`), as `assoc_network()`'s shortest paths.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `network_vulnerability`.

        A data frame, a mieco result of kind `network_vulnerability`, one row per feature of `net` (in
        its order), with `feature` and `vulnerability` (`NA` for a feature without edges). Attributes:
        `method` (`"assoc_network_vulnerability"`), `efficiency` (E, the global efficiency of the
        network), `vulnerability` (the network's: the largest of the features'), and `lengths`. Its
        title is "Vulnerability of" the network's title.

        `plot()` draws the most vulnerable features as a dot chart (`plot_dotchart()`; see
        network_robustness_plots).

    References
    ----------
    Latora, V., & Marchiori, M. (2001). Efficient behavior of small-world networks. *Physical Review
    Letters*, 87, 198701.

    Gol'dshtein, V., Koganov, G. A., & Surdutovich, G. I. (2004). Vulnerability and hierarchy of complex
    networks. arXiv:cond-mat/0409298.

    Yuan, M. M., Guo, X., Wu, L., Zhang, Y., Xiao, N., Ning, D., et al. (2021). Climate warming enhances
    microbial network complexity and stability. *Nature Climate Change*, 11, 343–348.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> net = mieco.assoc_network(assoc, threshold=0.4)
    >>> r = mieco.assoc_network_vulnerability(net)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R:
    https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.html
    """


@native
def assoc_pairs(
    x: Distances,
    threshold: Union[float, Literal["auto"]] = "auto",
    alpha: Union[float, None] = None,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
) -> Result:
    """Strongly Associated Pairs of Features.

    Lists the pairs of features whose correlation is at least `threshold` in absolute value, and
    optionally significant, from a `sparcc()` or `rho_p()` result, or the edges of a `spiec_easi_mb()`
    or `spiec_easi_glasso()` network: one row per pair, strongest first.

    Parameters
    ----------
    x : Result or square array
        Correlations between features: a result of `sparcc()`, `rho_p()`, `spiec_easi_mb()` or
        `spiec_easi_glasso()`, or a symmetric matrix of correlations with 1 on the diagonal (such as
        from `stats::cor()`).
    threshold : float or "auto", default "auto"
        Keep the pairs whose correlation is at least this in absolute value (|r| ≥ `threshold`), both
        positive and negative ones. `"auto"` (the default) is the result's own cutoff when its method
        chooses one, as for `assoc_network()`: the non-zero entries of a selected network
        (`spiec_easi_mb()`, `spiec_easi_glasso()`); otherwise `0.3`, the SparCC paper's cutoff for a
        network. At least 0.
    alpha : float, default None
        Also keep only the pairs whose adjusted p-value is at most this. `None` (the default) for no
        p-value filter. Above 0 and at most 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every pair: one of stats::p.adjust.methods.

    Returns
    -------
    Result
        Of kind `assoc_pairs`.

        A data frame, a mieco result of kind `assoc_pairs` (see mieco; it has no plot), one row per pair
        kept, ordered from the largest |r| to the smallest, with columns:

        - `from`, `to`: the two features' names (their positions, as text, when the features have no
          names), `from` being the one that comes first in the input table.
        - `association`: their correlation, with its sign.
        - `p_value`, `p_adjusted`: when `x` has p-values, the pair's p-value and its adjustment by
          `p_adjust` over all pairs.

        Attributes: `method` (the method that made `x`, such as `"sparcc"`; absent for a matrix),
        `threshold`, and, when used, `alpha` and `p_adjust`.

        With no pair kept, the data frame has no rows.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> r = mieco.assoc_pairs(assoc, threshold=0.4)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_pairs.html
    """


@native
def assoc_pearson(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "clr",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    permutations: Union[int, Matrix] = 0,
    strata: Union[Samples, None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Pearson Correlation.

    Correlates every pair of features of one table, with a p-value for each: the plain correlation
    network that most co-occurrence studies build (often with `Hmisc::rcorr()`), ready for
    `assoc_network()` with both a cutoff on |r| and one on the adjusted p-values.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features), or any numeric table without `NA`s with
        `norm="none"`.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "clr"
        How `counts` is transformed first: any of `normalize()`'s norms (`"percent"`, `"clr"`, `"log"`,
        `"rclr"`, `"hellinger"`, ..., `"none"`).
    pseudocount : float or "auto", default "auto"
        For `norm="clr"` or `"log"`: the value added to every count first. `"auto"` (the default) adds
        nothing when `counts` has no zeros, else half the smallest value above zero, to two significant
        digits (0.5 for counts), and says so (see mieco_conditions); `None` is the same. Above 0.
    permutations : int or Result or array, default 0
        `0` (the default) for p-values from Student's t (see P-values); a number of permutations for
        permutation p-values; or a matrix with one permutation of `1:n` per row (`n` the samples), to
        use instead of random ones. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for the random permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `sparcc()` returns),
        labelled with the feature names, a mieco result of kind `dist`, so that `plot()` draws it as a
        heatmap (see dist_plots). Its title is `"Spearman Correlation"` or `"Pearson Correlation"`
        (followed by "of" the title of `counts`, when it has one). Besides `dist`'s `Size`, `Labels`,
        `Diag` and `Upper`, its attributes are:

        - `method`: `"assoc_spearman"` or `"assoc_pearson"`.
        - `n_samples`: the number of samples used.
        - `p_value`: one two-sided p-value per pair, **parallel to the triangle** (same length and
          order: `p_value[k]` belongs to `x[k]`). Not adjusted for testing every pair: `assoc_network()`
          and `assoc_pairs()` adjust them with their `p_adjust` (Benjamini-Hochberg by default), or see
          `stats::p.adjust()`.
        - `n_perm`: with permutations, how many.
        - `order`: with `clust`, each feature's position in the input.

        The correlations are a **similarity** in a `dist` container: `as.matrix()` puts 0 on the
        diagonal, where they are 1, and they must not be given as `dm` to an ordination or test. For a
        dissimilarity, use `1 - r`.

    References
    ----------
    Friedman, J., & Alm, E. J. (2012). Inferring correlation networks from genomic survey data. *PLoS
    Computational Biology*, 8, e1002687. https://doi.org/10.1371/journal.pcbi.1002687

    Pearson, K. (1896). Mathematical contributions to the theory of evolution. III. Regression,
    heredity, and panmixia. *Philosophical Transactions of the Royal Society of London, Series A*, 187,
    253–318. https://doi.org/10.1098/rsta.1896.0007

    Pearson, K. (1897). Mathematical contributions to the theory of evolution. On a form of spurious
    correlation which may arise when indices are used in the measurement of organs. *Proceedings of the
    Royal Society of London*, 60, 489–498.

    Röttjers, L., & Faust, K. (2018). From hairballs to hypotheses: biological insights from microbial
    networks. *FEMS Microbiology Reviews*, 42(6), 761–780. https://doi.org/10.1093/femsre/fuy030

    Spearman, C. (1904). The proof and measurement of association between two things. *American Journal
    of Psychology*, 15, 72–101. https://doi.org/10.2307/1412159

    Weiss, S., Van Treuren, W., Lozupone, C., et al. (2016). Correlation detection strategies in
    microbial data sets vary widely in sensitivity and precision. *The ISME Journal*, 10, 1669–1681.
    https://doi.org/10.1038/ismej.2015.235

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.assoc_pearson(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_spearman.html
    """


@native
def assoc_rmt(
    x: Distances,
    thresholds: Union[float, Sequence[float]] = DEFAULT,
    unfold: Literal["spline", "gaussian"] = "spline",
    alpha: float = 0.01,
    cpus: int = DEFAULT,
) -> Result:
    """Random-Matrix-Theory Threshold.

    Chooses the cutoff of an association network from the data, as the molecular ecological network
    approach (MENA; Zhou et al. 2010, Deng et al. 2012) does with random matrix theory (RMT; Luo et al.
    2007): the associations are cut at each of a series of cutoffs, and the spacings between the
    eigenvalues of what is left are compared with the two limits of random matrix theory. While noise
    dominates, they follow the Gaussian orthogonal ensemble (GOE); once only the network's structure is
    left, a Poisson distribution. The cutoff is where they first follow the Poisson distribution.
    `assoc_network(x, threshold = "rmt")` builds the network at that cutoff.

    Parameters
    ----------
    x : Result or square array
        Associations between features, as `assoc_network()` takes them: a result of `assoc_pearson()`,
        `assoc_spearman()`, `sparcc()` or another similarity of `feature_assoc()`, or a symmetric matrix
        of correlations with 1 on the diagonal.
    thresholds : float, or several, optional
        The cutoffs to try, in increasing order: numbers from 0 to 1. Default: 0.3, 0.31, ..., 0.99. At
        least 0 and at most 1.
    unfold : {"spline", "gaussian"}, default "spline"
        How the eigenvalues are unfolded (see Details): `"spline"` (the default), a cubic spline fitted
        to their cumulative count, or `"gaussian"`, a Gaussian kernel density.
    alpha : float, default 0.01
        The level of the chi-square tests: the cutoff chosen is the first, once the spacings' fit to the
        GOE is rejected at this level, at which their fit to the Poisson distribution is not. Above 0
        and below 1.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `assoc_rmt`.

        A data frame, a mieco result of kind `assoc_rmt`, one row per cutoff (in increasing order), with
        `threshold`, `n_nodes` (the features with at least one association at or above it), `n_edges`
        (the pairs at or above it), `n_outliers` (the eigenvalues left out as outliers, see
        **Details**), the chi-square statistics and p-values of the spacings' fit to the Poisson
        distribution (`chisq_poisson`, `p_poisson`) and to the GOE (`chisq_goe`, `p_goe`), and their
        degrees of freedom `df`. The tests (and `n_outliers`) are `NA` at a cutoff that leaves fewer
        than 11 features, or 11 eigenvalues once the outliers are left out (10 spacings).

        Attributes: `threshold` (the cutoff chosen: the first at or above `threshold_goe` at which
        `p_poisson >= alpha`, Luo et al.'s r_h; `NA`, with a warning, when there is none),
        `threshold_goe` (the first cutoff at which `p_goe < alpha`: where the spacings start to depart
        from the GOE, Luo et al.'s r_l; the two bound the transition), `alpha`, `unfold`, `method`
        (`"rmt"`), and `spacings` (the unfolded spacings at the chosen cutoff, or with none at the
        cutoff with the largest `p_poisson`) with `spacings_threshold` (that cutoff). Its title is "RMT
        Threshold of" the title of `x`.

        `plot()` draws the p-values against the cutoff (`plot_curve()`), or the spacings at the chosen
        cutoff with the two limits (`plot_histogram()`); see assoc_rmt_plots.

    References
    ----------
    Luo, F., Zhong, J., Yang, Y., Scheuermann, R. H., & Zhou, J. (2006). Application of random matrix
    theory to biological networks. *Physics Letters A*, 357, 420-423.
    https://doi.org/10.1016/j.physleta.2006.04.076

    Luo, F., Yang, Y., Zhong, J., Gao, H., Khan, L., Thompson, D. K., & Zhou, J. (2007). Constructing
    gene co-expression networks and predicting functions of unknown genes by random matrix theory. *BMC
    Bioinformatics*, 8, 299. https://doi.org/10.1186/1471-2105-8-299

    Zhou, J., Deng, Y., Luo, F., He, Z., Tu, Q., & Zhi, X. (2010). Functional molecular ecological
    networks. *mBio*, 1(4), e00169-10. https://doi.org/10.1128/mBio.00169-10

    Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012). Molecular ecological network
    analyses. *BMC Bioinformatics*, 13, 113.

    Fritsch, F. N., & Carlson, R. E. (1980). Monotone piecewise cubic interpolation. *SIAM Journal on
    Numerical Analysis*, 17, 238-246. https://doi.org/10.1137/0717021

    Moore, D. S. (1986). Tests of chi-squared type. In R. B. D'Agostino & M. A. Stephens (Eds.),
    *Goodness-of-Fit Techniques* (pp. 63-95). Marcel Dekker.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> assoc = mieco.assoc_spearman(study, norm="clr")
    >>> r = mieco.assoc_rmt(assoc, thresholds=[0.3, 0.4, 0.5])
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_rmt.html
    """


@native
def assoc_spearman(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    permutations: Union[int, Matrix] = 0,
    strata: Union[Samples, None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Spearman Correlation.

    Correlates every pair of features of one table, with a p-value for each: the plain correlation
    network that most co-occurrence studies build (often with `Hmisc::rcorr()`), ready for
    `assoc_network()` with both a cutoff on |r| and one on the adjusted p-values.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features), or any numeric table without `NA`s with
        `norm="none"`.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "percent"
        How `counts` is transformed first: any of `normalize()`'s norms (`"percent"`, `"clr"`, `"log"`,
        `"rclr"`, `"hellinger"`, ..., `"none"`).
    pseudocount : float or "auto", default "auto"
        For `norm="clr"` or `"log"`: the value added to every count first. `"auto"` (the default) adds
        nothing when `counts` has no zeros, else half the smallest value above zero, to two significant
        digits (0.5 for counts), and says so (see mieco_conditions); `None` is the same. Above 0.
    permutations : int or Result or array, default 0
        `0` (the default) for p-values from Student's t (see P-values); a number of permutations for
        permutation p-values; or a matrix with one permutation of `1:n` per row (`n` the samples), to
        use instead of random ones. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for the random permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `sparcc()` returns),
        labelled with the feature names, a mieco result of kind `dist`, so that `plot()` draws it as a
        heatmap (see dist_plots). Its title is `"Spearman Correlation"` or `"Pearson Correlation"`
        (followed by "of" the title of `counts`, when it has one). Besides `dist`'s `Size`, `Labels`,
        `Diag` and `Upper`, its attributes are:

        - `method`: `"assoc_spearman"` or `"assoc_pearson"`.
        - `n_samples`: the number of samples used.
        - `p_value`: one two-sided p-value per pair, **parallel to the triangle** (same length and
          order: `p_value[k]` belongs to `x[k]`). Not adjusted for testing every pair: `assoc_network()`
          and `assoc_pairs()` adjust them with their `p_adjust` (Benjamini-Hochberg by default), or see
          `stats::p.adjust()`.
        - `n_perm`: with permutations, how many.
        - `order`: with `clust`, each feature's position in the input.

        The correlations are a **similarity** in a `dist` container: `as.matrix()` puts 0 on the
        diagonal, where they are 1, and they must not be given as `dm` to an ordination or test. For a
        dissimilarity, use `1 - r`.

    References
    ----------
    Friedman, J., & Alm, E. J. (2012). Inferring correlation networks from genomic survey data. *PLoS
    Computational Biology*, 8, e1002687. https://doi.org/10.1371/journal.pcbi.1002687

    Pearson, K. (1896). Mathematical contributions to the theory of evolution. III. Regression,
    heredity, and panmixia. *Philosophical Transactions of the Royal Society of London, Series A*, 187,
    253–318. https://doi.org/10.1098/rsta.1896.0007

    Pearson, K. (1897). Mathematical contributions to the theory of evolution. On a form of spurious
    correlation which may arise when indices are used in the measurement of organs. *Proceedings of the
    Royal Society of London*, 60, 489–498.

    Röttjers, L., & Faust, K. (2018). From hairballs to hypotheses: biological insights from microbial
    networks. *FEMS Microbiology Reviews*, 42(6), 761–780. https://doi.org/10.1093/femsre/fuy030

    Spearman, C. (1904). The proof and measurement of association between two things. *American Journal
    of Psychology*, 15, 72–101. https://doi.org/10.2307/1412159

    Weiss, S., Van Treuren, W., Lozupone, C., et al. (2016). Correlation detection strategies in
    microbial data sets vary widely in sensitivity and precision. *The ISME Journal*, 10, 1669–1681.
    https://doi.org/10.1038/ismej.2015.235

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.assoc_spearman(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/assoc_spearman.html
    """


@native
def cross_assoc(
    x: Counts,
    y: Union[Columns, Values, Table, Counts],
    data: Union[Metadata, None] = None,
    method: Literal["pearson", "spearman", "kendall"] = "spearman",
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    y_norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    given: Union[Columns, str, Table, None] = None,
    permutations: Union[int, Matrix] = 0,
    strata: Union[Samples, None] = None,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    min_samples: int = 3,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Associations Between Two Tables.

    Correlates every feature of one table (taxa) with every variable of another measured on the same
    samples (environmental factors, metabolites, clinical variables): the correlation, its p-value and a
    p-value adjusted for testing every pair. `plot()` draws the familiar heatmap with stars on the
    significant cells.

    Parameters
    ----------
    x : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features), or any numeric table (metabolites, host gene expression)
        with `norm="none"`.
    y : str or list of str or array or DataFrame or array or table (array, DataFrame or sparse matrix) or Dataset
        The second table, with samples in rows: a numeric matrix, a data frame of numeric or logical
        columns, a numeric vector (one variable), or a count table of any type listed under Input Types,
        such as another rbiom or phyloseq object of the same samples.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample, for `y`, `given` and `strata` given as
        column names (or `given` as a formula). `None`: No metadata: variables are given as values, one
        per sample, not as column names.
    method : {"pearson", "spearman", "kendall"}, default "spearman"
        The correlation coefficient: `"spearman"` (the default), `"pearson"`, or `"kendall"` (tau-b).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "percent"
        How `x` is transformed first: any of `normalize()`'s norms (`"percent"`, `"clr"`, `"log"`,
        `"rclr"`, `"hellinger"`, `"tmm"`, ..., `"none"`).
    y_norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        How `y` is transformed first, as `norm`.
    pseudocount : float or "auto", default "auto"
        For `norm` or `y_norm` `"clr"` or `"log"`: the value added to every count first. `"auto"` (the
        default) adds nothing when `counts` has no zeros, else half the smallest value above zero, to
        two significant digits (0.5 for counts), and says so (see mieco_conditions); `None` is the same.
        Above 0.
    given : str or list of str or str or DataFrame or array, default None
        Covariates to partial out, for partial correlations: a one-sided formula over the columns of
        `data` (such as `~ age + sex`), the names of columns of `data`, or a data frame or matrix with
        one row per sample. `None`: Nothing adjusted for.
    permutations : int or Result or array, default 0
        `0` (the default) for p-values from the coefficient's distribution (see P-values); a number of
        permutations for permutation p-values; or a matrix with one permutation of `1:n` per row (`n`
        the samples), to use instead of random ones. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every pair: any method of `stats::p.adjust()`, over all
        the pairs at once.
    min_samples : int, default 3
        Pairs with fewer samples (after leaving out `NA`s) get `NA`. At least 3.
    seed : int, default 0
        An integer seed for the random permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `cross_assoc`.

        A data frame, a mieco result of kind `cross_assoc`, with one row per pair, in `x`-major order
        (all of `y` for the first feature of `x`, then the next), and columns:

        - `x`, `y`: the feature and the variable (their input positions, as text, when unnamed);
        - `association`: the correlation;
        - `statistic`: Student's t (Pearson, Spearman) or the normal z (Kendall) behind the p-value;
        - `p_value`, `p_adjusted` and `reject` (`p_adjusted <= alpha`);
        - `n`: the samples used, when this differs between pairs (with `NA`s in `y`).

        Attributes: `method` (`"spearman"`, `"pearson"` or `"kendall"`), `alpha`, `p_adjust`,
        `n_samples`, `given` (the covariates' names, with `given`), `n_perm` (with permutations), and
        `x_features`, `y_features` (each table's names in input order).

        `as.matrix(res)` gives the p × q matrix of correlations (features of `x` in rows), and
        `as.matrix(res, "p_adjusted")` that of any other column. `plot(res)` draws it as a heatmap
        (`plot_heatmap()`): see cross_assoc_plots.

    References
    ----------
    Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful
    approach to multiple testing. *Journal of the Royal Statistical Society B*, 57, 289–300.
    https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

    Kendall, M. G. (1970). *Rank Correlation Methods* (4th ed.). Griffin.

    Knight, W. R. (1966). A computer method for calculating Kendall's tau with ungrouped data. *Journal
    of the American Statistical Association*, 61(314), 436-439.
    https://doi.org/10.1080/01621459.1966.10480879

    Spearman, C. (1904). The proof and measurement of association between two things. *American Journal
    of Psychology*, 15, 72–101. https://doi.org/10.2307/1412159

    ter Braak, C. J. F. (1992). Permutation versus bootstrap significance tests in multiple regression
    and ANOVA. In K.-H. Jöckel, G. Rothe, & W. Sendler (Eds.), *Bootstrapping and Related Techniques*
    (pp. 79–86). Springer.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.cross_assoc(study, y=["ph", "age", "day"], data=study, norm="clr")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/cross_assoc.html
    """


@native
def feature_assoc(
    counts: Counts,
    method: str,
    **kwargs: Any,
) -> Result:
    """Associations Between Features.

    Runs any of mieco's measures of association between the features of a count table by name, as
    `count_ord()` does for ordinations. Every one returns a `dist` over the features.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    method : {"vlr", "rho_p", "phi_s", "sparcc", "spiec_easi_mb", "spiec_easi_glasso", "secom_pearson", "secom_spearman", "secom_dcor", "assoc_spearman", "assoc_pearson"}
        The name of an association measure: `"vlr"`, `"rho_p"`, `"phi_s"`, `"sparcc"`,
        `"spiec_easi_mb"`, `"spiec_easi_glasso"`, `"secom_pearson"`, `"secom_spearman"`, `"secom_dcor"`,
        `"assoc_spearman"` or `"assoc_pearson"`.
    **kwargs
        Further arguments for the method's function, such as `margin`, `pseudocount`, `clust` and
        `cpus`, `rho_p()`'s and `phi_s()`'s `denominator`, `sparcc()`'s `n_draws`, `permutations` and
        `seed`, `spiec_easi_mb()`'s `n_subsamples` and `max_instability`, or `secom_pearson()`'s
        `bias_counts` and `n_splits`, or `assoc_spearman()`'s `norm`, `permutations` and `strata`.

    Returns
    -------
    Result
        Of kind `dist`.

        The method's result: a `dist` over the features, a mieco result of kind `dist`, with attribute
        `method` set to the method's ID. `feature_assoc(counts, "sparcc", ...)` is the same as
        `sparcc(counts, ...)`.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.feature_assoc(study, method="rho_p")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/feature_assoc.html
    """


@native
def halla(
    x: Counts,
    y: Union[Columns, Values, Table, Counts],
    data: Union[Metadata, None] = None,
    method: Literal["spearman", "pearson"] = "spearman",
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    y_norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    fnr: float = 0.2,
    rank_by: Literal["best", "average"] = "best",
    gini_tolerance: float = 0.02,
    linkage: Literal["average", "complete", "single", "weighted"] = "average",
    max_freq: float = 1,
    cpus: int = DEFAULT,
) -> Result:
    """Hierarchical All-against-All Association Testing (HAllA).

    Finds **blocks of associated features** between two tables measured on the same samples (taxa and
    metabolites, taxa and host genes, taxa and clinical variables): groups of correlated features of one
    table that are associated, as a group, with a group of correlated features of the other. HAllA
    (Ghazi et al. 2022) tests every pair, as `cross_assoc()` does, then reports blocks instead of a long
    list of redundant pairs.

    Parameters
    ----------
    x : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features), or any numeric table (metabolites, host gene expression)
        with `norm="none"`.
    y : str or list of str or array or DataFrame or array or table (array, DataFrame or sparse matrix) or Dataset
        The second table, with samples in rows: a numeric matrix, a data frame of numeric or logical
        columns, a numeric vector (one variable), or a count table of any type listed under Input Types,
        such as another rbiom or phyloseq object of the same samples.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample, for `y` given as the names of its
        columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    method : {"spearman", "pearson"}, default "spearman"
        The correlation: `"spearman"` (the default, as HAllA's) or `"pearson"`.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "percent"
        How `x` is transformed first: any of `normalize()`'s norms (`"percent"`, `"clr"`, `"log"`,
        `"rclr"`, `"hellinger"`, `"tmm"`, ..., `"none"`).
    y_norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        How `y` is transformed first, as `norm`.
    pseudocount : float or "auto", default "auto"
        For `norm` or `y_norm` `"clr"` or `"log"`: the value added to every count first. `"auto"` (the
        default) adds nothing when `counts` has no zeros, else half the smallest value above zero, to
        two significant digits (0.5 for counts), and says so (see mieco_conditions); `None` is the same.
        Above 0.
    alpha : float, default 0.05
        The false discovery rate of a significant pair: a pair is significant when its adjusted p-value
        is at most `alpha`. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How the p-values of all the pairs are adjusted: any method of `stats::p.adjust()`.
    fnr : float, default 0.2
        The share of a block's pairs that may be non-significant: a block is reported when at least 1 -
        `fnr` of its pairs are significant. At least 0 and below 1.
    rank_by : {"best", "average"}, default "best"
        How the blocks are ranked: by the smallest adjusted p-value of their pairs (`"best"`, the
        default) or by the mean (`"average"`).
    gini_tolerance : float, default 0.02
        When the Gini impurities of splitting either table's cluster differ by less than this, and the
        block has more than 25 pairs, the cluster with more features is split. At least 0.
    linkage : {"average", "complete", "single", "weighted"}, default "average"
        How the features of each table are clustered: `"average"` (the default), `"complete"`,
        `"single"` or `"weighted"` (McQuitty's WPGMA), as `scipy.cluster.hierarchy.linkage()` does them.
    max_freq : float, default 1
        Features whose most frequent value is in at least this share of the samples are left out, from
        either table (a missing value counts as a value). Above 0 and at most 1.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `halla`. Its tables, for `to_frame()`: `"blocks"`, `"members"`, `"associations"`.

        A data frame, a mieco result of kind `halla`, with one row per block, best first:

        - `block`: its rank, 1, 2, ...
        - `x_features`, `y_features`: the features of `x` and of `y` in the block (list columns of
          names, in the order of their trees);
        - `n_x`, `n_y`: how many;
        - `best_q` (or `mean_q`, with `rank_by="average"`): the smallest (or mean) adjusted p-value of
          its pairs, by which the blocks are ranked;
        - `fraction_significant`: the share of its pairs that are significant;
        - `mean_association`: the mean correlation of its pairs (its sign says whether the block is a
          positive or a negative association).

        Attributes:

        - `associations`: every pair, a `cross_assoc()` result (`x`, `y`, `association`, `statistic`,
          `p_value`, `p_adjusted`, `reject`, and `n` with `NA`s in `y`), so that `as.matrix()` and
          `plot()` work on it as on `cross_assoc()`'s;
        - `x_tree`, `y_tree`: the clustering of each table's features, as `stats::hclust()` objects
          (`plot(res.attrs["x_tree"])` draws it); `None` for a table of one feature;
        - `method`, `alpha`, `p_adjust`, `fnr`, `rank_by`, `linkage`, `n_samples`; `x_features`,
          `y_features` (the features used) and `x_dropped`, `y_dropped` (those `max_freq` left out).

        `to_frame()` gives the blocks with the features as text (separated by `"; "`),
        `to_frame("members")` one row per feature of each block (`block`, `table`, `feature`), and
        `to_frame("associations")` every pair. `plot(res)` draws the hallagram (`plot_heatmap()`): see
        halla_plots.

    References
    ----------
    Ghazi, A. R., Sucipto, K., Rahnavard, A., Franzosa, E. A., McIver, L. J., Lloyd-Price, J., Schwager,
    E., Weingart, G., Moon, Y. S., Morgan, X. C., Waldron, L., & Huttenhower, C. (2022).
    High-sensitivity pattern discovery in large, paired multiomic datasets. *Bioinformatics*, 38(Suppl.
    1), i378–i385. https://doi.org/10.1093/bioinformatics/btac232

    Müllner, D. (2011). Modern hierarchical, agglomerative clustering algorithms. *arXiv*, 1109.2378.
    https://doi.org/10.48550/arXiv.1109.2378

    Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful
    approach to multiple testing. *Journal of the Royal Statistical Society B*, 57, 289–300.
    https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

    Breiman, L., Friedman, J. H., Olshen, R. A., & Stone, C. J. (1984). *Classification and Regression
    Trees*. Wadsworth.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.halla(study, y=["ph", "age", "day"], data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/halla.html
    """


@native
def list_feature_assocs(
    val: Literal["data.frame", "list", "func", "id", "name"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
) -> Result:
    """Find and Browse Association Measures.

    Programmatic access to the list of association measures that `feature_assoc()` runs, and their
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

        **`match_feature_assoc()`**

        A `list` with the following elements.

        - `name` : Measure name, e.g. `"SparCC Correlation"`
        - `id` : Measure ID - also the name of the function, e.g. `"sparcc"`
        - `kind` : `"similarity"` (larger means more associated) or `"dissimilarity"`.
        - `lower`, `upper` : The range of its values.
        - `fisher_z` : Whether its values are Pearson-type correlations, which `assoc_network_diff()`
          can compare with Fisher's z.
        - `sparse` : Whether its zeros mean "no edge" (a selected graph).
        - `strict` : Whether its own cutoff keeps |r| > the cutoff, rather than ≥.
        - `func` : The function for this measure, e.g. `mieco::sparcc`
        - `params` : Formal args for `func`, e.g. `["counts", "margin", ...]`
        - `design`, `seed`, `tree`, `added` : As in `list_methods()`

        **`list_feature_assocs()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_feature_assoc()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of measure IDs.
        - `val="name"` : A character vector of measure names.

        If `nm` is set, then the names of the vector or list will be the measure ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_feature_assocs()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/feature_assocs.html
    """


@native
def match_feature_assoc(
    method: str,
) -> Result:
    """Find and Browse Association Measures.

    Programmatic access to the list of association measures that `feature_assoc()` runs, and their
    associated functions.

    Parameters
    ----------
    method : str
        The name of an association measure to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_feature_assoc()`**

        A `list` with the following elements.

        - `name` : Measure name, e.g. `"SparCC Correlation"`
        - `id` : Measure ID - also the name of the function, e.g. `"sparcc"`
        - `kind` : `"similarity"` (larger means more associated) or `"dissimilarity"`.
        - `lower`, `upper` : The range of its values.
        - `fisher_z` : Whether its values are Pearson-type correlations, which `assoc_network_diff()`
          can compare with Fisher's z.
        - `sparse` : Whether its zeros mean "no edge" (a selected graph).
        - `strict` : Whether its own cutoff keeps |r| > the cutoff, rather than ≥.
        - `func` : The function for this measure, e.g. `mieco::sparcc`
        - `params` : Formal args for `func`, e.g. `["counts", "margin", ...]`
        - `design`, `seed`, `tree`, `added` : As in `list_methods()`

        **`list_feature_assocs()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_feature_assoc()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of measure IDs.
        - `val="name"` : A character vector of measure names.

        If `nm` is set, then the names of the vector or list will be the measure ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_feature_assoc("SparCC")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/feature_assocs.html
    """


@native
def secom_dcor(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 0,
    bias_counts: Union[Counts, None] = None,
    winsorize: Union[float, Sequence[float]] = (0.05, 0.95),
    max_bias_corr: float = 0.5,
    permutations: Union[int, Matrix] = 999,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """SECOM (distance correlation).

    Estimates the correlations between the features of a count table after removing the biases that
    sequencing puts into their abundances, with SECOM (Lin, Eggesbø & Peddada 2022). `secom_pearson()`
    and `secom_spearman()` estimate linear and rank correlations, sparsified by a cross-validated
    threshold; `secom_dcor()` estimates distance correlations, which detect any kind of dependence, with
    permutation p-values.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 0
        Added to every count of `counts` before the logs are taken. At least 0.
    bias_counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        The table to estimate the sample biases from: `None` (the default) for `counts` itself, or a
        table of the same samples (matched by name when both have names, else in the same order) with
        other features, read with the same `margin`.
    winsorize : float, or several, default (0.05, 0.95)
        The lower and upper quantiles at which each feature's bias-corrected values are clamped before
        the correlations are taken, to limit the influence of outliers. At least 0 and at most 1.
    max_bias_corr : float, default 0.5
        A pair of features whose values both correlate with the sample biases by more than this gets
        correlation 0 and p-value 1: such features have very small variances, and their correlation
        would be an artefact of the bias correction. At least 0.
    permutations : int or Result or array, default 999
        How many permutations to test each pair's distance correlation with; `0` for no p-values. At
        least 0 and at most 1e+08.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for the cross-validation splits and the permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `sparcc()` returns),
        labelled with the feature names, a mieco result of kind `dist` that `plot()` draws as a heatmap
        (see dist_plots). Its title names the method, such as `"SECOM (Pearson)"`. It holds every pair's
        correlation (Pearson's r, Spearman's ρ, or the distance correlation, from 0 to 1),
        unthresholded, with the false-positive filter applied: ANCOMBC's `corr` or `dcorr`. Pairs with
        fewer than 2 samples in common are 0 (p-value 1), pairs with exactly 2 are ±1 (p-value 0, as
        ANCOMBC: see the warning about pairs with few samples), and pairs where a feature is constant on
        their common samples are `NA` (p-value 1; distance correlation 0). Besides `dist`'s `Size`,
        `Labels`, `Diag` and `Upper`, its attributes are:

        - `method`: `"secom_pearson"`, `"secom_spearman"` or `"secom_dcor"`.
        - `n_samples`: the number of samples.
        - `bias`: the estimated sample biases ŝ_i, named by sample.
        - `threshold`: `secom_pearson()` and `secom_spearman()`: the cross-validated threshold
          (ANCOMBC's `thresh_opt`). The sparse estimate keeps the correlations **above** it in absolute
          value, as `assoc_network()` and `assoc_pairs()` do by default.
        - `thresholds`, `cv_error`: the thresholds tried, and each one's mean cross-validation error
          (ANCOMBC's `thresh_grid` and `cv_error`).
        - `p_value`: one p-value per pair, **parallel to the triangle** (same length and order:
          `p_value[k]` belongs to `x[k]`); Pearson's and Spearman's from the t distribution with n_(ij)
          - 2 degrees of freedom, distance correlation's from permutations (absent with
          `permutations=0`). Not adjusted for testing every pair.
        - `n_pairs`: each pair's number of samples in common (where neither is missing), parallel to the
          triangle (ANCOMBC's `mat_cooccur`). `assoc_network_diff()` uses it for Fisher's z.
        - `order`: with `clust`, each feature's position in the input.

        The correlations are a **similarity** in a `dist` container: they must not be given as `dm` to
        an ordination or test.

    References
    ----------
    Lin, H., Eggesbø, M., & Peddada, S. D. (2022). Linear and nonlinear correlation estimators unveil
    undescribed taxa interactions in microbiome data. *Nature Communications*, 13, 4946.
    https://doi.org/10.1038/s41467-022-32243-x

    Székely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and testing dependence by
    correlation of distances. *The Annals of Statistics*, 35, 2769–2794.
    https://doi.org/10.1214/009053607000000505

    Huo, X., & Székely, G. J. (2016). Fast computing for distance covariance. *Technometrics*, 58,
    435–447. https://doi.org/10.1080/00401706.2015.1054435

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.secom_dcor(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/secom_pearson.html
    """


@native
def secom_pearson(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 0,
    bias_counts: Union[Counts, None] = None,
    winsorize: Union[float, Sequence[float]] = (0.05, 0.95),
    max_bias_corr: float = 0.5,
    n_thresholds: int = 100,
    n_splits: int = 10,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """SECOM (Pearson).

    Estimates the correlations between the features of a count table after removing the biases that
    sequencing puts into their abundances, with SECOM (Lin, Eggesbø & Peddada 2022). `secom_pearson()`
    and `secom_spearman()` estimate linear and rank correlations, sparsified by a cross-validated
    threshold; `secom_dcor()` estimates distance correlations, which detect any kind of dependence, with
    permutation p-values.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 0
        Added to every count of `counts` before the logs are taken. At least 0.
    bias_counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        The table to estimate the sample biases from: `None` (the default) for `counts` itself, or a
        table of the same samples (matched by name when both have names, else in the same order) with
        other features, read with the same `margin`.
    winsorize : float, or several, default (0.05, 0.95)
        The lower and upper quantiles at which each feature's bias-corrected values are clamped before
        the correlations are taken, to limit the influence of outliers. At least 0 and at most 1.
    max_bias_corr : float, default 0.5
        A pair of features whose values both correlate with the sample biases by more than this gets
        correlation 0 and p-value 1: such features have very small variances, and their correlation
        would be an artefact of the bias correction. At least 0.
    n_thresholds : int, default 100
        How many thresholds the cross-validation tries, evenly spaced from 0 to the largest absolute
        correlation below 1. At least 1 and at most 10000.
    n_splits : int, default 10
        How many random splits of the samples the cross-validation averages over. At least 1 and at most
        100000.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for the cross-validation splits and the permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `sparcc()` returns),
        labelled with the feature names, a mieco result of kind `dist` that `plot()` draws as a heatmap
        (see dist_plots). Its title names the method, such as `"SECOM (Pearson)"`. It holds every pair's
        correlation (Pearson's r, Spearman's ρ, or the distance correlation, from 0 to 1),
        unthresholded, with the false-positive filter applied: ANCOMBC's `corr` or `dcorr`. Pairs with
        fewer than 2 samples in common are 0 (p-value 1), pairs with exactly 2 are ±1 (p-value 0, as
        ANCOMBC: see the warning about pairs with few samples), and pairs where a feature is constant on
        their common samples are `NA` (p-value 1; distance correlation 0). Besides `dist`'s `Size`,
        `Labels`, `Diag` and `Upper`, its attributes are:

        - `method`: `"secom_pearson"`, `"secom_spearman"` or `"secom_dcor"`.
        - `n_samples`: the number of samples.
        - `bias`: the estimated sample biases ŝ_i, named by sample.
        - `threshold`: `secom_pearson()` and `secom_spearman()`: the cross-validated threshold
          (ANCOMBC's `thresh_opt`). The sparse estimate keeps the correlations **above** it in absolute
          value, as `assoc_network()` and `assoc_pairs()` do by default.
        - `thresholds`, `cv_error`: the thresholds tried, and each one's mean cross-validation error
          (ANCOMBC's `thresh_grid` and `cv_error`).
        - `p_value`: one p-value per pair, **parallel to the triangle** (same length and order:
          `p_value[k]` belongs to `x[k]`); Pearson's and Spearman's from the t distribution with n_(ij)
          - 2 degrees of freedom, distance correlation's from permutations (absent with
          `permutations=0`). Not adjusted for testing every pair.
        - `n_pairs`: each pair's number of samples in common (where neither is missing), parallel to the
          triangle (ANCOMBC's `mat_cooccur`). `assoc_network_diff()` uses it for Fisher's z.
        - `order`: with `clust`, each feature's position in the input.

        The correlations are a **similarity** in a `dist` container: they must not be given as `dm` to
        an ordination or test.

    References
    ----------
    Lin, H., Eggesbø, M., & Peddada, S. D. (2022). Linear and nonlinear correlation estimators unveil
    undescribed taxa interactions in microbiome data. *Nature Communications*, 13, 4946.
    https://doi.org/10.1038/s41467-022-32243-x

    Székely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and testing dependence by
    correlation of distances. *The Annals of Statistics*, 35, 2769–2794.
    https://doi.org/10.1214/009053607000000505

    Huo, X., & Székely, G. J. (2016). Fast computing for distance covariance. *Technometrics*, 58,
    435–447. https://doi.org/10.1080/00401706.2015.1054435

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.secom_pearson(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/secom_pearson.html
    """


@native
def secom_spearman(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 0,
    bias_counts: Union[Counts, None] = None,
    winsorize: Union[float, Sequence[float]] = (0.05, 0.95),
    max_bias_corr: float = 0.5,
    n_thresholds: int = 100,
    n_splits: int = 10,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """SECOM (Spearman).

    Estimates the correlations between the features of a count table after removing the biases that
    sequencing puts into their abundances, with SECOM (Lin, Eggesbø & Peddada 2022). `secom_pearson()`
    and `secom_spearman()` estimate linear and rank correlations, sparsified by a cross-validated
    threshold; `secom_dcor()` estimates distance correlations, which detect any kind of dependence, with
    permutation p-values.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 0
        Added to every count of `counts` before the logs are taken. At least 0.
    bias_counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        The table to estimate the sample biases from: `None` (the default) for `counts` itself, or a
        table of the same samples (matched by name when both have names, else in the same order) with
        other features, read with the same `margin`.
    winsorize : float, or several, default (0.05, 0.95)
        The lower and upper quantiles at which each feature's bias-corrected values are clamped before
        the correlations are taken, to limit the influence of outliers. At least 0 and at most 1.
    max_bias_corr : float, default 0.5
        A pair of features whose values both correlate with the sample biases by more than this gets
        correlation 0 and p-value 1: such features have very small variances, and their correlation
        would be an artefact of the bias correction. At least 0.
    n_thresholds : int, default 100
        How many thresholds the cross-validation tries, evenly spaced from 0 to the largest absolute
        correlation below 1. At least 1 and at most 10000.
    n_splits : int, default 10
        How many random splits of the samples the cross-validation averages over. At least 1 and at most
        100000.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for the cross-validation splits and the permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `sparcc()` returns),
        labelled with the feature names, a mieco result of kind `dist` that `plot()` draws as a heatmap
        (see dist_plots). Its title names the method, such as `"SECOM (Pearson)"`. It holds every pair's
        correlation (Pearson's r, Spearman's ρ, or the distance correlation, from 0 to 1),
        unthresholded, with the false-positive filter applied: ANCOMBC's `corr` or `dcorr`. Pairs with
        fewer than 2 samples in common are 0 (p-value 1), pairs with exactly 2 are ±1 (p-value 0, as
        ANCOMBC: see the warning about pairs with few samples), and pairs where a feature is constant on
        their common samples are `NA` (p-value 1; distance correlation 0). Besides `dist`'s `Size`,
        `Labels`, `Diag` and `Upper`, its attributes are:

        - `method`: `"secom_pearson"`, `"secom_spearman"` or `"secom_dcor"`.
        - `n_samples`: the number of samples.
        - `bias`: the estimated sample biases ŝ_i, named by sample.
        - `threshold`: `secom_pearson()` and `secom_spearman()`: the cross-validated threshold
          (ANCOMBC's `thresh_opt`). The sparse estimate keeps the correlations **above** it in absolute
          value, as `assoc_network()` and `assoc_pairs()` do by default.
        - `thresholds`, `cv_error`: the thresholds tried, and each one's mean cross-validation error
          (ANCOMBC's `thresh_grid` and `cv_error`).
        - `p_value`: one p-value per pair, **parallel to the triangle** (same length and order:
          `p_value[k]` belongs to `x[k]`); Pearson's and Spearman's from the t distribution with n_(ij)
          - 2 degrees of freedom, distance correlation's from permutations (absent with
          `permutations=0`). Not adjusted for testing every pair.
        - `n_pairs`: each pair's number of samples in common (where neither is missing), parallel to the
          triangle (ANCOMBC's `mat_cooccur`). `assoc_network_diff()` uses it for Fisher's z.
        - `order`: with `clust`, each feature's position in the input.

        The correlations are a **similarity** in a `dist` container: they must not be given as `dm` to
        an ordination or test.

    References
    ----------
    Lin, H., Eggesbø, M., & Peddada, S. D. (2022). Linear and nonlinear correlation estimators unveil
    undescribed taxa interactions in microbiome data. *Nature Communications*, 13, 4946.
    https://doi.org/10.1038/s41467-022-32243-x

    Székely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and testing dependence by
    correlation of distances. *The Annals of Statistics*, 35, 2769–2794.
    https://doi.org/10.1214/009053607000000505

    Huo, X., & Székely, G. J. (2016). Fast computing for distance covariance. *Technometrics*, 58,
    435–447. https://doi.org/10.1080/00401706.2015.1054435

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.secom_spearman(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/secom_pearson.html
    """


@native
def sparcc(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    n_draws: int = 100,
    max_exclusions: int = 20,
    exclusion_threshold: float = 0.1,
    permutations: Union[int, Matrix] = 0,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """SparCC Correlation.

    Estimates the correlations between the log **absolute** abundances of features from their relative
    abundances alone, with SparCC (Friedman & Alm 2012): the "co-occurrence network" correlations most
    often reported for microbiome data. They can be estimated only approximately, by assuming that most
    pairs of features are uncorrelated and that there are many features.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of raw counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    n_draws : int, default 100
        How many draws of the samples' fractions to take from their Dirichlet posterior. At least 1 and
        at most 1e+06.
    max_exclusions : int, default 20
        At most how many strongly correlated pairs to exclude, one at a time, when estimating the
        features' variances. At least 0.
    exclusion_threshold : float, default 0.1
        A pair is strongly correlated, and may be excluded, when the absolute value of its correlation
        is above this. At least 0.
    permutations : int or Result or array, default 0
        How many null datasets to make for p-values: `0` (the default) for none. At least 0 and at most
        1e+08.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for the random draws and resampling.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `rho_p()` returns),
        labelled with the feature names, a mieco result of kind `dist`, so that `plot()` draws it as a
        heatmap (see dist_plots). Its title is `"SparCC Correlation"`. Besides `dist`'s `Size`,
        `Labels`, `Diag` and `Upper`, its attributes are:

        - `method`: `"sparcc"`.
        - `n_samples`: the number of samples.
        - `variances`: the estimated variance of each feature's log basis abundance (ω²), its median
          over the draws, named by feature and in the order of the result's labels.
        - `p_value`: with `permutations > 0`, one two-sided permutation p-value per pair, **parallel to
          the triangle** (same length and order: `p_value[k]` belongs to `x[k]`). Not adjusted for
          testing every pair: see `stats::p.adjust()`.
        - `order`: with `clust`, each feature's position in the input.

        The correlations are a **similarity** in a `dist` container: `as.matrix()` puts 0 on the
        diagonal, where they are 1, and they must not be given as `dm` to an ordination or test.
        `assoc_pairs()` lists the strongly associated pairs, as a data frame, optionally only the
        significant ones; `abs(as.matrix(r)) > 0.3` gives an adjacency matrix. For a dissimilarity, use
        `1 - r`.

    References
    ----------
    Friedman, J., & Alm, E. J. (2012). Inferring correlation networks from genomic survey data. *PLoS
    Computational Biology*, 8, e1002687. https://doi.org/10.1371/journal.pcbi.1002687

    Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be zero: calculating exact
    p-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular
    Biology*, 9, 39. https://doi.org/10.2202/1544-6115.1585

    Watts, S. C., Ritchie, S. C., Inouye, M., & Holt, K. E. (2019). FastSpar: rapid and scalable
    correlation estimation for compositional data. *Bioinformatics*, 35, 1064–1066.
    https://doi.org/10.1093/bioinformatics/bty734

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.sparcc(study, n_draws=5)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/sparcc.html
    """


@native
def spiec_easi_glasso(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 1,
    n_lambdas: int = 20,
    lambda_min_ratio: float = 0.001,
    lambda_: Union[float, Sequence[float], None] = None,
    n_subsamples: int = 20,
    subsample_size: Union[int, None] = None,
    max_instability: float = 0.05,
    max_iters: int = 100,
    tol: float = 1e-06,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """SPIEC-EASI (graphical lasso).

    Estimates which features are **conditionally** associated, given all the others, with SPIEC-EASI
    (Kurtz et al. 2015): a sparse network whose edges are the non-zero entries of the inverse covariance
    matrix of the clr-transformed counts. `spiec_easi_mb()` finds each feature's neighbours by a lasso
    regression on all the others (Meinshausen & Bühlmann 2006), and `spiec_easi_glasso()` estimates the
    whole sparse inverse covariance matrix at once (the graphical lasso, Friedman et al. 2008). The
    amount of sparsity is chosen by StARS stability selection (Liu et al. 2010).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 1
        Added to every count before the clr transform. Above 0.
    n_lambdas : int, default 20
        How many values of the penalty λ to try, log-spaced from λ_max (the largest absolute
        correlation, at which the network is empty) down to `lambda_min_ratio` times it. At least 1 and
        at most 10000.
    lambda_min_ratio : float, default 0.001
        The smallest λ of the path, as a fraction of λ_max. Above 0 and below 1.
    lambda_ : float, or several, default None
        A decreasing vector of penalties to use instead of the path that `n_lambdas` and
        `lambda_min_ratio` make. `None`: The path that `n_lambdas` and `lambda_min_ratio` make. At least
        0.
    n_subsamples : int, default 20
        How many subsamples StARS draws. At least 2 and at most 100000.
    subsample_size : int, default None
        How many samples each subsample has, fewer than the whole. `None` (the default) takes floor(0.8
        n) when n ≤ 144 and floor(10 sqrt(n)) above, as SpiecEasi does. At least 2.
    max_instability : float, default 0.05
        StARS's cap β on the instability: the selected network is the densest one along the path whose
        instability stays at or below this. Above 0 and at most 1.
    max_iters : int, default 100
        The most iterations of the solver: of the graphical lasso's sweeps over the columns (each
        column's lasso may take as many, and at least 20), or of each regression's coordinate descent
        for `spiec_easi_mb()`. At least 1 and at most 1e+09.
    tol : float, default 1e-06
        On the graphical lasso's duality gap (each column's lasso stops at a hundredth of it, relative
        to the column's squared norm); for `spiec_easi_mb()`, on each regression's duality gap (the
        features are standardized). Above 0.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for drawing the subsamples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `sparcc()` returns),
        labelled with the feature names, a mieco result of kind `dist`, titled by the method (such as
        `"SPIEC-EASI (neighbourhood selection)"`). It holds the edge weights of the selected network,
        and 0 for pairs with no edge: for `spiec_easi_glasso()`, the partial correlations -Theta_(ij) /
        √(Theta_(ii) Theta_(jj)) of the estimated inverse covariance Theta; for `spiec_easi_mb()`, the
        mean of the two regression coefficients (β_(ij) + β_(ji)) / 2, as SpiecEasi's `symBeta()` gives
        them (so an edge that only one of the two regressions selects has half of that one's
        coefficient). Besides `dist`'s `Size`, `Labels`, `Diag` and `Upper`, its attributes are:

        - `method`: `"spiec_easi_mb"` or `"spiec_easi_glasso"`.
        - `n_samples`: the number of samples.
        - `lambda_selected`: the λ that StARS selected.
        - `max_instability`: the cap it was selected with.
        - `lambda`: the whole path of λ, decreasing.
        - `instability`: StARS's (monotonized) instability at each λ of the path, down to the first one
          above `max_instability`, and `NA` after it, where StARS stops (see **StARS**).
        - `stability`: each pair's edge frequency over the subsamples at the selected λ, **parallel to
          the triangle** (same length and order: `stability[k]` belongs to `x[k]`), from 0 to 1. Kurtz
          et al. use it to rank the edges.
        - `order`: with `clust`, each feature's position in the input.

        The weights are a **similarity** in a `dist` container whose zeros mean "no edge":
        `assoc_network()` makes a network of the non-zero entries by default, and `assoc_pairs()` lists
        them. `plot(x)` draws them as a heatmap (`plot_heatmap()`), and `plot_curve()` the StARS path
        (see dist_plots). They must not be given as `dm` to an ordination or test.

    References
    ----------
    Kurtz, Z. D., Müller, C. L., Miraldi, E. R., Littman, D. R., Blaser, M. J., & Bonneau, R. A. (2015).
    Sparse and compositionally robust inference of microbial ecological networks. *PLoS Computational
    Biology*, 11, e1004226. https://doi.org/10.1371/journal.pcbi.1004226

    Meinshausen, N., & Bühlmann, P. (2006). High-dimensional graphs and variable selection with the
    Lasso. *Annals of Statistics*, 34, 1436–1462. https://doi.org/10.1214/009053606000000281

    Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse covariance estimation with the
    graphical lasso. *Biostatistics*, 9, 432–441. https://doi.org/10.1093/biostatistics/kxm045

    Liu, H., Roeder, K., & Wasserman, L. (2010). Stability approach to regularization selection (StARS)
    for high dimensional graphical models. *Advances in Neural Information Processing Systems*, 23.
    arXiv:1006.3316

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.spiec_easi_glasso(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/spiec_easi_mb.html
    """


@native
def spiec_easi_mb(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 1,
    rule: Literal["or", "and"] = "or",
    n_lambdas: int = 20,
    lambda_min_ratio: float = 0.001,
    lambda_: Union[float, Sequence[float], None] = None,
    n_subsamples: int = 20,
    subsample_size: Union[int, None] = None,
    max_instability: float = 0.05,
    max_iters: int = 100,
    tol: float = 1e-06,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """SPIEC-EASI (neighbourhood selection).

    Estimates which features are **conditionally** associated, given all the others, with SPIEC-EASI
    (Kurtz et al. 2015): a sparse network whose edges are the non-zero entries of the inverse covariance
    matrix of the clr-transformed counts. `spiec_easi_mb()` finds each feature's neighbours by a lasso
    regression on all the others (Meinshausen & Bühlmann 2006), and `spiec_easi_glasso()` estimates the
    whole sparse inverse covariance matrix at once (the graphical lasso, Friedman et al. 2008). The
    amount of sparsity is chosen by StARS stability selection (Liu et al. 2010).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 1
        Added to every count before the clr transform. Above 0.
    rule : {"or", "and"}, default "or"
        How to combine the two neighbourhood regressions into an edge: `"or"` (the default, as in
        SpiecEasi) links i and j when either selects the other; `"and"` when both do.
    n_lambdas : int, default 20
        How many values of the penalty λ to try, log-spaced from λ_max (the largest absolute
        correlation, at which the network is empty) down to `lambda_min_ratio` times it. At least 1 and
        at most 10000.
    lambda_min_ratio : float, default 0.001
        The smallest λ of the path, as a fraction of λ_max. Above 0 and below 1.
    lambda_ : float, or several, default None
        A decreasing vector of penalties to use instead of the path that `n_lambdas` and
        `lambda_min_ratio` make. `None`: The path that `n_lambdas` and `lambda_min_ratio` make. At least
        0.
    n_subsamples : int, default 20
        How many subsamples StARS draws. At least 2 and at most 100000.
    subsample_size : int, default None
        How many samples each subsample has, fewer than the whole. `None` (the default) takes floor(0.8
        n) when n ≤ 144 and floor(10 sqrt(n)) above, as SpiecEasi does. At least 2.
    max_instability : float, default 0.05
        StARS's cap β on the instability: the selected network is the densest one along the path whose
        instability stays at or below this. Above 0 and at most 1.
    max_iters : int, default 100
        The most iterations of the solver: of the graphical lasso's sweeps over the columns (each
        column's lasso may take as many, and at least 20), or of each regression's coordinate descent
        for `spiec_easi_mb()`. At least 1 and at most 1e+09.
    tol : float, default 1e-06
        The solver's convergence tolerance. Above 0.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default None
        Whether and how to cluster the features (rows and columns) of the result, as for `vlr()` (see
        `beta_div()`'s `clust`). `None`: Not clustered: the features stay in their input order.
    seed : int, default 0
        An integer seed for drawing the subsamples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dist`.

        A `dist` object **over the features** (the packed lower triangle, as `sparcc()` returns),
        labelled with the feature names, a mieco result of kind `dist`, titled by the method (such as
        `"SPIEC-EASI (neighbourhood selection)"`). It holds the edge weights of the selected network,
        and 0 for pairs with no edge: for `spiec_easi_glasso()`, the partial correlations -Theta_(ij) /
        √(Theta_(ii) Theta_(jj)) of the estimated inverse covariance Theta; for `spiec_easi_mb()`, the
        mean of the two regression coefficients (β_(ij) + β_(ji)) / 2, as SpiecEasi's `symBeta()` gives
        them (so an edge that only one of the two regressions selects has half of that one's
        coefficient). Besides `dist`'s `Size`, `Labels`, `Diag` and `Upper`, its attributes are:

        - `method`: `"spiec_easi_mb"` or `"spiec_easi_glasso"`.
        - `n_samples`: the number of samples.
        - `lambda_selected`: the λ that StARS selected.
        - `max_instability`: the cap it was selected with.
        - `lambda`: the whole path of λ, decreasing.
        - `instability`: StARS's (monotonized) instability at each λ of the path, down to the first one
          above `max_instability`, and `NA` after it, where StARS stops (see **StARS**).
        - `stability`: each pair's edge frequency over the subsamples at the selected λ, **parallel to
          the triangle** (same length and order: `stability[k]` belongs to `x[k]`), from 0 to 1. Kurtz
          et al. use it to rank the edges.
        - `order`: with `clust`, each feature's position in the input.

        The weights are a **similarity** in a `dist` container whose zeros mean "no edge":
        `assoc_network()` makes a network of the non-zero entries by default, and `assoc_pairs()` lists
        them. `plot(x)` draws them as a heatmap (`plot_heatmap()`), and `plot_curve()` the StARS path
        (see dist_plots). They must not be given as `dm` to an ordination or test.

    References
    ----------
    Kurtz, Z. D., Müller, C. L., Miraldi, E. R., Littman, D. R., Blaser, M. J., & Bonneau, R. A. (2015).
    Sparse and compositionally robust inference of microbial ecological networks. *PLoS Computational
    Biology*, 11, e1004226. https://doi.org/10.1371/journal.pcbi.1004226

    Meinshausen, N., & Bühlmann, P. (2006). High-dimensional graphs and variable selection with the
    Lasso. *Annals of Statistics*, 34, 1436–1462. https://doi.org/10.1214/009053606000000281

    Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse covariance estimation with the
    graphical lasso. *Biostatistics*, 9, 432–441. https://doi.org/10.1093/biostatistics/kxm045

    Liu, H., Roeder, K., & Wasserman, L. (2010). Stability approach to regularization selection (StARS)
    for high dimensional graphical models. *Advances in Neural Information Processing Systems*, 23.
    arXiv:1006.3316

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.spiec_easi_mb(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/spiec_easi_mb.html
    """
