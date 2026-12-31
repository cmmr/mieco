# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Ordination."""

from __future__ import annotations

from typing import Any, Literal, Mapping, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Distances, Matrix, Metadata, Samples, Table, Tree, Values

__all__ = [
    "bioenv",
    "ca",
    "capda",
    "capscale",
    "cca",
    "coinertia",
    "count_ord",
    "dbrda",
    "dca",
    "diablo",
    "diablo_tune",
    "diffusion_map",
    "dist_ord",
    "dpcoa",
    "envfit",
    "forward_select",
    "isomap",
    "largevis",
    "lda",
    "list_count_ords",
    "list_dist_ords",
    "match_count_ord",
    "match_dist_ord",
    "mds",
    "nmds",
    "oplsda",
    "ord_biplot",
    "pacmap",
    "pca",
    "pcoa",
    "phate",
    "plsda",
    "principal_response_curves",
    "procrustes",
    "procrustes_test",
    "rda",
    "rpca",
    "rpca_joint",
    "rpca_phylo",
    "splsda",
    "splsda_tune",
    "tsne",
    "umap",
    "varpart",
    "varpart_hierarchical",
    "vif",
]


@native
def bioenv(
    dm: Distances,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    method: Literal["pearson", "spearman", "kendall"] = "spearman",
    metric: Literal["euclidean", "mahalanobis", "manhattan", "gower"] = "euclidean",
    max_vars: Union[int, None] = None,
    given: Union[Distances, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Best Subset of Environmental Variables (BIOENV).

    Finds the subset of environmental variables whose distances among the samples best match the
    community distances: for each subset size, the subset with the highest (rank) correlation between
    its distances and `dm`. This is BIOENV (Clarke & Ainsworth 1993), as `vegan::bioenv()` and
    scikit-bio's `bioenv()` (QIIME 2's `diversity bioenv`) compute it, with the same results. Every
    subset is searched, in parallel C.

    Parameters
    ----------
    dm : Result or square array
        The community distances: a `dist` object, such as from `beta_div()` or `bray()`, or a symmetric
        numeric matrix of distances.
    formula : str, default None
        Which variables to search: a one-sided formula over the columns of `data`, such as `~ N + P + K
        + pH` or `~ log(N) + P`, each of whose terms is one variable. `None` searches every numeric
        column of `data`, skipping any others (and the column `given` names, if any), and those with
        only one value among the samples, or none, which are left out and named in a message (see
        mieco_conditions).
    data : DataFrame, dict of columns or Dataset, default None
        The environmental variables: a data frame (or matrix) with one row per sample. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    method : {"pearson", "spearman", "kendall"}, default "spearman"
        The correlation coefficient: `"spearman"`, `"pearson"`, or `"kendall"` (tau-b), as in
        `stats::cor()`.
    metric : {"euclidean", "mahalanobis", "manhattan", "gower"}, default "euclidean"
        The distances among the samples on a subset of variables: `"euclidean"`: Euclidean distances on
        the variables scaled to unit variance (and centred).
    max_vars : int, default None
        The largest subset size to search, as `vegan::bioenv()`'s `upto`. `None`: every size up to the
        number of variables. At least 1.
    given : Result or square array, default None
        Distances whose effect is removed from each correlation, as `vegan::bioenv()`'s `partial`: the
        partial correlation of `dm` and each subset's distances, given these. `None`: Nothing adjusted
        for.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `bioenv`.

        A data frame with one row per subset size, as `summary()` of `vegan::bioenv()` and scikit-bio's
        `bioenv()`:

        - `size`: The number of variables.
        - `variables`: The best subset of that size: the variables' names, joined by `", "`.
        - `correlation`: Its correlation with `dm`.

        Attributes:

        - `best`: The best subset overall (the smallest, of equally good ones): a character vector of
          the variables' names.
        - `method`, `metric`: As given.
        - `partial`: Whether `given` was given.
        - `n_subsets`: The number of subsets searched.

        `plot()` draws it with `plot_curve()` (see bioenv_plots).

    References
    ----------
    Clarke, K. R., & Ainsworth, M. (1993). A method of linking multivariate community structure to
    environmental variables. *Marine Ecology Progress Series*, 92, 205-219.
    https://doi.org/10.3354/meps092205

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.bioenv(dm, formula="~ ph + day + age", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/bioenv.html
    """


@native
def ca(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Correspondence Analysis (CA).

    Unconstrained ordination of samples from their feature abundances in the chi-square metric. Gives
    the same results as `vegan::ca()`, computed straight from sparse input without forming any n x n or
    dense table, so it takes far less time and memory for large datasets. `cca()` is its constrained
    form, canonical correspondence analysis.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative feature abundances (samples × features), or any of the table
        types listed under "Input Types".
    margin : {1, 2}, default 1
        The margin containing samples.
    n_axes : int, default 3
        The number of axes to return. At least 1.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, named `"CA1"`, `"CA2"`, etc.,
        as described in "Ordination result" below. The values are `vegan`'s site scores in scaling 2:
        what `vegan::scores(vegan::ca(counts), display = "sites")` returns and what
        `phyloseq::plot_ordination()` plots. Its attributes are:

        - `method`: `"ca"`.
        - `eig`: The eigenvalue (inertia) of each axis.
        - `prop`: The proportion of the total inertia that each axis explains, `eig / trace`. `vegan`'s
          "Proportion Explained".
        - `trace`: The total inertia: Pearson's chi-square statistic of the table divided by its grand
          total (`vegan`'s `tot.chi`), which is also the sum of all the eigenvalues.
        - `loadings`: The species scores: one row per feature and one column per axis, `vegan::scores(x,
          display = "species")` (scaling 2). Features with no observations get `0`. `plot(x, scaling =
          1)` (or `3`) draws `vegan`'s other scalings.
        - `weights`: Each sample's weight, its share of the table's grand total (summing to 1), named by
          sample: `vegan::weights(x, display = "sites")`. plot() uses them for the centres and
          covariances of its group `ellipses` and `spiders`, as `vegan`'s `ordiellipse()` and
          `ordispider()` do.

    References
    ----------
    Legendre, P., & Gallagher, E. D. (2001). Ecologically meaningful transformations for ordination of
    species data. *Oecologia*, 129(2), 271-280. https://doi.org/10.1007/s004420100716

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Greenacre, M. (2007). *Correspondence Analysis in Practice* (2nd ed.). Chapman & Hall/CRC.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ca(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ca.html
    """


@native
def capda(
    dm: Distances,
    groups: Samples,
    data: Union[Metadata, None] = None,
    n_pcoa_axes: Union[int, None] = None,
    max_pcoa_axes: Union[int, None] = None,
    n_axes: Union[int, None] = None,
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Discriminant Canonical Analysis of Principal Coordinates (CAP).

    Supervised ordination of samples from any distances: linear discriminant analysis (`lda()`) of their
    first m principal coordinates (`pcoa()`), with m chosen by leave-one-out classification success, and
    a permutation test of the separation of the groups (Anderson & Willis 2003; "CAP" in
    PRIMER-PERMANOVA+). Gives the same number of axes, squared canonical correlations and classification
    success as `BiodiversityR::CAPdiscrim()`. It is not `vegan::capscale()`, which is distance-based
    redundancy analysis.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group, which the axes separate: a vector or factor with one value per sample,
        matched to the samples in `dm` by name when both are named, else in the same order as `dm`.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    n_pcoa_axes : int, default None
        The number of principal coordinates (PCoA axes), m, to run the discriminant analysis on. `None`:
        which chooses the m with the highest leave-one-out classification success, as Anderson & Willis
        (2003) do (see "Choosing m"). At least 1 and at most 1e+06.
    max_pcoa_axes : int, default None
        With `n_pcoa_axes=None`, the largest m to consider. At least 1.
    n_axes : int, default None
        The number of discriminant (canonical) axes to return. `None`: which means as many as there are,
        up to 3. At least 1.
    permutations : int or Result or array, default 999
        The number of permutations for the test of the trace statistic. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `split`: how to adjust the p-values over the levels: any method of `stats::p.adjust()`
        (`"holm"`, the default; `"BH"`; `"none"`; ...).
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels,
        `"level"` leaves each level's own p-value as it is.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"fit"`, `"levels"`.

        A numeric matrix with one row per sample and one column per canonical axis, named `"CAP1"`,
        `"CAP2"`, etc., as described in "Ordination result" below. The values are the discriminant
        scores of `lda()` run on the first m PCoA axes. Attributes:

        - `method`: `"capda"`.
        - `eig`: Each axis's squared canonical correlation δ² between the m PCoA axes and the groups:
          the proportion of the variance of the axis's scores that lies between the groups (between 0
          and 1).
        - `prop`: Each axis's proportion of `trace_stat`, the sum of δ² over all the canonical axes.
        - `n_pcoa_axes`: m, the number of PCoA axes used.
        - `success`: Leave-one-out classification success: a data frame with one row per m considered
          (every m from 1 to the maximum when it was chosen, else just the given one), and columns
          `n_pcoa_axes` (m), `overall` (the proportion of all samples classified correctly) and one per
          group (the proportion of that group's samples classified correctly), named by group.
        - `loo_table`: The leave-one-out classification table at the chosen m: the number of samples of
          each group (rows) given to each group (columns), with a column `NA` for samples that couldn't
          be classified, if any.
        - `loo_class`: Each sample's leave-one-out class at the chosen m: a factor with the levels of
          `groups`, `NA` where it couldn't be classified.
        - `trace_stat`: The trace statistic: the sum of δ² over all the canonical axes (Pillai's trace,
          for a MANOVA of the m PCoA axes).
        - `p_value`: The permutation p-value of `trace_stat`: the proportion of permutations, counting
          the observed one, with a trace at least as large. `NA` without permutations.
        - `n_perm`: The number of permutations.
        - `trace_perm`: The trace of each permutation.
        - `scaling`: The coefficients of the canonical axes on the PCoA axes: one row per PCoA axis and
          one column per canonical axis, as `lda()`'s `scaling`.
        - `groups`: Each sample's group, as a factor.

    References
    ----------
    Anderson, M. J., & Willis, T. J. (2003). Canonical analysis of principal coordinates: a useful
    method of constrained ordination for ecology. *Ecology*, 84(2), 511-525.
    https://doi.org/10.1890/0012-9658(2003)084[0511:CAOPCA]2.0.CO;2

    Anderson, M. J., Gorley, R. N., & Clarke, K. R. (2008). *PERMANOVA+ for PRIMER: Guide to Software
    and Statistical Methods*. PRIMER-E, Plymouth.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.capda(dm, groups="diet", data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/capda.html
    """


@native
def capscale(
    dm: Distances,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    n_axes: int = 3,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Constrained Analysis of Principal Coordinates (capscale).

    Constrained ordination of samples from their distances, like `dbrda()`, but of the principal
    coordinates with positive eigenvalues only. Gives the same results as `vegan::capscale()` (and so as
    `phyloseq::ordinate(method = "CAP")`). For Euclidean distances it gives the same results as
    `dbrda()`.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    formula : str, default None
        Instead of `groups`, for models of several variables: a one-sided formula naming the variables
        in `data` that constrain the ordination, such as `~ treatment + ph`. `None`: Not given: the
        model is `groups`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    groups : name of a column of the metadata, or one value per sample, default None
        The one variable that constrains the ordination: a vector or factor with one value per sample,
        matched to the samples in `dm` by name when both are named, else in the same order as `dm`.
        `None`: No groups.
    n_axes : int, default 3
        The number of axes to return. At least 1.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"biplot"`, `"fit"`,
        `"levels"`.

        A numeric matrix with one row per sample and one column per axis, as described in "Ordination
        result" below. Constrained axes come first, named `"CAP1"`, `"CAP2"`, etc., then, if the
        constraints give fewer than `n_axes` of them, unconstrained axes named `"MDS1"`, `"MDS2"`, etc.
        The values are `vegan`'s site scores ("wa" scores, scaling 2), as for `dbrda()`. Its attributes
        are:

        - `method`: `"capscale"`.
        - `eig`: The eigenvalue of each axis.
        - `prop`: The proportion of the real inertia (see `inertia`) that each axis explains, not
          counting the conditional inertia: `eig / (trace - inertia[["imaginary"]] -
          inertia[["conditional"]])`. `vegan`'s "Proportion Explained".
        - `trace`: The total inertia, `vegan`'s: the sum of all eigenvalues of G, including negative
          ones, as `dbrda()`'s.
        - `inertia`: The total inertia split into four parts, which add up to `trace`: a named vector of
          - `conditional`: explained by the `Condition()` variables (`0` if there are none); -
          `constrained`: explained by the constraints, after the conditions; - `unconstrained`: the rest
          of the real inertia; - `imaginary`: the sum of the negative eigenvalues of G, which
          `capscale()` leaves out (`0` for Euclidean distances). The first three add up to the real
          inertia, `trace - imaginary`, the sum of the positive eigenvalues of G.
        - `constrained_eig`: Every non-zero constrained eigenvalue.
        - `r_squared`: The proportion of the real inertia that the constraints explain,
          `inertia[["constrained"]] / (trace - inertia[["imaginary"]])`, as
          `vegan::RsquareAdj(x)$r.squared`.
        - `adj_r_squared`: `r_squared` adjusted for the number of constraint columns, as
          `vegan::RsquareAdj(x)$adj.r.squared` and as for `dbrda()`. With conditions, `vegan` takes
          their proportion of `trace`, not of the real inertia, and so does `capscale()`.
        - `biplot`, `centroids`, `vif`: As for `dbrda()`.

    References
    ----------
    Legendre, P., & Anderson, M. J. (1999). Distance-based redundancy analysis: testing multispecies
    responses in multifactorial ecological experiments. *Ecological Monographs*, 69(1), 1-24.
    https://doi.org/10.1890/0012-9615(1999)069[0001:DBRATM]2.0.CO;2

    Anderson, M. J., & Willis, T. J. (2003). Canonical analysis of principal coordinates: a useful
    method of constrained ordination for ecology. *Ecology*, 84(2), 511-525.
    https://doi.org/10.1890/0012-9658(2003)084[0511:CAOPCA]2.0.CO;2

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.capscale(dm, formula="~ diet + ph", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/capscale.html
    """


@native
def cca(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    permutations: Union[int, Matrix] = 1000,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Canonical Correspondence Analysis (CCA).

    Constrained ordination of samples from their feature abundances in the chi-square metric: the axes
    of correspondence analysis that sample metadata explain, followed by correspondence analysis axes of
    what they leave unexplained (ter Braak 1986). Gives the same results as `vegan::cca()`, computed
    straight from sparse input without forming any n x n or dense table, so it takes far less time and
    memory for large datasets. With `Condition()` terms, partial CCA.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative feature abundances (samples × features), or any of the table
        types listed under "Input Types".
    formula : str, default None
        Instead of `groups`, for models of several variables: a one-sided formula naming the variables
        in `data` that constrain the ordination, such as `~ treatment + ph`. `None`: Not given: the
        model is `groups`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    groups : name of a column of the metadata, or one value per sample, default None
        The one variable that constrains the ordination: a vector or factor with one value per sample,
        matched to the samples in `counts` by name when both are named, else in the same order. `None`:
        No groups.
    margin : {1, 2}, default 1
        The margin containing samples.
    n_axes : int, default 3
        The number of axes to return. At least 1.
    permutations : int or Result or array, default 1000
        The number of permutations for `adj_r_squared`. At least 0 and at most 1e+08.
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"biplot"`,
        `"fit"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, as described in "Ordination
        result" below. Constrained axes come first, named `"CCA1"`, `"CCA2"`, etc. If the constraints
        give fewer than `n_axes` of them, unconstrained axes follow, named `"CA1"`, `"CA2"`, etc. The
        values are `vegan`'s site scores ("wa" scores, scaling 2): what `vegan::scores(x, display =
        "sites")` returns and what `phyloseq::plot_ordination()` plots. Its attributes are those of
        `rda()`, with the same meanings, but for inertia in place of variance:

        - `method`: `"cca"`.
        - `eig`: The eigenvalue (inertia) of each axis.
        - `prop`: The proportion of the inertia that each axis explains, not counting the conditional
          inertia: `eig / (trace - inertia[["conditional"]])`. `vegan`'s "Proportion Explained".
        - `trace`: The total inertia: Pearson's chi-square statistic of the table divided by its grand
          total (`vegan`'s `tot.chi`).
        - `inertia`: The total inertia split into three parts, which add up to `trace`: a named vector
          of - `conditional`: explained by the `Condition()` variables (`0` if there are none); -
          `constrained`: explained by the constraints, after the conditions (the sum of all constrained
          eigenvalues); - `unconstrained`: the rest.
        - `constrained_eig`: Every non-zero constrained eigenvalue.
        - `r_squared`: The proportion of the total inertia that the constraints explain,
          `inertia[["constrained"]] / trace`, as `vegan::RsquareAdj(x)$r.squared`.
        - `adj_r_squared`: `r_squared` adjusted by permutation, as `vegan::RsquareAdj(x)$adj.r.squared`
          (see "Adjusted R-squared" below). `0` without constraints; `NA` for `permutations=0`, or a
          model with no residual degrees of freedom.
        - `biplot`: Biplot scores of the constraints: their weighted correlations with the constrained
          axes' "lc" scores, one row per column of the model matrix and one column per axis (`0` for
          unconstrained axes). `vegan::scores(x, display = "bp")`.
        - `centroids`: The weighted centroid of each factor level on each axis, as `vegan::scores(x,
          display = "cn")`, or `None` if no variable is a factor.
        - `vif`: The variance inflation factors of the model's columns, weighted by the samples'
          weights, as `vegan::vif.cca(x)`; see `vif()`.
        - `loadings`: The species scores: one row per feature and one column per axis, `vegan::scores(x,
          display = "species")` (scaling 2). Features with no observations get `0`. `plot(x, scaling =
          1)` (or `3`) draws `vegan`'s other scalings.
        - `weights`: Each sample's weight, its share of the table's grand total (summing to 1), named by
          sample: `vegan::weights(x, display = "sites")`. plot() uses them for the centres and
          covariances of its group `ellipses` and `spiders`, as `vegan`'s `ordiellipse()` and
          `ordispider()` do.

    References
    ----------
    ter Braak, C. J. F. (1986). Canonical correspondence analysis: a new eigenvector technique for
    multivariate direct gradient analysis. *Ecology*, 67(5), 1167-1179. https://doi.org/10.2307/1938672

    Legendre, P., & Gallagher, E. D. (2001). Ecologically meaningful transformations for ordination of
    species data. *Oecologia*, 129(2), 271-280. https://doi.org/10.1007/s004420100716

    Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006). Variation partitioning of species
    data matrices: estimation and comparison of fractions. *Ecology*, 87(10), 2614-2625.
    https://doi.org/10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Greenacre, M. (2007). *Correspondence Analysis in Practice* (2nd ed.). Chapman & Hall/CRC.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.cca(study, formula="~ diet + ph", permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/cca.html
    """


@native
def coinertia(
    x: Union[Counts, Table, Distances, Matrix],
    y: Union[Columns, Values, Table, Counts, Distances, Matrix],
    data: Union[Metadata, None] = None,
    x_method: Union[Literal["pca", "pca_scaled", "ca", "pcoa"], None] = None,
    y_method: Union[Literal["pca", "pca_scaled", "ca", "pcoa"], None] = None,
    n_axes: int = 3,
    permutations: Union[int, Matrix] = 999,
    seed: int = 0,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Co-inertia Analysis of Two Tables of the Same Samples.

    Finds the axes along which two tables of the same samples vary together: taxa and metabolites, say,
    or a community and its environment, or the same samples under two distance metrics. Co-inertia
    analysis (Dolédec & Chessel 1994; Dray et al. 2003) analyses each table on its own (a PCA, a
    correspondence analysis, or a PCoA of distances), then finds pairs of axes, one in each table's
    space, whose sample scores have the largest covariance. The RV coefficient (Robert & Escoufier 1976)
    measures how much structure the two tables share overall, from 0 (none) to 1, and a permutation test
    asks whether it is more than chance. Gives the same eigenvalues, scores, loadings and RV coefficient
    as `ade4::coinertia()`.

    Parameters
    ----------
    x : table (array, DataFrame or sparse matrix) or Dataset or DataFrame or array or Result or square array or Result or array
        The first table: a numeric matrix or data frame with one row per sample (a count table, or other
        measurements such as metabolites or environmental variables), any table type that `bray()` takes
        (see Input Types there), a `dist` object such as from `beta_div()`, or an ordination such as
        from `pcoa()` or `umap()`, whose coordinates are used as a table.
    y : str or list of str or array or DataFrame or array or table (array, DataFrame or sparse matrix) or Dataset or Result or square array or Result or array
        The second table, of the same samples: any of the types `x` may be.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample, for `y` given as the names of its
        columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    x_method : {"pca", "pca_scaled", "ca", "pcoa"}, default None
        The analysis of each table, which gives it its row and column weights: * `"pca"`: principal
        component analysis of the centred table. `None`: 'pcoa' when `x` is a dist object, 'pca'
        otherwise.
    y_method : {"pca", "pca_scaled", "ca", "pcoa"}, default None
        The analysis of each table, which gives it its row and column weights: * `"pca"`: principal
        component analysis of the centred table. `None`: 'pcoa' when `y` is a dist object, 'pca'
        otherwise.
    n_axes : int, default 3
        The number of co-inertia axes to return. At least 1.
    permutations : int or Result or array, default 999
        The number of permutations for the RV test, or `0` for no test. At least 0 and at most 1e+08.
    seed : int, default 0
        An integer seed for the random permutations.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `split`, how to adjust the levels' p-values: any method of `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To analyse the two tables separately within each level of a column of `data` (each body site,
        say), on that level's samples alone: its name, or one value per sample. `None` (the default) for
        one analysis of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `coinertia`. Its tables, for `to_frame()`: `"axes"`, `"x_scores"`, `"y_scores"`,
        `"x_loadings"`, `"y_loadings"`, `"test"`, `"levels"`.

        A list, a mieco result of kind `"coinertia"`, with:

        - `x_scores`, `y_scores`: The samples' scores on the co-inertia axes (`CoIA1`, `CoIA2`, ...)
          from each table: ordinations (kind `ord`), `ade4::coinertia()`'s `lX` and `lY`. Each has
          attributes `eig` and `prop` (as the whole result's, for its axes), `loadings` (the table's
          loadings below), `rv` and `analysis` (`x_method` or `y_method`), so that `plot(res$x_scores)`
          draws a biplot of the samples and the table's features.
        - `x_loadings`, `y_loadings`: The co-inertia axes in each table's space, one row per column of
          the table (or PCoA axis, for distances), each of unit length in the table's column weights:
          `ade4::coinertia()`'s `c1` and `l1`. A table's scores are its centred (and weighted) table
          times these.
        - `axes`: A data frame, one row per returned axis: `axis`, `eigenvalue` (the squared covariance
          of the two scores), `proportion` (of the total co-inertia), `covariance`, `sd_x` and `sd_y`
          (the scores' standard deviations, weighted), `correlation` (between the two scores), and
          `x_inertia_ratio` and `y_inertia_ratio`: the variance of each table's scores on axes 1 to this
          one, as a share of the most its own analysis gives on as many axes. As
          `summary(ade4::coinertia())`.
        - `eig`, `prop`: Every non-zero eigenvalue of the co-inertia, and its share of their sum (the
          total co-inertia).
        - `rv`: The RV coefficient.
        - `test`: The RV test, a mieco result of kind `["rv_test", "test"]` (see mieco_kinds):
          `statistic` (`c(RV = ...)`), `p_value`, `z`, `n_perm`, `n_samples`, `permutation`, and
          attribute `rv_perm`, the permuted values. `None` with `permutations=0`.
        - `x_method`, `y_method`: The analyses used.
        - `n`: The number of samples.

        `to_frame()` gives the `axes`, and with `part`, `"x_scores"`, `"y_scores"`, `"x_loadings"`,
        `"y_loadings"` or `"test"`. `plot()` draws `plot_scatter()` (see coinertia_plots).

    References
    ----------
    Dolédec, S., & Chessel, D. (1994). Co-inertia analysis: an alternative method for studying
    species-environment relationships. *Freshwater Biology*, 31, 277-294.
    https://doi.org/10.1111/j.1365-2427.1994.tb01741.x

    Dray, S., Chessel, D., & Thioulouse, J. (2003). Co-inertia analysis and the linking of ecological
    data tables. *Ecology*, 84, 3078-3089. https://doi.org/10.1890/03-0178

    Robert, P., & Escoufier, Y. (1976). A unifying tool for linear multivariate statistical methods: the
    RV-coefficient. *Journal of the Royal Statistical Society, Series C (Applied Statistics)*, 25,
    257-265. https://doi.org/10.2307/2347233

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.coinertia(study, y=["ph", "age", "day"], data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/coinertia.html
    """


@native
def count_ord(
    counts: Counts,
    method: str,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    given: Union[Columns, None] = None,
    formula: Union[str, None] = None,
    split: Union[Samples, None] = None,
    **kwargs: Any,
) -> Result:
    """Count Table Ordination.

    Runs any of mieco's ordination methods that take a count table by name, as `dist_ord()` does for the
    methods that take distances.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    method : {"ca", "cca", "dca", "dpcoa", "lda", "oplsda", "pca", "plsda", "rda", "rpca", "rpca_phylo", "splsda"}
        The name of an ordination method: `"ca"`, `"cca"`, `"dca"`, `"dpcoa"`, `"lda"`, `"oplsda"`,
        `"pca"`, `"plsda"`, `"rda"`, `"rpca"`, `"rpca_phylo"`, or `"splsda"`.
    groups : name of a column of the metadata, or one value per sample, default None
        For a method with a model of the samples, the variables that constrain the ordination: one or
        more column names of `data`, as in `count_ord(counts, "rda", ["ph", "site"], meta)`, or one
        vector with a value per sample. `None`: No variables: an unconstrained ordination.
    data : DataFrame, dict of columns or Dataset, default None
        The sample metadata that `groups` and `given` name columns of: a data frame with a row per
        sample, matched to the samples of `counts` by row name. `None`: No metadata: variables are given
        as values, one per sample, not as column names.
    given : str or list of str, default None
        Column names of `data` whose effect is removed before the ordination is constrained by `groups`
        (a partial analysis; in a formula, `Condition()`). `None`: Nothing adjusted for.
    **kwargs
        Further arguments for the method's function, such as `n_axes`, `margin`, `cpus`, `pca()`'s
        `norm`, `pseudocount`, and `scale`, `splsda()`'s `n_features`, `rpca_phylo()`'s `tree`, or
        `dpcoa()`'s `tree` or `taxa_dm`.
    formula : str, default None
        Instead of `groups` and `given`, for a model with interactions or transformed variables: a
        one-sided formula over the columns of `data`, such as `~ ph * site + Condition(batch)`. `None`:
        Not given: the model is `groups`.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"biplot"`,
        `"fit"`, `"levels"`.

        The method's result, as described in "Ordination result" below. `count_ord(counts, "pca", ...)`
        is the same as `pca(counts, ...)`.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.count_ord(study, method="pca")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/count_ord.html
    """


@native
def dbrda(
    dm: Distances,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    n_axes: int = 3,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Distance-based Redundancy Analysis (db-RDA).

    Constrained ordination of samples from their distances: the axes of beta diversity that sample
    metadata explain. Gives the same results as `vegan::dbrda()`, without ever forming an n x n matrix,
    so it takes far less time and memory for large datasets. `capscale()` is the same analysis of the
    distances' positive eigenvalues only, as in `vegan::capscale()`.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    formula : str, default None
        Instead of `groups`, for models of several variables: a one-sided formula naming the variables
        in `data` that constrain the ordination, such as `~ treatment + ph`. `None`: Not given: the
        model is `groups`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    groups : name of a column of the metadata, or one value per sample, default None
        The one variable that constrains the ordination: a vector or factor with one value per sample,
        matched to the samples in `dm` by name when both are named, else in the same order as `dm`.
        `None`: No groups.
    n_axes : int, default 3
        The number of axes to return. At least 1.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"biplot"`, `"fit"`,
        `"levels"`.

        A numeric matrix with one row per sample and one column per axis, as described in "Ordination
        result" below. Constrained axes come first, named `"dbRDA1"`, `"dbRDA2"`, etc. If the
        constraints give fewer than `n_axes` of them, unconstrained axes follow, named `"MDS1"`,
        `"MDS2"`, etc. The values are `vegan`'s site scores ("wa" scores, scaling 2): what
        `vegan::scores(x, display = "sites")` returns and what `phyloseq::plot_ordination()` plots. Its
        attributes are:

        - `method`: `"dbrda"`.
        - `eig`: The eigenvalue of each axis.
        - `prop`: The proportion of the inertia that each axis explains, not counting the conditional
          inertia: `eig / (trace - inertia[["conditional"]])`. `vegan`'s "Proportion Explained".
        - `trace`: The total inertia: the sum of all eigenvalues of the unconstrained ordination,
          including negative ones. On the same scale as `eig`; see "Scale" below for how it relates to
          `pcoa()`'s.
        - `inertia`: The total inertia split into three parts, which add up to `trace`: a named vector
          of - `conditional`: explained by the `Condition()` variables (`0` if there are none); -
          `constrained`: explained by the constraints, after the conditions (the sum of all constrained
          eigenvalues); - `unconstrained`: the rest.
        - `constrained_eig`: Every non-zero constrained eigenvalue, including negative ones.
        - `r_squared`: The proportion of the total inertia that the constraints explain,
          `inertia[["constrained"]] / trace`: PERMANOVA's R² for the same model (`permanova()`), and
          `vegan::RsquareAdj(x)$r.squared`.
        - `adj_r_squared`: `r_squared` adjusted for the number of constraint columns p (after dropping
          redundant ones), as `vegan::RsquareAdj(x)$adj.r.squared`: 1 - (1 - R²)(n - 1) / (n - p - 1).
          With conditions, of q columns explaining a proportion R²_c of `trace`, it is the adjusted R²
          of constraints and conditions together less that of the conditions alone (Peres-Neto et al.
          2006). `NA` when the model leaves no residual degrees of freedom (n - p - q - 1 = 0).
        - `biplot`: Biplot scores of the constraints: one row per column of the model matrix and one
          column per axis (`0` for unconstrained axes). `vegan::scores(x, display = "bp")`.
        - `centroids`: The centroid of each factor level on each axis, as `vegan::scores(x, display =
          "cn")`, or `None` if no variable is a factor.
        - `vif`: The variance inflation factor of each column of the model matrix, conditions first,
          `NA` for the columns dropped as linear combinations of earlier ones, as `vegan::vif.cca(x)`;
          absent without constraints. `vif()` returns them as a result.

    References
    ----------
    McArdle, B. H., & Anderson, M. J. (2001). Fitting multivariate models to community data: a comment
    on distance-based redundancy analysis. *Ecology*, 82(1), 290-297.
    https://doi.org/10.1890/0012-9658(2001)082[0290:FMMTCD]2.0.CO;2

    Legendre, P., & Anderson, M. J. (1999). Distance-based redundancy analysis: testing multispecies
    responses in multifactorial ecological experiments. *Ecological Monographs*, 69(1), 1-24.
    https://doi.org/10.1890/0012-9615(1999)069[0001:DBRATM]2.0.CO;2

    Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006). Variation partitioning of species
    data matrices: estimation and comparison of fractions. *Ecology*, 87(10), 2614-2625.
    https://doi.org/10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.dbrda(dm, formula="~ diet + ph", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dbrda.html
    """


@native
def dca(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    n_segments: int = 26,
    n_rescales: int = 4,
    downweight: bool = False,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Detrended Correspondence Analysis (DCA).

    Unconstrained ordination of samples from their feature abundances: a correspondence analysis whose
    second and later axes have the arch that a long gradient leaves there flattened out, and whose axes
    are stretched to units of species turnover (Hill & Gauch 1980). Its first axis's **gradient length**
    is still widely used to choose between linear and unimodal methods. Gives the same results as
    `vegan::decorana()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative feature abundances (samples × features), or any of the table
        types listed under "Input Types".
    margin : {1, 2}, default 1
        The margin containing samples.
    n_axes : int, default 3
        The number of axes to return. At least 1 and at most 1e+06.
    n_segments : int, default 26
        How many segments the earlier axes are cut into to detrend a later one: a whole number from 10
        to 46. At least 10 and at most 46.
    n_rescales : int, default 4
        How many times to rescale each axis, so that species turnover is even along it: a whole number
        from 0 to 20. At least 0 and at most 20.
    downweight : bool, default False
        Give rare features less weight? Features that are less than a fifth as frequent as the commonest
        have their abundances reduced in proportion (see "Rare features" below).
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, named `"DCA1"`, `"DCA2"`,
        etc., as described in "Ordination result" below. The values are what
        `vegan::scores(vegan::decorana(counts))` returns, in units of species turnover (SD), with 0 at
        the samples' weighted mean. Its attributes are:

        - `method`: `"dca"`.
        - `eig`: The eigenvalue of each axis, from the averaging that finds it, detrended but not yet
          rescaled: `vegan`'s "Decorana values".
        - `prop`: `NA`. The axes don't divide up the table's inertia, so there is no proportion
          explained.
        - `axis_lengths`: **The gradient lengths**, in SD units: the range of the sample scores on each
          axis (`vegan`'s "Axis lengths"). `NA` for an axis that only separates samples that share no
          features.
        - `loadings`: The species scores: one row per feature and one column per axis, on the same scale
          as the samples: `vegan::scores(x, display = "species")`. A sample's score is the weighted mean
          of its features'. Features with no observations get `0`.
        - `dispersion`: The weighted variance of the sample scores over that of the species scores, on
          the finished axes: what `vegan` prints as "Eigenvalues". The same as `eig` for the first axis
          when `n_rescales=0`.
        - `origin`: How far each axis's origin is from its first sample. Add it to an axis for
          DECORANA's own scale, on which the lowest sample score is 0.
        - `weights`: Each sample's weight, its share of the table's grand total (summing to 1), named by
          sample. plot() uses them for the centres and covariances of its group `ellipses` and
          `spiders`.
        - `downweights`: With `downweight=True`, what each feature's abundances were multiplied by.

        `to_frame("axes")` has the eigenvalues, dispersions and gradient lengths in one table.

    References
    ----------
    Hill, M. O., & Gauch, H. G. (1980). Detrended correspondence analysis: an improved ordination
    technique. *Vegetatio*, 42, 47-58. https://doi.org/10.1007/BF00048870

    Hill, M. O. (1979). *DECORANA: a FORTRAN program for detrended correspondence analysis and
    reciprocal averaging*. Ecology and Systematics, Cornell University, Ithaca, New York.

    Minchin, P. R. (1987). An evaluation of the relative robustness of techniques for ecological
    ordination. *Vegetatio*, 69, 89-107. https://doi.org/10.1007/BF00038690

    Oksanen, J., & Minchin, P. R. (1997). Instability of ordination results under changes in input data
    order: explanations and remedies. *Journal of Vegetation Science*, 8(3), 447-454.
    https://doi.org/10.2307/3237336

    Lepš, J., & Šmilauer, P. (2003). *Multivariate Analysis of Ecological Data using CANOCO*. Cambridge
    University Press. https://doi.org/10.1017/CBO9780511615146

    Legendre, P., & Gallagher, E. D. (2001). Ecologically meaningful transformations for ordination of
    species data. *Oecologia*, 129(2), 271-280. https://doi.org/10.1007/s004420100716

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.dca(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dca.html
    """


@native
def diablo(
    counts: Union[Sequence[Counts], Mapping[str, Counts]],
    groups: Samples,
    data: Union[Metadata, None] = None,
    n_features: Union[Union[float, Sequence[Any], Mapping[str, Any]], None] = None,
    design: Union[float, str, Matrix] = 0.1,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    scale: Union[bool, Union[float, Sequence[Any], Mapping[str, Any]], Sequence[bool]] = True,
    n_axes: int = 2,
    max_iters: int = 500,
    tol: float = 1e-06,
    cpus: int = DEFAULT,
) -> Result:
    """DIABLO: Multi-Block Sparse PLS Discriminant Analysis.

    Supervised integration of several tables measured on the same samples (a microbiome, a metabolome, a
    host transcriptome, ...): for each table ("block"), sparse components that both separate known
    groups and agree with the other blocks' components, each built from a chosen number of features.
    DIABLO (Singh et al. 2019) is a multi-block `splsda()`: sparse generalized canonical correlation
    analysis (SGCCA; Tenenhaus et al. 2014) with the groups' dummy matrix as one more block. Gives the
    same results as `mixOmics::block.splsda()`, computed straight from sparse input without forming any
    dense table.

    Parameters
    ----------
    counts : list or dict of tables
        A named list of two or more tables (one is allowed) over the same samples: count tables of any
        type mieco reads, or numeric matrices or data frames of other measurements (such as log
        intensities, which may be negative, with `norm="none"`).
    groups : name of a column of the metadata, or one value per sample
        The group of each sample: a vector with one value per sample, or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame with a column named by `groups`, its rows matched to the samples by name (or in
        order). `None`: No metadata: variables are given as values, one per sample, not as column names.
    n_features : one value, or a list or dict of them, default None
        The number of features each block's components keep (`mixOmics`' `keepX`): a list with one
        element per block (matched by name, or in order), each one whole number for every component or
        one per component, or `None` for all of that block's features.
    design : float or str or Result or array, default 0.1
        How strongly the blocks' components are linked to each other (each block's link to the groups is
        always 1): one number between 0 and 1 for every pair of blocks, `"full"` (1) or `"null"` (0), or
        a symmetric matrix with one row and column per block (matched by name when it has names). At
        least 0 and at most 1.
    margin : {1, 2}, default 1
        As for `plsda()`: one value for every block, or a list (or vector) with one per block.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        As for `plsda()`: one value for every block, or a list (or vector) with one per block.
    pseudocount : float or "auto", default "auto"
        As for `plsda()`: one value for every block, or a list (or vector) with one per block. `"auto"`:
        A `pseudocount` of `"auto"` (the default) adds nothing to a block without zeros, else half its
        smallest value above zero, to two significant digits, and one message gives the blocks' values
        (see mieco_conditions); `None` is the same. Above 0.
    scale : bool or one value, or a list or dict of them, or several, default True
        As for `plsda()`: one value for every block, or a list (or vector) with one per block.
    n_axes : int, default 2
        The number of components of every block (`mixOmics`' `ncomp`). At least 1 and at most 1e+06.
    max_iters : int, default 500
        The most iterations to run for each component (`mixOmics`' `max.iter`, which allows one more).
        At least 1 and at most 1e+09.
    tol : float, default 1e-06
        The iterations for a component stop once the largest squared change in any block's (unit-length)
        weights is below `tol` (`mixOmics`' `tol`). Above 0.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `diablo`, `model`.

        A list, a mieco result of kinds `diablo` and `model` (see mieco and mieco_kinds):

        - `scores`: a named list with one ordination per block (see "Ordination result" below), columns
          `"DIABLO1"`, `"DIABLO2"`, etc.: the block's components (`mixOmics`' `variates`), so that
          `plot(res$scores$metabolome)` plots one block. Each has `splsda()`'s attributes: `method`
          (`"diablo"`), `eig`, `prop`, `trace`, `loadings`, `weights` (`mixOmics`' `loadings`),
          `y_loadings` (the block's regression of the groups' dummy matrix on its scores, for
          prediction), `groups`, `centroids`, `selected`, `center`, `scale`, `norm`, `pseudocount`; and
          `feature_cor` (the correlation of each selected feature with the block's components:
          `mixOmics::plotVar()`'s coordinates) and `group_means` (each selected feature's mean in each
          group, in the normalized table).
        - `design`: the design matrix used, with a row and column for the groups (`"Y"`).
        - `y_weights`, `y_scores`: the weights and components of the groups' dummy matrix (`mixOmics`'
          `loadings$Y`, `variates$Y`).
        - `block_weights`: a matrix with one row per block and one column per component: the correlation
          of each block's component with the groups' (`mixOmics`' `weights`). Their means over the
          components weight the blocks' votes in `predict()` (see **Predictions**).
        - `correlation`: an array, blocks × blocks × components, of the correlations between the blocks'
          components.
        - `n_iters`: the iterations run for each component.

        The list's attribute `method` is `"diablo"`, and its title is "DIABLO (Block Sparse PLS-DA)".
        `plot()` draws each block's samples (`plot_scatter()`); `plot_diablo()`, `plot_variables()`,
        `plot_bar()` (the weights) and `plot_circos()` are also available (see diablo_plots).
        `to_frame()` gives the selected features: a data frame with `block`, `component`, `feature` and
        `weight`.

    References
    ----------
    Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt, S. J., & Lê Cao, K.-A.
    (2019). DIABLO: an integrative approach for identifying key molecular drivers from multi-omics
    assays. *Bioinformatics*, 35, 3055–3062. https://doi.org/10.1093/bioinformatics/bty1054

    Tenenhaus, A., Philippe, C., Guillemot, V., Lê Cao, K.-A., Grill, J., & Frouin, V. (2014). Variable
    selection for generalized canonical correlation analysis. *Biostatistics*, 15, 569–583.
    https://doi.org/10.1093/biostatistics/kxu001

    Tenenhaus, A., & Tenenhaus, M. (2011). Regularized generalized canonical correlation analysis.
    *Psychometrika*, 76, 257–284. https://doi.org/10.1007/s11336-011-9206-8

    Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant analysis: biologically
    relevant feature selection and graphical displays for multiclass problems. *BMC Bioinformatics*, 12,
    253. https://doi.org/10.1186/1471-2105-12-253

    Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an R package for 'omics
    feature selection and multiple data integration. *PLoS Computational Biology*, 13(11), e1005752.
    https://doi.org/10.1371/journal.pcbi.1005752

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> families = mieco.count_rollup(study, feature_groups="Family")
    >>> r = mieco.diablo(
    ...     {"genera": study, "families": families}, groups="diet", data=study, n_features=5
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/diablo.html
    """


@native
def diablo_tune(
    counts: Union[Sequence[Counts], Mapping[str, Counts]],
    groups: Samples,
    data: Union[Metadata, None] = None,
    n_features: Union[float, Sequence[Any], Mapping[str, Any]] = (5, 10, 20),
    design: Union[float, str, Matrix] = 0.1,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    scale: Union[bool, Union[float, Sequence[Any], Mapping[str, Any]], Sequence[bool]] = True,
    n_axes: int = 2,
    prediction: Literal["max", "centroids", "mahalanobis"] = "max",
    vote: Literal["weighted", "majority"] = "weighted",
    measure: Literal["ber", "overall"] = "ber",
    n_folds: Union[int, Literal["auto"]] = "auto",
    folds: Union[Samples, Values, str, None] = None,
    n_repeats: int = 10,
    alpha: float = 0.01,
    max_iters: int = 500,
    tol: float = 1e-06,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Choose DIABLO's Numbers of Features and Components by Cross-Validation.

    Estimates by repeated, stratified cross-validation how well a `diablo()` model classifies new
    samples, for every combination of the blocks' candidate numbers of features, one component at a
    time, and chooses each block's number of features for each component and the number of components
    (as `mixOmics::tune.block.splsda()`).

    Parameters
    ----------
    counts : list or dict of tables
        A named list of two or more tables (one is allowed) over the same samples: count tables of any
        type mieco reads, or numeric matrices or data frames of other measurements (such as log
        intensities, which may be negative, with `norm="none"`).
    groups : name of a column of the metadata, or one value per sample
        The group of each sample: a vector with one value per sample, or the name of a column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame with a column named by `groups`, its rows matched to the samples by name (or in
        order). `None`: No metadata: variables are given as values, one per sample, not as column names.
    n_features : one value, or a list or dict of them, default (5, 10, 20)
        The numbers of features to try (`mixOmics`' `test.keepX`): one vector of candidates for every
        block, or a list with one element per block (matched by name, or in order): a vector of
        candidates for every component, or a list of one vector per component (a single value fixes that
        component's number, as `mixOmics`' `already.tested.X`).
    design : float or str or Result or array, default 0.1
        How strongly the blocks' components are linked to each other (each block's link to the groups is
        always 1): one number between 0 and 1 for every pair of blocks, `"full"` (1) or `"null"` (0), or
        a symmetric matrix with one row and column per block (matched by name when it has names). At
        least 0 and at most 1.
    margin : {1, 2}, default 1
        As for `plsda()`: one value for every block, or a list (or vector) with one per block.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log"}, default "none"
        As for `plsda()`: one value for every block, or a list (or vector) with one per block.
    pseudocount : float or "auto", default "auto"
        As for `plsda()`: one value for every block, or a list (or vector) with one per block. `"auto"`:
        A `pseudocount` of `"auto"` (the default) adds nothing to a block without zeros, else half its
        smallest value above zero, to two significant digits, and one message gives the blocks' values
        (see mieco_conditions); `None` is the same. Above 0.
    scale : bool or one value, or a list or dict of them, or several, default True
        As for `plsda()`: one value for every block, or a list (or vector) with one per block.
    n_axes : int, default 2
        The number of components to tune. At least 1 and at most 1e+06.
    prediction : {"max", "centroids", "mahalanobis"}, default "max"
        How each block assigns a held-out sample to a group: `"max"`, `"centroids"` or `"mahalanobis"`,
        as for `predict()` of a `diablo()` result.
    vote : {"weighted", "majority"}, default "weighted"
        How the blocks' groups are combined: `"weighted"` (the default, as `mixOmics`' `weighted=True`)
        or `"majority"`.
    measure : {"ber", "overall"}, default "ber"
        The error to minimize: `"ber"`, the balanced error rate (the mean of the groups' error rates;
        the default), or `"overall"`, the proportion of samples misclassified.
    n_folds : int or "auto", default "auto"
        The number of folds. `"auto"` uses 5, or fewer where the data have fewer: as many as the
        smallest group has samples, but at least 2. At least 2 and at most 1e+06.
    folds : name of a column of the metadata, or one value per sample or array or str, default None
        The folds instead: a vector with each sample's fold (any labels), or a column name of `data`,
        for one repeat; or a matrix with one row per sample and one column per repeat. `None`: Random
        folds, from `n_folds` and `seed`.
    n_repeats : int, default 10
        How many times to repeat the cross-validation with new folds (`mixOmics`' `nrepeat`). At least 1
        and at most 1e+06.
    alpha : float, default 0.01
        The significance level of the t-tests that choose the number of components. Above 0 and below 1.
    max_iters : int, default 500
        The most iterations to run for each component (`mixOmics`' `max.iter`, which allows one more).
        At least 1 and at most 1e+09.
    tol : float, default 1e-06
        The iterations for a component stop once the largest squared change in any block's (unit-length)
        weights is below `tol` (`mixOmics`' `tol`). Above 0.
    seed : int, default 0
        An integer seed for the folds.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `diablo_tune`. Its tables, for `to_frame()`: `"error"`, `"performance"`, `"n_features"`,
        `"error_class"`.

        A list, a mieco result of kind `diablo_tune`:

        - `error`: a data frame with one row per component and combination tried: `component`, one
          column per block (its number of features), `error` (the mean over repeats) and `error_sd` (the
          standard deviation over repeats; `NA` with one repeat).
        - `n_features`: the chosen numbers of features, a list with one vector per block (one value per
          component), ready for `diablo()`'s `n_features`.
        - `n_axes`: the chosen number of components (see Details), or `NA` with fewer than 3 repeats.
        - `error_repeats`: each repeat's error at each component's chosen numbers of features (repeats ×
          components).
        - `error_class`: each group's error rate at each component's chosen numbers of features,
          averaged over repeats.
        - `performance`: the cross-validated errors of the chosen model with 1, 2, ... components, for
          every `prediction`, by each block alone and by both votes (as `mixOmics::perf()`): a data
          frame with `component`, `prediction`, `vote` (`"majority"`, `"weighted"`, or the block whose
          own predictions they are), `error` and `error_sd`.
        - `folds`: each sample's fold in each repeat (samples × repeats).

        Attributes `method` (`"diablo_tune"`), `prediction`, `vote`, `measure` and `alpha`.

    References
    ----------
    Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an R package for 'omics
    feature selection and multiple data integration. *PLoS Computational Biology*, 13(11), e1005752.
    https://doi.org/10.1371/journal.pcbi.1005752

    Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt, S. J., & Lê Cao, K.-A.
    (2019). DIABLO: an integrative approach for identifying key molecular drivers from multi-omics
    assays. *Bioinformatics*, 35, 3055–3062. https://doi.org/10.1093/bioinformatics/bty1054

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> families = mieco.count_rollup(study, feature_groups="Family")
    >>> r = mieco.diablo_tune(
    ...     {"genera": study, "families": families}, groups="diet", data=study, n_features=[3, 6],
    ...     n_axes=1, n_folds=3, n_repeats=1
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/diablo_tune.html
    """


@native
def diffusion_map(
    dm: Distances,
    n_axes: int = 3,
    n_neighbors: Union[int, Literal["auto"]] = "auto",
    kernel: Literal["gaussian", "adaptive", "umap"] = "gaussian",
    epsilon: Union[Literal["bgh"], float] = "bgh",
    alpha: float = 0.5,
    t: float = 1,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Diffusion Map.

    Ordinates samples from their distances, for plotting beta diversity, by a random walk among each
    sample's nearest neighbours: samples that the walk links by many short paths end up close together.
    Suits continuous gradients and trajectories, such as time series and successions, which `pcoa()`
    bends into arches. A parallel C port of the diffusion maps of pydiffmap (`kernel="gaussian"`) and
    scanpy's `tl.diffmap()` (`kernel="adaptive"` or `"umap"`).

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 3
        The number of diffusion components to return, after the trivial first one. At least 1.
    n_neighbors : int or "auto", default "auto"
        How many nearest neighbours of each sample (not counting the sample itself) the kernel links it
        to. `"auto"` uses 15, or n - 1 when that is smaller, and says which (see mieco_conditions). At
        least 1.
    kernel : {"gaussian", "adaptive", "umap"}, default "gaussian"
        How to weight the links between neighbours: `"gaussian"` (the default; pydiffmap's),
        `"adaptive"` (scanpy's `method="gauss"`, Haghverdi et al.'s), or `"umap"` (scanpy's default,
        UMAP's fuzzy graph).
    epsilon : {"bgh"} or float, default "bgh"
        For `kernel="gaussian"`, the bandwidth ε (in squared units of `dm`): a positive number, or
        `"bgh"` (the default) to choose it from the data, by Berry, Harlim & Giannakis's rule, as
        pydiffmap does. Above 0.
    alpha : float, default 0.5
        The density normalization α of Coifman & Lafon, between 0 and 1: `0` is the classical normalized
        graph Laplacian, `0.5` (the default, as in pydiffmap) the Fokker-Planck diffusion, and `1` the
        Laplace-Beltrami operator, which removes the effect of how densely the samples cover each region
        (scanpy always uses 1). At least 0 and at most 1.
    t : float, default 1
        The diffusion time t: each component is scaled by its eigenvalue to the power `t`, so that
        larger `t` shrinks the finer-scale components. At least 0.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per diffusion component, named `"DC1"`,
        `"DC2"`, etc., as described in "Ordination result" below. Its attributes are:

        - `method`: `"diffusion_map"`.
        - `eig`: The eigenvalue λ of each component: of the transition matrix P, in (0, 1], largest
          first. The trivial eigenvalue 1 of the constant eigenvector is left out.
        - `prop`: `NA`: the eigenvalues don't partition a total variance.
        - `kernel`: `"gaussian"`, `"adaptive"`, or `"umap"`.
        - `epsilon`: The bandwidth varepsilon used, given or chosen (`NA` for the other kernels).
        - `alpha`, `t`: As given.
        - `n_neighbors`: The number of neighbours used.
        - `components`: The number of connected components of the kernel's graph. `1` if it is connected
          (see below).
        - `membership`: Each sample's component, an integer vector named by sample. Components are
          numbered in order of their first sample.

    References
    ----------
    Coifman, R. R., & Lafon, S. (2006). Diffusion maps. *Applied and Computational Harmonic Analysis*,
    21(1), 5-30. https://doi.org/10.1016/j.acha.2006.04.006

    Berry, T., Harlim, J., & Giannakis, D. (2015). Nonparametric forecasting of low-dimensional
    dynamical systems. *Physical Review E*, 91, 032915. https://doi.org/10.1103/PhysRevE.91.032915

    Haghverdi, L., Buettner, M., Wolf, F. A., Buettner, F., & Theis, F. J. (2016). Diffusion pseudotime
    robustly reconstructs lineage branching. *Nature Methods*, 13, 845-848.
    https://doi.org/10.1038/nmeth.3971

    Wolf, F. A., Angerer, P., & Theis, F. J. (2018). SCANPY: large-scale single-cell gene expression
    data analysis. *Genome Biology*, 19, 15. https://doi.org/10.1186/s13059-017-1382-0

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.diffusion_map(dm)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/diffusion_map.html
    """


@native
def dist_ord(
    dm: Distances,
    method: str,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    given: Union[Columns, None] = None,
    formula: Union[str, None] = None,
    split: Union[Samples, None] = None,
    **kwargs: Any,
) -> Result:
    """Distance-based Ordination.

    Runs any of mieco's distance-based ordination methods by name, as `beta_div()` does for beta
    diversity metrics and `dist_test()` does for statistical tests. Compute the distances once with
    `beta_div()` (or a metric's own function, such as `bray()`), then pass them to `dist_ord()` and
    `dist_test()`.

    Parameters
    ----------
    dm : Result or square array
        The distances to ordinate: a `dist` object such as from `beta_div()`, or a symmetric matrix of
        distances.
    method : {"capda", "capscale", "dbrda", "diffusion_map", "isomap", "largevis", "mds", "nmds", "pacmap", "pcoa", "phate", "tsne", "umap"}
        The name of an ordination method: `"capda"`, `"capscale"`, `"dbrda"`, `"diffusion_map"`,
        `"isomap"`, `"largevis"`, `"mds"`, `"nmds"`, `"pacmap"`, `"pcoa"`, `"phate"`, `"tsne"`, or
        `"umap"`.
    groups : name of a column of the metadata, or one value per sample, default None
        For a method with a model of the samples, the variables that constrain the ordination: one or
        more column names of `data`, as in `dist_ord(dm, "dbrda", ["ph", "site"], meta)`, or one vector
        with a value per sample. `None`: No variables: an unconstrained ordination.
    data : DataFrame, dict of columns or Dataset, default None
        The sample metadata that `groups` and `given` name columns of: a data frame with a row per
        sample, matched to the samples of `dm` by row name. `None`: No metadata: variables are given as
        values, one per sample, not as column names.
    given : str or list of str, default None
        Column names of `data` whose effect is removed before the ordination is constrained by `groups`
        (a partial analysis; in a formula, `Condition()`). `None`: Nothing adjusted for.
    **kwargs
        Further arguments for the method's function, such as `n_axes`, `seed`, `cpus`, or `pcoa`'s
        `correction`.
    formula : str, default None
        Instead of `groups` and `given`, for a model with interactions or transformed variables: a
        one-sided formula over the columns of `data`, such as `~ ph * site + Condition(batch)`. `None`:
        Not given: the model is `groups`.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"biplot"`, `"fit"`,
        `"levels"`.

        The method's result, as described in "Ordination result" below. `dist_ord(dm, "pcoa", ...)` is
        the same as `pcoa(dm, ...)`.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.dist_ord(dm, method="nmds")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dist_ord.html
    """


@native
def dpcoa(
    counts: Counts,
    tree: Union[Tree, None] = None,
    taxa_dm: Union[Distances, None] = None,
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Double Principal Coordinate Analysis.

    Ordinates samples and taxa in one space, using the phylogeny (or any Euclidean dissimilarity) among
    the taxa: DPCoA (Pavoine, Dufour & Chessel 2004). The taxa are placed by a principal coordinate
    analysis of their dissimilarities, each sample sits at the abundance-weighted centre of its taxa,
    and the axes are the samples' principal axes. Distances between samples are those of Rao's quadratic
    entropy, a phylogenetic diversity. This is ade4's `dpcoa()` and phyloseq's `ordinate(method =
    "DPCoA")`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × taxa, see `margin`), or any of the other
        objects listed in "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object with branch lengths, whose tips include every taxon of `counts` (see
        `read_tree()`). `None`: Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi
        object, or its `tree` attribute) where a tree is needed.
    taxa_dm : Result or square array, default None
        Instead of `tree`: the dissimilarities among the taxa, as a `dist` object or symmetric matrix,
        used as given. `None`: The features' distances come from `tree`.
    margin : {1, 2}, default 1
        The margin containing samples.
    n_axes : int, default 3
        The number of axes to return. At least 1.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, named `"DPCoA1"`, `"DPCoA2"`,
        etc., a mieco result of kind `ord` (see "Ordination result" below), with attributes:

        - `method`: `"dpcoa"`.
        - `eig`: The eigenvalues: each axis's weighted variance of the samples, as ade4's `eig`.
        - `prop`: Each axis's share of the total inertia, `trace`.
        - `taxa`: The taxa coordinates on the same axes (taxa × axes, ade4's `dls`), named by taxon. A
          taxon absent from every sample doesn't shape the axes (its weight is 0), but is placed on them
          too.
        - `rao`: Each sample's Rao quadratic entropy (ade4's `RaoDiv`), named by sample.
        - `trace`: The total inertia: the weighted sum of the samples' squared distances from their
          centre. It is the among-sample part of Rao's apportionment of diversity: the Rao entropy of
          all samples pooled, less the weighted mean of `rao`.

    References
    ----------
    Pavoine, S., Dufour, A.-B., & Chessel, D. (2004). From dissimilarities among species to
    dissimilarities among communities: a double principal coordinate analysis. *Journal of Theoretical
    Biology*, 228(4), 523-537. https://doi.org/10.1016/j.jtbi.2004.02.014

    Rao, C. R. (1982). Diversity and dissimilarity coefficients: a unified approach. *Theoretical
    Population Biology*, 21(1), 24-43. https://doi.org/10.1016/0040-5809(82)90004-1

    Purdom, E. (2011). Analysis of a data matrix and a graph: metagenomic data and the phylogenetic
    tree. *The Annals of Applied Statistics*, 5(4), 2326-2358. https://doi.org/10.1214/10-AOAS402

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.dpcoa(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dpcoa.html
    """


@native
def envfit(
    ord: Matrix,
    data: Union[Metadata, None] = None,
    counts: Union[Counts, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    axes: Union[int, str, Sequence[int], Sequence[str], None] = None,
    formula: Union[str, None] = None,
    na_rm: bool = True,
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Fit Variables or Taxa onto an Ordination.

    Finds the direction in an ordination along which each numeric variable (or taxon) increases fastest,
    and how strongly it correlates with the ordination (r²); and, for each factor, the centroid of each
    of its levels and how well the factor separates the samples. Permutation tests give p-values. Gives
    the same arrows, centroids, and r² as `vegan::envfit()`, and the same p-values for the same
    permutations, but runs in parallel C, so that fitting thousands of taxa with 999 permutations each
    takes seconds. Use it for the arrows and labels of a biplot.

    Parameters
    ----------
    ord : Result or array
        An ordination: a numeric matrix with one row per sample and one column per axis, such as from
        `pcoa()`, `pca()`, `nmds()`, `dbrda()`, `tsne()`, or `umap()`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata to fit: a data frame with one row per sample. `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        A feature table to fit, such as taxa abundances: each feature is fitted as a vector. `None`:
        Only the variables of `data` are fitted.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize `counts` before fitting them, as in `beta_div()`: `"none"`, `"percent"`, `"chord"`,
        `"hellinger"`, `"binary"`, `"clr"`, `"rclr"`, `"log"`, `"chisq"`, or a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`),
        whose factors come from the samples that match `ord` only.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    axes : int or str, or several, default None
        Which columns of `ord` to fit onto: indices or column names. `None`: The default, `None`, uses
        every column. At least 1.
    formula : str, default None
        Which variables of `data` to fit: a one-sided formula (`~ pH + site`, with transformations such
        as `log(depth)`), its text, or column names (`["pH", "Body Site"]`). `None` (the default) fits
        every column of `data` that can say something about the samples: not one with a single value, or
        none, nor names, categories of fewer than two samples each, such as the samples' own or those of
        subjects sampled once.
    na_rm : bool, default True
        Leave out samples with missing values (`NA`) in `ord`, in any column of `data` or in `strata`,
        as `vegan::envfit(na.rm = True)` does, with a warning of class `mieco_na_dropped` that names
        them (see mieco_missing).
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks). `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        When `ord` is a split ordination (see mieco_split), which fits the variables within each level:
        how to adjust each variable's p-values over the levels, any method of `stats::p.adjust()`
        (`"holm"`, the default; `"BH"`; `"none"`; ...).
    split_adjust : {"all", "level"}, default "all"
        When `ord` is a split ordination: `"all"` (the default) adjusts over the levels, `"level"`
        leaves each level's p-values as they are.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `envfit`. Its tables, for `to_frame()`: `"variables"`, `"levels"`.

        A data frame with one row per numeric variable and per level of each factor of `data`, in the
        order of its columns, followed by one row per feature of `counts`. Its columns are:

        - `variable`: The variable's name.
        - `level`: The factor level, or `NA` for numeric variables.
        - One column per axis of `ord` fitted, named as in `ord` (such as `PCoA1`, `PCoA2`). For a
          numeric variable, the direction of its arrow, as unit-length coordinates (multiply by
          `sqrt(r2)` for `vegan::scores(fit, "vectors")`'s arrows). For a factor level, the mean
          coordinates of its samples (the centroid).
        - `r2`: The squared correlation of a numeric variable with its fitted values, or for a factor,
          the proportion of the ordination's variance that is between its levels (repeated on each
          level's row).
        - `p_value`: The permutation p-value of `r2` (also repeated for factors).
        - `z`: The standardized effect size, `(r2 - mean(r2_perm)) / sd(r2_perm)`, for that variable's
          column of `r2_perm`.

        Row names are the variables' names, and for factor levels, the variable's name pasted to the
        level's, as in `vegan::envfit()`. It is a mieco result of kind `envfit`, titled for `ord`, which
        `plot()` draws with `plot_envfit()` (see envfit_plots).

        Attributes: `r2_perm`, a matrix of the r² of each permutation (rows) for each variable
        (columns); `n_perm`, the number of permutations; and, when columns of `data` were left out,
        `left_out`, why, named by column.

    References
    ----------
    Dargie, T. C. D. (1984). On the integrated interpretation of indirect site ordinations: a case study
    using semi-arid vegetation in southeastern Spain. *Vegetatio*, 55, 37-55.
    https://doi.org/10.1007/BF00039980

    Oksanen, J., et al. vegan: Community Ecology Package. `envfit()`.
    https://CRAN.R-project.org/package=vegan

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> ord = mieco.pcoa(dm, n_axes=3)
    >>> r = mieco.envfit(ord, data=study, formula="~ ph + diet", permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/envfit.html
    """


@native
def forward_select(
    x: Union[Distances, Counts],
    formula: Union[str, None] = None,
    *,
    data: Metadata,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    margin: Literal[1, 2] = 1,
    alpha: float = 0.05,
    max_vars: Union[int, None] = None,
    global_test: bool = True,
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Forward Selection of Explanatory Variables.

    Picks, one at a time, the explanatory variables that best explain a community, by redundancy
    analysis of a count table (`rda()`) or distance-based redundancy analysis of distances (`dbrda()`).
    At each step the variable that raises the adjusted R² most is added, if a permutation test of it
    (given the variables already chosen) is significant, and if the adjusted R² stays within that of all
    the candidates together: the double stopping rule of Blanchet et al. (2008), as in
    `vegan::ordiR2step()`, with the same results. Usually run before `varpart()`.

    Parameters
    ----------
    x : Result or square array or table (array, DataFrame or sparse matrix) or Dataset
        The community: a `dist` object of distances among the samples, such as from `beta_div()` or
        `bray()`, for db-RDA; or a count table (samples × features, or any of the table types listed
        under "Input Types"), for RDA.
    formula : str, default None
        A one-sided formula naming the candidate variables in `data`, such as `~ ph + temp + depth`
        (vegan's `scope`). `None` makes every column of `data` (except `strata`) a candidate, but those
        that can't be a term: a column with only one value among the samples (a factor of one level, a
        constant), or none, or of names, categories of fewer than two samples each, is left out, and a
        message names it (see "Columns taken by default" in mieco_missing).
    data : DataFrame, dict of columns or Dataset
        Sample metadata: a data frame with one row per sample, holding the variables in `formula` (and
        `strata`).
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    alpha : float, default 0.05
        The significance level: a variable is added only if its permutation p-value is at most `alpha`
        (vegan's `Pin`). Above 0 and at most 1.
    max_vars : int, default None
        The most terms to select, or `None` for no limit (as adespatial's `forward.sel(K)`). At least 1.
    global_test : bool, default True
        Test the global model (all the candidates together) first, and select nothing if it is not
        significant (p-value above `alpha`), as Blanchet et al. (2008) recommend.
    permutations : int or Result or array, default 999
        The number of permutations for each test. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks): the name of a column of `data`, or a vector
        with one value per row of `data` (or, without `data` row names, per sample). `None`: Permute
        freely.
    seed : int, default 0
        With `chisquare=True` and a number of `permutations`: the random seed for the permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `forward_select`.

        A data frame with one row per variable selected, in the order selected (no rows if none was),
        and columns:

        - `variable`: The term added.
        - `df`: The number of model columns it adds.
        - `r_squared`: The R² it adds.
        - `r_squared_cum`: The R² of the model with it and every variable before it.
        - `adj_r_squared`: The adjusted R² it adds.
        - `adj_r_squared_cum`: The adjusted R² of the model with it and every variable before it
          (`ordiR2step()`'s `R2.adj`).
        - `F`: The pseudo-F of the variable, given the variables before it (and any `Condition()`
          terms).
        - `p_value`: Its permutation p-value.

        Attributes:

        - `selected`: A one-sided formula of the variables selected, in order, ready for `varpart()` or
          `rda()` (`~ 1` if none was). `Condition()` terms are not included.
        - `global`: A one-row data frame of the global model, all candidates together (given any
          `Condition()` terms): `df`, `r_squared`, `adj_r_squared`, `F`, and `p_value` (`NA` without
          `global_test`).
        - `stop`: Why selection stopped: `"global test not significant"`, `"no candidates left"`,
          `"adjusted R-squared does not increase"`, `'adjusted R-squared would exceed the global
          model\\'s'`, `"not significant"`, or `"max_vars reached"`.
        - `next_best`: The candidate that would have been added next, as a one-row data frame with the
          same columns as the result (`p_value` is `NA` if it was not tested), or `None`.
        - `method`: `"rda"` or `"dbrda"`.
        - `norm`: The normalization, for RDA.
        - `n`: The number of samples.
        - `n_perm`: The number of permutations per test.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        `plot()` draws it with `plot_curve()` (see forward_select_plots).

    References
    ----------
    Blanchet, F. G., Legendre, P., & Borcard, D. (2008). Forward selection of explanatory variables.
    *Ecology*, 89, 2623-2632. https://doi.org/10.1890/07-0986.1

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.forward_select(
    ...     study, formula="~ diet + ph + age", data=study, norm="hellinger", permutations=99
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/forward_select.html
    """


@native
def isomap(
    dm: Distances,
    n_axes: int = 3,
    n_neighbors: Union[int, Literal["auto"]] = "auto",
    radius: Union[float, None] = None,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Isometric Feature Mapping (Isomap).

    Ordinates samples from their distances, for plotting beta diversity, by replacing each distance with
    the length of the shortest path between the two samples through a graph that links each sample to
    its nearest neighbors, then running principal coordinates analysis on those path lengths. Recovers
    long ecological gradients that `pcoa()` bends into an arch or horseshoe. A parallel C port of
    scikit-learn's `Isomap` with `metric="precomputed"`.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 3
        The number of axes to compute. At least 1.
    n_neighbors : int or "auto", default "auto"
        How many nearest neighbors to link each sample to. `"auto"` uses 5, or n - 1 when that is
        smaller, and says which (see mieco_conditions). At least 1.
    radius : float, default None
        Instead of `n_neighbors`, link each sample to every other sample within this distance
        (inclusive). `None`: A number of at least 0, or `None` (the default) to use `n_neighbors`. At
        least 0.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, named `"Isomap1"`,
        `"Isomap2"`, etc., as described in "Ordination result" below. Its attributes are:

        - `method`: `"isomap"`.
        - `eig`: The eigenvalue of each axis, on the same scale as `pcoa()`'s: of Gower's centered
          matrix of the squared geodesic distances.
        - `prop`: The proportion of the total variance of the geodesic distances that each axis
          explains, `eig / trace`.
        - `trace`: The total variance: the sum of all eigenvalues, including negative ones.
        - `n_neighbors`: The number of neighbors used, or `NA` with `radius`.
        - `radius`: The radius used, or `NA` with `n_neighbors`.
        - `components`: The number of connected components of the neighbor graph, before they were
          joined (see below). `1` if it was connected.
        - `membership`: Each sample's component, an integer vector named by sample. Components are
          numbered in order of their first sample.

    References
    ----------
    Tenenbaum, J. B., de Silva, V., & Langford, J. C. (2000). A global geometric framework for nonlinear
    dimensionality reduction. *Science*, 290(5500), 2319-2323.
    https://doi.org/10.1126/science.290.5500.2319

    Dijkstra, E. W. (1959). A note on two problems in connexion with graphs. *Numerische Mathematik*, 1,
    269-271. https://doi.org/10.1007/BF01386390

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    Gower, J. C. (1966). Some distance properties of latent root and vector methods used in multivariate
    analysis. *Biometrika*, 53(3-4), 325-338. https://doi.org/10.1093/biomet/53.3-4.325

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.isomap(dm)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/isomap.html
    """


@native
def largevis(
    dm: Distances,
    n_axes: int = 2,
    perplexity: Union[float, Literal["auto"]] = "auto",
    n_neighbors: Union[int, Literal["auto"]] = "auto",
    n_epochs: Union[int, Literal["auto"]] = "auto",
    learning_rate: float = 1,
    negative_sample_rate: float = 5,
    repulsion_strength: float = 7,
    init: Union[Literal["pcoa", "random"], Matrix] = "pcoa",
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """LargeVis.

    Ordinates samples from their distances, for plotting beta diversity, by placing samples that are
    near neighbours in `dm` near each other on the plot (Tang et al. 2016). **`umap()` has superseded
    LargeVis, and is usually preferable**: it grew out of the same ideas, is faster, and is what most
    readers know. Use `largevis()` to compare with earlier work, or for a layout between t-SNE's and
    UMAP's. Gives the same layout as `uwot::lvish(batch = True)` from the same settings, starting
    coordinates and random seeds.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 2
        The number of dimensions. At least 1 and at most 1e+06.
    perplexity : float or "auto", default "auto"
        Roughly, how many neighbours each sample's neighbourhood counts, as in `tsne()`: a number of at
        least 1. `"auto"` uses 50, or (n - 1) / 3 when that is smaller, and says which (see
        mieco_conditions). At least 1.
    n_neighbors : int or "auto", default "auto"
        How many nearest neighbours of each sample (counting the sample itself) to use. `"auto"` uses 3
        times the perplexity, and says so. At least 2.
    n_epochs : int or "auto", default "auto"
        The number of optimization epochs; `0` returns the starting layout. `"auto"` uses as many as
        sample about 10,000 pairs of neighbours for each sample, the paper's recommendation, and says
        how many (see "Number of epochs" below). At least 0 and at most 1e+06.
    learning_rate : float, default 1
        The initial learning rate (step size) of the optimization. Above 0.
    negative_sample_rate : float, default 5
        How many randomly chosen samples (negative samples) to push away for each neighbour pulled
        closer. Above 0 and at most 1e+06.
    repulsion_strength : float, default 7
        The weight of the repulsion from negative samples, relative to the attraction of neighbours: the
        paper's γ. At least 0.
    init : {"pcoa", "random"} or Result or array, default "pcoa"
        The starting coordinates: `"pcoa"` (the default), `"random"`, or a numeric matrix with one row
        per sample and `n_axes` columns, none of them constant.
    seed : int, default 0
        An integer seed for the random parts of the method: the negative samples, and random starting
        coordinates.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per dimension, named `"LargeVis1"`,
        `"LargeVis2"`, etc., as described in "Ordination result" below. `method` is `"largevis"`; `eig`
        and `prop` are `NA`, as LargeVis has no eigenvalues. Then come:

        - `init`: How the starting coordinates were chosen: `"pcoa"`, `"random"`, or `"matrix"` (given
          in `init`); `"none"` for fewer than 2 samples, which are placed at 0.
        - `n_epochs`: The number of optimization epochs run.
        - `perplexity`, `n_neighbors`: The settings used, after any reduction.

    References
    ----------
    Tang, J., Liu, J., Zhang, M., & Mei, Q. (2016). Visualizing large-scale and high-dimensional data.
    *Proceedings of the 25th International Conference on World Wide Web*, 287-297.
    https://doi.org/10.1145/2872427.2883041

    Melville, J. (2020). uwot: The Uniform Manifold Approximation and Projection (UMAP) Method for
    Dimensionality Reduction. R package. Its C++ header library (BSD 2-Clause License) is the basis of
    the graph and layout code. https://github.com/jlmelville/uwot

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.largevis(dm, n_epochs=50)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/largevis.html
    """


@native
def lda(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    prior: Union[float, Sequence[float], None] = None,
    n_axes: Union[int, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Linear Discriminant Analysis (LDA).

    Supervised ordination of samples from a few features: Fisher's linear discriminants, the axes along
    which known groups are furthest apart relative to the variation within them. Gives the same scores,
    coefficients and proportion of trace as `MASS::lda()`, and, up to a constant factor, the same scores
    as scikit-learn's `LinearDiscriminantAnalysis`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature values (samples × features), or any of the table types listed under
        "Input Types".
    groups : name of a column of the metadata, or one value per sample
        The known group of each sample: a vector or factor with one value per sample, matched to the
        samples in `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the column named in `groups`.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "chord", "hellinger", "binary", "log", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    prior : float, or several, default None
        The prior probability of each group: a numeric vector with one positive value per group, named
        by group or else in the order of the groups (a factor's levels, otherwise sorted), adding up to
        1. `None`: the proportion of samples in each group. Above 0.
    n_axes : int, default None
        The number of discriminant axes to return. `None`: which means as many as there are, up to 3. At
        least 1.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per discriminant axis, named `"LD1"`,
        `"LD2"`, etc., as described in "Ordination result" below. The values are the discriminant
        scores, as `predict(MASS::lda(...))$x` gives them. Attributes:

        - `method`: `"lda"`.
        - `eig`: The ratio of the between-group to the within-group variance (mean squares) of the
          scores on each axis: `MASS::lda()`'s `svd`, squared (the "canonical F statistics").
        - `prop`: Each axis's proportion of the sum of `eig` over all the discriminant axes:
          `MASS::lda()`'s "proportion of trace", and scikit-learn's `explained_variance_ratio_`.
        - `scaling`: The coefficients of the discriminants: one row per feature and one column per axis
          (`MASS::lda()`'s `scaling`). The scores are the table, minus `prior %*% means`, times
          `scaling`.
        - `means`: The mean of each feature in each group: one row per group and one column per feature.
        - `prior`: The prior probabilities, named by group.
        - `groups`: Each sample's group, as a factor whose levels are the groups, in the order of the
          rows of `means`.

    References
    ----------
    Fisher, R. A. (1936). The use of multiple measurements in taxonomic problems. *Annals of Eugenics*,
    7(2), 179-188. https://doi.org/10.1111/j.1469-1809.1936.tb02137.x

    Anderson, M. J., & Willis, T. J. (2003). Canonical analysis of principal coordinates: a useful
    method of constrained ordination for ecology. *Ecology*, 84(2), 511-525.
    https://doi.org/10.1890/0012-9658(2003)084[0511:CAOPCA]2.0.CO;2

    Venables, W. N., & Ripley, B. D. (2002). *Modern Applied Statistics with S* (4th ed.). Springer.
    https://doi.org/10.1007/978-0-387-21706-2

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.lda(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/lda.html
    """


@native
def list_count_ords(
    val: Literal["data.frame", "list", "func", "id", "name", "design"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
) -> Result:
    """Find and Browse Count Table Ordination Methods.

    Programmatic access to the list of ordination methods that `count_ord()` runs, and their associated
    functions.

    Parameters
    ----------
    val : {"data.frame", "list", "func", "id", "name", "design"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_count_ord()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Principal Component Analysis"`
        - `id` : Method ID - also the name of the function, e.g. `"pca"`
        - `design` : What it takes of `groups` and `given`: `"none"`, `"groups"` or `"model"`; see
          `count_ord()`
        - `func` : The function for this method, e.g. `mieco::pca`
        - `params` : Formal args for `func`, e.g. `["counts", "margin", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_count_ords()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_count_ord()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.
        - `val="design"` : A character vector of each method's design.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_count_ords()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/count_ords.html
    """


@native
def list_dist_ords(
    val: Literal["data.frame", "list", "func", "id", "name", "design"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
) -> Result:
    """Find and Browse Distance-based Ordination Methods.

    Programmatic access to the list of ordination methods that `dist_ord()` runs, and their associated
    functions.

    Parameters
    ----------
    val : {"data.frame", "list", "func", "id", "name", "design"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_dist_ord()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Principal Coordinates Analysis"`
        - `id` : Method ID - also the name of the function, e.g. `"pcoa"`
        - `design` : What it takes of `groups` and `given`: `"none"`, `"groups"` or `"model"`; see
          `dist_ord()`
        - `func` : The function for this method, e.g. `mieco::pcoa`
        - `params` : Formal args for `func`, e.g. `["dm", "n_axes", "cpus"]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_dist_ords()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_dist_ord()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.
        - `val="design"` : A character vector of each method's design.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_dist_ords()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dist_ords.html
    """


@native
def match_count_ord(
    method: str,
) -> Result:
    """Find and Browse Count Table Ordination Methods.

    Programmatic access to the list of ordination methods that `count_ord()` runs, and their associated
    functions.

    Parameters
    ----------
    method : str
        The name of an ordination method to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_count_ord()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Principal Component Analysis"`
        - `id` : Method ID - also the name of the function, e.g. `"pca"`
        - `design` : What it takes of `groups` and `given`: `"none"`, `"groups"` or `"model"`; see
          `count_ord()`
        - `func` : The function for this method, e.g. `mieco::pca`
        - `params` : Formal args for `func`, e.g. `["counts", "margin", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_count_ords()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_count_ord()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.
        - `val="design"` : A character vector of each method's design.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_count_ord("PCA")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/count_ords.html
    """


@native
def match_dist_ord(
    method: str,
) -> Result:
    """Find and Browse Distance-based Ordination Methods.

    Programmatic access to the list of ordination methods that `dist_ord()` runs, and their associated
    functions.

    Parameters
    ----------
    method : str
        The name of an ordination method to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_dist_ord()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Principal Coordinates Analysis"`
        - `id` : Method ID - also the name of the function, e.g. `"pcoa"`
        - `design` : What it takes of `groups` and `given`: `"none"`, `"groups"` or `"model"`; see
          `dist_ord()`
        - `func` : The function for this method, e.g. `mieco::pcoa`
        - `params` : Formal args for `func`, e.g. `["dm", "n_axes", "cpus"]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_dist_ords()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_dist_ord()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.
        - `val="design"` : A character vector of each method's design.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_dist_ord("Principal Coordinates Analysis")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dist_ords.html
    """


@native
def mds(
    dm: Distances,
    n_axes: int = 2,
    n_starts: int = 4,
    max_iters: int = 1000,
    tol: float = 1e-07,
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Metric Multidimensional Scaling (MDS).

    Ordinates samples from their distances, for plotting beta diversity, by placing them so that their
    distances on the plot match the distances in `dm` as closely as possible, in least squares. Uses the
    SMACOF algorithm of scikit-learn's metric `MDS()`, ported to parallel C that works from `dm`
    directly, with far less time and memory.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 2
        The number of dimensions. At least 1.
    n_starts : int, default 4
        The number of random starts to run after the start from the PCoA solution, from 0 to 1000. At
        least 0 and at most 1000.
    max_iters : int, default 1000
        The maximum number of SMACOF iterations for each start. At least 0 and at most 1e+09.
    tol : float, default 1e-07
        Each start stops once an iteration lowers the raw stress by no more than `tol` times the sum of
        squared distances on the plot. At least 0.
    seed : int, default 0
        An integer seed for the random starts.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"fit"`, `"levels"`.

        A numeric matrix with one row per sample and one column per dimension, named `"MDS1"`, `"MDS2"`,
        etc., as described in "Ordination result" below. `method` is `"mds"`; `eig` and `prop` are `NA`,
        as metric MDS has no eigenvalues. Then come:

        - `stress`: The stress of the solution, from 0 (a perfect fit) to 1 (no better than putting
          every point in one place). See "Stress" below.
        - `converged`: `True` if the best start stopped because a plain step met `tol`, `False` if it
          stopped at `max_iters`.
        - `n_iters`: The number of SMACOF iterations the best start ran.
        - `n_starts`: The number of random starts run.
        - `best_start`: Which start gave the solution: `0` for the PCoA start, else the random start's
          number.
        - `n_best`: How many starts (of `n_starts + 1`) ended within 0.1% of the lowest stress.

        With fewer than two samples there is nothing to fit: the result has no columns, `stress` is 0,
        and no starts are run.

    References
    ----------
    de Leeuw, J. (1977). Applications of convex analysis to multidimensional scaling. In J. R. Barra, F.
    Brodeau, G. Romier, & B. van Cutsem (Eds.), *Recent Developments in Statistics* (pp. 133-145). North
    Holland.

    de Leeuw, J., & Heiser, W. J. (1980). Multidimensional scaling with restrictions on the
    configurations. In P. R. Krishnaiah (Ed.), *Multivariate Analysis V* (pp. 501-522). North Holland.

    Borg, I., & Groenen, P. J. F. (2005). *Modern Multidimensional Scaling: Theory and Applications*
    (2nd ed.). Springer. https://doi.org/10.1007/0-387-28981-X

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    The C code of `mds()` is ported from scikit-learn 1.9.1's `sklearn.manifold.smacof()`, under
    scikit-learn's BSD-3-Clause license (Copyright (c) 2007-2026 The scikit-learn developers).

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.mds(dm, n_starts=2)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mds.html
    """


@native
def nmds(
    dm: Distances,
    n_axes: int = 2,
    n_starts: int = 4,
    max_iters: int = 1000,
    tol: float = 1e-07,
    ties: Literal["primary", "secondary"] = "primary",
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Non-metric Multidimensional Scaling (NMDS).

    Ordinates samples from their distances, for plotting beta diversity, by placing them so that their
    distances on the plot are in the same rank order as the distances in `dm`, as nearly as possible.
    Uses the SMACOF algorithm of scikit-learn's non-metric `MDS()`, ported to parallel C that works from
    `dm` directly, with far less time and memory.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 2
        The number of dimensions. At least 1.
    n_starts : int, default 4
        The number of random starts to run after the start from the PCoA solution, from 0 to 1000. At
        least 0 and at most 1000.
    max_iters : int, default 1000
        The maximum number of SMACOF iterations for each start. At least 0 and at most 1e+09.
    tol : float, default 1e-07
        Each start stops once an iteration lowers the raw stress by no more than `tol` times the sum of
        squared distances on the plot (i.e., Kruskal's stress-1, squared, improves by less than about
        `tol`). At least 0.
    ties : {"primary", "secondary"}, default "primary"
        How to treat tied distances in `dm`: `"primary"` (the default) lets them have different
        distances on the plot; `"secondary"` gives them equal disparities, as scikit-learn does.
    seed : int, default 0
        An integer seed for the random starts.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"fit"`, `"levels"`.

        A numeric matrix with one row per sample and one column per dimension, named `"NMDS1"`,
        `"NMDS2"`, etc., as described in "Ordination result" below. `method` is `"nmds"`; `eig` and
        `prop` are `NA`, as NMDS has no eigenvalues. Then come:

        - `stress`: Kruskal's stress-1 of the solution, from 0 (a perfect rank order) to 1.
        - `converged`: `True` if the best start stopped because a plain step met `tol`, `False` if it
          stopped at `max_iters`.
        - `n_iters`: The number of SMACOF iterations the best start ran.
        - `n_starts`: The number of random starts run.
        - `best_start`: Which start gave the solution: `0` for the PCoA start, else the random start's
          number.
        - `n_best`: How many starts (of `n_starts + 1`) ended within 0.1% of the lowest stress. If it is
          1, other starts might still find lower stress: try more.
        - `ties`: The approach to ties used, `"primary"` or `"secondary"`.

        With fewer than two samples there is nothing to fit: the result has no columns, `stress` is 0,
        and no starts are run.

    References
    ----------
    Kruskal, J. B. (1964). Nonmetric multidimensional scaling: A numerical method. *Psychometrika*,
    29(2), 115-129. https://doi.org/10.1007/BF02289694

    de Leeuw, J. (1977). Applications of convex analysis to multidimensional scaling. In J. R. Barra, F.
    Brodeau, G. Romier, & B. van Cutsem (Eds.), *Recent Developments in Statistics* (pp. 133-145). North
    Holland.

    de Leeuw, J., & Heiser, W. J. (1980). Multidimensional scaling with restrictions on the
    configurations. In P. R. Krishnaiah (Ed.), *Multivariate Analysis V* (pp. 501-522). North Holland.

    Borg, I., & Groenen, P. J. F. (2005). *Modern Multidimensional Scaling: Theory and Applications*
    (2nd ed.). Springer. https://doi.org/10.1007/0-387-28981-X

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    The C code of `nmds()` is ported from scikit-learn 1.9.1's `sklearn.manifold.smacof()` and
    `sklearn.isotonic`, under scikit-learn's BSD-3-Clause license (Copyright (c) 2007-2026 The
    scikit-learn developers).

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.nmds(dm, n_starts=5)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/nmds.html
    """


@native
def oplsda(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    scale: bool = True,
    n_orthogonal: int = 1,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Orthogonal Partial Least Squares Discriminant Analysis (OPLS-DA).

    Supervised ordination of samples from two groups: one predictive component that separates the
    groups, and orthogonal components that describe the rest of the table's variation, unrelated to the
    groups. OPLS-DA (Trygg & Wold 2002) gives the same predictions as a one-component `plsda()`, rotated
    so that the plot of the first two components shows the group difference along the first axis alone.
    Gives the same results as pyopls and `ropls::opls()`, computed straight from sparse input without
    forming any dense table or n x n matrix.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature abundances (samples × features), or any of the table types listed
        under "Input Types".
    groups : name of a column of the metadata, or one value per sample
        The known group of each sample: a vector or factor with one value per sample, matched to the
        samples in `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the column named in `groups`.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    scale : bool, default True
        Scale each feature to unit variance (after `norm`, before the analysis), as `ropls::opls()`
        (`scaleC = "standard"`) and pyopls (`scale=True`) do by default, so that every feature has equal
        weight.
    n_orthogonal : int, default 1
        The number of orthogonal components. At least 0.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"fit"`,
        `"levels"`.

        A numeric matrix with one row per sample and one column per component: the predictive component
        `"p1"`, then the orthogonal ones `"o1"`, `"o2"`, etc., as described in "Ordination result"
        below. The values are the scores (`ropls`' `scoreMN` and `orthoScoreMN`). So `plot(ord)` draws
        the usual OPLS-DA score plot, `p1` against `o1`. Attributes:

        - `method`: `"oplsda"`.
        - `eig`: The variance of the table that each component explains, |t|² |p|² / (n - 1) for scores
          t and loadings p. (As `plsda()`'s: OPLS components are not eigenvectors.)
        - `prop`: The proportion of the table's total variance that each component explains, `eig /
          trace`: R²X of each component, as `ropls` reports it (`modelDF$R2X`).
        - `trace`: The total variance of the table: the sum of all features' variances (after `norm` and
          `scale`), as `pca()`'s `trace`.
        - `r2x`: R²X, the proportion of the table's variance that all the components explain together:
          `sum(prop)` (`ropls`' `R2X(cum)`).
        - `r2y`: R²Y, the proportion of the variance of the groups' indicator that the model explains
          (`ropls`' `R2Y(cum)`; the R² of the fitted values, as in pyopls). Only the predictive
          component contributes.
        - `loadings`: The loadings p: one row per feature and one column per component (`ropls`'
          `loadingMN` and `orthoLoadingMN`).
        - `weights`: The weights w, unit-length columns (`ropls`' `weightMN` and `orthoWeightMN`,
          pyopls's `W_ortho_`).
        - `y_loading`: The Y loading q of the predictive component, for the indicator of the second
          group as centred (and scaled).
        - `vip`: Variable importance in projection (VIP) of the predictive component: one value per
          feature (`ropls`' `vipVn`). See "Method".
        - `groups`: Each sample's group, as a factor with two levels, in the order of the rows of
          `centroids`.
        - `centroids`: The mean score of each group: two rows and one column per component.

    References
    ----------
    Trygg, J., & Wold, S. (2002). Orthogonal projections to latent structures (O-PLS). *Journal of
    Chemometrics*, 16(3), 119-128. https://doi.org/10.1002/cem.695

    Bylesjö, M., Rantalainen, M., Cloarec, O., Nicholson, J. K., Holmes, E., & Trygg, J. (2006). OPLS
    discriminant analysis: combining the strengths of PLS-DA and SIMCA classification. *Journal of
    Chemometrics*, 20, 341-351. https://doi.org/10.1002/cem.1006

    Galindo-Prieto, B., Eriksson, L., & Trygg, J. (2014). Variable influence on projection (VIP) for
    orthogonal projections to latent structures (OPLS). *Journal of Chemometrics*, 28(8), 623-632.
    https://doi.org/10.1002/cem.2627

    Thévenot, E. A., Roux, A., Xu, Y., Ezan, E., & Junot, C. (2015). Analysis of the human adult urinary
    metabolome variations with age, body mass index, and gender by implementing a comprehensive workflow
    for univariate and OPLS statistical analyses. *Journal of Proteome Research*, 14(8), 3322-3335.
    https://doi.org/10.1021/acs.jproteome.5b00354

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.oplsda(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/oplsda.html
    """


@native
def ord_biplot(
    ord: Matrix,
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    axes: Union[int, str, Sequence[int], Sequence[str], None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Biplot Arrows of a Feature Table on Any Ordination.

    Fits the features of a table, such as taxa, onto the axes of a finished ordination, so that they can
    be drawn as arrows over its samples: `plot(ord, arrows = ord_biplot(ord, counts))`. The table need
    not be the one the ordination was made from: an ordination of OTUs can carry arrows for genera
    (`count_rollup(counts, "Genus")`) without being computed again.

    Parameters
    ----------
    ord : Result or array
        An ordination of samples: a result of `pcoa()` (with any `correction`), `mds()`, `nmds()`,
        `dbrda()`, `capscale()`, `capda()`, `pca()`, `rpca()`, `rpca_phylo()`, `rda()`, `cca()`, `ca()`,
        `dca()`, `dpcoa()`, `lda()`, `plsda()`, `oplsda()`, `splsda()` or `procrustes()` (or of
        `dist_ord()` or `count_ord()` with one of those methods), or a numeric matrix with one row per
        sample and one column per axis.
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A table of the samples in `ord` (samples × features when `margin=1`): the features to draw, such
        as the ordination's own table summed to genera with `count_rollup()`, or environmental
        variables.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        How to transform each sample's values before fitting them: `"none"`: As given, as in scikit-bio.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    axes : int or str, or several, default None
        Which axes of `ord` to fit onto: indices or column names. `None`: Default `None`: every axis. At
        least 1.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord_biplot`. Its tables, for `to_frame()`: `"arrows"`, `"levels"`.

        A numeric matrix with one row per feature, named after the features, and one column per axis
        fitted, named as `ord`'s columns (`"PCoA1"`, `"PCoA2"`, ...): each row is the tip of the
        feature's arrow. A mieco result of kind `ord_biplot`, for the `arrows` of `plot_scatter()` (see
        ord_plots). Its attribute `r2` holds each feature's R²: the share of its variance that the axes
        fitted explain.

    References
    ----------
    Legendre, P., & Legendre, L. (1998). *Numerical Ecology* (2nd English ed., chap. 9). Elsevier.

    scikit-bio development team. scikit-bio: A Bioinformatics Library for Data Scientists, Students, and
    Developers. https://scikit.bio

    Dargie, T. C. D. (1984). On the integrated interpretation of indirect site ordinations: a case study
    using semi-arid vegetation in southeastern Spain. *Vegetatio*, 55, 37-55.
    https://doi.org/10.1007/BF00039980

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> ord = mieco.pcoa(dm, n_axes=3)
    >>> r = mieco.ord_biplot(ord, counts=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ord_biplot.html
    """


@native
def pacmap(
    dm: Distances,
    n_axes: int = 2,
    n_neighbors: int = 10,
    mn_ratio: float = 0.5,
    fp_ratio: float = 2,
    n_iters: Union[int, Sequence[int]] = 450,
    init: Union[Literal["pcoa", "random"], Matrix] = "pcoa",
    learning_rate: float = 1,
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Pairwise Controlled Manifold Approximation (PaCMAP).

    Ordinates samples from their distances, for plotting beta diversity, by placing near neighbours in
    `dm` near each other on the plot while keeping clusters that are far apart in `dm` apart. A parallel
    C port of the `PaCMAP` Python package (Wang et al. 2021) that works from `dm` directly.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 2
        The number of dimensions. At least 1 and at most 1e+06.
    n_neighbors : int, default 10
        How many nearest neighbours of each sample (not counting the sample itself) to pull close. At
        least 1.
    mn_ratio : float, default 0.5
        How many mid-near pairs to sample per sample, as a multiple of `n_neighbors`. At least 0.
    fp_ratio : float, default 2
        How many further pairs to sample per sample, as a multiple of `n_neighbors`. Above 0.
    n_iters : int, or several, default 450
        The number of iterations: a single number, the total, run as phases of 100, 100, and the rest
        (so shorter runs stop part way through the schedule), or three numbers, the lengths of the three
        phases, as PaCMAP's `num_iters`. At least 0 and at most 1e+06.
    init : {"pcoa", "random"} or Result or array, default "pcoa"
        The starting coordinates: `"pcoa"` (the default), `"random"`, or a numeric matrix with one row
        per sample and `n_axes` columns.
    learning_rate : float, default 1
        The learning rate (step size) of the Adam optimizer. Above 0.
    seed : int, default 0
        An integer seed for the random parts of the method: the mid-near and further pairs, and random
        starting coordinates.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per dimension, named `"PaCMAP1"`,
        `"PaCMAP2"`, etc., as described in "Ordination result" below. `method` is `"pacmap"`; `eig` and
        `prop` are `NA`, as PaCMAP has no eigenvalues. Then come:

        - `init`: How the starting coordinates were chosen: `"pcoa"`, `"random"`, or `"matrix"` (given
          in `init`); `"none"` for fewer than 2 samples, which are placed at 0.
        - `n_iters`: The number of iterations run.
        - `n_neighbors`, `n_mid_near`, `n_further`: The numbers of neighbour, mid-near and further pairs
          used per sample.
        - `mn_ratio`, `fp_ratio`: The ratios given.

    References
    ----------
    Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). Understanding how dimension reduction tools
    work: An empirical approach to deciphering t-SNE, UMAP, TriMap, and PaCMAP for data visualization.
    *Journal of Machine Learning Research*, 22(201), 1-73. https://jmlr.org/papers/v22/20-1061.html

    Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. PaCMAP: Pairwise Controlled Manifold Approximation
    Projection. Python package, version 0.9.1 (Apache License 2.0), the basis of this port.
    https://github.com/YingfanWang/PaCMAP

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.pacmap(dm)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/pacmap.html
    """


@native
def pca(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    n_axes: int = 3,
    scale: bool = False,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Principal Component Analysis (PCA).

    Ordinates samples from their feature abundances, optionally after a normalization such as the
    centered log ratio (CLR, giving an "Aitchison PCA"). Gives the same scores, loadings, and variances
    as `stats::prcomp()` on the normalized table, but computes only the first few axes, straight from
    sparse input, which takes far less time and memory for large datasets.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts before the PCA.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    n_axes : int, default 3
        The number of axes to compute. At least 1.
    scale : bool, default False
        Scale each feature to unit variance (after `norm`, before the PCA), as in `prcomp(scale.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, named `"PC1"`, `"PC2"`, etc.,
        as described in "Ordination result" below. Its attributes are:

        - `method`: `"pca"`.
        - `eig`: The variance of each axis: `prcomp()`'s `sdev^2`.
        - `prop`: The proportion of the total variance that each axis explains, `eig / trace`.
        - `trace`: The total variance: the sum of all features' variances (after `norm` and `scale`),
          which is also the sum of all axes' `eig`.
        - `loadings`: A matrix with one row per feature and one column per axis: the unit-length
          principal axes, `prcomp()`'s `rotation`.
        - `norm`, `scale`: The transform the loadings are in (`norm`'s name and `scale`), which
          qualifies them: plot() reads them to say whether the links of a compositional biplot are log
          ratios. A `norm` other than `"none"` is also recorded in the result's `.mieco$norm`.

    References
    ----------
    Pearson, K. (1901). On lines and planes of closest fit to systems of points in space. *The London,
    Edinburgh, and Dublin Philosophical Magazine and Journal of Science*, 2(11), 559-572.
    https://doi.org/10.1080/14786440109462720

    Aitchison, J. (1983). Principal component analysis of compositional data. *Biometrika*, 70(1),
    57-65. https://doi.org/10.1093/biomet/70.1.57

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.pca(study, norm="hellinger")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/pca.html
    """


@native
def pcoa(
    dm: Distances,
    n_axes: int = 3,
    correction: Literal["none", "lingoes", "cailliez"] = "none",
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Principal Coordinates Analysis (PCoA).

    Ordinates samples from their distances, for plotting beta diversity. Also known as classical or
    metric multidimensional scaling. Gives the same coordinates and eigenvalues as `stats::cmdscale()`,
    `ape::pcoa()`, and `vegan::wcmdscale()`, but computes only the first few axes, which takes far less
    time and memory for large datasets.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 3
        The number of axes to compute. At least 1.
    correction : {"none", "lingoes", "cailliez"}, default "none"
        How to deal with negative eigenvalues: `"none"` (the default), `"lingoes"`, or `"cailliez"`.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, named `"PCoA1"`, `"PCoA2"`,
        etc., as described in "Ordination result" below. Its attributes are:

        - `method`: `"pcoa"`.
        - `eig`: The eigenvalue of each axis: of Gower's centered matrix, so on the scale of sums of
          squares. `pca()`'s `eig` are variances, these divided by n - 1; `dbrda()`'s are too when any
          distance is 4 or more.
        - `prop`: The proportion of the total variance that each axis explains, `eig / trace`.
        - `trace`: The total variance: the sum of all eigenvalues, including negative ones.
        - `correction`: `"none"`, `"lingoes"`, or `"cailliez"`.
        - `constant`: The constant that the correction added, c_1 or c_2 below; `0` with
          `correction="none"`, or when the distances needed no correction.

        With a correction, `eig`, `prop`, and `trace` are those of the corrected distances.

    References
    ----------
    Cailliez, F. (1983). The analytical solution of the additive constant problem. *Psychometrika*,
    48(2), 305-308. https://doi.org/10.1007/BF02294026

    Gower, J. C. (1966). Some distance properties of latent root and vector methods used in multivariate
    analysis. *Biometrika*, 53(3-4), 325-338. https://doi.org/10.1093/biomet/53.3-4.325

    Gower, J. C., & Legendre, P. (1986). Metric and Euclidean properties of dissimilarity coefficients.
    *Journal of Classification*, 3(1), 5-48. https://doi.org/10.1007/BF01896809

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd English ed., sec. 9.3). Elsevier.

    Lingoes, J. C. (1971). Some boundary conditions for a monotone analysis of symmetric matrices.
    *Psychometrika*, 36(2), 195-203. https://doi.org/10.1007/BF02291398

    Wu, K., & Simon, H. (2000). Thick-restart Lanczos method for large symmetric eigenvalue problems.
    *SIAM Journal on Matrix Analysis and Applications*, 22(2), 602-616.
    https://doi.org/10.1137/S0895479898334605

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.pcoa(dm)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/pcoa.html
    """


@native
def phate(
    dm: Distances,
    n_axes: int = 2,
    n_neighbors: Union[int, Literal["auto"]] = "auto",
    decay: float = 40,
    t: Union[int, Literal["auto"]] = "auto",
    gamma: float = 1,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Potential of Heat-diffusion for Affinity-based Trajectory Embedding (PHATE).

    Ordinates samples from their distances, for plotting beta diversity, by where a random walk among
    near neighbours takes each of them: samples whose walks spread alike, near and far, are placed close
    together. Shows trajectories, branches and gradients, such as time series and successions, in two
    dimensions, with much of the noise around them smoothed away (Moon et al. 2019).

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 2
        The number of dimensions. At least 1.
    n_neighbors : int or "auto", default "auto"
        Which neighbour's distance sets how far each sample's kernel reaches: that of its
        `n_neighbors`-th nearest (not counting the sample itself). `"auto"` uses 5, or n - 2 when that
        is smaller, and says which (see mieco_conditions). At least 1.
    decay : float, default 40
        How sharply the kernel falls off around that distance: the exponent α below. Above 0.
    t : int or "auto", default "auto"
        The diffusion time: how many steps the random walk takes. `"auto"` (the default) chooses it from
        1 to 98, by the knee of the von Neumann entropy (see "Diffusion time" below), and says which. At
        least 1 and at most 1e+06.
    gamma : float, default 1
        Which distance between the walks' probabilities to use, from `-1` to `1`: `1` (the default)
        compares their logarithms (PHATE's potential distance), `0` their square roots (the Hellinger
        distance), and `-1` the probabilities themselves. At least -1 and at most 1.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"fit"`, `"levels"`.

        A numeric matrix with one row per sample and one column per dimension, named `"PHATE1"`,
        `"PHATE2"`, etc., as described in "Ordination result" below. `method` is `"phate"`; `eig` and
        `prop` are `NA`, as metric MDS has no eigenvalues. Then come:

        - `t`: The diffusion time used.
        - `n_neighbors`, `decay`, `gamma`: The settings used.
        - `stress`: How well the plot's distances, before the coordinates were rescaled, fit the
          potential distances, from 0 (a perfect fit) to 1, as `mds()`'s.
        - `converged`, `n_iters`: Whether the last step's fit had converged, and in how many iterations.
        - `components`: The number of connected components of the kernel's graph. `1` if it is connected
          (see below).
        - `membership`: Each sample's component, an integer vector named by sample. Components are
          numbered in order of their first sample.
        - `entropy`: With `t="auto"`, the von Neumann entropy after each number of steps from 1 to 100.
          `plot(x.attrs["entropy"], type = "l")` shows the curve; its knee is at `t + 1` (see "Diffusion
          time").

    References
    ----------
    Moon, K. R., van Dijk, D., Wang, Z., Gigante, S., Burkhardt, D. B., Chen, W. S., Yim, K., van den
    Elzen, A., Hirn, M. J., Coifman, R. R., Ivanova, N. B., Wolf, G., & Krishnaswamy, S. (2019).
    Visualizing structure and transitions in high-dimensional biological data. *Nature Biotechnology*,
    37(12), 1482-1492. https://doi.org/10.1038/s41587-019-0336-3

    de Leeuw, J. (1977). Applications of convex analysis to multidimensional scaling. In J. R. Barra, F.
    Brodeau, G. Romier, & B. van Cutsem (Eds.), *Recent Developments in Statistics* (pp. 133-145). North
    Holland.

    Borg, I., & Groenen, P. J. F. (2005). *Modern Multidimensional Scaling: Theory and Applications*
    (2nd ed.). Springer. https://doi.org/10.1007/0-387-28981-X

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.phate(dm)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/phate.html
    """


@native
def plsda(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    scale: bool = True,
    n_axes: int = 2,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Partial Least Squares Discriminant Analysis (PLS-DA).

    Supervised ordination of samples from their feature abundances: the components of a (normalized)
    count table that best separate known groups. PLS-DA is partial least squares (PLS) regression of a
    dummy matrix of the groups on the table. Gives the same results as scikit-learn's `PLSRegression`
    and `mixOmics::plsda()`, computed straight from sparse input without forming any dense table or n x
    n matrix.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature abundances (samples × features), or any of the table types listed
        under "Input Types".
    groups : name of a column of the metadata, or one value per sample
        The known group of each sample: a vector or factor with one value per sample, matched to the
        samples in `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the column named in `groups`.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    scale : bool, default True
        Scale each feature to unit variance (after `norm`, before the analysis), and each column of the
        dummy matrix too, as scikit-learn's `PLSRegression(scale = True)` and `mixOmics::plsda(scale =
        True)` do, so that every feature has equal weight.
    n_axes : int, default 2
        The number of components to return. At least 1.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"levels"`.

        A numeric matrix with one row per sample and one column per component, named `"PLSDA1"`,
        `"PLSDA2"`, etc., as described in "Ordination result" below. The values are the X scores t
        (scikit-learn's `x_scores_`, `mixOmics`' `variates$X`). Attributes:

        - `method`: `"plsda"`.
        - `eig`: The variance of the table that each component explains, |t|² |p|² / (n - 1) for scores
          t and loadings p. (PLS components are not eigenvectors; this is the analogue of `pca()`'s
          eigenvalues, and it adds up over components.)
        - `prop`: The proportion of the table's total variance that each component explains, `eig /
          trace`: `mixOmics`' `prop_expl_var$X`.
        - `trace`: The total variance of the table: the sum of all features' variances (after `norm` and
          `scale`), as `pca()`'s `trace`.
        - `loadings`: The X loadings p: one row per feature and one column per component (scikit-learn's
          `x_loadings_`). Each column regresses the (deflated) table on the component's scores.
        - `weights`: The X weights w, unit-length columns (scikit-learn's `x_weights_`; what `mixOmics`
          calls `loadings$X`).
        - `y_loadings`: The Y loadings q: one row per group and one column per component (scikit-learn's
          `y_loadings_`), for the dummy matrix as centred (and scaled).
        - `vip`: Variable importance in projection (VIP): one row per feature, and one column per number
          of components, the column for a components counting the first a (as `mixOmics::vip()`). See
          "Method".
        - `groups`: Each sample's group, as a factor whose levels are the groups, in the order of the
          rows of `y_loadings` and `centroids`.
        - `centroids`: The mean score of each group: one row per group and one column per component.

    References
    ----------
    Wold, S., Sjöström, M., & Eriksson, L. (2001). PLS-regression: a basic tool of chemometrics.
    *Chemometrics and Intelligent Laboratory Systems*, 58(2), 109-130.
    https://doi.org/10.1016/S0169-7439(01)00155-1

    Barker, M., & Rayens, W. (2003). Partial least squares for discrimination. *Journal of
    Chemometrics*, 17(3), 166-173. https://doi.org/10.1002/cem.785

    Mehmood, T., Liland, K. H., Snipen, L., & Sæbø, S. (2012). A review of variable selection methods in
    partial least squares regression. *Chemometrics and Intelligent Laboratory Systems*, 118, 62-69.
    https://doi.org/10.1016/j.chemolab.2012.07.010

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.plsda(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/plsda.html
    """


@native
def principal_response_curves(
    counts: Counts,
    treatment: Samples,
    time: Samples = DEFAULT,
    data: Union[Metadata, None] = None,
    control: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    n_axes: int = 1,
    scaling: Literal["sites", "species", "symmetric"] = "symmetric",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    plots: Union[Samples, None] = DEFAULT,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Principal Response Curves (PRC).

    How the communities of treated samples diverge from those of a control over time, summarized as one
    curve per treatment (van den Brink & ter Braak 1999). The method is a partial redundancy analysis,
    `rda(counts ~ treatment:time + Condition(time))`: the effect of time is removed, and what remains is
    the treatments' effect at each time point. Each treatment's curve is its canonical coefficient at
    each time point, measured from the control (whose curve is 0), and each feature's weight says how
    closely its abundance follows the curves. Gives the same results as `vegan::prc()`, with permutation
    tests of the first axis and of all axes as `anova(vegan::prc(...), first = True)` and `anova(...)`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature abundances (samples × features), or any of the table types listed
        under "Input Types".
    treatment : name of a column of the metadata, or one value per sample
        Each sample's treatment: a vector or factor with one value per sample (matched to the samples by
        name when both are named, else in the same order), or, with `data`, the name of one of its
        columns.
    time : name of a column of the metadata, or one value per sample
        Each sample's time point, given as `treatment` is. Required, but with
        `mieco.options.key_defaults` on, a Dataset's `keys["time"]` when left out.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `treatment`,
        `time`, `strata` or `plots`. `None`: No metadata: variables are given as values, one per sample,
        not as column names.
    control : str or list of str, default None
        The control treatment: one of the values of `treatment`. `None`: the first level of `treatment`
        (its first value in sorted order, if not a factor), as in `vegan::prc()`.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts before the PCA.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    n_axes : int, default 1
        The number of principal response curves (axes) to return. At least 1.
    scaling : {"sites", "species", "symmetric"}, default "symmetric"
        How the coefficients and weights are scaled, as in `vegan`'s `summary()` and `plot()` of a
        `prc()` result: `vegan`'s scaling `1` (`"sites"`), `2` (`"species"`) or `3` (`"symmetric"`).
    permutations : int or Result or array, default 999
        The number of random permutations for the tests, or a matrix with one permutation of the samples
        per row (such as `permute::shuffleSet()` returns). At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks): the name of a column of `data`, or a vector
        with one value per sample. `None`: Permute freely.
    plots : name of a column of the metadata, or one value per sample, default None
        Permute whole plots (the experimental units, such as the ponds or ditches sampled at each time
        point) instead of samples: the name of a column of `data`, or a vector with one value per
        sample. `None`: Samples are permuted, not whole plots. With `mieco.options.key_defaults` on, a
        Dataset's `keys["subject"]` when left out.
    seed : int, default 0
        The random seed for the permutations: an integer.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `prc`. Its tables, for `to_frame()`: `"coefficients"`, `"weights"`, `"axes"`, `"test"`.

        A list, which `plot()` draws with `plot_prc()` (see prc_plots):

        - `coefficients`: A data frame with one row per treatment and time point, control first and in
          time order within each treatment: `treatment`, `time` (factors), and one column of canonical
          coefficients per axis, `PRC1`, `PRC2`, etc. The control's are 0. `NA` for a treatment with no
          samples at that time point, and for every treatment at a time point with no control samples.
          `vegan::summary(prc)$coefficients`, in long form.
        - `weights`: The features' weights, one row per feature and one column per axis:
          `vegan::summary(prc)$sp`.
        - `eig`: Each axis's eigenvalue (a variance).
        - `prop`: The proportion of the variance that each axis explains, not counting the variance that
          time explains, as in `rda()`.
        - `test`: The permutation tests: a data frame with rows `PRC1` (the first axis) and `all` (all
          constrained axes), and columns `df`, `variance`, `F`, `z` and `p_value`. `NA` when
          `permutations=0`, and `F` too when the model leaves no residual degrees of freedom.
        - `df_residual`, `residual`: The residual degrees of freedom and variance, the denominator of
          both tests.
        - `F_perm`: The permuted F statistics: one row per permutation and one column per test.
        - `n_perm`: The number of permutations.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, `"whole plots"` or
          `"supplied matrix"`.
        - `scaling`: The scaling of `coefficients` and `weights`: `"sites"`, `"species"` or
          `"symmetric"`.
        - `control`: The control treatment.
        - `rda`: The underlying partial RDA, an `rda()` result with `n_axes` axes, whose signs follow
          the curves' (see "Signs").

    References
    ----------
    van den Brink, P. J., & ter Braak, C. J. F. (1999). Principal response curves: analysis of
    time-dependent multivariate responses of biological community to stress. *Environmental Toxicology
    and Chemistry*, 18(2), 138-148. https://doi.org/10.1002/etc.5620180207

    Legendre, P., Oksanen, J., & ter Braak, C. J. F. (2011). Testing the significance of canonical axes
    in redundancy analysis. *Methods in Ecology and Evolution*, 2(3), 269-277.
    https://doi.org/10.1111/j.2041-210X.2010.00078.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.principal_response_curves(
    ...     study, treatment="diet", time="visit", norm="hellinger", permutations=99
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R:
    https://cmmr.github.io/mieco/reference/principal_response_curves.html
    """


@native
def procrustes(
    ord: Union[Matrix, Distances],
    target: Union[Matrix, Distances],
    axes: Union[int, str, Sequence[int], Sequence[str], None] = None,
    symmetric: bool = False,
    dilate: bool = True,
    n_axes: int = 3,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Procrustes Rotation of One Ordination onto Another.

    Rotates, reflects, and optionally dilates (uniformly scales) one ordination, `ord`, to fit another
    of the same samples, `target`, as closely as possible, and reports how close the fit is: the
    Procrustes sum of squares, m². Use it to ask how similar two pictures of the same samples are: the
    same samples under two beta diversity metrics, say, or from 16S and from shotgun metagenomics. Gives
    the same results as `vegan::procrustes()`. `procrustes_test()` tests whether the fit is better than
    chance (PROTEST).

    Parameters
    ----------
    ord : Result or array or Result or square array
        The ordination to rotate onto `target`: a numeric matrix (or data frame) with one row per sample
        and one column per axis, such as from `pcoa()`, `nmds()`, `pca()`, or `umap()`; or a `dist`
        object, such as from `beta_div()`, which is first ordinated with `pcoa()`.
    target : Result or array or Result or square array
        The ordination that `ord` is fitted to, in any of the forms `ord` takes.
    axes : int or str, or several, default None
        Which axes (columns) of `ord` and `target` to use: whole numbers, as in `envfit()`. `None`: the
        first `min(ncol(ord), ncol(target))` axes. At least 1.
    symmetric : bool, default False
        Use the symmetric Procrustes statistic: scale both `ord` and `target` to unit sum of squares
        first, so that m^2 is between 0 and 1 and is the same whichever of the two is rotated.
    dilate : bool, default True
        Allow a uniform dilation (scaling) of `ord`, as well as the rotation and reflection.
    n_axes : int, default 3
        When `ord` or `target` is a `dist` object, the number of PCoA axes to compute from it, as in
        `pcoa()`. At least 1.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To rotate the ordination separately within each level of a column of `data` (each body site,
        say), on that level's samples alone: its name, or one value per sample. `None` (the default) for
        one analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"fit"`, `"levels"`.

        The rotated `ord`: a numeric matrix, a mieco result of kind `ord`, with one row per sample and
        one column per axis (named for `target`'s axes), as `vegan::procrustes()`'s `Yrot`. It is
        centred, and in `target`'s frame: `target`'s centred coordinates (scaled to unit sum of squares,
        if `symmetric`) are attribute `target`. Its attributes:

        - `method`: `"procrustes"`.
        - `eig`, `prop`: `NA` for each axis, as Procrustes rotation has no eigenvalues.
        - `ss`: The Procrustes sum of squares, m²: the sum of squared distances between `target` and the
          rotated `ord`. vegan's `ss`.
        - `rotation`: The k × k orthogonal matrix that rotates (and possibly reflects) the centred `ord`
          onto `target`. vegan's `rotation`.
        - `translation`: The shift that takes the centroid of the rotated and dilated `ord` to that of
          `target`, one value per axis, so that `dilation * ord %*% rotation + translation` (adding
          `translation` to each row of the uncentred `ord`) gives the fitted coordinates. Zero when
          `symmetric`, as both are centred first. vegan's `translation`.
        - `dilation`: The dilation factor applied to `ord`: 1 when `dilate=False`. vegan's `scale`.
        - `residuals`: Each sample's distance between `target` and the rotated `ord`, as `residuals()`
          of a `vegan::procrustes()` result.
        - `symmetric`: Whether the symmetric statistic was used.
        - `target`: `target`'s coordinates as fitted: centred, scaled to unit sum of squares if
          `symmetric`, and padded with zeros to the same axes. vegan's `X`.

    References
    ----------
    Gower, J. C. (1975). Generalized Procrustes analysis. *Psychometrika*, 40(1), 33-51.
    https://doi.org/10.1007/BF02291478

    Gower, J. C., & Dijksterhuis, G. B. (2004). *Procrustes Problems*. Oxford University Press.

    Peres-Neto, P. R., & Jackson, D. A. (2001). How well do multivariate data sets match? The advantages
    of a Procrustean superimposition approach over the Mantel test. *Oecologia*, 129(2), 169-178.
    https://doi.org/10.1007/s004420100720

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> ord = mieco.pcoa(dm, n_axes=3)
    >>> ord2 = mieco.pca(study, norm="hellinger", n_axes=3)
    >>> r = mieco.procrustes(ord, target=ord2)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/procrustes.html
    """


@native
def procrustes_test(
    ord: Union[Matrix, Distances],
    target: Union[Matrix, Distances],
    axes: Union[int, str, Sequence[int], Sequence[str], None] = None,
    n_axes: int = 3,
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Procrustes Randomization Test (PROTEST).

    Tests whether two ordinations of the same samples agree better than chance: PROTEST (Jackson 1995;
    Peres-Neto & Jackson 2001). The statistic is the symmetric Procrustes correlation, r = √(1 - m²),
    from `procrustes()` with `symmetric=True`, and its p-value comes from permutations of `ord`'s
    samples. Gives the same statistic as `vegan::protest()`, and the same p-values for the same
    permutations, computed in parallel C.

    Parameters
    ----------
    ord : Result or array or Result or square array
        The ordination to rotate onto `target`: a numeric matrix (or data frame) with one row per sample
        and one column per axis, such as from `pcoa()`, `nmds()`, `pca()`, or `umap()`; or a `dist`
        object, such as from `beta_div()`, which is first ordinated with `pcoa()`.
    target : Result or array or Result or square array
        The ordination that `ord` is fitted to, in any of the forms `ord` takes.
    axes : int or str, or several, default None
        Which axes (columns) of `ord` and `target` to use: whole numbers, as in `envfit()`. `None`: the
        first `min(ncol(ord), ncol(target))` axes. At least 1.
    n_axes : int, default 3
        When `ord` or `target` is a `dist` object, the number of PCoA axes to compute from it, as in
        `pcoa()`. At least 1.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures: a
        vector with one value per sample, matched to `ord`'s samples by name when it has names,
        otherwise in the same order. `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `split`, how to adjust the levels' p-values: any method of `stats::p.adjust()`.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To test the agreement separately within each level of a column of `data` (each body site, say),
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
        Of kind `procrustes_test`, `test`. Its tables, for `to_frame()`: `"test"`, `"levels"`.

        A list, a mieco result of kind `["procrustes_test", "test"]` (see mieco_kinds), with:

        - `statistic`: The symmetric Procrustes correlation, `c(r = ...)`: √(1 - m²).
          `vegan::protest()`'s `t0`.
        - `p_value`: The permutation p-value: the proportion of permutations, counting the observed one,
          with r at least as large.
        - `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.
        - `n_perm`: The number of permutations.
        - `ss`: The symmetric Procrustes sum of squares, m². `vegan::protest()`'s `ss`.
        - `n`: The number of samples.
        - `n_axes`: The number of axes compared (after any zero-padding).
        - `procrustes`: The fit: `procrustes()`'s result (an ordination), with `symmetric=True`, which
          `plot_scatter()` draws.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        Attribute `r_perm` is a vector of the statistics of the permutations, as `vegan::protest()`'s
        `t`. `to_frame()` gives the main results as one row.

    References
    ----------
    Jackson, D. A. (1995). PROTEST: a PROcrustean Randomization TEST of community environment
    concordance. *Ecoscience*, 2(3), 297-303. https://doi.org/10.1080/11956860.1995.11682297

    Peres-Neto, P. R., & Jackson, D. A. (2001). How well do multivariate data sets match? The advantages
    of a Procrustean superimposition approach over the Mantel test. *Oecologia*, 129(2), 169-178.
    https://doi.org/10.1007/s004420100720

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> ord = mieco.pcoa(dm, n_axes=3)
    >>> ord2 = mieco.pca(study, norm="hellinger", n_axes=3)
    >>> r = mieco.procrustes_test(ord, target=ord2, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/procrustes_test.html
    """


@native
def rda(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    scale: bool = False,
    n_axes: int = 3,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Redundancy Analysis (RDA).

    Constrained ordination of samples from their feature abundances: the axes of a (normalized) count
    table that sample metadata explain, followed by principal components of what they leave unexplained.
    Gives the same results as `vegan::rda()`, computed straight from sparse input without forming any n
    x n or dense table, so it takes far less time and memory for large datasets. With `norm="hellinger"`
    or `norm="chord"` it is transformation-based RDA (tb-RDA); with `Condition()` terms, partial RDA.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature abundances (samples × features), or any of the table types listed
        under "Input Types".
    formula : str, default None
        Instead of `groups`, for models of several variables: a one-sided formula naming the variables
        in `data` that constrain the ordination, such as `~ treatment + ph`. `None`: Not given: the
        model is `groups`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    groups : name of a column of the metadata, or one value per sample, default None
        The one variable that constrains the ordination: a vector or factor with one value per sample,
        matched to the samples in `counts` by name when both are named, else in the same order. `None`:
        No groups.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts before the PCA.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    scale : bool, default False
        Scale each feature to unit variance (after `norm`, before the analysis), as in `vegan::rda(scale
        = True)` and `pca()`'s `scale`, so that every feature has equal weight.
    n_axes : int, default 3
        The number of axes to return. At least 1.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"biplot"`,
        `"fit"`, `"levels"`.

        A numeric matrix with one row per sample and one column per axis, as described in "Ordination
        result" below. Constrained axes come first, named `"RDA1"`, `"RDA2"`, etc. If the constraints
        give fewer than `n_axes` of them, unconstrained axes follow, named `"PC1"`, `"PC2"`, etc. The
        values are `vegan`'s site scores ("wa" scores, scaling 2): what `vegan::scores(x, display =
        "sites")` returns and what `phyloseq::plot_ordination()` plots. Its attributes are those of
        `dbrda()`, with the same meanings, plus `loadings`:

        - `method`: `"rda"`.
        - `eig`: The variance of each axis.
        - `prop`: The proportion of the variance that each axis explains, not counting the conditional
          variance: `eig / (trace - inertia[["conditional"]])`. `vegan`'s "Proportion Explained".
        - `trace`: The total variance: the sum of all features' variances (after `norm` and `scale`), as
          `pca()`'s `trace`.
        - `inertia`: The total variance split into three parts, which add up to `trace`: a named vector
          of - `conditional`: explained by the `Condition()` variables (`0` if there are none); -
          `constrained`: explained by the constraints, after the conditions (the sum of all constrained
          eigenvalues); - `unconstrained`: the rest.
        - `constrained_eig`: Every non-zero constrained eigenvalue.
        - `r_squared`: The proportion of the total variance that the constraints explain,
          `inertia[["constrained"]] / trace`, as `vegan::RsquareAdj(x)$r.squared`.
        - `adj_r_squared`: `r_squared` adjusted for the number of constraint columns, as
          `vegan::RsquareAdj(x)$adj.r.squared`; see `dbrda()` for the formula, with and without
          conditions. `NA` when the model leaves no residual degrees of freedom.
        - `biplot`: Biplot scores of the constraints: one row per column of the model matrix and one
          column per axis (`0` for unconstrained axes). `vegan::scores(x, display = "bp")`.
        - `centroids`: The centroid of each factor level on each axis, as `vegan::scores(x, display =
          "cn")`, or `None` if no variable is a factor.
        - `vif`: The variance inflation factors of the model's columns, as `dbrda()`'s and
          `vegan::vif.cca(x)`; see `vif()`.
        - `loadings`: The species scores: one row per feature and one column per axis, `vegan::scores(x,
          display = "species")` (scaling 2). Unlike `pca()`'s `loadings`, these are not unit-length:
          each axis's are scaled by the square root of its share of the variance, so that the sites and
          species form a correlation biplot, as in `vegan`. `plot(x, scaling = 1)` (or `3`) draws
          `vegan`'s other scalings.

    References
    ----------
    Rao, C. R. (1964). The use and interpretation of principal component analysis in applied research.
    *Sankhya A*, 26(4), 329-358.

    Legendre, P., & Gallagher, E. D. (2001). Ecologically meaningful transformations for ordination of
    species data. *Oecologia*, 129(2), 271-280. https://doi.org/10.1007/s004420100716

    Borcard, D., Legendre, P., & Drapeau, P. (1992). Partialling out the spatial component of ecological
    variation. *Ecology*, 73(3), 1045-1055. https://doi.org/10.2307/1940179

    Legendre, P., Oksanen, J., & ter Braak, C. J. F. (2011). Testing the significance of canonical axes
    in redundancy analysis. *Methods in Ecology and Evolution*, 2(3), 269-277.
    https://doi.org/10.1111/j.2041-210X.2010.00078.x

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.rda(study, formula="~ diet + ph", norm="hellinger")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rda.html
    """


@native
def rpca(
    counts: Counts,
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    max_iters: int = 5,
    tol: float = 1e-05,
    min_sample_count: float = 0,
    min_feature_count: float = 0,
    min_feature_frequency: float = 0,
    distances: bool = False,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Robust Aitchison PCA (RPCA).

    Ordinates samples straight from a count table, treating zeros as missing values rather than
    replacing them with pseudocounts. Robust Aitchison PCA (Martino et al. 2019) is the method of
    DEICODE and of QIIME 2's `gemelli` plugin: a robust centered log-ratio transform of the non-zero
    counts, completion of the missing entries with a low-rank matrix (OptSpace), and a PCA of the
    completed matrix. It returns sample scores and feature loadings for a biplot.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features), or any of the other objects listed in
        "Input Types".
    margin : {1, 2}, default 1
        The margin containing samples.
    n_axes : int, default 3
        The rank of the low-rank model, which is also the number of axes returned: a whole number from 1
        to 10 (gemelli suggests fewer than 10). At least 1 and at most 10.
    max_iters : int, default 5
        The largest number of OptSpace gradient descent iterations; fewer are run if `tol` is reached
        first. At least 1 and at most 1e+06.
    tol : float, default 1e-05
        Stop early once the root mean squared error of the fit to the (rescaled) observed values falls
        below `tol`. At least 0.
    min_sample_count : float, default 0
        Drop samples whose total count (after the feature filters) is not above this. At least 0.
    min_feature_count : float, default 0
        Drop features whose total count is not above this. At least 0.
    min_feature_frequency : float, default 0
        Drop features that are non-zero in no more than this percentage of samples (0 to 100). At least
        0 and at most 100.
    distances : bool, default False
        If `True`, also return gemelli's distances between samples, as a `dist` object in attribute
        `dm`.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"levels"`.

        A numeric matrix with one row per kept sample and one column per axis, named `"RPCA1"`,
        `"RPCA2"`, etc., as described in "Ordination result" below. Samples removed by the filters (see
        "Method") have no row. Rows are named after the samples, or numbered by their position in
        `counts` if it has no sample names, so that the kept samples can always be identified. Its
        attributes are:

        - `method`: `"rpca"`.
        - `eig`: The variance of each axis: s² / (n - 1) for n kept samples, as for `pca()`. See
          "Relation to gemelli's results".
        - `prop`: The proportion of the centered completed matrix's total variance that each axis
          explains, `eig / trace`. This is gemelli's `proportion_explained`.
        - `trace`: The centered completed matrix's total variance: the sum of all `n_axes` axes'
          variances. (The completed matrix has rank `n_axes`.)
        - `loadings`: A matrix with one row per kept feature and one column per axis: the unit-length
          feature loadings, for a biplot.
        - `cost`: The root mean squared error of the low-rank fit to the observed values, after
          OptSpace's initialization and after each iteration (on OptSpace's rescaled data, as gemelli
          measures it).
        - `n_iters`: The number of OptSpace iterations run.
        - `dm`: Only with `distances=True`. A `dist` object of distances between the kept samples, a
          mieco result of kind `dist` (class `["mieco", "dist"]`, see mieco), as `beta_div()` returns.

    References
    ----------
    Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi, A., Knight, R., & Zengler, K.
    (2019). A novel sparse compositional technique reveals microbial perturbations. *mSystems*, 4(1),
    e00016-19. https://doi.org/10.1128/mSystems.00016-19

    Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA and other compositional data
    analysis methods at controlling for uneven sequencing effort. *mSystems*, 11, e00930-26.
    https://doi.org/10.1128/msystems.00930-26

    Schloss, P. D. (2024). Rarefaction is currently the best approach to control for uneven sequencing
    effort in amplicon sequence analyses. *mSphere*, 9, e00354-23.
    https://doi.org/10.1128/msphere.00354-23

    Keshavan, R. H., Montanari, A., & Oh, S. (2010). Matrix completion from a few entries. *IEEE
    Transactions on Information Theory*, 56(6), 2980-2998. https://doi.org/10.1109/TIT.2010.2046205

    Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*. Chapman & Hall, London.

    Martino, C. (2019). *gemelli* (Python package, version 0.0.13). BSD 3-Clause License.
    https://pypi.org/project/gemelli/

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.rpca(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rpca.html
    """


@native
def rpca_joint(
    counts: Union[Sequence[Counts], Mapping[str, Counts]],
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    max_iters: int = 5,
    n_test_samples: int = 10,
    test_samples: Union[Samples, str, Values, None] = None,
    data: Union[Metadata, None] = None,
    norm: Literal["rclr", "none"] = "rclr",
    min_sample_count: float = 0,
    min_feature_count: float = 0,
    min_feature_frequency: float = 0,
    shared_names: Literal["error", "suffix"] = "error",
    distances: bool = False,
    cpus: int = DEFAULT,
) -> Result:
    """Joint Robust Aitchison PCA (Joint-RPCA) of Several Tables.

    Ordinates the same samples measured by several 'omics at once (16S, metagenomics, metabolomics,
    ...): Joint-RPCA (Cordazzo Vargas et al. 2026), as gemelli's `joint_rpca()` and QIIME 2's `gemelli
    joint-rpca` run it. Each table is robust-clr transformed, and one low-rank model with **shared
    sample factors** and a feature factor per table is fitted to all of them, treating zeros as missing
    values, as `rpca()` does for one table. Held-out test samples give a cross-validated reconstruction
    error after each iteration, to guide the choice of `n_axes`; they are then projected onto the
    ordination. With one table, it is gemelli's `rpca_with_cv()`.

    Parameters
    ----------
    counts : list or dict of tables
        A list of two or more count tables (one is allowed) of the same samples, each a numeric matrix
        (samples × features) or any of the other objects listed in "Input Types", named by table:
        `list(taxa = otus, metabolites = mtb)`.
    margin : {1, 2}, default 1
        The orientation of every table: `1` if samples are rows, `2` if samples are columns.
    n_axes : int, default 3
        The rank of the joint model, which is also the number of axes returned: a whole number from 1 to
        10. At least 1 and at most 10.
    max_iters : int, default 5
        The number of iterations: they are all run (there is no tolerance, as in gemelli). At least 1
        and at most 1e+06.
    n_test_samples : int, default 10
        How many samples to hold out as test samples when `test_samples` is `None`, chosen spread along
        the first axis of an `rpca()` of the first table (see "Test samples"); `0` for none. At least 0.
    test_samples : name of a column of the metadata, or one value per sample or str or array, default None
        The test samples, instead of choosing them: the names of samples, a logical vector with one
        value per sample used (`True` for a test sample), or the name of a column of `data` holding
        `"train"` or `"test"` for each sample (gemelli's `train_test_column`). `None`: to choose
        `n_test_samples` of them.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample (matched by row name, else in the first
        table's order), when `test_samples` names one of its columns. `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    norm : {"rclr", "none"}, default "rclr"
        `"rclr"`, the robust clr transform of each table (gemelli's default), or `"none"` for tables
        already transformed (or normalized): their values are used as they are, with `NA` as the missing
        values, and the filters are not applied (as gemelli's `rclr_transform_tables=False`).
    min_sample_count : float, default 0
        `rpca()`'s filters, applied to each table. At least 0.
    min_feature_count : float, default 0
        `rpca()`'s filters, applied to each table. At least 0.
    min_feature_frequency : float, default 0
        `rpca()`'s filters, applied to each table. At least 0 and at most 100.
    shared_names : {"error", "suffix"}, default "error"
        What to do with feature names that more than one table has (a genus in a 16S and in a
        metagenomic table): `"error"` (the default) stops, naming them; `"suffix"` adds the table's name
        to each of them, in every table that has it (`"Prevotella:taxa"` and `"Prevotella:genes"`).
    distances : bool, default False
        If `True`, also return gemelli's distances between samples, as a `dist` object in attribute
        `dm`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"cv_error"`.

        A numeric matrix with one row per sample used (the training and the test samples, in the first
        table's order) and one column per axis, named `"RPCA1"`, `"RPCA2"`, etc., as described in
        "Ordination result" below. Its attributes are those of `rpca()` (`method`, `eig`, `prop`,
        `trace`, `loadings`, `n_iters`, and `dm` with `distances=True`) except `cost`, and:

        - `method`: `"rpca_joint"`.
        - `eig`, `prop`, `trace`: as `rpca()`'s, from the training samples: `eig` is s² / (n - 1) for n
          training samples.
        - `loadings`: One row per feature of every table (stacked, in the order of `counts`) and one
          column per axis: the unit-length feature loadings. Its attribute `table` is a factor naming
          each row's table, so `split(as.data.frame(ord.attrs["loadings"]), attr(ord.attrs["loadings"],
          "table"))` gives each table's.
        - `test`: A logical vector, `True` for the rows of the test samples.
        - `cv_error`: A data frame with one row per iteration: `iteration`, `mean` and `sd`, the mean
          and (population) standard deviation over the tables of the test samples' reconstruction error
          (gemelli's `mean_CV` and `std_CV`). `NA` without test samples.

    References
    ----------
    Cordazzo Vargas, B., Martino, C., Dilmore, A. H., Metcalf, J. L., Burcham, Z. M., Lahti, L., ... &
    Shenhav, L. (2026). Joint-RPCA: domain-aware multi-omics integration for systems microbiology.
    *Molecular Systems Biology*, 22(11), 1789-1808. https://doi.org/10.1038/s44320-026-00236-3

    Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi, A., Knight, R., & Zengler, K.
    (2019). A novel sparse compositional technique reveals microbial perturbations. *mSystems*, 4(1),
    e00016-19. https://doi.org/10.1128/mSystems.00016-19

    Keshavan, R. H., Montanari, A., & Oh, S. (2010). Matrix completion from a few entries. *IEEE
    Transactions on Information Theory*, 56(6), 2980-2998. https://doi.org/10.1109/TIT.2010.2046205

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
    >>> families = mieco.count_rollup(study, feature_groups="Family")
    >>> r = mieco.rpca_joint({"genera": study, "families": families}, n_test_samples=6)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rpca_joint.html
    """


@native
def rpca_phylo(
    counts: Counts,
    tree: Union[Tree, None] = None,
    margin: Literal[1, 2] = 1,
    n_axes: int = 3,
    max_iters: int = 5,
    tol: float = 1e-05,
    min_sample_count: float = 0,
    min_feature_count: float = 0,
    min_feature_frequency: float = 0,
    min_depth: int = 0,
    distances: bool = False,
    node_counts: bool = False,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Phylogenetic Robust Aitchison PCA.

    Robust Aitchison PCA (`rpca()`) of a count table expanded to every node of a phylogenetic tree: each
    node's count is the total of the tips below it, weighted by its branch length. Clades that change
    together then act as one feature, and the result is a compositional counterpart of a UniFrac PCoA,
    with loadings for every clade. This is gemelli's `phylogenetic_rpca()` (Martino et al. 2022), QIIME
    2's `gemelli phylogenetic-rpca`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of count data (samples × features), or any of the other objects listed in
        "Input Types".
    tree : Result, Newick text or a path, or Dataset, default None
        A `phylo` object whose tips include every feature of `counts` (see `read_tree()`). `None`: Taken
        from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree`
        attribute) where a tree is needed.
    margin : {1, 2}, default 1
        The margin containing samples.
    n_axes : int, default 3
        The rank of the low-rank model, which is also the number of axes returned: a whole number from 1
        to 10. At least 1 and at most 10.
    max_iters : int, default 5
        The largest number of OptSpace gradient descent iterations; fewer are run if `tol` is reached
        first. At least 1 and at most 1e+06.
    tol : float, default 1e-05
        Stop early once the root mean squared error of the fit to the (rescaled) observed values falls
        below `tol`. At least 0.
    min_sample_count : float, default 0
        Drop samples whose total count (after the feature filters) is not above this. At least 0.
    min_feature_count : float, default 0
        Drop tips whose total count is not above this. At least 0.
    min_feature_frequency : float, default 0
        Drop tips that are non-zero in no more than this percentage of samples (0 to 100). At least 0
        and at most 100.
    min_depth : int, default 0
        Drop the internal nodes that have at most this many tips with counts below them (gemelli's
        `min_depth`). At least 0.
    distances : bool, default False
        If `True`, also return gemelli's distances between samples, as a `dist` object in attribute
        `dm`.
    node_counts : bool, default False
        If `True`, also return the count of every node in every sample (the total of its tips' counts,
        not weighted by branch length) in attribute `node_counts`.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"loadings"`, `"levels"`.

        A numeric matrix with one row per kept sample and one column per axis, named `"RPCA1"`,
        `"RPCA2"`, etc., with the same attributes as `rpca()`'s (see "Ordination result" below), except
        that:

        - `method` is `"rpca_phylo"`.
        - `loadings` has one row per **node** of the tree that is used: the tips, named by their labels,
          and the internal nodes, named `"n<id>"` as gemelli names them (see "Method"). In a covariance
          biplot, `plot(ord, scaling = "covariance", links = )`, links between nodes are log ratios of
          their branch-length-weighted counts (see "Compositional biplots" in ord_plots).
        - `tree`: the tree that was used, as a `phylo` object: `tree` cut down to the tips with counts,
          with nodes merged and removed as described in "Method", and with internal nodes labelled with
          the names used in `loadings`, so that loadings can be drawn on it. Its root length, if not 0,
          is in `root.edge`.
        - `node_counts`: Only with `node_counts=True`. The node counts, with one row per kept sample and
          one column per node (in the order of `loadings`): a sparse `dgCMatrix` if the Matrix package
          is installed, else a base matrix.

    References
    ----------
    Martino, C., McDonald, D., Cantrell, K., Dilmore, A. H., Vázquez-Baeza, Y., Shenhav, L., Shaffer, J.
    P., Rahman, G., Armstrong, G., Allaband, C., Song, S. J., & Knight, R. (2022). Compositionally aware
    phylogenetic beta-diversity measures better resolve microbiomes associated with phenotype.
    *mSystems*, 7(3), e00050-22. https://doi.org/10.1128/msystems.00050-22

    Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi, A., Knight, R., & Zengler, K.
    (2019). A novel sparse compositional technique reveals microbial perturbations. *mSystems*, 4(1),
    e00016-19. https://doi.org/10.1128/mSystems.00016-19

    Martino, C. (2019). *gemelli* (Python package, version 0.0.13). BSD 3-Clause License.
    https://pypi.org/project/gemelli/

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
    >>> r = mieco.rpca_phylo(study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rpca_phylo.html
    """


@native
def splsda(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    n_features: Union[int, Sequence[int]] = 10,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    scale: bool = True,
    n_axes: int = 2,
    max_iters: int = 500,
    tol: float = 1e-06,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Sparse Partial Least Squares Discriminant Analysis (sPLS-DA).

    Supervised ordination that selects features: the components of a (normalized) count table that best
    separate known groups, each built from a chosen number of features only. Sparse PLS-DA (Lê Cao et
    al. 2011) is `plsda()` with an L1 penalty on each component's feature weights, so the features it
    keeps are the ones that discriminate the groups. Gives the same results as `mixOmics::splsda()`,
    computed straight from sparse input without forming any dense table.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature abundances (samples × features), or any of the table types listed
        under "Input Types".
    groups : name of a column of the metadata, or one value per sample
        The known group of each sample: a vector or factor with one value per sample, matched to the
        samples in `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the column named in `groups`.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    n_features : int, or several, default 10
        The number of features each component keeps (`mixOmics`' `keepX`): one whole number for every
        component, or one per component. At least 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the incoming counts.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    scale : bool, default True
        Scale each feature to unit variance (after `norm`, before the analysis), and each column of the
        dummy matrix too, as scikit-learn's `PLSRegression(scale = True)` and `mixOmics::plsda(scale =
        True)` do, so that every feature has equal weight.
    n_axes : int, default 2
        The number of components to return. At least 1 and at most 1e+06.
    max_iters : int, default 500
        The most iterations to run for each component (`mixOmics`' `max.iter`, which allows one more).
        At least 1 and at most 1e+09.
    tol : float, default 1e-06
        The iterations for a component stop once the squared change in its (unit-length) weights is
        below `tol` (`mixOmics`' `tol`). Above 0.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `splsda`, `model`, `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`,
        `"loadings"`, `"levels"`.

        A numeric matrix with one row per sample and one column per component, named `"sPLSDA1"`,
        `"sPLSDA2"`, etc.: a mieco result of kinds `splsda`, `model` (for `predict()`; see
        **Predictions**) and `ord` (see "Ordination result" below, and mieco_kinds). The values are the
        X scores (`mixOmics`' `variates$X`). Attributes, as `plsda()`'s:

        - `method`: `"splsda"`.
        - `eig`, `prop`, `trace`: the variance of the table each component explains, its proportion of
          the total (`mixOmics`' `prop_expl_var$X`), and the total, as for `plsda()`.
        - `loadings`: the X loadings (one row per feature, one column per component). They are not
          sparse.
        - `weights`: the X weights, unit-length columns that are zero except for the features each
          component keeps (`mixOmics`' `loadings$X`).
        - `y_loadings`, `vip`, `groups`, `centroids`: as for `plsda()`.

        Then:

        - `selected`: a list with one element per component: the features it keeps (names, or positions
          when the features have no names), ordered by decreasing absolute weight
          (`mixOmics::selectVar()`).
        - `n_iters`: the iterations run for each component.
        - `center`, `scale`: each feature's mean and standard deviation in the normalized table (`scale`
          only with `scale=True`; 0 for constant features), and `norm` and `pseudocount`: the
          normalization. These are what `predict()` needs to place new samples.

    References
    ----------
    Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant analysis: biologically
    relevant feature selection and graphical displays for multiclass problems. *BMC Bioinformatics*, 12,
    253. https://doi.org/10.1186/1471-2105-12-253

    Lê Cao, K.-A., Rossouw, D., Robert-Granié, C., & Besse, P. (2008). A sparse PLS for variable
    selection when integrating omics data. *Statistical Applications in Genetics and Molecular Biology*,
    7(1), 35. https://doi.org/10.2202/1544-6115.1390

    Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an R package for 'omics
    feature selection and multiple data integration. *PLoS Computational Biology*, 13(11), e1005752.
    https://doi.org/10.1371/journal.pcbi.1005752

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.splsda(study, groups="diet", n_features=5)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/splsda.html
    """


@native
def splsda_tune(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    n_features: Union[int, Union[float, Sequence[Any], Mapping[str, Any]], Sequence[int]] = (5, 10, 15, 20, 30, 50),
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    scale: bool = True,
    n_axes: Union[int, None] = None,
    prediction: Literal["max", "centroids", "mahalanobis"] = "max",
    measure: Literal["ber", "overall"] = "ber",
    n_folds: Union[int, Literal["auto"]] = "auto",
    folds: Union[Samples, Values, str, None] = None,
    n_repeats: int = 10,
    alpha: float = 0.01,
    max_iters: int = 500,
    tol: float = 1e-06,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Choose sPLS-DA's Number of Features and Components by Cross-Validation.

    Estimates by repeated, stratified cross-validation how well an `splsda()` model classifies new
    samples, for each number of features in a grid, one component at a time, and chooses the number of
    features for each component and the number of components (as `mixOmics::tune.splsda()`; Rohart et
    al. 2017).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of feature abundances (samples × features), or any of the table types listed
        under "Input Types".
    groups : name of a column of the metadata, or one value per sample
        The known group of each sample: a vector or factor with one value per sample, matched to the
        samples in `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the column named in `groups`.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    n_features : int or one value, or a list or dict of them, or several, default (5, 10, 15, 20, 30, 50)
        The numbers of features to try (`mixOmics`' `test.keepX`): a vector of whole numbers, tried for
        every component, or a list with one such vector per component (a single number fixes that
        component, as `mixOmics`' `already.tested.X`). At least 1.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log"}, default "none"
        As for `splsda()`, a normalization that treats each sample on its own, so that held-out samples
        are normalized as the training ones: `"none"` (the default), `"percent"`, `"chord"`,
        `"hellinger"`, `"binary"`, `"clr"`, `"rclr"` or `"log"`.
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    scale : bool, default True
        Scale each feature to unit variance (after `norm`, before the analysis), and each column of the
        dummy matrix too, as scikit-learn's `PLSRegression(scale = True)` and `mixOmics::plsda(scale =
        True)` do, so that every feature has equal weight.
    n_axes : int, default None
        The number of components to tune. `None`: The number of groups. At least 1 and at most 1e+06.
    prediction : {"max", "centroids", "mahalanobis"}, default "max"
        How to assign each held-out sample to a group: `"max"`, `"centroids"` or `"mahalanobis"` (see
        `splsda()`'s Predictions).
    measure : {"ber", "overall"}, default "ber"
        The error to minimize: `"ber"`, the balanced error rate (the mean over the groups of the share
        of each group's samples misclassified), or `"overall"`, the share of all samples misclassified.
    n_folds : int or "auto", default "auto"
        The number of folds. `"auto"` uses 5, or fewer where the data have fewer: as many as the
        smallest group has samples, but at least 2. At least 2 and at most 1e+06.
    folds : name of a column of the metadata, or one value per sample or array or str, default None
        The folds instead: a vector with each sample's fold (any labels), or a column name of `data`,
        for one repeat; or a matrix with one row per sample and one column per repeat. `None`: Random
        folds, from `n_folds` and `seed`.
    n_repeats : int, default 10
        How many times to repeat the cross-validation with new folds (`mixOmics`' `nrepeat`). At least 1
        and at most 1e+06.
    alpha : float, default 0.01
        The significance level of the t-tests that choose the number of components. Above 0 and below 1.
    max_iters : int, default 500
        The most iterations to run for each component (`mixOmics`' `max.iter`, which allows one more).
        At least 1 and at most 1e+09.
    tol : float, default 1e-06
        The iterations for a component stop once the squared change in its (unit-length) weights is
        below `tol` (`mixOmics`' `tol`). Above 0.
    seed : int, default 0
        An integer seed for the folds.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `splsda_tune`. Its tables, for `to_frame()`: `"error"`, `"n_features"`, `"error_class"`.

        A list, a mieco result of kind `splsda_tune`:

        Attributes `method` (`"splsda_tune"`), `prediction`, `measure` and `alpha`.

    References
    ----------
    Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an R package for 'omics
    feature selection and multiple data integration. *PLoS Computational Biology*, 13(11), e1005752.
    https://doi.org/10.1371/journal.pcbi.1005752

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.splsda_tune(study, groups="diet", n_features=[3, 6], n_axes=2, n_folds=3, n_repeats=1)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/splsda_tune.html
    """


@native
def tsne(
    dm: Distances,
    n_axes: int = 2,
    perplexity: Union[float, Literal["auto"]] = "auto",
    theta: float = 0.5,
    gradient: Literal["auto", "exact", "barnes_hut"] = "auto",
    init: Union[Literal["pcoa", "random"], Matrix] = "pcoa",
    max_iters: int = 1000,
    early_exaggeration: float = 12,
    learning_rate: Union[Literal["auto"], float] = "auto",
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """t-distributed Stochastic Neighbor Embedding (t-SNE).

    Ordinates samples from their distances, for plotting beta diversity, by placing samples that are
    near neighbors in `dm` near each other on the plot. t-SNE is good at showing clusters, but the
    distances between clusters, and their sizes, mean little. A port of scikit-learn's `TSNE` (with
    `metric="precomputed"`) to parallel C, with exact and Barnes-Hut gradients, that never copies `dm`
    into an n × n matrix.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 2
        The number of dimensions. At least 1 and at most 1e+06.
    perplexity : float or "auto", default "auto"
        Roughly, how many neighbors each sample's neighborhood counts. `"auto"` uses 30, or (n - 1) / 3
        when that is smaller, and says which (see mieco_conditions). Above 0.
    theta : float, default 0.5
        Accuracy of the Barnes-Hut gradient, from 0 (exact, and slow) to 1 (fast, and rough): a group of
        samples is treated as one point when its cell's width, divided by its distance, is below
        `theta`. At least 0 and at most 1.
    gradient : {"auto", "exact", "barnes_hut"}, default "auto"
        How to compute the gradient: `"exact"`, `"barnes_hut"`, or `"auto"` (the default), which uses
        `"exact"` for up to 500 samples, or when `k > 3`, and `"barnes_hut"` otherwise, and says which
        in a message (see mieco_conditions).
    init : {"pcoa", "random"} or Result or array, default "pcoa"
        The starting layout: `"pcoa"` (the default), `"random"`, or a numeric matrix with one row per
        sample, in the same order as `dm`, and `n_axes` columns, none of them constant (a constant
        column could never move).
    max_iters : int, default 1000
        The most iterations to run, including the first 250 with early exaggeration. At least 1 and at
        most 1e+06.
    early_exaggeration : float, default 12
        How much to multiply the affinities by during the first 250 iterations, which pulls clusters
        apart early on. Above 0.
    learning_rate : {"auto"} or float, default "auto"
        The step size: a positive number, or `"auto"` (the default) for max(n / early_exaggeration / 4,
        50), as in scikit-learn, said in a message (see mieco_conditions). Above 0.
    seed : int, default 0
        An integer seed for the random starting layout.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"fit"`, `"levels"`.

        A numeric matrix with one row per sample and one column per dimension, named `"TSNE1"`,
        `"TSNE2"`, etc., as described in "Ordination result" below. `method` is `"tsne"`; `eig` and
        `prop` are `NA`, as t-SNE has no eigenvalues. Then come:

        - `kl_divergence`: The Kullback-Leibler divergence of the result's affinities from the input
          affinities: the quantity t-SNE minimizes. With the Barnes-Hut gradient, it is the Barnes-Hut
          estimate.
        - `perplexity`: The perplexity used, after any reduction.
        - `init`: How the starting layout was chosen: `"pcoa"`, `"random"`, or `"matrix"` (given in
          `init`); `"none"` for fewer than 2 samples, which are all placed at 0.
        - `n_iters`: The number of iterations run.
        - `learning_rate`: The learning rate used.
        - `gradient`: `"exact"` or `"barnes_hut"`.

    References
    ----------
    van der Maaten, L., & Hinton, G. (2008). Visualizing data using t-SNE. *Journal of Machine Learning
    Research*, 9(86), 2579-2605. https://jmlr.org/papers/v9/vandermaaten08a.html

    van der Maaten, L. (2014). Accelerating t-SNE using tree-based algorithms. *Journal of Machine
    Learning Research*, 15(93), 3221-3245. https://jmlr.org/papers/v15/vandermaaten14a.html

    Belkina, A. C., Ciccolella, C. O., Anno, R., Halpert, R., Spidlen, J., & Snyder-Cappione, J. E.
    (2019). Automated optimized parameters for T-distributed stochastic neighbor embedding improve
    visualization and analysis of large datasets. *Nature Communications*, 10, 5415.
    https://doi.org/10.1038/s41467-019-13055-y

    Kobak, D., & Linderman, G. C. (2021). Initialization is critical for preserving global data
    structure in both t-SNE and UMAP. *Nature Biotechnology*, 39, 156-157.
    https://doi.org/10.1038/s41587-020-00809-z

    Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python. *Journal of Machine Learning
    Research*, 12, 2825-2830. https://jmlr.org/papers/v12/pedregosa11a.html

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.tsne(dm, perplexity=8)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/tsne.html
    """


@native
def umap(
    dm: Distances,
    n_axes: int = 2,
    n_neighbors: Union[int, Literal["auto"]] = "auto",
    min_dist: float = 0.1,
    spread: float = 1,
    n_epochs: Union[int, Literal["auto"]] = "auto",
    learning_rate: float = 1,
    negative_sample_rate: float = 5,
    repulsion_strength: float = 1,
    set_op_mix_ratio: float = 1,
    local_connectivity: float = 1,
    bandwidth: float = 1,
    init: Union[Literal["spectral", "pcoa", "random"], Matrix] = "spectral",
    seed: int = 0,
    data: Union[Metadata, None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Uniform Manifold Approximation and Projection (UMAP).

    Ordinates samples from their distances, for plotting beta diversity, by placing samples that are
    near neighbours in `dm` near each other on the plot. Follows the same procedure as `uwot::umap(batch
    = True)` given a `dist` object, and gives the same layout from the same settings, starting
    coordinates and random seeds, but runs in parallel C, without ever copying `dm` into an n × n
    matrix.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    n_axes : int, default 2
        The number of dimensions. At least 1 and at most 1e+06.
    n_neighbors : int or "auto", default "auto"
        How many nearest neighbours of each sample (counting the sample itself) to use. `"auto"` uses
        15, or the number of samples when there are fewer, and says which (see mieco_conditions). At
        least 2.
    min_dist : float, default 0.1
        How close samples can be packed together on the plot, relative to `spread`. At least 0.
    spread : float, default 1
        The scale of the plot's distances, together with `min_dist`. Above 0.
    n_epochs : int or "auto", default "auto"
        The number of optimization epochs; `0` returns the starting layout. `"auto"` uses 500 for up to
        10,000 samples and 200 for more, as `uwot::umap()` does, and says which (see mieco_conditions);
        `None` is the same. At least 0 and at most 1e+06.
    learning_rate : float, default 1
        The initial learning rate (step size) of the optimization. Above 0.
    negative_sample_rate : float, default 5
        How many non-neighbours (negative samples) to push away for each neighbour pulled closer. Above
        0 and at most 1e+06.
    repulsion_strength : float, default 1
        The weight of the repulsion from negative samples, relative to the attraction of neighbours. At
        least 0.
    set_op_mix_ratio : float, default 1
        How the neighbour graphs of the samples are combined, from `0` (fuzzy intersection) to `1`
        (fuzzy union). At least 0 and at most 1.
    local_connectivity : float, default 1
        How many nearest neighbours of each sample are assumed to be fully connected to it. Above 0.
    bandwidth : float, default 1
        Scales the effective number of neighbours, as in `uwot::umap()`. Above 0.
    init : {"spectral", "pcoa", "random"} or Result or array, default "spectral"
        The starting coordinates: `"spectral"` (the default), `"pcoa"`, `"random"`, or a numeric matrix
        with one row per sample and `n_axes` columns.
    seed : int, default 0
        An integer seed for the random parts of the method: the negative samples, random starting
        coordinates, and the small random jitter added to spectral ones.
    data : DataFrame, dict of columns or Dataset, default None
        Only for `split`: a data frame of sample metadata with the column that it names, whose rows are
        matched to the samples by row name (else in their order). `None`: No metadata: variables are
        given as values, one per sample, not as column names.
    split : name of a column of the metadata, or one value per sample, default None
        To make a separate ordination of each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one ordination of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ord`. Its tables, for `to_frame()`: `"scores"`, `"axes"`, `"levels"`.

        A numeric matrix with one row per sample and one column per dimension, named `"UMAP1"`,
        `"UMAP2"`, etc., as described in "Ordination result" below. `method` is `"umap"`; `eig` and
        `prop` are `NA`, as UMAP has no eigenvalues. Then come:

        - `a`, `b`: The parameters of the curve 1 / (1 + a d^(2b)) that turns plot distances d into
          similarities, fitted from `min_dist` and `spread`.
        - `init`: How the starting coordinates were chosen: `"spectral"`, `"pcoa"`, `"random"`, or
          `"matrix"` (given in `init`); `"none"` for fewer than 2 samples, which are placed at 0.
        - `n_epochs`: The number of optimization epochs run.
        - `n_neighbors`: The `n_neighbors` given.

    References
    ----------
    McInnes, L., Healy, J., & Melville, J. (2018). UMAP: Uniform manifold approximation and projection
    for dimension reduction. *arXiv*, 1802.03426. https://doi.org/10.48550/arXiv.1802.03426

    Melville, J. (2020). uwot: The Uniform Manifold Approximation and Projection (UMAP) Method for
    Dimensionality Reduction. R package. Its C++ header library (BSD 2-Clause License) is the basis of
    the graph and layout code. https://github.com/jlmelville/uwot

    Wu, K., & Simon, H. (2000). Thick-restart Lanczos method for large symmetric eigenvalue problems.
    *SIAM Journal on Matrix Analysis and Applications*, 22(2), 602-616.
    https://doi.org/10.1137/S0895479898334605

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.umap(dm, n_neighbors=8)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/umap.html
    """


@native
def varpart(
    x: Union[Distances, Counts],
    data: Union[Metadata, None] = None,
    sets: Union[Mapping[str, Union[str, Sequence[str]]], None] = None,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    margin: Literal[1, 2] = 1,
    chisquare: bool = False,
    permutations: Union[int, Matrix] = 1000,
    seed: int = 0,
    cpus: int = DEFAULT,
    **kwargs: Any,
) -> Result:
    """Variation Partitioning.

    Splits the variation in a community among two to four sets of explanatory variables (such as
    environment, space, and time): the fractions that each set explains on its own, the fractions they
    explain jointly, and what none of them explains. Each fraction is an adjusted R² from (partial)
    redundancy analysis of a count table (`rda()`), distance-based redundancy analysis of distances
    (`dbrda()`), or canonical correspondence analysis (`cca()`), as in `vegan::varpart()`, with the same
    results.

    Parameters
    ----------
    x : Result or square array or table (array, DataFrame or sparse matrix) or Dataset
        The community: a `dist` object of distances among the samples, such as from `beta_div()` or
        `bray()`, for db-RDA; or a count table (samples × features, or any of the table types listed
        under "Input Types"), for RDA, or with `chisquare=True` for CCA.
    **kwargs
        Two to four sets of explanatory variables, each one of: a one-sided formula over the columns of
        `data`, such as `~ ph + temp`; a data frame, whose factor and character columns are coded as
        dummy variables, as `model.matrix()` codes them; a numeric matrix, used as it is (such as
        spatial eigenvectors); or a vector or factor (one variable).
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata for the sets given as formulas: a data frame with one row per sample, matched to
        the samples of `x` by row name (or, without row names, in the same order). `None`: No metadata:
        variables are given as values, one per sample, not as column names.
    sets : dict of formulas or lists of columns, default None
        The sets instead of `...`, for a program that names columns rather than writing formulas: a
        named list of two to four sets, each a character vector of column names of `data` (an additive
        model of them) or a one-sided formula, such as `list(env = ["ph", "temp"], space = ["x", "y"])`.
        `None`: the sets of `...`.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the count table first, as in `rda()`: `"none"`, `"percent"`, `"chord"`, `"hellinger"`,
        `"binary"`, `"clr"`, `"rclr"`, `"log"`, `"chisq"`, or a library-size normalization (`"css"`,
        `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`).
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    chisquare : bool, default False
        Partition the chi-square inertia of the count table by CCA, rather than its variance by RDA, as
        `vegan::varpart(chisquare = True)` does.
    permutations : int or Result or array, default 1000
        With `chisquare=True`: the number of permutations for each adjusted R^2 (at least 1), or a
        matrix with one permutation of the samples per row (such as from `permute::shuffleSet()`), so
        that results can be compared exactly with vegan's. At least 0 and at most 1e+08.
    seed : int, default 0
        With `chisquare=True` and a number of `permutations`: the random seed for the permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `varpart`.

        A data frame with one row per fraction of the Venn diagram, named as vegan names them: `[a]` to
        `[d]` for two sets, `[a]` to `[h]` for three, and `[a]` to `[p]` for four, the last being the
        residuals. The first rows are the fractions unique to each set (`[a]` for the first set, `[b]`
        for the second, ...). Columns:

        - `sets`: Which sets the fraction belongs to, such as `"env"` (unique to `env`), `"env & space"`
          (shared by those two only), or `"residuals"`.
        - `df`: For a unique fraction, the number of model columns that its set adds to all the others
          (its rank, less any it shares with them). `NA` for shared fractions and the residuals.
        - `r_squared`: The fraction of the inertia, unadjusted, which is biased upwards (vegan shows
          `NA`).
        - `adj_r_squared`: The adjusted fraction (Peres-Neto et al. 2006). A shared fraction may be
          negative.
        - `testable`: Whether a (partial) constrained ordination can test the fraction: only the unique
          fractions, each by the set conditioned on all the others, as in `rda(x, formula = ~ set +
          Condition(others))`.

        Attributes:

        - `unions`: A data frame of every set and union of sets (vegan's "Partition table"), with
          columns `fractions` (the Venn fractions it comprises, such as `"[a+d+f+g]"`), `df` (its rank),
          `r_squared`, `adj_r_squared`, and `testable` (all `True`). Rows are named by the sets, joined
          by `+`.
        - `conditional`: For three or four sets, a data frame of each set conditioned on some, but not
          all, of the others (vegan's "Controlling 1 table" and "Controlling 2 tables"), with rows named
          like `"env | space"` and the same columns as `unions`. `None` for two sets.
        - `method`: `"rda"`, `"dbrda"`, or `"cca"`.
        - `norm`: The normalization, for RDA.
        - `total`: The total inertia: for RDA, the sum of squares of the centred (normalized) table
          (vegan's "Total variation (SS)"); for db-RDA, Σd_(ij)² / n over pairs of samples; for CCA, the
          total chi-square inertia.
        - `n`: The number of samples.
        - `set_labels`: The sets as given, named by their names.
        - `n_perm`: For CCA, the number of permutations per adjusted R².

        `plot()` draws its Venn diagram with `plot_venn()` (see varpart_plots).

    References
    ----------
    Borcard, D., Legendre, P., & Drapeau, P. (1992). Partialling out the spatial component of ecological
    variation. *Ecology*, 73(3), 1045-1055. https://doi.org/10.2307/1940179

    Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006). Variation partitioning of species
    data matrices: estimation and comparison of fractions. *Ecology*, 87(10), 2614-2625.
    https://doi.org/10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.varpart(
    ...     study, data=study, sets={"design": "~ diet + day", "chemistry": "~ ph"}, norm="hellinger"
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/varpart.html
    """


@native
def varpart_hierarchical(
    x: Union[Distances, Counts],
    data: Union[Metadata, None] = None,
    sets: Union[Mapping[str, Union[str, Sequence[str]]], None] = None,
    norm: str = "none",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    margin: Literal[1, 2] = 1,
    chisquare: bool = False,
    adjusted: bool = True,
    test_permutations: Union[int, Matrix] = 0,
    permutations: Union[int, Matrix] = 1000,
    seed: int = 0,
    cpus: int = DEFAULT,
    **kwargs: Any,
) -> Result:
    """Hierarchical Partitioning.

    How much of the variation in a community each of several sets of explanatory variables explains,
    shared fractions included: the hierarchical partitioning of Chevan & Sutherland (1991), generalized
    to redundancy analysis (`rda()`), distance-based redundancy analysis (`dbrda()`) and canonical
    correspondence analysis (`cca()`) by Lai et al. (2022), with the same results as
    `rdacca.hp::rdacca.hp()`. Each set's **individual** importance is the fraction it explains on its
    own plus an equal share of every fraction it shares with other sets, so that the individual
    importances add up to the adjusted R² of all the sets together, and can be compared as percentages.
    An optional permutation test of each individual importance is that of `rdacca.hp::permu.hp()`.

    Parameters
    ----------
    x : Result or square array or table (array, DataFrame or sparse matrix) or Dataset
        The community: a `dist` object of distances among the samples, such as from `beta_div()` or
        `bray()`, for db-RDA; or a count table (samples × features, or any of the table types listed
        under "Input Types"), for RDA, or with `chisquare=True` for CCA.
    **kwargs
        Two or more sets of explanatory variables, each one of: a one-sided formula over the columns of
        `data`, such as `~ ph + temp`; a data frame, whose factor and character columns are coded as
        dummy variables, as `model.matrix()` codes them; a numeric matrix, used as it is (such as
        spatial eigenvectors); or a vector or factor (one variable).
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata for the sets given as formulas: a data frame with one row per sample, matched to
        the samples of `x` by row name (or, without row names, in the same order). `None`: No metadata:
        variables are given as values, one per sample, not as column names.
    sets : dict of formulas or lists of columns, default None
        The sets instead of `...`, for a program that names columns rather than writing formulas: a
        named list of sets, each a character vector of column names of `data` (an additive model of
        them) or a one-sided formula, such as `list(env = ["ph", "temp"], space = ["x", "y"])`. `None`:
        the sets of `...`.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize the count table first, as in `rda()`: `"none"`, `"percent"`, `"chord"`, `"hellinger"`,
        `"binary"`, `"clr"`, `"rclr"`, `"log"`, `"chisq"`, or a library-size normalization (`"css"`,
        `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`).
    pseudocount : float or "auto", default "auto"
        Value added to counts to handle zeros when `norm="clr"` or `"log"`; ignored for other
        normalizations. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    margin : {1, 2}, default 1
        The margin containing samples.
    chisquare : bool, default False
        Partition the chi-square inertia of the count table by CCA, rather than its variance by RDA, as
        `vegan::varpart(chisquare = True)` does.
    adjusted : bool, default True
        Partition the adjusted R^2 (`True`, as `rdacca.hp(type = "adjR2")`), or R^2 itself (`False`, as
        `type="R2"`), which is biased upwards and grows with the number of variables in a set.
    test_permutations : int or Result or array, default 0
        Test each set's individual importance with this many permutations (as `rdacca.hp::permu.hp()`);
        `0` for no test. At least 0 and at most 1e+08.
    permutations : int or Result or array, default 1000
        With `chisquare=True` and `adjusted=True`: the number of permutations for each adjusted R^2 of
        CCA (at least 1), or a matrix with one permutation of the samples per row, as in `varpart()`. At
        least 1 and at most 1e+08.
    seed : int, default 0
        The random seed for the permutations of `permutations` and of `test_permutations`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `varpart_hierarchical`. Its tables, for `to_frame()`: `"sets"`, `"commonalities"`,
        `"unions"`.

        A data frame with one row per set, and columns:

        - `set`: The set's name.
        - `df`: The number of model columns of the set (its rank).
        - `unique`: The fraction that the set explains on its own, given all the others (`varpart()`'s
          unique fraction).
        - `average_share`: Its share of the fractions it has in common with other sets: each such
          fraction divided by the number of sets that share it, summed. May be negative.
        - `individual`: `unique + average_share`, the set's individual importance.
        - `individual_percent`: `individual` as a percentage of the sum of all sets' individual
          importances, which is the R² (or adjusted R²) of all the sets together.
        - `p_value`: With `test_permutations`, the permutation p-value of `individual`: the share of
          permutations, counting the data as one, whose individual importance is at least the observed
          one.

        Attributes:

        - `explained`: The R², or adjusted R², of all the sets together (rdacca.hp's
          `Total_explained_variation`).
        - `commonalities`: A data frame of every fraction of the commonality analysis (rdacca.hp's
          `Var.part`), the 2^k - 1 regions of the Venn diagram of the sets: `sets` (the sets that share
          it, such as `"env & space"`), `n_sets`, `fraction` and `percent` (of `explained`). The
          fractions of one set are the unique ones. For two to four sets they are `varpart()`'s
          fractions.
        - `unions`: A data frame of every union of sets: `sets` (joined by `+`), `df` (its rank),
          `r_squared` and `adj_r_squared`.
        - `adjusted`: Whether the adjusted R² was partitioned.
        - `method`: `"rda"`, `"dbrda"`, or `"cca"`.
        - `norm`: The normalization, for RDA.
        - `total`: The total inertia, as in `varpart()`.
        - `n`: The number of samples.
        - `set_labels`: The sets as given, named by their names.
        - `n_perm`: For CCA with `adjusted`, the number of permutations per adjusted R².
        - With `test_permutations`: `n_perm_test`, the number of permutations; `permuted`, `"each set"`
          or `"all sets together"`; and `individual_perm`, the individual importances of every
          permutation (one row per permutation, one column per set).

        `to_frame()` gives the sets' table, and with `part="commonalities"` or `"unions"` the others.
        `plot()` draws `plot_bar()` of the individual importances, and, for two to four sets,
        `plot_venn()` of the commonalities (see varpart_hierarchical_plots).

    References
    ----------
    Chevan, A., & Sutherland, M. (1991). Hierarchical partitioning. *The American Statistician*, 45(2),
    90-96. https://doi.org/10.1080/00031305.1991.10475776

    Lai, J., Zou, Y., Zhang, J., & Peres-Neto, P. R. (2022). Generalizing hierarchical and variation
    partitioning in multiple regression and canonical analyses using the rdacca.hp R package. *Methods
    in Ecology and Evolution*, 13(4), 782-788. https://doi.org/10.1111/2041-210X.13800

    Seibold, D. R., & McPhee, R. D. (1979). Commonality analysis: a method for decomposing explained
    variance in multiple regression analyses. *Human Communication Research*, 5(4), 355-365.
    https://doi.org/10.1111/j.1468-2958.1979.tb00649.x

    Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006). Variation partitioning of species
    data matrices: estimation and comparison of fractions. *Ecology*, 87(10), 2614-2625.
    https://doi.org/10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.varpart_hierarchical(
    ...     study, data=study, sets={"diet": "diet", "ph": "ph", "age": "age"}, norm="hellinger"
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/varpart_hierarchical.html
    """


@native
def vif(
    ord: Matrix,
) -> Result:
    """Variance Inflation Factors of a Constrained Ordination.

    How collinear the explanatory variables of an RDA, CCA or db-RDA are: one variance inflation factor
    (VIF) per column of the model, as `vegan::vif.cca()` gives them. Values above 10 (some authors use
    20) mark variables that are nearly linear combinations of the others, whose biplot arrows and tests
    are then unstable; the usual remedy is to drop the variable with the largest VIF, refit, and repeat.

    Parameters
    ----------
    ord : Result or array
        A result of `rda()`, `cca()`, `dbrda()` or `capscale()` (or of `count_ord()` or `dist_ord()`
        with one of those methods) with at least one constraint.

    Returns
    -------
    Result
        Of kind `vif`.

        A named numeric vector with one value per column of the model matrix, conditions first, then
        constraints, named as `stats::model.matrix()` names them: a factor gets one value per contrast
        (level), and an interaction one per product column. Columns that the ordination dropped because
        they were linear combinations of the ones before them are `NA`. A mieco result of kind `vif`,
        titled after `ord`; `print()` names the values above 10 and the `NA`s below the values.
        Arithmetic gives plain values. The same numbers are the `vif` attribute of `ord`.

    References
    ----------
    Groß, J. (2003). Variance inflation factors. *R News*, 3(1), 13-15.

    Borcard, D., Gillet, F., & Legendre, P. (2018). *Numerical Ecology with R* (2nd ed.). Springer.
    https://doi.org/10.1007/978-3-319-71404-2

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> constrained = mieco.rda(study, groups="diet", norm="hellinger")
    >>> r = mieco.vif(constrained)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/vif.html
    """
